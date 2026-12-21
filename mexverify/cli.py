import argparse
import os
import shutil
import subprocess
import sys

from . import __version__


def read_samples(path):
    if not os.path.exists(path):
        sys.exit(f"samples file not found: {path}")
    out = []
    base = os.path.dirname(os.path.abspath(path))
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "species":
                continue
            if len(f) < 3:
                sys.exit(f"{path} line {n}: expected 3 tab-separated columns (species, genome, annotation), "
                         f"got {len(f)}" + (" - columns look space-separated" if " " in line.strip() else ""))
            sp, genome, gff = f[:3]
            genome, gff = os.path.join(base, genome), os.path.join(base, gff)
            for x in (genome, gff):
                if not os.path.exists(x):
                    sys.exit(f"{path} line {n}: file not found: {x}")
            out.append((sp, genome, gff))
    codes = [s[0] for s in out]
    dup = sorted({c for c in codes if codes.count(c) > 1})
    if dup:
        sys.exit(f"{path}: species code used more than once: {', '.join(dup)}")
    return out


def check_tool(name, flag):
    if shutil.which(name) is None:
        sys.exit(f"'{name}' not found on PATH (set {flag} or install it, e.g. "
                 f"mamba install -c conda-forge -c bioconda hmmer diamond)")


def main(argv=None):
    p = argparse.ArgumentParser(prog="mexverify", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("discover", help="find conserved short exons in a gene family and models that miss them")
    d.add_argument("--samples", required=True, help="TSV: species<TAB>genome.fa[.gz]<TAB>annotation.gff3[.gz]")
    d.add_argument("--hmm", required=True, help="profile HMM(s) defining the family (HMMER3)")
    d.add_argument("--out", required=True)
    d.add_argument("--max-exon", type=int, default=51, help="max coding exon length in nt (default 51)")
    d.add_argument("--min-species", type=int, default=3)
    d.add_argument("--cpu", type=int, default=4, help="CPU cores to use (default 4); results do not depend on it")
    d.add_argument("--jobs", type=int, default=None,
                   help="species processed in parallel (default: --cpu). Lower it if memory is short")
    d.add_argument("--aligner", choices=["python", "parasail"], default="python",
                   help="local aligner for the ortholog step: built-in (default, reference results) or parasail "
                        "(optional SIMD; same scores, but tie-breaking among co-optimal alignments can change calls)")
    d.add_argument("--hmmsearch", default="hmmsearch")
    d.add_argument("--diamond", default="diamond")
    d.add_argument("--mode", choices=["ortholog", "flank"], default="ortholog",
                   help="how members lacking an exon are found: DIAMOND best hits + alignment (default) or flank motifs")
    d.add_argument("--reuse", action="store_true", help="reuse per-species hmmsearch results in --out")

    v = sub.add_parser("locus", help="locus-by-locus calls for family models with a preset (pipeline v2 engine)")
    v.add_argument("--genomes", required=True, help="directory with prepared genomes")
    v.add_argument("--work", required=True)
    v.add_argument("--out", required=True)
    v.add_argument("--preset", default="AP2-VYL", help="preset name in <engine>/presets/ or path to an .env file")
    v.add_argument("--config", default="",
                   help="extra settings file (e.g. presets/paper.env); relative paths: current directory, then engine")
    v.add_argument("--engine", default=os.environ.get("MEXVERIFY_ENGINE", ""),
                   help="path to the pipeline v2 folder (run_pipeline.sh)")

    r = sub.add_parser("rna", help="optional: splice-junction reads at missing_exon_in_genome calls (PSI per sample)")
    r.add_argument("--missing", required=True, help="missing.tsv from discover")
    r.add_argument("--samples", required=True,
                   help="TSV: sample<TAB>species<TAB>junctions (BAM, STAR SJ.out.tab or 4-col TSV)[<TAB>cultivar_match]")
    r.add_argument("--out", required=True, help="output TSV (e.g. out/rna.tsv)")
    r.add_argument("--min-reads", type=int, default=10, help="informative reads for a sample to count (default 10)")
    r.add_argument("--psi-high", type=float, default=0.9, help="PSI for annotation_error (default 0.9)")
    r.add_argument("--psi-low", type=float, default=0.1, help="PSI at or below = low inclusion (default 0.1)")
    r.add_argument("--multi", action="store_true", help="STAR SJ.out.tab: add multi-mapping reads (column 8)")

    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["verify"]:  # former name of the locus command, still accepted
        print("[mexverify] note: 'verify' is now 'locus'", file=sys.stderr)
        argv[0] = "locus"
    a = p.parse_args(argv)
    if a.cmd == "discover":
        from .discover import run
        samples = read_samples(a.samples)
        if not os.path.exists(a.hmm):
            sys.exit(f"HMM file not found: {a.hmm}")
        check_tool(a.hmmsearch, "--hmmsearch")
        if a.mode == "ortholog":
            check_tool(a.diamond, "--diamond")
        if len(samples) < a.min_species:
            print(f"[mexverify] warning: {len(samples)} species but --min-species {a.min_species}: "
                  f"no exon can count as conserved, so outputs will be empty", file=sys.stderr)
        run(samples, a.hmm, a.out, a.max_exon, a.min_species, a.cpu, a.hmmsearch,
            a.diamond, a.mode, a.reuse, a.jobs, a.aligner)
    elif a.cmd == "rna":
        from .rna import run as rna_run
        rna_run(a.missing, a.samples, a.out, a.min_reads, a.psi_high, a.psi_low, a.multi)
    elif a.cmd == "locus":
        if not a.engine or not os.path.exists(os.path.join(a.engine, "run_pipeline.sh")):
            sys.exit("locus: set --engine to the pipeline v2 folder (contains run_pipeline.sh)")
        env = dict(os.environ)
        # --preset: a path to an .env file, or a name looked up in <engine>/presets/ (MEXverify's presets/
        # AP2-VYL.env and paper.env are identical copies of the engine v1.0.0 files)
        preset = a.preset if a.preset.endswith(".env") else os.path.join(a.engine, "presets", a.preset + ".env")
        if not os.path.exists(preset):
            sys.exit(f"locus: preset not found: {preset}")
        env["PRESET"] = os.path.abspath(preset)
        if a.config:
            # relative paths: current directory first, then the engine folder
            cfg = a.config if os.path.isabs(a.config) or os.path.exists(a.config) else os.path.join(a.engine, a.config)
            if not os.path.exists(cfg):
                sys.exit(f"locus: config not found: {a.config}")
            env["CONFIG"] = os.path.abspath(cfg)
        cmd = f"bash '{a.engine}/run_pipeline.sh' '{a.genomes}' '{a.work}' '{a.out}'"
        sys.exit(subprocess.call(["bash", "-c", cmd], env=env))


if __name__ == "__main__":
    main()
