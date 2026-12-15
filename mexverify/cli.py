import argparse
import os
import subprocess
import sys

from . import __version__


def read_samples(path):
    out = []
    base = os.path.dirname(os.path.abspath(path))
    for line in open(path):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[0] == "species":
            continue
        sp, genome, gff = f[:3]
        out.append((sp, os.path.join(base, genome), os.path.join(base, gff)))
    return out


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

    v = sub.add_parser("verify", help="gene-level verification of family models (pipeline v2 engine)")
    v.add_argument("--genomes", required=True, help="directory with prepared genomes")
    v.add_argument("--work", required=True)
    v.add_argument("--out", required=True)
    v.add_argument("--preset", default="AP2-VYL")
    v.add_argument("--config", default="", help="extra settings file for the engine (e.g. presets/paper.env)")
    v.add_argument("--engine", default=os.environ.get("MEXVERIFY_ENGINE", ""),
                   help="path to the pipeline v2 folder (run_pipeline.sh)")

    a = p.parse_args(argv)
    if a.cmd == "discover":
        from .discover import run
        run(read_samples(a.samples), a.hmm, a.out, a.max_exon, a.min_species, a.cpu, a.hmmsearch,
            a.diamond, a.mode, a.reuse, a.jobs, a.aligner)
    elif a.cmd == "verify":
        if not a.engine or not os.path.exists(os.path.join(a.engine, "run_pipeline.sh")):
            sys.exit("verify: set --engine to the pipeline v2 folder (contains run_pipeline.sh)")
        env = dict(os.environ)
        preset = os.path.join(a.engine, "presets", a.preset + ".env")
        env["PRESET"] = preset
        if a.config:
            env["CONFIG"] = a.config if os.path.isabs(a.config) else os.path.join(a.engine, a.config)
        cmd = f"bash '{a.engine}/run_pipeline.sh' '{a.genomes}' '{a.work}' '{a.out}'"
        sys.exit(subprocess.call(["bash", "-c", cmd], env=env))


if __name__ == "__main__":
    main()
