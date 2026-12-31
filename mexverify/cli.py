import argparse
import os
import shutil
import subprocess
import sys

from . import __version__, runinfo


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


def _evidence_options(p, needs=""):
    p.add_argument("--protein-effect", action="store_true",
                   help="add columns on what each missing exon changes in the protein: residues only or the reading "
                        "frame, and how many residues; calls are unchanged" + needs)
    p.add_argument("--relatives", metavar="TSV",
                   help="add columns on whether the best-matching protein of each related species carries the exon "
                        "(TSV: name<TAB>proteins.fa[.gz][<TAB>species codes it is used for]); supporting information "
                        "only, weak for exons <= 15 nt; calls are unchanged" + needs)


def _junction_options(p, name):
    for fmt, tool, use in (("star", "STAR", "--sjdbFileChrStartEnd"), ("hisat2", "HISAT2", "--known-splicesite-infile"),
                           ("bed", "BED", "")):
        p.add_argument(f"--{fmt}-junctions", action="store_true",
                       help=f"also write {name}.{'bed' if fmt == 'bed' else fmt + '.tsv'}: the introns on both sides of "
                            f"each proposed exon, " + (f"for {tool} {use}" if use else "as standard BED"))


def _junction_formats(a):
    from .junctions import FORMATS
    return [f for f in FORMATS if getattr(a, f"{f}_junctions")]


def _relatives(a):
    if not a.relatives:
        return None
    from .evidence import read_relatives
    check_tool(a.diamond, "--diamond")
    return read_relatives(a.relatives)


def main(argv=None):
    p = argparse.ArgumentParser(prog="mexverify", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("discover", help="find conserved short exons in a gene family and models that miss them")
    d.add_argument("--samples", required=True, help="TSV: species<TAB>genome.fa[.gz]<TAB>annotation.gff3[.gz]")
    fam = d.add_mutually_exclusive_group(required=True)
    fam.add_argument("--hmm", help="profile HMM(s) defining the family (HMMER3)")
    fam.add_argument("--all-genes", action="store_true",
                     help="search every gene: groups come from reciprocal best DIAMOND hits between species, no HMM")
    d.add_argument("--out", required=True)
    d.add_argument("--max-exon", type=int, default=51, help="max coding exon length in nt (default 51)")
    d.add_argument("--min-exon", type=int, default=1,
                   help="min coding exon length in nt (default 1 = no lower limit, v1.0.0 results)")
    d.add_argument("--min-species", type=int, default=None,
                   help="species that must have an exon for it to count as conserved (default 3; 2 with --relaxed)")
    d.add_argument("--relaxed", action="store_true",
                   help="look for more: the same as --min-species 2 --max-len-diff 0.2. The extra calls are weaker "
                        "(about 45%% confirmed by RNA against about 65%% of the default calls in seven vertebrates); see "
                        "support_grade in missing.tsv. Off by default")
    d.add_argument("--cpu", type=int, default=4, help="CPU cores to use (default 4); results do not depend on it")
    d.add_argument("--jobs", type=int, default=None,
                   help="species processed in parallel (default: --cpu). Lower it if memory is short")
    d.add_argument("--aligner", choices=["python", "numba", "parasail"], default="python",
                   help="local aligner for the ortholog step: built-in (default, reference results), numba (the same "
                        "algorithm compiled, same alignments, needs numba) or parasail "
                        "(optional SIMD; same scores, but tie-breaking among co-optimal alignments can change calls)")
    d.add_argument("--hmmsearch", default="hmmsearch")
    d.add_argument("--diamond", default="diamond")
    d.add_argument("--search", choices=["per-species", "pooled"], default="per-species",
                   help="DIAMOND search: one per target species, best subject only (default), or all species in one "
                        "without a limit on subjects, as in 1.0.2")
    d.add_argument("--mode", choices=["ortholog", "flank"], default="ortholog",
                   help="how members lacking an exon are found: DIAMOND best hits + alignment (default) or flank motifs")
    d.add_argument("--reuse", action="store_true", help="reuse hmmsearch and per-species DIAMOND results in --out whose inputs are unchanged")

    d.add_argument("--incremental", action="store_true",
                   help="for species that are added later: DIAMOND searches every pair of species on its own and keeps "
                        "the results in --out; the next run with this option and the same --out searches only pairs "
                        "with a new or changed species. Includes --reuse")
    d.add_argument("--splice", choices=["label", "filter", "off"], default="label",
                   help="splice-site score learned from each species' annotation: label calls of exons <= 15 nt with "
                        "a confidence and break ties (default), filter out candidates below the cut-off (loses some real exons), or off")
    d.add_argument("--max-len-diff", type=float, default=None, metavar="SHARE",
                   help="also find missing exons whose length differs from the partner's by up to this share, in "
                        "whole codons, for exons >= 31 nt (default 0 = same length only, 0.2 with --relaxed; 0.2 suits exons to 200 nt)")

    d.add_argument("--next-partners", action="store_true",
                   help="when the best-scoring partner does not show the gap or is too different around the exon, try "
                        "the partners in the other species in the order of their scores. Off by default")
    d.add_argument("--min-local-identity", type=float, default=0.55, metavar="SHARE",
                   help="least identity with the partner within 15 residues of the expected exon (default 0.55). "
                        "Models under it are listed in below_identity_limit.tsv. Lower values are not validated")
    _evidence_options(d)
    _junction_options(d, "junctions.<species>")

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

    q = sub.add_parser("pairs", help="short exons of one annotation that another annotation of the same assembly "
                                     "splices over")
    q.add_argument("--reference", required=True, help="reference annotation, GFF3 (e.g. RefSeq)")
    q.add_argument("--test", required=True, help="annotation to check, GFF3 (e.g. the submitter's)")
    q.add_argument("--out", required=True, help="output TSV")
    q.add_argument("--genome", help="genome FASTA with the reference's sequence names; adds splice-site scores")
    q.add_argument("--seqmap", help="TSV: test name<TAB>reference name, or an NCBI *_assembly_report.txt")
    q.add_argument("--max-exon", type=int, default=51, help="max coding exon length in nt (default 51)")
    _evidence_options(q, " (needs --genome)")
    _junction_options(q, "<out>.junctions")
    q.add_argument("--diamond", default="diamond", help="used by --relatives")
    q.add_argument("--cpu", type=int, default=4, help="threads for --relatives (default 4)")

    g = sub.add_parser("grade-alignments", help="grade missing short exons in your own miniprot or Spaln alignments by "
                                                "the number of relatives that support them")
    g.add_argument("--species", required=True, help="name of the target species, as in the --samples of discover and rna")
    g.add_argument("--genome", required=True, help="target genome FASTA")
    g.add_argument("--gff", required=True, help="target annotation, GFF3")
    g.add_argument("--alignments", required=True, help="TSV: relative<TAB>GFF3 of its proteins aligned to the target "
                                                       "genome (miniprot --gff or spaln -O0)")
    g.add_argument("--out", required=True, help="output TSV; 'rna --missing' reads it")
    g.add_argument("--missing", help="missing.tsv from discover; marks the exons it proposes too")
    g.add_argument("--max-exon", type=int, default=51, help="max coding exon length in nt (default 51)")

    n = sub.add_parser("suggest-species", help="list the nearest annotated species of a target, from NCBI files that "
                                               "you downloaded")
    n.add_argument("--species", required=True, help="scientific name or NCBI taxid of the target")
    n.add_argument("--taxonomy", required=True, help="NCBI taxdump.tar.gz, or a folder with its nodes.dmp and names.dmp")
    n.add_argument("--assemblies", required=True, nargs="+", metavar="FILE",
                   help="NCBI assembly_summary files, RefSeq and GenBank, of the group of the target (e.g. plant)")
    n.add_argument("--number", type=int, default=4, help="species to list (default 4, the number that was tested)")
    n.add_argument("--out", help="also write the list as TSV")

    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["verify"]:  # former name of the locus command, still accepted
        print("[mexverify] note: 'verify' is now 'locus'", file=sys.stderr)
        argv[0] = "locus"
    a = p.parse_args(argv)
    if a.cmd == "discover":
        from .discover import run
        if a.min_species is None:  # a value that is given wins over --relaxed
            a.min_species = 2 if a.relaxed else 3
        if a.max_len_diff is None:
            a.max_len_diff = 0.2 if a.relaxed else 0
        if a.incremental and (a.search == "pooled" or a.mode != "ortholog"):
            sys.exit("--incremental needs --search per-species and --mode ortholog")
        if not 0 < a.min_local_identity <= 1:
            sys.exit("--min-local-identity must be above 0 and at most 1 (0.55 = 55%)")
        if a.mode != "ortholog" and (a.next_partners or a.min_local_identity != 0.55):
            sys.exit("--next-partners and --min-local-identity need --mode ortholog")
        samples = read_samples(a.samples)
        if a.all_genes and a.search == "pooled":
            sys.exit("--all-genes needs --search per-species")
        if a.all_genes and a.mode != "ortholog":
            sys.exit("--all-genes needs --mode ortholog")
        if a.hmm:
            if not os.path.exists(a.hmm):
                sys.exit(f"HMM file not found: {a.hmm}")
            check_tool(a.hmmsearch, "--hmmsearch")
        if a.mode == "ortholog":
            check_tool(a.diamond, "--diamond")
        if len(samples) < a.min_species:
            print(f"[mexverify] warning: {len(samples)} species but --min-species {a.min_species}: "
                  f"no exon can count as conserved, so outputs will be empty", file=sys.stderr)
        relatives = _relatives(a)
        os.makedirs(a.out, exist_ok=True)
        runinfo.note_earlier_results(a.out, os.path.join(a.out, "missing.tsv"), a.reuse or a.incremental)
        tools = [("hmmsearch", a.hmmsearch)] * bool(a.hmm) + [("diamond", a.diamond)] * bool(a.mode == "ortholog" or relatives)
        with runinfo.Record(runinfo.path_for(a.out), argv, vars(a), tools,
                            [a.aligner] if a.aligner != "python" else [], samples):
            run(samples, a.hmm, a.out, a.max_exon, a.min_species, a.cpu, a.hmmsearch,
                a.diamond, a.mode, a.reuse, a.jobs, a.aligner, a.splice, a.min_exon, a.search,
                a.max_len_diff, a.protein_effect, relatives, _junction_formats(a), a.incremental,
                a.min_local_identity, a.next_partners)
    elif a.cmd == "rna":
        from .rna import run as rna_run
        runinfo.note_earlier_results(a.out, a.out)
        with runinfo.Record(runinfo.path_for(a.out), argv, vars(a)):
            rna_run(a.missing, a.samples, a.out, a.min_reads, a.psi_high, a.psi_low, a.multi)
    elif a.cmd == "pairs":
        for x in (a.reference, a.test, a.genome, a.seqmap):
            if x and not os.path.exists(x):
                sys.exit(f"pairs: file not found: {x}")
        if (a.protein_effect or a.relatives) and not a.genome:
            sys.exit("pairs: --protein-effect and --relatives need --genome")
        from .pairs import run as pairs_run
        relatives = _relatives(a)
        runinfo.note_earlier_results(a.out, a.out)
        with runinfo.Record(runinfo.path_for(a.out), argv, vars(a), [("diamond", a.diamond)] if relatives else []):
            pairs_run(a.reference, a.test, a.out, a.genome, a.seqmap, a.max_exon, a.protein_effect, relatives,
                      a.diamond, a.cpu, _junction_formats(a))
    elif a.cmd == "grade-alignments":
        for x in (a.genome, a.gff, a.alignments, a.missing):
            if x and not os.path.exists(x):
                sys.exit(f"grade-alignments: file not found: {x}")
        from .aligned import run as grade_run
        runinfo.note_earlier_results(a.out, a.out)
        with runinfo.Record(runinfo.path_for(a.out), argv, vars(a)):
            grade_run(a.species, a.genome, a.gff, a.alignments, a.out, a.missing, a.max_exon)
    elif a.cmd == "suggest-species":
        if a.number < 1:
            sys.exit("suggest-species: --number must be at least 1")
        from .suggest import HOW_TO_GET, run as suggest_run
        for x in (a.taxonomy, *a.assemblies):
            if not os.path.exists(x):
                sys.exit(f"suggest-species: file not found: {x}\n{HOW_TO_GET}")
        if a.out:
            runinfo.note_earlier_results(a.out, a.out)
            with runinfo.Record(runinfo.path_for(a.out), argv, vars(a)):
                suggest_run(a.species, a.taxonomy, a.assemblies, a.number, a.out)
        else:
            suggest_run(a.species, a.taxonomy, a.assemblies, a.number)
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
