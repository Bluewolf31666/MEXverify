"""Grade missing short exons proposed by a protein-to-genome aligner (command grade-alignments).

MEXverify does not run the aligner and downloads nothing: the user aligns the proteins of each relative to the target
genome with miniprot (--gff) or Spaln (-O0, GFF3) and lists the files. A coding segment is a candidate when

  1. it is <= max_exon nt long,
  2. the segments beside it end exactly at the two boundaries of one annotated intron (same place in the same gene,
     not a paralogue elsewhere), and
  3. it overlaps no annotated coding segment on the same strand.

Candidates with the same coordinates are one call. Its grade is the number of different relatives behind it, and the
number of relatives aligned across that intron at all:

  strong        >= 3 relatives have the exon
  weak          2 relatives
  single        1 relative
  cannot_judge  < 3 relatives have it and < 3 are aligned across the intron, so the count says little

No call is dropped for its grade. The output has the columns of missing.tsv that 'rna' reads."""
import bisect
import collections
import csv
import os

from .discover import STRONG, support_grade
from .gff import _attrs, read_cds
from .junctions import MIN_INTRON
from .seqio import opener, revcomp, translate

COLS = ["cluster", "species", "transcript", "exon_nt", "verdict", "found_aa", "found_nt", "chrom", "g_start", "g_end",
        "strand", "intron_start", "intron_end", "grade", "n_support", "n_aligned", "support", "aligners",
        "splice_score", "splice_ok", "in_discover", "note"]


def read_alignments(path):
    """TSV: relative<TAB>GFF3[.gz]. A relative may have several lines (e.g. one per aligner); it counts once."""
    if not os.path.exists(path):
        raise SystemExit(f"grade-alignments: file not found: {path}")
    out, base = [], os.path.dirname(os.path.abspath(path))
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = [x.strip() for x in line.rstrip("\r\n").split("\t")]
            if len(f) < 2 or not f[0] or not f[1]:
                raise SystemExit(f"{path} line {n}: expected relative<TAB>GFF3")
            gff = os.path.join(base, f[1])
            if not os.path.exists(gff):
                raise SystemExit(f"{path} line {n}: file not found: {gff}")
            out.append((f[0], gff))
    if not out:
        raise SystemExit(f"{path}: no alignments listed")
    return out


def read_models(path):
    """Aligned models of a miniprot or Spaln GFF3: (chrom, strand, aligner, sorted segments). Spaln writes the
    feature type 'cds', miniprot 'CDS'. The query is part of the key because joined files can repeat an ID."""
    segs = collections.defaultdict(set)
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9 or f[2].lower() != "cds":
                continue
            a = _attrs(f[8])
            tool = {"ALN": "spaln"}.get(f[1], f[1])
            segs[f[0], f[6], tool, a.get("Parent", a.get("ID", "")), a.get("Target", "").split(" ")[0]].add(
                (int(f[3]), int(f[4])))
    for (chrom, strand, tool, _, _), s in segs.items():
        yield chrom, strand, tool, sorted(s)


class Annotation:
    """Introns and coding segments of the target's annotation."""

    def __init__(self, cds):
        self.cds, self.introns, exons = cds, {}, collections.defaultdict(set)
        size = {t: sum(e - s + 1 for s, e in r["segs"]) for t, r in cds.items()}
        for t in sorted(cds, key=lambda t: (-size[t], t)):  # an intron is named after its longest transcript
            r = cds[t]
            s = sorted(r["segs"])
            exons[r["chrom"], r["strand"]].update(s)
            for x, y in zip(s, s[1:]):
                if y[0] - x[1] - 1 >= MIN_INTRON:
                    self.introns.setdefault((r["chrom"], r["strand"], x[1] + 1, y[0] - 1), t)
        self.exons = {k: sorted(v) for k, v in exons.items()}
        self.longest = {k: max(e - s for s, e in v) for k, v in self.exons.items()}

    def overlaps(self, chrom, strand, s, e):
        v = self.exons.get((chrom, strand), [])
        i = bisect.bisect_left(v, (s - self.longest.get((chrom, strand), 0), 0))
        while i < len(v) and v[i][0] <= e:
            if v[i][1] >= s:
                return True
            i += 1
        return False


def collect(alignments, ann, max_exon=51):
    """alignments: (relative, GFF3) pairs. Returns (support, aligned, models per file): support maps (chrom, strand,
    start, end, intron start, intron end) to {relative: set of aligners}, aligned maps an intron to the relatives
    with a model that ends and starts exactly at its two boundaries."""
    support = collections.defaultdict(lambda: collections.defaultdict(set))
    aligned, count = collections.defaultdict(set), []
    for name, path in alignments:
        n = 0
        for chrom, strand, tool, segs in read_models(path):
            n += 1
            for i in range(len(segs) - 1):
                a = segs[i][1] + 1
                for j in (i + 1, i + 2):
                    if j < len(segs) and (chrom, strand, a, segs[j][0] - 1) in ann.introns:
                        aligned[chrom, strand, a, segs[j][0] - 1].add(name)
                        if j == i + 2:
                            s, e = segs[i + 1]
                            if e - s + 1 <= max_exon and not ann.overlaps(chrom, strand, s, e):
                                support[chrom, strand, s, e, a, segs[j][0] - 1][name].add(tool)
        count.append((name, path, n))
    return support, aligned, count


def grade(n_support, n_aligned):
    return "cannot_judge" if n_support < STRONG and n_aligned < STRONG else support_grade(n_support)


def peptide(rec, seq, s, e, a, b):
    """(exon nt, peptide) of the exon s..e in the intron a..b, with the codons that the exon shares with its
    neighbours, in the reading frame of the annotated model."""
    fwd = rec["strand"] == "+"
    segs = rec["segs"]  # 5'->3'
    k = next(i for i, x in enumerate(segs) if (x[1] + 1 == a if fwd else x[0] - 1 == b))

    def cut(x, y):
        return seq[x - 1:y] if fwd else revcomp(seq[x - 1:y])
    left = cut(*segs[k])
    first = (rec.get("phases") or [None])[0] or 0  # a model that starts inside a codon
    shared = (sum(y - x + 1 for x, y in segs[:k + 1]) - first) % 3
    exon = cut(s, e)
    body = (left[-shared:] if shared else "") + exon
    return exon, translate(body + cut(*segs[k + 1])[:-len(body) % 3])


def run(species, genome, gff, alignments, out, missing=None, max_exon=51):
    from .discover import log, write_tsv
    from .seqio import read_fasta
    from .splice import train
    cds = read_cds(gff, True)
    if not cds:
        raise SystemExit(f"grade-alignments: no CDS features in {gff}")
    ann = Annotation(cds)
    files = read_alignments(alignments)
    support, aligned, count = collect(files, ann, max_exon)
    for name, path, n in count:
        if not n:
            log(f"warning: grade-alignments: no aligned model in {path} ({name}); expected GFF3 of miniprot --gff "
                "or spaln -O0")
    relatives = {name for name, _ in files}
    if species in relatives:
        raise SystemExit(f"grade-alignments: {species} is the target and cannot support its own exons")
    if any(n for _, _, n in count) and not aligned:
        log("warning: grade-alignments: no aligned model has an annotated intron; check that the alignments and the "
            "annotation use the same sequence names and the same assembly")
    if len(relatives) < STRONG:
        log(f"warning: grade-alignments: {len(relatives)} relatives; a grade needs {STRONG}, so all calls are "
            "cannot_judge")
    known = None
    if missing:
        with open(missing) as fh:
            known = {(r["chrom"], int(r["g_start"]), int(r["g_end"])) for r in csv.DictReader(fh, delimiter="\t")
                     if r["verdict"] == "missing_exon_in_genome" and r["species"] == species}
    seqs = read_fasta(genome, keep={r["chrom"] for r in cds.values()})
    try:
        model = train(cds, seqs, max_exon)
    except ValueError as err:
        model = None
        log(f"warning: grade-alignments: no splice-site scores: {err}")
    # one row per exon; when several introns hold it, the one most relatives support, then the shortest
    best = {}
    for key, sup in support.items():
        rank = (-len(sup), key[5] - key[4], key)
        if key[:4] not in best or rank < best[key[:4]][0]:
            best[key[:4]] = (rank, key, sup)
    rows = []
    for _, key, sup in sorted(best.values(), key=lambda x: x[1]):
        chrom, strand, s, e, a, b = key
        t = ann.introns[chrom, strand, a, b]
        row = dict(species=species, transcript=t, exon_nt=e - s + 1, verdict="missing_exon_in_genome", chrom=chrom,
                   g_start=s, g_end=e, strand=strand, intron_start=a, intron_end=b, n_support=len(sup),
                   n_aligned=len(aligned[chrom, strand, a, b]), support=",".join(sorted(sup)),
                   aligners=",".join(sorted(set().union(*sup.values()))), cluster=f"AL{len(rows) + 1:05d}")
        row["grade"] = grade(row["n_support"], row["n_aligned"])
        note = []
        if min(s - a, b - e) < MIN_INTRON:
            note.append("short_gap")  # an aligner's frameshift or a gap in the alignment, not an intron
        if (e - s + 1) % 3:
            note.append("frame_shift")
        if chrom in seqs:
            row["found_nt"], row["found_aa"] = peptide(cds[t], seqs[chrom], s, e, a, b)
            if "*" in row["found_aa"]:
                note.append("internal_stop")
            sc = model.score(seqs[chrom], s, e, strand) if model else None
            if sc is not None:
                row["splice_score"], row["splice_ok"] = round(sc, 2), "yes" if sc >= model.cutoff else "no"
        if known is not None:
            row["in_discover"] = "yes" if (chrom, s, e) in known else "no"
        row["note"] = ",".join(note)
        rows.append(row)
    write_tsv(out, rows, COLS)
    n = collections.Counter(r["grade"] for r in rows)
    log(f"grade-alignments: {len(rows)} proposed exons:", ", ".join(
        f"{n[g]} {g}" for g in ("strong", "weak", "single", "cannot_judge")))
    return rows
