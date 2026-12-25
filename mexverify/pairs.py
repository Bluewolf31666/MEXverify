"""pairs: compare two annotations of the SAME genome assembly.

Lists internal coding exons (<= max_exon nt) of the reference annotation that the test annotation (for example the
submitter's) splices directly over: the test model has an intron that joins the two neighbouring exons of the
reference model, and no exon at that place. Whether the reference itself also has a transcript without the exon is
reported, because such an exon may be alternatively spliced and its absence need not be an error.

The reference is a yardstick, not the truth: a listed exon still needs RNA or cross-species evidence."""
import collections
import os

from . import evidence, junctions
from .gff import read_cds

COLS = ["chrom", "strand", "start", "end", "exon_nt", "reference_gene", "reference_transcript", "test_transcript",
        "skip_start", "skip_end", "skip_len", "reference_also_skips", "splice_score", "splice_ok"]


def read_seqmap(path):
    """Two columns: sequence name in the test annotation, name in the reference annotation. An NCBI
    *_assembly_report.txt is also accepted (GenBank -> RefSeq accession)."""
    m = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) >= 9:
                m[f[4]] = f[6]
            elif len(f) >= 2:
                m[f[0]] = f[1]
    return m


def _introns(r):
    segs = sorted(r["segs"])
    return [(segs[i][1] + 1, segs[i + 1][0] - 1) for i in range(len(segs) - 1)]


def compare(ref, test, max_exon=51, seqmap=None):
    """ref, test: read_cds() output. Returns (rows, counts)."""
    seqmap = seqmap or {}
    exons, introns = set(), {}
    for t, r in test.items():
        k = (seqmap.get(r["chrom"], r["chrom"]), r["strand"])
        exons.update(k + tuple(x) for x in r["segs"])
        for i in _introns(r):
            introns.setdefault(k + i, t)
    ref_introns, flank = set(), collections.OrderedDict()
    for t, r in ref.items():
        k = (r["chrom"], r["strand"])
        segs = sorted(r["segs"])
        ref_introns.update(k + i for i in _introns(r))
        for i in range(1, len(segs) - 1):
            if segs[i][1] - segs[i][0] + 1 <= max_exon:
                flank.setdefault(k + tuple(segs[i]), {}).setdefault((segs[i - 1][1] + 1, segs[i + 1][0] - 1), t)
    rows, n = [], collections.Counter()
    for (chrom, strand, s, e), fl in flank.items():
        if (chrom, strand, s, e) in exons:
            n["shared"] += 1
            continue
        hit = [(b - a, a, b, t) for (a, b), t in fl.items() if (chrom, strand, a, b) in introns]
        if not hit:
            n["not_comparable"] += 1  # gene absent from the test annotation, or its neighbouring exons differ
            continue
        _, a, b, t = min(hit)
        also = any((chrom, strand, x, y) in ref_introns for x, y in fl)
        n["skipped_reference_also_skips" if also else "skipped_reference_never_skips"] += 1
        rows.append(dict(chrom=chrom, strand=strand, start=s, end=e, exon_nt=e - s + 1,
                         reference_gene=ref[t]["gene"], reference_transcript=t,
                         test_transcript=introns[(chrom, strand, a, b)], skip_start=a, skip_end=b,
                         skip_len=b - a + 1, reference_also_skips="yes" if also else "no"))
    rows.sort(key=lambda r: (r["chrom"], r["start"], r["end"], r["strand"]))
    return rows, n


def add_evidence(rows, ref, test, seqs, seqmap=None, protein_effect=False, relatives=None, diamond="diamond", cpu=4,
                 tmpdir=None):
    """Evidence columns for the listed exons. Of the reference transcripts with the exon and these neighbours and the
    test transcripts with the skipping intron, the pair that shares the most coding bases is compared (ties: longer
    test CDS, longer reference CDS, name). Returns the column names."""
    seqmap = seqmap or {}
    exon_tx, intron_tx = {}, {}
    for r in rows:
        k = (r["chrom"], r["strand"])
        exon_tx[k + (r["start"], r["end"], r["skip_start"], r["skip_end"])] = []
        intron_tx[k + (r["skip_start"], r["skip_end"])] = []
    for t, r in ref.items():
        k, segs = (r["chrom"], r["strand"]), sorted(r["segs"])
        for i in range(1, len(segs) - 1):
            x = k + tuple(segs[i]) + (segs[i - 1][1] + 1, segs[i + 1][0] - 1)
            if x in exon_tx:
                exon_tx[x].append(t)
    for t, r in test.items():
        k = (seqmap.get(r["chrom"], r["chrom"]), r["strand"])
        for i in _introns(r):
            if k + i in intron_tx:
                intron_tx[k + i].append(t)
    items = []
    for r in rows:
        k = (r["chrom"], r["strand"])
        a = [(t, _bases(ref[t])) for t in exon_tx[k + (r["start"], r["end"], r["skip_start"], r["skip_end"])]]
        b = [(t, _bases(test[t])) for t in intron_tx[k + (r["skip_start"], r["skip_end"])]]
        _, _, _, tt, tr = min((-len(x & y), -len(y), -len(x), u, t) for t, x in a for u, y in b)
        r["compared_reference"], r["compared_test"] = tr, tt
        seq = seqs.get(r["chrom"])
        full, less = (evidence.Model(m["segs"], m["strand"], m.get("phases")) if seq else None
                      for m in (ref[tr], test[tt]))
        items.append((r, None, full, less, (r["start"], r["end"]), seq, False))
    return (["compared_reference", "compared_test"]
            + evidence.annotate(items, protein_effect, relatives, diamond, cpu, tmpdir))


def _bases(r):
    return {p for s, e in r["segs"] for p in range(s, e + 1)}


def run(reference, test, out, genome=None, seqmap=None, max_exon=51, protein_effect=False, relatives=None,
        diamond="diamond", cpu=4, junction_formats=()):
    from .discover import log, write_tsv
    extra = protein_effect or bool(relatives)
    ref = read_cds(reference, extra)
    tst = read_cds(test, extra)
    m = read_seqmap(seqmap) if seqmap else {}
    names = {r["chrom"] for r in ref.values()}
    if not names & {m.get(r["chrom"], r["chrom"]) for r in tst.values()}:
        raise SystemExit("pairs: the two annotations share no sequence name; give --seqmap "
                         "(for NCBI files, the *_assembly_report.txt)")
    rows, n = compare(ref, tst, max_exon, m)
    if genome:
        from .seqio import read_fasta
        from .splice import train
        seqs = read_fasta(genome, keep=names)
        try:
            model = train(ref, seqs, max_exon)
        except ValueError as err:
            model = None
            log(f"warning: pairs: no splice-site scores, splice_score and splice_ok stay empty: {err}")
        for r in rows if model else ():
            sc = model.score(seqs[r["chrom"]], r["start"], r["end"], r["strand"]) if r["chrom"] in seqs else None
            if sc is not None:
                r["splice_score"] = round(sc, 2)
                r["splice_ok"] = "yes" if sc >= model.cutoff else "no"
    cols = COLS
    if extra:
        cols = COLS + add_evidence(rows, ref, tst, seqs, m, protein_effect, relatives, diamond, cpu,
                                   os.path.dirname(os.path.abspath(out)))
    write_tsv(out, rows, cols)
    gaps = [r for r in rows if min(r["start"] - r["skip_start"], r["skip_end"] - r["end"]) < junctions.MIN_INTRON]
    if gaps:
        log(f"warning: {len(gaps)} listed exons border a gap < {junctions.MIN_INTRON} nt in the reference, which is "
            "not an intron (often a genome-error correction in the annotation); they are part of a longer exon, "
            "leave them out of counts of short exons:")
        for r in gaps:
            log(f"  {r['chrom']}:{r['start']}-{r['end']} {r['reference_transcript']}")
    if junction_formats:
        kept = [r for r in rows if not any(r is g for g in gaps)]
        log(f"pairs: {junctions.pairs_lists(kept, out, junction_formats)[0]} junctions listed")
    if not n["skipped_reference_also_skips"] + n["skipped_reference_never_skips"] and n["shared"]:
        log("pairs: no difference at all; one annotation may be a copy of the other")
    log("pairs:", dict(n))
    return rows, n
