"""Optional columns for missing-exon calls (off by default): what the exon changes in the protein
(--protein-effect) and whether proteins of related species carry it (--relatives). They describe a call and never
add, drop or change one.

Both compare a model with the exon and the model without it. In discover these are the repaired and the annotated
model; in pairs, the reference and the tested annotation."""
import collections
import os
import subprocess
import tempfile

from .seqio import revcomp, translate, write_fasta

EFFECT_COLS = ["protein_effect", "aa_missing", "aa_affected", "aa_affected_pct", "protein_aa_with_exon",
               "protein_aa_without_exon"]
CONSERVATION_COLS = ["conservation", "relatives_with_exon", "relatives_without_exon", "relatives_not_judged",
                     "conservation_detail", "conservation_note"]
MIN_JUDGED_NT = 9  # shorter exons change the residue count too little to be judged
SHORT_NT = 15  # up to this length even well-supported exons are often absent from related annotations


class Model:
    """Codons of a coding model on the genome. frame: {genome position: 0, 1 or 2}; codons: position triples, 5'->3'.
    phases: GFF3 phase of each segment (5'->3'); without them the first base starts the first codon and the frame
    runs on through all segments."""

    def __init__(self, segs, strand, phases=None):
        self.segs, self.strand, self.frame, self.codons = segs, strand, {}, []
        cur, f = [], 0
        for k, (s, e) in enumerate(segs):
            if phases and phases[k] is not None:
                f = (3 - phases[k]) % 3
            for p in (range(s, e + 1) if strand == "+" else range(e, s - 1, -1)):
                if f == 0 and cur:
                    self.codons.append(tuple(cur))
                    cur = []
                self.frame[p] = f
                cur.append(p)
                f = (f + 1) % 3
        if cur:
            self.codons.append(tuple(cur))

    def protein(self, seq, stop_at_first=False):
        """Translate, and drop the stop codon (with stop_at_first, everything from the first stop on) and
        incomplete codons at the ends from the codon list. seq: chromosome, or a Region of it."""
        while self.codons and len(self.codons[0]) < 3:
            self.codons.pop(0)
        while self.codons and len(self.codons[-1]) < 3:
            self.codons.pop()
        aa = "".join(self._residue(c, seq) for c in self.codons)
        n = len(aa) - aa.endswith("*")
        if stop_at_first and "*" in aa:
            n = aa.index("*")
        del self.codons[n:]
        return aa[:n].replace("*", "X")

    def _residue(self, c, seq):
        nt = "".join(seq[p - 1:p] for p in c)
        return translate(revcomp(nt[::-1]) if self.strand == "-" else nt) or "X"


def protein_effect(full, less, exon):
    """What is lost from the protein of `full` in `less`, a model of the same gene that joins the two neighbours of
    exon (start, end) directly. Residues count as affected when they are encoded by the exon, or lie in the stretch
    next to the junction that `less` reads in another frame. Differences elsewhere are not counted.

    protein_effect: residues_only (the frame is the same on both sides), internal_segment_changed (the frame differs
    from the junction to a place where it is regained), c_terminus_changed or n_terminus_changed (not regained),
    both_sides_changed (the frame differs on both sides, which the exon alone cannot cause)."""
    i = full.segs.index(exon)
    up, down = full.segs[i - 1], full.segs[i + 1]
    u, d = (up[1], down[0]) if full.strand == "+" else (up[0], down[1])
    codons, other, n = full.codons, set(less.codons), len(full.codons)
    inside = [k for k, c in enumerate(codons) if any(exon[0] <= p <= exon[1] for p in c)]
    if not inside:  # a stop codon comes first
        return dict(protein_effect="not_assessed")
    same_up, same_down = full.frame[u] == less.frame.get(u), full.frame[d] == less.frame.get(d)
    lo, hi = inside[0], inside[-1]
    if not same_up:
        while lo > 0 and codons[lo - 1] not in other:
            lo -= 1
    if not same_down:
        while hi < n - 1 and codons[hi + 1] not in other:
            hi += 1
    if same_up and same_down:
        kind = "residues_only"
    elif same_up:
        kind = "internal_segment_changed" if hi < n - 1 else "c_terminus_changed"
    elif same_down:
        kind = "internal_segment_changed" if lo > 0 else "n_terminus_changed"
    else:
        kind = "both_sides_changed"
    starts = sum(exon[0] <= codons[k][0] <= exon[1] for k in inside)
    return dict(protein_effect=kind, aa_missing=starts, aa_affected=hi - lo + 1,
                aa_affected_pct=round(100 * (hi - lo + 1) / n, 1), protein_aa_with_exon=n,
                protein_aa_without_exon=len(less.codons))


# ---------------------------------------------------------------- proteins of related species
def read_relatives(path):
    """TSV: name<TAB>protein FASTA[.gz][<TAB>species codes it is a relative of, comma-separated]. Paths are relative
    to the file. Returns [(name, path, set of species or None)]."""
    if not os.path.exists(path):
        raise SystemExit(f"relatives file not found: {path}")
    out, base = [], os.path.dirname(os.path.abspath(path))
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 2:
                raise SystemExit(f"{path} line {n}: expected name<TAB>protein FASTA")
            faa = os.path.join(base, f[1])
            if not os.path.exists(faa):
                raise SystemExit(f"{path} line {n}: file not found: {faa}")
            only = {x.strip() for x in f[2].split(",") if x.strip()} if len(f) > 2 else set()
            out.append((f[0], faa, only or None))
    names = [x[0] for x in out]
    dup = sorted({x for x in names if names.count(x) > 1})
    if dup:
        raise SystemExit(f"{path}: name used more than once: {', '.join(dup)}")
    if not out:
        raise SystemExit(f"{path}: no relatives listed")
    return out


def judge(offset, nt, qlen, qstart, qseq, sseq):
    """Does the related protein carry the residues of the exon? offset: coding bases of the query before the exon;
    qlen: query length; qstart: 1-based start of the alignment in the query; qseq, sseq: aligned sequences.
    The residues of the relative between two anchors, 4 residues outside the exon, are counted and compared with the
    number expected with and without the exon. Needs 15 aligned residues with >= 40% identity on each side."""
    e0, e1, n = offset // 3, -(-(offset + nt) // 3), nt / 3
    u, d = e0 - 4, e1 + 4
    q0, col, s = qstart - 1, [], 0
    for x, y in zip(qseq, sseq):
        s += y != "-"
        if x != "-":
            col.append((x, y, s))
    if e0 - 15 < max(0, q0) or e1 + 15 > min(qlen, q0 + len(col)):
        return "no_flank"

    def identity(a, b):
        return sum(x == y for x, y, _ in col[a - q0:b - q0]) / (b - a)

    if identity(e0 - 15, e0) < 0.4 or identity(e1, e1 + 15) < 0.4:
        return "low_identity"
    if col[u - q0][1] == "-" or col[d - q0][1] == "-":
        return "gap_at_anchor"
    k = col[d - q0][2] - col[u - q0][2]
    if abs(k - (d - u)) <= n / 4:
        return "present"
    if abs(k - (d - u - n)) <= n / 4:
        return "absent"
    return "other_length"


def summarise(nt, verdicts):
    """verdicts: [(relative, verdict)] -> the conservation columns of one call."""
    c = collections.Counter(v for _, v in verdicts)
    judged = c["present"] + c["absent"]
    kind = "not_judged" if not judged else "present" if c["present"] >= c["absent"] else "absent"
    note = []
    if nt < MIN_JUDGED_NT:
        note.append(f"exon_under_{MIN_JUDGED_NT}_nt")
    elif nt <= SHORT_NT:
        note.append("reference_only_very_short_exon")
    if kind == "absent":
        note.append("absence_is_not_evidence_against_exon")
    return dict(conservation=kind, relatives_with_exon=c["present"], relatives_without_exon=c["absent"],
                relatives_not_judged=len(verdicts) - judged,
                conservation_detail=";".join(f"{r}={v}" for r, v in verdicts), conservation_note=";".join(note))


def _best_hits(queries, faa, tmp, diamond, cpu):
    """{query: (qstart, aligned query, aligned subject)} of the best subject of each query."""
    q, db, out = (os.path.join(tmp, x) for x in ("query.faa", "relative", "hits.tsv"))
    write_fasta(q, queries.items())
    subprocess.run([diamond, "makedb", "--in", faa, "-d", db, "--quiet", "--threads", str(cpu)], check=True)
    subprocess.run([diamond, "blastp", "-q", q, "-d", db, "-o", out, "--quiet", "--threads", str(cpu),
                    "--very-sensitive", "--masking", "0", "--max-target-seqs", "1", "--max-hsps", "1",
                    "--evalue", "1e-5", "--outfmt", "6", "qseqid", "qstart", "qseq_gapped", "sseq_gapped"], check=True)
    hits = {}
    with open(out) as fh:
        for line in fh:
            name, qs, a, b = line.rstrip("\n").split("\t")
            hits[name] = (int(qs), a, b)
    return hits


def conservation(calls, relatives, diamond="diamond", cpu=4, tmpdir=None):
    """calls: [(species or None, protein with the exon or None, coding offset of the exon in it, exon nt)].
    Returns the conservation columns for each call. A relative is not used for its own species."""
    verdicts = [[] for _ in calls]
    for name, faa, only in relatives:
        use = [i for i, c in enumerate(calls) if c[0] is None or (c[0] != name and (only is None or c[0] in only))]
        ask = [i for i in use if calls[i][1] and calls[i][3] >= MIN_JUDGED_NT]
        ids = {}  # one query per protein
        for i in ask:
            ids.setdefault(calls[i][1], f"q{len(ids)}")
        hits = {}
        if ids:
            with tempfile.TemporaryDirectory(dir=tmpdir, prefix="mexverify_") as tmp:
                hits = _best_hits({v: k for k, v in ids.items()}, faa, tmp, diamond, cpu)
        asked = set(ask)
        for i in use:
            _, prot, off, nt = calls[i]
            h = hits.get(ids[prot]) if i in asked else None
            v = "not_searched" if i not in asked else "no_hit" if h is None else judge(off, nt, len(prot), *h)
            verdicts[i].append((name, v))
    return [summarise(c[3], v) for c, v in zip(calls, verdicts)]


def exon_offset(model, exon):
    """Coding bases before the exon, counted from the first codon of model.protein(); None if the protein ends first."""
    for k, c in enumerate(model.codons):
        for j, p in enumerate(c):
            if exon[0] <= p <= exon[1]:
                return 3 * k + j
    return None


# ---------------------------------------------------------------- one entry point for discover and pairs
def annotate(items, effect=False, relatives=None, diamond="diamond", cpu=4, tmpdir=None):
    """items: [(row, species or None, full Model or None, less Model or None, exon, sequence, stop_at_first)].
    Adds the chosen columns to the rows. Returns the names of the added columns."""
    calls = []
    for row, sp, full, less, exon, seq, first in items:
        prot = off = None
        if full is not None:
            prot = full.protein(seq, first)
            less.protein(seq)
            off = exon_offset(full, exon)
        if effect:
            row.update(protein_effect(full, less, exon) if full is not None else dict(protein_effect="not_assessed"))
        calls.append((sp, prot if off is not None else None, off, exon[1] - exon[0] + 1))
    if relatives:
        for item, cols in zip(items, conservation(calls, relatives, diamond, cpu, tmpdir)):
            item[0].update(cols)
    return (EFFECT_COLS if effect else []) + (CONSERVATION_COLS if relatives else [])
