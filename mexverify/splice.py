"""Splice-site scores learned from the annotation itself (no external model, any species).

A position weight matrix is built for the acceptor (20 nt of intron + 3 nt of exon) and the donor (3 nt of exon +
6 nt of intron) of annotated internal coding exons. The score of a candidate exon is acceptor + donor (log2 odds
against equal base frequencies). The cut-off is the score that a chosen share (default 95%) of the annotated short
exons reaches, so it adapts to the species."""
import math

from .seqio import revcomp

ACC_IN, ACC_EX = 20, 3
DON_EX, DON_IN = 3, 6
_I = {c: i for i, c in enumerate("ACGT")}


def site_windows(seq, s, e, strand):
    """(acceptor window, donor window) of the exon s..e (1-based genome coordinates), 5'->3' on the gene strand."""
    if strand == "+":
        return seq[s - 1 - ACC_IN:s - 1 + ACC_EX], seq[e - DON_EX:e + DON_IN]
    return revcomp(seq[e - ACC_EX:e + ACC_IN]), revcomp(seq[s - 1 - DON_IN:s - 1 + DON_EX])


def _matrix(windows, n):
    m = [[1.0] * 4 for _ in range(n)]
    for w in windows:
        for row, c in zip(m, w):
            if c in _I:
                row[_I[c]] += 1
    return [[math.log2(x / sum(row) / 0.25) for x in row] for row in m]


def _score(m, w):
    return sum(row[_I[c]] for row, c in zip(m, w) if c in _I)


class SpliceModel:
    def __init__(self, acceptor, donor, cutoff):
        self.acceptor, self.donor, self.cutoff = acceptor, donor, cutoff

    def score(self, seq, s, e, strand):
        """Score of the exon s..e, or None when a window runs over the end of the sequence."""
        a, d = site_windows(seq, s, e, strand)
        if len(a) != ACC_IN + ACC_EX or len(d) != DON_EX + DON_IN:
            return None
        return _score(self.acceptor, a) + _score(self.donor, d)


def train(cds, genome, max_exon=51, keep=0.95):
    """Learn a SpliceModel. cds: read_cds() output; genome: dict chrom -> sequence (chromosomes that are not in it
    are skipped)."""
    return train_from(((r, genome[r["chrom"]]) for r in cds.values() if r["chrom"] in genome), max_exon, keep)


def train_from(models, max_exon=51, keep=0.95, min_exons=200, min_short=50):
    """models: (transcript record, sequence or Region in genome coordinates) pairs. The matrices use every internal
    coding exon once; the cut-off uses those of <= max_exon nt."""
    seen, wins = set(), []
    for r, seq in models:
        for s, e in r["segs"][1:-1]:
            key = (r["chrom"], r["strand"], s, e)
            if key in seen:
                continue
            seen.add(key)
            a, d = site_windows(seq, s, e, r["strand"])
            if len(a) == ACC_IN + ACC_EX and len(d) == DON_EX + DON_IN:
                wins.append((a, d, e - s + 1))
    short = [(a, d) for a, d, n in wins if n <= max_exon]
    if len(wins) < min_exons or len(short) < min_short:
        raise ValueError(f"too few internal coding exons to learn splice sites: {len(wins)} in all, "
                         f"{len(short)} of <= {max_exon} nt (need {min_exons} and {min_short})")
    am = _matrix([a for a, _, _ in wins], ACC_IN + ACC_EX)
    dm = _matrix([d for _, d, _ in wins], DON_EX + DON_IN)
    sc = sorted(_score(am, a) + _score(dm, d) for a, d in short)
    return SpliceModel(am, dm, sc[int((1 - keep) * len(sc))])
