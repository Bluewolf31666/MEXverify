"""Small pure-Python local protein alignment (Smith-Waterman, affine gaps, BLOSUM62)."""

_B62 = """
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X  *
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0 -4
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1 -4
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1 -4
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1 -4
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2 -4
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1 -4
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1 -4
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1 -4
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1 -4
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1 -4
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1 -4
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1 -4
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1 -4
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2 -4
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0 -4
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0 -4
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2 -4
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1 -4
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1 -4
B -2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1 -4
Z -1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4
X  0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1 -4
* -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4  1
"""
_lines = [l.split() for l in _B62.strip().splitlines()]
_cols = _lines[0]
B62 = {}
for row in _lines[1:]:
    for c, v in zip(_cols, row[1:]):
        B62[(row[0], c)] = int(v)


_PROF = {}


def _profile_row(ai, b):
    return [B62.get((ai, x), -1) for x in b]


def sw(a, b, go=11, ge=1):
    """Local alignment of a vs b. Returns (score, pairs) where pairs is a list of (i, j) aligned
    0-based positions (match/mismatch columns only).
    Gotoh affine gaps (gap of length k costs go + (k-1)*ge). Ties: the first maximal cell in row-major order
    ends the alignment; traceback prefers diagonal, then gap in b, then gap in a."""
    n, m = len(a), len(b)
    NEG = -10 ** 9
    Hp = [0] * (m + 1)
    Fp = [NEG] * (m + 1)
    T = [None] * (n + 1)  # per row: 0 stop, 1 diag, 2 up (gap in b), 3 left (gap in a)
    best, bi, bj = 0, 0, 0
    rows = {}
    rng = range(1, m + 1)
    for i in range(1, n + 1):
        ai = a[i - 1]
        prow = rows.get(ai)
        if prow is None:
            prow = rows[ai] = [0] + _profile_row(ai, b)
        Hi = [0] * (m + 1)
        Fi = [NEG] * (m + 1)
        Ti = [0] * (m + 1)
        e = NEG
        hl = 0
        for j in rng:
            x = e - ge
            y = hl - go
            e = x if x > y else y
            x = Fp[j] - ge
            y = Hp[j] - go
            f = x if x > y else y
            Fi[j] = f
            d = Hp[j - 1] + prow[j]
            h = d
            if e > h:
                h = e
            if f > h:
                h = f
            if h <= 0:
                hl = 0
                continue  # Hi[j] = 0, Ti[j] = 0 already
            Hi[j] = hl = h
            Ti[j] = 1 if h == d else (2 if h == f else 3)
            if h > best:
                best, bi, bj = h, i, j
        T[i] = Ti
        Hp, Fp = Hi, Fi
    pairs, i, j = [], bi, bj
    while i > 0 and j > 0 and T[i][j]:
        t = T[i][j]
        if t == 1:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif t == 2:
            i -= 1
        else:
            j -= 1
    return best, pairs[::-1]


def sw_parasail(a, b, go=11, ge=1):
    """Same scoring with parasail (SIMD). Scores are identical to sw(), but among co-optimal alignments
    parasail may pick a different path, which can change discover calls. Optional (--aligner parasail)."""
    import re
    import parasail
    res = parasail.sw_trace_scan_16(a, b, go, ge, parasail.blosum62)
    i, j, out = res.cigar.beg_query, res.cigar.beg_ref, []
    for n, op in re.findall(rb"(\d+)([=XIDM])", res.cigar.decode):
        n = int(n)
        if op in b"=XM":
            out += [(i + k, j + k) for k in range(n)]
            i += n
            j += n
        elif op == b"I":
            i += n
        else:
            j += n
    return res.score, out


def get_aligner(name="python"):
    if name == "python":
        return sw
    if name == "parasail":
        try:
            import parasail  # noqa: F401
        except ImportError:
            raise SystemExit("--aligner parasail needs the parasail package (pip install parasail)")
        return sw_parasail
    if name == "numba":
        try:
            from .align_numba import sw_numba
        except ImportError:
            raise SystemExit("--aligner numba needs numpy and numba (pip install 'mexverify[fast]')")
        return sw_numba
    raise ValueError(f"unknown aligner {name}")
