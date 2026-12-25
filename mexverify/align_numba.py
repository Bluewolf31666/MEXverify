"""align.sw compiled with Numba: same scoring and the same tie-breaking, so the alignments are identical."""
import numba as nb
import numpy as np

from .align import B62

_ALPHABET = "ARNDCQEGHILKMFPSTWYVBZX*"
_CODE = np.full(256, len(_ALPHABET), np.uint8)  # any other letter: last row and column, scored -1 as in align.sw
for _i, _c in enumerate(_ALPHABET):
    _CODE[ord(_c)] = _i
_MATRIX = np.full((len(_ALPHABET) + 1,) * 2, -1, np.int32)
for (_x, _y), _v in B62.items():
    _MATRIX[_CODE[ord(_x)], _CODE[ord(_y)]] = _v


@nb.njit("Tuple((i8, i8[:, ::1]))(u1[::1], u1[::1], i4[:, ::1], i8, i8)", cache=True)
def _sw(a, b, matrix, go, ge):
    n, m = len(a), len(b)
    neg = -10 ** 9
    H = np.zeros(m + 1, np.int64)  # previous row, overwritten from the left
    F = np.full(m + 1, neg, np.int64)
    T = np.zeros((n + 1, m + 1), np.uint8)  # 0 stop, 1 diagonal, 2 gap in b, 3 gap in a
    best = bi = bj = 0
    for i in range(1, n + 1):
        e, left, diag = neg, 0, 0
        row = matrix[a[i - 1]]
        for j in range(1, m + 1):
            e = max(e - ge, left - go)
            f = max(F[j] - ge, H[j] - go)
            F[j] = f
            d = diag + row[b[j - 1]]
            diag = H[j]
            h = max(d, e, f)
            if h <= 0:
                left = H[j] = 0
                continue
            H[j] = left = h
            T[i, j] = 1 if h == d else (2 if h == f else 3)
            if h > best:
                best, bi, bj = h, i, j
    pairs = np.empty((min(n, m), 2), np.int64)
    k, i, j = len(pairs), bi, bj
    while i > 0 and j > 0 and T[i, j]:
        t = T[i, j]
        if t == 1:
            k -= 1
            pairs[k, 0], pairs[k, 1] = i - 1, j - 1
            i -= 1
            j -= 1
        elif t == 2:
            i -= 1
        else:
            j -= 1
    return best, pairs[k:].copy()


def _encode(s):
    return _CODE[np.frombuffer(s.encode("latin-1", "replace"), np.uint8)]


def sw_numba(a, b, go=11, ge=1):
    best, pairs = _sw(_encode(a), _encode(b), _MATRIX, go, ge)
    return best, [tuple(p) for p in pairs.tolist()]
