"""Minimal sequence utilities (no third-party dependencies)."""
import gzip

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for a in _b:
    for b in _b:
        for c in _b:
            CODON[a + b + c] = _aa[_i]
            _i += 1

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def translate(nt):
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


_WS = b" \t\r\n\v\f"


def _open_bin(path):
    return gzip.open(path, "rb") if str(path).endswith(".gz") else open(path, "rb")


def iter_fasta(path, keep=None, block=1 << 22):
    """Yield (name, sequence) records (upper case) one at a time, reading the file in large blocks.
    keep: optional set of names; other records are skipped without building their sequence.
    Memory use is one record at a time, so whole genomes are never held in memory."""
    name, parts, skip = None, [], True

    def flush():
        return name, b"".join(parts).translate(None, _WS).upper().decode("latin-1")

    def feed(data):
        nonlocal name, parts, skip
        out = []
        i, n = 0, len(data)
        while i < n:
            if data[i] == 62:  # '>' at line start
                e = data.find(b"\n", i)
                e = n if e < 0 else e
                if name is not None and not skip:
                    out.append(flush())
                name, parts = data[i + 1:e].decode("latin-1").split()[0], []
                skip = keep is not None and name not in keep
                i = e + 1
                continue
            j = data.find(b"\n>", i)
            end = n if j < 0 else j + 1
            if name is not None and not skip:
                parts.append(data[i:end])
            i = end
        return out

    rest = b""
    with _open_bin(path) as fh:
        while True:
            chunk = fh.read(block)
            if not chunk:
                break
            data = rest + chunk
            k = data.rfind(b"\n")
            if k < 0:
                rest = data
                continue
            rest = data[k + 1:]
            yield from feed(data[:k + 1])
    if rest:
        yield from feed(rest)
    if name is not None and not skip:
        yield flush()


def read_fasta(path, keep=None):
    """Return dict name -> sequence (upper case). keep: optional set of names to load."""
    return {name: seq for name, seq in iter_fasta(path, keep)}


def write_fasta(path, records, width=60):
    with open(path, "w") as w:
        for name, s in records:
            w.write(f">{name}\n")
            for i in range(0, len(s), width):
                w.write(s[i:i + width] + "\n")
