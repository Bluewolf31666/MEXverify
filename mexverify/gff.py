"""Read CDS structures from GFF3 files of the main annotation sources
(Ensembl, RefSeq, Phytozome/LIS, MaizeGDB, RAP-DB, EVM/MAKER style).
GTF (key "value" attributes) is not supported: convert it to GFF3 first, e.g. with gffread or AGAT."""
import collections
from .seqio import opener


def _attrs(col9):
    a = {}
    for x in col9.strip().split(";"):
        if "=" in x:
            k, v = x.split("=", 1)
            a[k.strip()] = v.strip()
    return a


def read_cds(gff_path, phases=False):
    """Return dict transcript_id -> {'chrom','strand','segs':[(start,end),...] (5'->3'),'gene'}.
    Transcript = Parent of CDS; gene = Parent of the transcript when available.
    phases: also keep 'phases', the GFF3 phase of each segment (None where the file has none)."""
    tx_gene = {}
    cds = collections.defaultdict(list)
    info = {}
    phase = collections.defaultdict(dict)
    with opener(gff_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            typ = f[2]
            a = _attrs(f[8])
            if typ in ("mRNA", "transcript") and "ID" in a:
                tx_gene[a["ID"]] = a.get("Parent", a["ID"]).split(",")[0]
            elif typ == "CDS":
                for parent in a.get("Parent", a.get("ID", "")).split(","):
                    if not parent:
                        continue
                    cds[parent].append((int(f[3]), int(f[4])))
                    info[parent] = (f[0], f[6])
                    if phases:
                        phase[parent][int(f[3]), int(f[4])] = int(f[7]) if f[7] in ("0", "1", "2") else None
    out = {}
    for tx, segs in cds.items():
        chrom, strand = info[tx]
        segs = sorted(set(segs))
        if strand == "-":
            segs = segs[::-1]
        out[tx] = {"chrom": chrom, "strand": strand, "segs": segs, "gene": tx_gene.get(tx, tx)}
        if phases:
            out[tx]["phases"] = [phase[tx][x] for x in segs]
    return out


def primary_transcripts(cds):
    """Longest CDS per gene."""
    best = {}
    for tx, r in cds.items():
        L = sum(e - s + 1 for s, e in r["segs"])
        g = r["gene"]
        if g not in best or L > best[g][0]:
            best[g] = (L, tx)
    return {tx for _, tx in best.values()}
