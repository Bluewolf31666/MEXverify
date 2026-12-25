"""Deletion benchmark for coding exons of 1-200 nt: genome-check step of discover in several settings.

An annotated internal exon is taken out of a gene model and genome_check is asked to find it again from the peptide
of the homologous exon of a partner species ("deleted"); then the exon is cut out of the genome too, so that any
call is false ("absent"). The homologous exon is the partner exon with the most similar flanks, of any length between
half and twice the exon's, so exons whose length changed count as missed when only one length is searched.

Usage: python deletion_benchmark_long.py <data dir> <human|arabidopsis|fly> <out.csv> [exons per length bin]
Data dir: NCBI <assembly>.gff.gz of all species, .fna.gz of the tested and .faa.gz of the partner species."""
import collections
import csv
import gzip
import os
import random
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mexverify import splice  # noqa: E402
from mexverify.discover import genome_check  # noqa: E402
from mexverify.gff import primary_transcripts, read_cds  # noqa: E402
from mexverify.seqio import read_fasta, revcomp, translate  # noqa: E402

MAX_NT = 200
BINS = [(1, 15), (16, 30), (31, 51), (52, 100), (101, 200)]
FLANK = 10
MODES = {"off": dict(splice=None), "same": {}, "len0.1": dict(max_len_diff=0.1), "len0.2": dict(max_len_diff=0.2),
         "len0.3": dict(max_len_diff=0.3)}  # off: as in 1.0.2; same: with the splice label and tie-breaking
SETS = {  # assembly, partners, chromosomes used to train the splice model, chromosomes tested
    "human": ("GCF_000001405.40_GRCh38.p14",
              {"chicken": "GCF_016699485.2_bGalGal1.mat.broiler.GRCg7b", "zebrafish": "GCF_000002035.6_GRCz11"},
              ["NC_000002.12"], ["NC_000001.11", "NC_000003.12", "NC_000011.10", "NC_000017.11", "NC_000019.10"]),
    "arabidopsis": ("GCF_000001735.4_TAIR10.1", {"poplar": "GCF_000002775.5_P.trichocarpa_v4.1"},
                    ["NC_003070.9"], ["NC_003071.7", "NC_003074.8", "NC_003075.7", "NC_003076.8"]),
    "fly": ("GCF_000001215.4_Release_6_plus_ISO1_MT",
            {"D. virilis": "GCF_030788295.1_Dvir_AGI_RSII-ME", "mosquito": "GCF_002204515.2_AaegL5.0"},
            ["NT_033779.5", "NT_033778.4"], ["NT_037436.4", "NT_033777.3", "NC_004354.4"]),
}


def partner_exons(prefix):
    """{phase: (flank matrix, [(length, peptide), ...])} of the internal coding exons of every transcript."""
    prot = read_fasta(prefix + ".faa.gz")
    seg, strand = collections.defaultdict(set), {}
    with gzip.open(prefix + ".gff.gz", "rt") as fh:
        for line in fh:
            if "\tCDS\t" in line:
                f = line.rstrip("\n").split("\t")
                m = re.search(r"protein_id=([^;]+)", f[8])
                if m:
                    seg[m.group(1)].add((int(f[3]), int(f[4])))
                    strand[m.group(1)] = f[6]
    found = collections.defaultdict(set)
    for p, segs in seg.items():
        q, segs = prot.get(p), sorted(segs, reverse=strand[p] == "-")
        if not q or abs(sum(e - s + 1 for s, e in segs) - 3 * len(q) - 3) > 3:
            continue
        cum = 0
        for i, (s, e) in enumerate(segs):
            n = e - s + 1
            x, y = cum // 3, (cum + n - 1) // 3 + 1
            if 0 < i < len(segs) - 1 and n <= 2 * MAX_NT and x >= FLANK and y + FLANK <= len(q):
                found[cum % 3].add((q[x - FLANK:x] + q[y:y + FLANK], n, q[x:y]))
            cum += n
    return {k: (np.array([list(fl.encode()) for fl, _, _ in sorted(v)], np.uint8),
                np.array([n for _, n, _ in sorted(v)]), [p for _, _, p in sorted(v)]) for k, v in found.items()}


def main():
    data, name, out = sys.argv[1:4]
    per_bin = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
    asm, partners, train, test = SETS[name]
    prefix = os.path.join(data, asm)
    cds = read_cds(prefix + ".gff.gz")
    genome = read_fasta(prefix + ".fna.gz", keep=set(train + test))
    model = splice.train({t: r for t, r in cds.items() if r["chrom"] in train}, {c: genome[c] for c in train}, 51)
    partner = {p: partner_exons(os.path.join(data, a)) for p, a in partners.items()}
    pick, seen = collections.defaultdict(list), set()
    for t in sorted(primary_transcripts(cds)):
        r = cds[t]
        if r["chrom"] in test:
            for i, (s, e) in enumerate(r["segs"][1:-1], 1):
                b = next((b for b in BINS if b[0] <= e - s + 1 <= b[1]), None)
                if b and (r["chrom"], s, e) not in seen:
                    seen.add((r["chrom"], s, e))
                    pick[b].append((t, i))
    rng, rows = random.Random(1), []
    for b, items in sorted(pick.items()):
        rng.shuffle(items)
        used = 0
        for t, i in items:
            if used == per_bin:
                break
            r = cds[t]
            segs, chrom, strand = r["segs"], genome[r["chrom"]], r["strand"]
            nt = "".join(chrom[s - 1:e] for s, e in sorted(segs))
            prot = translate(nt if strand == "+" else revcomp(nt)).rstrip("*")
            s, e = segs[i]
            n, cum = e - s + 1, sum(y - x + 1 for x, y in segs[:i])
            x, y = cum // 3, (cum + n - 1) // 3 + 1
            lo = min(a for a, _ in segs) - 100
            if "*" in prot or x < FLANK or y + FLANK > len(prot) or lo < 1:
                continue
            used += 1
            flank = np.frombuffer((prot[x - FLANK:x] + prot[y:y + FLANK]).encode(), np.uint8)
            region = chrom[lo - 1:max(c for _, c in segs) + 100]
            S, E = s - lo + 1, e - lo + 1
            rest = [(p - lo + 1, q - lo + 1) for j, (p, q) in enumerate(segs) if j != i]
            cut = region[:S - 1] + region[E:]
            rest_cut = [(p - n, q - n) if p > E else (p, q) for p, q in rest]
            before, after = sorted((segs[i - 1], segs[i + 1]))
            for pname, d in partner.items():
                row = dict(species=name, partner=pname, bin=f"{b[0]}-{b[1]}", transcript=t, exon_nt=n,
                           intron_len=after[0] - before[1] - 1, homolog=0, same_length=0)
                rows.append(row)
                if cum % 3 not in d:
                    continue
                M, lens, peps = d[cum % 3]
                sim = (M == flank).mean(1)
                ok = (sim >= 0.55) & (lens >= n / 2) & (lens <= n * 2)
                if not ok.any():
                    continue
                k = int((np.where(ok, sim, -1) + (lens == n) * 1e-6).argmax())  # best flanks; same length on a tie
                pn = int(lens[k])
                row.update(homolog=1, same_length=int(pn == n), partner_nt=pn)
                cand = dict(transcript=t, exon_nt=pn, junction_aa=x + 1, consensus=peps[k])
                for lab, kw in MODES.items():
                    v = genome_check(cand, {t: dict(segs=rest, strand=strand, chrom="g")}, {"g": region}, **{"splice": model, **kw})
                    hit = v["verdict"] == "missing_exon_in_genome"
                    row[lab + "_deleted"] = ("correct" if (v["g_start"], v["g_end"]) == (S, E) else "wrong_place") if hit else "not_found"
                    row[lab + "_deleted_confidence"] = v.get("confidence", "")
                    v = genome_check(cand, {t: dict(segs=rest_cut, strand=strand, chrom="g")}, {"g": cut}, **{"splice": model, **kw})
                    row[lab + "_absent"] = "false_call" if v["verdict"] == "missing_exon_in_genome" else "no_call"
                    row[lab + "_absent_confidence"] = v.get("confidence", "")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(max(rows, key=len)))
        w.writeheader()
        w.writerows(rows)
    print("species partner bin homologs same_length_pct | per mode: recovered wrong_place false_calls (% of homologs)")
    for p in partners:
        for b in BINS:
            g = [x for x in rows if x["partner"] == p and x["bin"] == f"{b[0]}-{b[1]}" and x["homolog"]]
            pc = lambda k, v: f"{100 * sum(x[k] == v for x in g) / max(1, len(g)):.1f}"  # noqa: E731
            print(name, p, f"{b[0]}-{b[1]}", len(g), pc("same_length", 1), *(
                f"{m}: {pc(m + '_deleted', 'correct')} {pc(m + '_deleted', 'wrong_place')} {pc(m + '_absent', 'false_call')}"
                for m in MODES), sep="\t")
        g = [x for x in rows if x["partner"] == p and x["homolog"] and x["bin"] == "1-15"]
        for c in ("high", "low"):
            print(name, p, "1-15 confidence", c, "correct", sum(x["same_deleted"] == "correct" and x["same_deleted_confidence"] == c for x in g),
                  "wrong_place", sum(x["same_deleted"] == "wrong_place" and x["same_deleted_confidence"] == c for x in g),
                  "false_calls", sum(x["same_absent"] == "false_call" and x["same_absent_confidence"] == c for x in g), "of", len(g))


if __name__ == "__main__":
    main()
