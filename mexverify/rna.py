"""Optional RNA layer: splice-junction reads at each missing_exon_in_genome call.

Reads discover's missing.tsv and junction files the user already has; it never changes discover output.

Per sample:  RL, RR = inclusion junction reads left/right of the short exon, S = skip reads
             PSI = 2*min(RL,RR) / (2*min(RL,RR) + S);  informative n = 2*min(RL,RR) + S
A sample qualifies if n >= min_reads.
  annotation_error                  : >=1 qualifying sample, all qualifying samples PSI >= hi
  unannotated_alt_splicing_putative : any qualifying sample with lo < PSI < hi
  review_low_inclusion              : all qualifying samples PSI <= lo
  undetermined_rna                  : junction reads present, no qualifying sample
  no_rna                            : no junction reads
flag 'borderline'   : in any qualifying sample with skip reads > 0, the 95% interval of PSI contains hi
95% interval        : Wilson interval on the junction-level proportion p = min(RL,RR) / (min(RL,RR) + S)
                      (n = min + S, so inclusion reads are not counted twice), mapped to the PSI scale by
                      PSI = 2p / (1 + p); approximate (reads within a sample are not fully independent)
cultivar_note       : every sample whose cultivar_match is not 'yes' (blank = 'unknown') counts as mismatched;
                      all qualifying samples mismatched -> NOTE; some samples with reads mismatched -> mixed note

Junction inputs (manifest column 'junctions'):
  *.bam                 coordinate-sorted, indexed BAM (needs pysam); primary, non-duplicate reads only
  STAR SJ.out.tab       9 columns; column 7 (unique reads), plus column 8 with --multi
  4-column TSV          chrom, intron_start, intron_end, reads (1-based, inclusive intron; header optional)
"""
import collections
import csv
import gzip
import math
import os
import sys

from . import multiqc

NOTE = "cultivar differs from reference genome; same-species evidence only"
TOL = 3  # nt tolerance on the inclusion junction position


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def psi_ci(m, s, z=1.96):
    """95% interval of PSI = 2m/(2m+s) via Wilson on p = m/(m+s)."""
    a, b = wilson(m, m + s, z)
    return 2 * a / (1 + a), 2 * b / (1 + b)


def read_manifest(path):
    base = os.path.dirname(os.path.abspath(path))
    out = []
    with open(path) as f:
        rows = [l.rstrip("\n").split("\t") for l in f if l.strip() and not l.startswith("#")]
    head = rows[0] if rows and rows[0][0] == "sample" else ["sample", "species", "junctions", "cultivar_match"]
    for r in rows[1:] if rows and rows[0][0] == "sample" else rows:
        d = dict(zip(head, r))
        if not d.get("junctions"):
            sys.exit(f"rna: manifest row without junction file: {r}")
        j = d["junctions"]
        d["junctions"] = j if os.path.isabs(j) else os.path.join(base, j)
        d["cultivar_match"] = (d.get("cultivar_match") or "unknown").strip().lower()
        out.append(d)
    return out


def _is_bam(p):
    return p.lower().endswith(".bam")


def _alias(c):
    return c[3:] if c.lower().startswith("chr") else "chr" + c


def load_table(path, multi):
    """{chrom: [(start, end, reads)]} from STAR SJ.out.tab or a 4-column TSV."""
    J = collections.defaultdict(list)
    with _open(path) as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            if len(x) < 4 or not x[1].isdigit():
                continue
            if len(x) >= 9:
                n = int(x[6]) + (int(x[7]) if multi else 0)
            else:
                n = int(x[3])
            if n:
                J[x[0]].append((int(x[1]), int(x[2]), n))
    return J


def bam_junctions(path, chrom, lo, hi):
    try:
        import pysam
    except ImportError:
        sys.exit("rna: BAM input needs pysam (pip install pysam), or give STAR SJ.out.tab / junction TSV")
    out = collections.Counter()
    with pysam.AlignmentFile(path) as b:
        if chrom not in b.references:
            chrom = _alias(chrom)
            if chrom not in b.references:
                return []
        for r in b.fetch(chrom, max(0, lo - 1), hi):
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
                continue
            pos = r.reference_start
            for op, ln in r.cigartuples:
                if op == 3:
                    out[(pos + 1, pos + ln)] += 1
                if op in (0, 2, 3, 7, 8):
                    pos += ln
    return [(s, e, n) for (s, e), n in out.items()]


def count(junc, ms, me):
    rl = rr = sk = 0
    for s, e, n in junc:
        if abs(e - (ms - 1)) <= TOL:
            rl += n
        elif abs(s - (me + 1)) <= TOL:
            rr += n
        elif s < ms and e > me:
            sk += n
    return rl, rr, sk


def classify(per, min_reads, hi, lo):
    q = []
    for name, (rl, rr, sk), cm in per:
        m = min(rl, rr)
        n = 2 * m + sk
        if n and n >= min_reads:  # n = 0 never counts, also with --min-reads 0
            q.append((2 * m / n, n, m, name, cm, sk))
    if not any(sum(c) for _, c, _ in per):
        return "no_rna", None, q
    if not q:
        return "undetermined_rna", None, q
    if any(lo < p < hi for p, *_ in q):
        cls = "unannotated_alt_splicing_putative"
    elif all(p >= hi for p, *_ in q):
        cls = "annotation_error"
    elif all(p <= lo for p, *_ in q):
        cls = "review_low_inclusion"
    else:
        cls = "unannotated_alt_splicing_putative"
    return cls, max(q, key=lambda t: t[1]), q


def run(missing, manifest, out, min_reads=10, hi=0.9, lo=0.1, multi=False):
    with open(missing) as fh:
        allrows = list(csv.DictReader(fh, delimiter="\t"))
    calls = [r for r in allrows if r["verdict"] == "missing_exon_in_genome"]
    samples = read_manifest(manifest)
    known = {r["species"] for r in allrows}
    for s in samples:
        if s["species"] not in known:
            print(f"[mexverify rna] warning: sample {s['sample']}: species '{s['species']}' is not in {missing} "
                  f"(species there: {', '.join(sorted(known))}); its reads are not used", file=sys.stderr)
    tables = {}
    for s in samples:
        if not _is_bam(s["junctions"]):
            tables[s["sample"]] = load_table(s["junctions"], multi)
    rows, per_sample = [], {s["sample"]: collections.Counter() for s in samples}
    for c in calls:
        ms, me = int(c["g_start"]), int(c["g_end"])
        per = []
        for s in samples:
            if s["species"] != c["species"]:
                continue
            if _is_bam(s["junctions"]):
                junc = bam_junctions(s["junctions"], c["chrom"], ms - 1, me + 1)
            else:
                t = tables[s["sample"]]
                junc = t.get(c["chrom"]) or t.get(_alias(c["chrom"]), [])
            per.append((s["sample"], count(junc, ms, me), s["cultivar_match"]))
        for name, (rl, rr, sk), _ in per:
            n = 2 * min(rl, rr) + sk
            p = 2 * min(rl, rr) / n if n else 0
            per_sample[name]["no_reads" if not (rl or rr or sk) else "few_reads" if not n or n < min_reads else
                             "included" if p >= hi else "skipped" if p <= lo else "partly"] += 1
        cls, best, q = classify(per, min_reads, hi, lo)
        detail = []
        for name, (rl, rr, sk), _ in per:
            if not (rl or rr or sk):
                continue
            n = 2 * min(rl, rr) + sk
            detail.append(f"{name}:L{rl}/R{rr}/S{sk}" + (f"/psi{2 * min(rl, rr) / n:.2f}" if n else ""))
        psi = ci_lo = ci_hi = flag = note = ""
        if best:
            a, b = psi_ci(best[2], best[5])
            psi, ci_lo, ci_hi = f"{best[0]:.2f}", f"{a:.2f}", f"{b:.2f}"
            border = [t[3] for t in q if t[5] > 0 and psi_ci(t[2], t[5])[0] <= hi <= psi_ci(t[2], t[5])[1]]
            if border:
                flag = "borderline (" + ",".join(border) + ")"
        mism = [name for name, c3, cm in per if cm != "yes" and sum(c3)]
        if q and all(t[4] != "yes" for t in q):
            note = NOTE
        elif mism:
            note = "includes cultivar-mismatched samples: " + ",".join(mism) + "; " + NOTE + " for those samples"
        rows.append([c["cluster"], c["species"], c["transcript"], c["exon_nt"], c["chrom"], c["g_start"], c["g_end"],
                     cls, psi, ci_lo, ci_hi, len(q), "; ".join(detail), flag, note])
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w") as f:
        f.write("cluster\tspecies\ttranscript\texon_nt\tchrom\tg_start\tg_end\trna_class\tpsi_best_sample\t"
                "psi_95ci_low\tpsi_95ci_high\tqualifying_samples\tper_sample\tflag\tcultivar_note\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    multiqc.rna(os.path.splitext(out)[0] + "_mqc.tsv", list(per_sample.items()))
    cnt = collections.Counter(r[7] for r in rows)
    print(f"[mexverify rna] {len(rows)} calls: " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())), file=sys.stderr)
    return rows
