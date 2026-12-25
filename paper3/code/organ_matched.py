#!/usr/bin/env python3
"""Organ-matched annotation-error rates for the 24-species analysis (rules: plan/statistical_plan_en.md, appendix B).

usage: python3 organ_matched.py counts.tsv rna_runs.csv out_prefix

counts.tsv  one line per exon and run, tab-separated, with a header:
            species  id  run  L  R  S     (id must be unique within a species; candidates only,
            or add a column "kind" to get one table per kind)
out_prefix  writes <prefix>.exons.csv (expected weights per exon), <prefix>.species.csv,
            <prefix>.draws.csv (spread of the species rate over the single draws; descriptive only,
            the number of draws is never used as a sample size) and <prefix>.depth.csv (read depth)

Nothing is drawn at random: for each exon the average over EVERY possible draw is computed exactly.
"""
import csv, itertools, math, sys
from collections import defaultdict

MIN_READS, PSI_ERR = 10, 0.9
DROP = {("Caretta caretta", "gonad")}            # sex not given; may duplicate testis or ovary
WHOLE_BODY = {"embryo/larva"}                    # left out in the k=3 analysis


def esp(x, k):
    """Sum over all k-subsets of x of the product of their members."""
    e = [1.0] + [0.0] * k
    for v in x:
        for r in range(k, 0, -1):
            e[r] += e[r - 1] * v
    return e[k]


def full(runs):
    """Main analysis rule: (classified, annotation error)."""
    p = [psi for _, n, psi in runs if n >= MIN_READS]
    return float(bool(p)), float(bool(p) and min(p) >= PSI_ERR)


def design(runs, k):
    """k organs, one run per organ. runs: (organ, n, psi) for every run of the species."""
    by = defaultdict(list)
    for o, n, psi in runs:
        by[o].append((n >= MIN_READS, n >= MIN_READS and psi >= PSI_ERR))
    if len(by) < k:
        return None
    unin = [sum(not i for i, _ in v) / len(v) for v in by.values()]
    okay = [sum((not i) or g for i, g in v) / len(v) for v in by.values()]
    c = math.comb(len(by), k)
    none = esp(unin, k) / c
    return 1 - none, esp(okay, k) / c - none


def exon_level(runs, k):
    """Exactly k organs in which this exon is informative, one informative run per organ."""
    by = defaultdict(list)
    for o, n, psi in runs:
        if n >= MIN_READS:
            by[o].append(psi >= PSI_ERR)
    if len(by) < k:
        return 0.0, 0.0
    return 1.0, esp([sum(v) / len(v) for v in by.values()], k) / math.comb(len(by), k)


def quantile(v, q):
    v = sorted(v); h = (len(v) - 1) * q; i = int(h)
    return v[i] + (h - i) * (v[min(i + 1, len(v) - 1)] - v[i])


def draws(organ_of_run, k):
    """Every set of k runs from k different organs."""
    by = defaultdict(list)
    for r, o in organ_of_run.items():
        by[o].append(r)
    for S in itertools.combinations(sorted(by), k):
        yield from itertools.product(*[by[o] for o in S])


def main(counts, runlist, out):
    runs_info = list(csv.DictReader(open(runlist)))
    organ = {r["run_accession"]: (r["species"], r["organ"]) for r in runs_info}
    pairs = {r["run_accession"]: float(r["read_pairs_M"]) for r in runs_info}
    data = defaultdict(list); listed = defaultdict(set); seen = defaultdict(set)
    for r, (s, _) in organ.items():
        listed[s].add(r)
    for r in csv.DictReader(open(counts), delimiter="\t"):
        s = r["species"].replace("_", " ")
        if r["run"] not in organ:
            sys.exit(f"run {r['run']} is not in the run list")
        if organ[r["run"]][0] != s:
            sys.exit(f"run {r['run']} belongs to {organ[r['run']][0]}, not {s}")
        i = 2 * min(int(r["L"]), int(r["R"])); n = i + int(r["S"])
        data[r.get("kind") or "candidate", s, r["id"]].append((r["run"], organ[r["run"]][1], n, i / n if n else 0.0))
        seen[s].add(r["run"])
    for s in seen:
        if listed[s] - seen[s]:
            print(f"WARNING {s}: no counts for {sorted(listed[s] - seen[s])}", file=sys.stderr)
    names = ["full", "design4", "design3_no_whole_body", "exon3"]
    tot = defaultdict(lambda: [0.0] * 8); size = defaultdict(int)
    with open(out + ".exons.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["kind", "species", "id"] + [f"{m}_{q}" for m in names for q in ("classified", "error")])
        for (kind, s, i), rr in sorted(data.items()):
            if len({x[0] for x in rr}) != len(rr) or len(rr) != len(seen[s]):
                sys.exit(f"{s} {i}: runs are missing or repeated")
            a = [x[1:] for x in rr]; m = [x for x in a if (s, x[0]) not in DROP]
            b = [x for x in m if x[0] not in WHOLE_BODY]
            v = []
            for q in (full(a), design(m, 4), design(b, 3), exon_level(m, 3)):
                if q is None:
                    sys.exit(f"{s}: too few organs for the matched analysis")
                v += list(q)
            w.writerow([kind, s, i] + [round(x, 6) for x in v])
            tot[kind, s] = [x + y for x, y in zip(tot[kind, s], v)]; size[kind, s] += 1
    with open(out + ".species.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["kind", "species", "exons"] + [f"{m}_{q}" for m in names for q in ("classified", "error", "rate")])
        for key, v in sorted(tot.items()):
            row = list(key) + [size[key]]
            for j in range(0, 8, 2):
                row += [round(v[j], 3), round(v[j + 1], 3), round(v[j + 1] / v[j], 4) if v[j] else ""]
            w.writerow(row)
    groups = defaultdict(list)
    for (kind, s, i), rr in data.items():
        groups[kind, s].append({r: (o, n, psi) for r, o, n, psi in rr})
    with open(out + ".draws.csv", "w", newline="") as f, open(out + ".depth.csv", "w", newline="") as g:
        w = csv.writer(f); w.writerow(["kind", "species", "draws", "rate_min", "rate_q1", "rate_median", "rate_q3", "rate_max"])
        d = csv.writer(g); d.writerow(["kind", "species", "read_pairs_M_10_runs", "read_pairs_M_4_runs_mean", "read_pairs_M_4_runs_min",
                                       "read_pairs_M_4_runs_max", "junction_reads_per_exon_and_run_median"])
        for (kind, s), ex in sorted(groups.items()):
            use = {r: organ[r][1] for r in seen[s] if (s, organ[r][1]) not in DROP}
            D = list(draws(use, 4)); rate = []
            for c in D:
                v = [full([e[r] for r in c]) for e in ex]; a = sum(x[0] for x in v)
                if a: rate.append(sum(x[1] for x in v) / a)
            w.writerow([kind, s, len(D)] + ([round(quantile(rate, q), 4) for q in (0, .25, .5, .75, 1)] if rate else [""] * 5))
            # each organ set has the same weight, as in design()
            by = defaultdict(list)
            for r, o in use.items(): by[o].append(pairs[r])
            t = [sum(pairs[r] for r in c) for c in D]; m = [x[1] for e in ex for x in e.values()]
            d.writerow([kind, s, round(sum(pairs[r] for r in seen[s]), 1), round(4 * sum(sum(v) / len(v) for v in by.values()) / len(by), 1),
                        round(min(t), 1), round(max(t), 1), quantile(m, .5)])


def selftest():
    """Compare the formulas with listing every draw."""
    import random
    rnd = random.Random(1)
    for _ in range(200):
        orgs = [rnd.choice("abcdef") for _ in range(10)]
        runs = [(o, rnd.choice([0, 5, 30]), rnd.choice([.2, .95, 1])) for o in orgs]
        by = defaultdict(list)
        for x in runs: by[x[0]].append(x)
        if len(by) < 4: continue
        W = []; Y = []
        for S in itertools.combinations(by, 4):
            d = [full(c) for c in itertools.product(*[by[o] for o in S])]
            W.append(sum(x[0] for x in d) / len(d)); Y.append(sum(x[1] for x in d) / len(d))
        w, y = design(runs, 4)
        assert abs(w - sum(W) / len(W)) < 1e-9 and abs(y - sum(Y) / len(Y)) < 1e-9
        inf = {o: [x for x in v if x[1] >= MIN_READS] for o, v in by.items()}
        inf = {o: v for o, v in inf.items() if v}
        if len(inf) >= 3:
            d = [sum(full(c)[1] for c in itertools.product(*[inf[o] for o in S])) / math.prod(len(inf[o]) for o in S)
                 for S in itertools.combinations(inf, 3)]
            assert abs(exon_level(runs, 3)[1] - sum(d) / len(d)) < 1e-9
    print("selftest ok")


if __name__ == "__main__":
    selftest() if sys.argv[1:] == ["selftest"] else main(*sys.argv[1:4])
