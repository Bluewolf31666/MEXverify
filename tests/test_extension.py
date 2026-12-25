"""Tests of the splice-site scores and the pairs command: python -m unittest discover -s tests -v"""
import contextlib
import io
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from mexverify import discover, pairs, splice  # noqa: E402
from mexverify.cli import main  # noqa: E402
from mexverify.seqio import revcomp  # noqa: E402
from test_units import CAND, plus_case, rd, wr  # noqa: E402

ACC, DON = "T" * 14 + "TTTTCAG", "GTAAGT"


def toy_genome(n=300, seed=3):
    """n genes of three exons (middle one 30 nt) with strong splice sites, alternating strands."""
    rng = random.Random(seed)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))  # noqa: E731
    seq, cds, pos = [], {}, 0
    for i in range(n):
        parts = [rnd(30), rnd(40), DON + rnd(60) + ACC, rnd(30), DON + rnd(60) + ACC, rnd(40), rnd(30)]
        gene = "".join(parts)
        c = [0]
        for p in parts:
            c.append(c[-1] + len(p))
        segs = [(c[1] + 1, c[2]), (c[3] + 1, c[4]), (c[5] + 1, c[6])]
        strand = "+"
        if i % 2:
            gene, strand = revcomp(gene), "-"
            segs = [(len(gene) - e + 1, len(gene) - s + 1) for s, e in segs]
        cds[f"t{i}"] = dict(chrom="c", strand=strand, segs=[(s + pos, e + pos) for s, e in segs], gene=f"g{i}")
        seq.append(gene)
        pos += len(gene)
    return cds, {"c": "".join(seq)}


def gff(cds):
    out = []
    for t, r in cds.items():
        out.append(f"{r['chrom']}\tx\tmRNA\t1\t2\t.\t{r['strand']}\t.\tID={t};Parent={r['gene']}")
        out += [f"{r['chrom']}\tx\tCDS\t{s}\t{e}\t.\t{r['strand']}\t0\tParent={t}" for s, e in r["segs"]]
    return "\n".join(out) + "\n"


class SpliceTests(unittest.TestCase):
    def test_real_sites_pass_on_both_strands(self):
        cds, g = toy_genome()
        m = splice.train(cds, g)
        ok = {"+": 0, "-": 0}
        for r in cds.values():
            ok[r["strand"]] += m.score(g["c"], *r["segs"][1], r["strand"]) >= m.cutoff
        self.assertGreaterEqual(min(ok.values()), 135)  # 150 each; the cut-off keeps 95%
        r = cds["t0"]
        s, e = r["segs"][1]
        self.assertLess(m.score(g["c"], s + 7, e + 7, "+"), m.cutoff)

    def test_too_few_exons(self):
        cds, g = toy_genome(10)
        self.assertRaises(ValueError, splice.train, cds, g)

    def test_genome_check_drops_weak_site(self):
        cds, g = toy_genome()
        m = splice.train(cds, g)
        weak = plus_case()
        self.assertEqual(discover.genome_check(CAND, *weak)["verdict"], "missing_exon_in_genome")
        self.assertEqual(discover.genome_check(CAND, *weak, splice=m, splice_filter=True)["verdict"], "not_found")
        strong = plus_case(DON + "A" * 30 + ACC + "GTTTATCTT" + DON + "A" * 30 + "AG")
        r = discover.genome_check(CAND, *strong, splice=m)
        self.assertEqual((r["verdict"], r["found_nt"]), ("missing_exon_in_genome", "GTTTATCTT"))


class DiscoverSpliceTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("hmmsearch"), "hmmsearch not installed")
    def test_too_few_exons_ends_cleanly_with_workers(self):
        root = os.path.dirname(HERE)
        r = subprocess.run([sys.executable, "-m", "mexverify.cli", "discover", "--samples",
                            os.path.join(root, "example", "samples.tsv"), "--hmm",
                            os.path.join(root, "presets", "TF_PlantTFDB_noaux.hmm"), "--out", tempfile.mkdtemp(),
                            "--cpu", "2", "--splice", "filter"], cwd=root, capture_output=True, text=True, timeout=60)
        self.assertEqual(r.returncode, 1)
        self.assertIn("--splice filter cannot be used", r.stderr)


class SeqidMismatchTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("hmmsearch"), "hmmsearch not installed")
    def test_zero_proteins_ends_cleanly_with_workers(self):
        root = os.path.dirname(HERE)
        tmp = tempfile.mkdtemp()
        rows = [x.rstrip("\n").split("\t") for x in open(os.path.join(root, "example", "samples.tsv")) if x.strip()]
        with open(os.path.join(tmp, "samples.tsv"), "w") as fh:
            for sp, genome, gff in rows:
                fa = os.path.join(tmp, sp + ".fa")
                with open(fa, "w") as out:
                    out.write(">unrelated_name\nACGTACGT\n")
                gff = gff if os.path.isabs(gff) else os.path.join(root, "example", gff)
                gff = gff if os.path.exists(gff) else os.path.join(root, rows[0][2])
                fh.write(f"{sp}\t{fa}\t{gff}\n")
        r = subprocess.run([sys.executable, "-m", "mexverify.cli", "discover", "--samples",
                            os.path.join(tmp, "samples.tsv"), "--hmm",
                            os.path.join(root, "presets", "TF_PlantTFDB_noaux.hmm"), "--out", tmp,
                            "--cpu", "2"], cwd=root, capture_output=True, text=True, timeout=60)
        self.assertEqual(r.returncode, 1)
        self.assertIn("0 proteins", r.stderr)


class PairTests(unittest.TestCase):
    def setUp(self):
        seg = [(1, 90), (201, 224), (301, 390)]
        base = dict(chrom="c", strand="+", gene="g")
        self.ref = {"r1": dict(base, segs=seg)}
        self.skip = dict(base, segs=[seg[0], seg[2]])

    def test_skip_is_reported(self):
        rows, n = pairs.compare(self.ref, {"m1": self.skip})
        self.assertEqual([(r["start"], r["end"], r["skip_len"], r["reference_also_skips"]) for r in rows],
                         [(201, 224, 210, "no")])
        self.assertEqual(n["skipped_reference_never_skips"], 1)

    def test_alternative_shared_and_not_comparable(self):
        rows, _ = pairs.compare(dict(self.ref, r2=self.skip), {"m1": self.skip})
        self.assertEqual(rows[0]["reference_also_skips"], "yes")
        self.assertEqual(pairs.compare(self.ref, self.ref)[1], {"shared": 1})
        other = dict(self.skip, segs=[(1, 80), (301, 390)])  # neighbouring exon ends elsewhere
        self.assertEqual(pairs.compare(self.ref, {"m1": other})[1], {"not_comparable": 1})
        minus = dict(self.skip, strand="-")
        self.assertEqual(pairs.compare(self.ref, {"m1": minus})[1], {"not_comparable": 1})

    def test_too_few_exons_for_scores_still_writes_the_table(self):
        cds, g = toy_genome(10)
        d = tempfile.mkdtemp()
        p = lambda x: os.path.join(d, x)  # noqa: E731
        test = dict(cds, t0=dict(cds["t0"], segs=[cds["t0"]["segs"][0], cds["t0"]["segs"][2]]))
        wr(p("ref.gff3"), gff(cds)); wr(p("test.gff3"), gff(test)); wr(p("g.fa"), ">c\n" + g["c"] + "\n")
        args = ["pairs", "--reference", p("ref.gff3"), "--test", p("test.gff3")]
        main(args + ["--out", p("plain.tsv")])
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            main(args + ["--out", p("o.tsv"), "--genome", p("g.fa")])
        self.assertIn("no splice-site scores", err.getvalue())
        self.assertIn("too few internal coding exons", err.getvalue())
        self.assertEqual(len(rd(p("o.tsv")).splitlines()), 2)
        self.assertEqual(rd(p("o.tsv")), rd(p("plain.tsv")))

    def test_command_with_seqmap(self):
        cds, g = toy_genome()
        d = tempfile.mkdtemp()
        p = lambda x: os.path.join(d, x)  # noqa: E731
        test = {t: dict(r, chrom="sub1") for t, r in cds.items()}
        for t in ("t0", "t1"):
            test[t] = dict(test[t], segs=[test[t]["segs"][0], test[t]["segs"][2]])
        wr(p("ref.gff3"), gff(cds)); wr(p("test.gff3"), gff(test)); wr(p("g.fa"), ">c\n" + g["c"] + "\n")
        wr(p("map.tsv"), "sub1\tc\n")
        args = ["pairs", "--reference", p("ref.gff3"), "--test", p("test.gff3"), "--out", p("o.tsv")]
        self.assertRaises(SystemExit, main, args)
        main(args + ["--seqmap", p("map.tsv"), "--genome", p("g.fa")])
        rows = [x.split("\t") for x in rd(p("o.tsv")).splitlines()]
        self.assertEqual(rows[0], pairs.COLS)
        self.assertEqual([r[6] for r in rows[1:]], ["t0", "t1"])
        self.assertTrue(all(r[12] for r in rows[1:]))


def _slow_first(x):
    time.sleep(x[1] / 20)
    return x[0]


def _die_at_b(x):
    if x[0] == "b":
        os._exit(9)
    return x[0]


class SpeedTests(unittest.TestCase):
    """The faster code paths return exactly what the plain ones return."""

    def test_disk_regions_equal_memory_regions(self):
        rng = random.Random(1)
        seq = "".join(rng.choice("ACGTN") for _ in range(5000))
        spans = {f"t{i}": (a, a + rng.randrange(1, 1500)) for i, a in enumerate(rng.randrange(0, 4900) for _ in range(40))}
        d = tempfile.mkdtemp()
        path = os.path.join(d, "r.bin")
        with open(path, "wb") as fh:
            fh.write(b"xx")  # regions of an earlier chromosome
            got = discover._write_regions(fh, path, spans, bytearray(seq.encode()))
        for t, (lo, hi) in spans.items():
            ref = discover.Region(lo, seq[lo:hi])
            for _ in range(50):
                a = lo + rng.randrange(0, hi - lo)
                b = a + rng.randrange(0, 400)
                self.assertEqual(got[t][a:b], ref[a:b])
        self.assertLessEqual(os.path.getsize(path), len(seq) + 2)  # overlapping spans are stored once
        shutil.rmtree(d)

    def test_numba_aligner_same_alignment(self):
        try:
            from mexverify.align_numba import sw_numba
        except ImportError:
            self.skipTest("numba not installed")
        from mexverify.align import sw
        rng = random.Random(2)
        for _ in range(150):
            a = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWYXU*") for _ in range(rng.randrange(1, 70)))
            b = "".join(c if rng.random() > 0.3 else rng.choice("ACDEFGHIKL") for c in a if rng.random() > 0.1) or "A"
            self.assertEqual(sw_numba(a, b), sw(a, b))
        self.assertEqual(sw_numba("AAA", "WWW"), sw("AAA", "WWW"))

    def test_reciprocal_groups(self):
        h = lambda sp, t: (sp, t, 100.0, 1, 1)  # noqa: E731
        best = {("A", "a1"): {"B": h("B", "b1")}, ("B", "b1"): {"A": h("A", "a1"), "C": h("C", "c1")},
                ("C", "c1"): {"B": h("B", "b1")}, ("A", "a2"): {"B": h("B", "b1")}}  # a2 is not reciprocal
        g = discover.reciprocal_groups(best)
        self.assertEqual(set(g), {("A", "a1"), ("B", "b1"), ("C", "c1")})
        self.assertEqual(len(set(g.values())), 1)

    def test_one_gap_similarity(self):
        sim = discover._sim_one_gap
        self.assertEqual(sim("ABCDEF", "ABCDEF"), 1)
        for longer in ("XABCDEF", "ABCXDEF", "ABCDEFX"):
            self.assertAlmostEqual(sim("ABCDEF", longer), 6 / 7)
            self.assertAlmostEqual(sim(longer, "ABCDEF"), 6 / 7)

    def _gene_with_exon(self, nt, seed=5):
        """Toy gene whose model lacks a middle exon of nt; returns (struct, genome, peptide, exon start)."""
        rng = random.Random(seed)
        coding = lambda n: "".join(rng.choice(["GCT", "GAA", "CTT", "AAA", "TCT", "CCA"]) for _ in range(n // 3))  # noqa: E731
        e1, mid, e2 = coding(60), coding(nt), coding(60)
        intron = lambda: DON + "".join(rng.choice("CT") for _ in range(80)) + ACC  # noqa: E731
        g = e1 + intron() + mid + intron() + e2
        s = g.index(mid)
        struct = {"t": dict(chrom="c", strand="+", segs=[(1, 60), (len(g) - 59, len(g))])}
        return struct, {"c": g}, discover.translate(mid), s + 1

    def test_missing_exon_of_another_length(self):
        struct, genome, pep, start = self._gene_with_exon(60)
        partner = pep[:9] + "WY" + pep[9:]  # the partner's exon is 6 nt longer
        cand = dict(transcript="t", exon_nt=66, junction_aa=21, consensus=partner)
        self.assertNotEqual(discover.genome_check(cand, struct, genome)["verdict"], "missing_exon_in_genome")
        r = discover.genome_check(cand, struct, genome, max_len_diff=0.2)
        self.assertEqual((r["verdict"], r["g_start"], r["g_end"], r["length_diff"]),
                         ("missing_exon_in_genome", start, start + 59, -6))

    def test_cluster_counts_species_with_another_length(self):
        base = dict(families="F", left="ACDEFG", right="HIKLMN", transcript="t", in_domain="")
        pep = "ACDEFGHIKLMNPQRSTVWY"
        rows = [dict(base, species="A", exon_nt=60, peptide=pep), dict(base, species="B", exon_nt=60, peptide=pep),
                dict(base, species="C", exon_nt=63, peptide=pep[:7] + "W" + pep[7:])]
        self.assertEqual(discover.cluster_exons(rows), [])
        self.assertEqual(sorted(c["exon_nt"] for c in discover.cluster_exons(rows, max_len_diff=0.2)), [60, 63])

    def test_confidence(self):
        m = splice.SpliceModel(None, None, 5.0)
        self.assertEqual([discover.confidence(*a) for a in ((9, 6.0, m), (9, 4.0, m), (9, None, None), (45, 1.0, m))],
                         ["high", "low", "unscored", "high"])

    def test_repair_uses_one_of_two_overlapping_calls(self):
        c = [dict(g_start=10, g_end=40, score=0.6), dict(g_start=13, g_end=40, score=0.9), dict(g_start=90, g_end=99, score=0.5)]
        self.assertEqual(discover._without_overlaps(c), c[1:])

    def test_fresh_processes_keep_order(self):
        self.assertEqual(list(discover._map_fresh(_slow_first, [("a", 3), ("b", 0), ("c", 1), ("d", 0), ("e", 2)], 2)), list("abcde"))

    def test_dead_worker_is_reported(self):
        with self.assertRaisesRegex(discover.InputError, "b: the worker process ended without a result"):
            list(discover._map_fresh(_die_at_b, [("a", 0), ("b", 0), ("c", 0)], 2))

    def test_min_exon(self):
        segs = [(1, 30), (101, 109), (201, 230), (301, 330)]
        struct = {"t": dict(chrom="c", strand="+", segs=segs, prot="M" * 33)}
        self.assertEqual([r["exon_nt"] for r in discover.exon_table("A", struct, {"t": []})], [9, 30])
        self.assertEqual([r["exon_nt"] for r in discover.exon_table("A", struct, {"t": []}, min_exon=16)], [30])


if __name__ == "__main__":
    unittest.main()
