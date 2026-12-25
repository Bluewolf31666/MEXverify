"""Tests of the junction lists and the short-gap warning: python -m unittest discover -s tests -v"""
import contextlib
import io
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from mexverify import discover, junctions  # noqa: E402
from mexverify.cli import main  # noqa: E402
from mexverify.seqio import revcomp  # noqa: E402
from test_evidence import flip, gene  # noqa: E402

ALL = ["--star-junctions", "--hisat2-junctions", "--bed-junctions"]


def gff(models, strand="+"):
    out = ["##gff-version 3"]
    for t, segs in models.items():
        out.append(f"c1\tx\tmRNA\t{min(s for s, _ in segs)}\t{max(e for _, e in segs)}\t.\t{strand}\t.\tID={t};Parent=g{t}")
        out += [f"c1\tx\tCDS\t{s}\t{e}\t.\t{strand}\t0\tParent={t}" for s, e in segs]
    return "\n".join(out) + "\n"


class PairsLists(unittest.TestCase):
    def run_pairs(self, ref, test, strand="+", opts=ALL):
        with tempfile.TemporaryDirectory() as d:
            for name, m in (("ref", ref), ("test", test)):
                with open(f"{d}/{name}.gff3", "w") as w:
                    w.write(gff(m, strand))
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                main(["pairs", "--reference", f"{d}/ref.gff3", "--test", f"{d}/test.gff3", "--out", f"{d}/p.tsv", *opts])
            files = {}
            for f in os.listdir(d):
                with open(f"{d}/{f}") as fh:
                    files[f] = [l.rstrip("\n").split("\t") for l in fh]
            return files, err.getvalue()

    def test_three_formats_name_the_same_introns(self):
        seq, segs, _ = gene([90, 6, 90])
        for strand, (g, s) in (("+", (seq, segs)), ("-", flip(seq, segs))):
            s = sorted(s)
            files, _ = self.run_pairs({"r": s}, {"t": [s[0], s[2]]}, strand)
            want = [(s[0][1] + 1, s[1][0] - 1), (s[1][1] + 1, s[2][0] - 1)]
            for a, b in want:  # the listed bases are the introns of the toy genome
                intron = g[a - 1:b] if strand == "+" else revcomp(g[a - 1:b])
                self.assertEqual((intron[:2], intron[-2:]), ("GT", "AG"))
            self.assertEqual(files["p.junctions.star.tsv"], [["c1", str(a), str(b), strand] for a, b in want])
            # 0-based positions of the exon bases on both sides
            self.assertEqual(files["p.junctions.hisat2.tsv"], [["c1", str(a - 2), str(b), strand] for a, b in want])
            self.assertEqual([[r[0], r[1], r[2], r[5]] for r in files["p.junctions.bed"]],
                             [["c1", str(a - 1), str(b), strand] for a, b in want])

    def test_off_by_default(self):
        _, s, _ = gene([90, 6, 90])
        files, err = self.run_pairs({"r": s}, {"t": [s[0], s[2]]}, opts=[])
        self.assertEqual(sorted(files), ["p.run_info.tsv", "p.tsv", "ref.gff3", "test.gff3"])
        self.assertNotIn("warning", err)

    def test_one_nt_gap_is_warned_about_and_not_listed(self):
        ref = [(101, 190), (241, 270), (272, 300), (351, 440)]  # exon 241-300 split by a 1-nt gap at 271
        files, err = self.run_pairs({"r": ref}, {"t": [ref[0], ref[2], ref[3]]})
        self.assertEqual(len(files["p.tsv"]), 2)  # the table itself is unchanged
        self.assertIn("warning: 1 listed exons border a gap", err)
        self.assertIn("c1:241-270 r", err)
        self.assertEqual(files["p.junctions.star.tsv"], [])
        self.assertEqual(files["p.junctions.hisat2.tsv"], [])


class DiscoverLists(unittest.TestCase):
    def call(self, a, b, score=1.0):
        return dict(species="A", transcript="t", verdict="missing_exon_in_genome", g_start=a, g_end=b, score=score,
                    cluster="MX1", partner="B|u")

    def test_exons_alone_and_together(self):
        structs = {"A": {"t": dict(chrom="c1", strand="-", segs=[(1001, 1100), (101, 200)])}, "B": {}}
        cands = [self.call(301, 306), self.call(501, 509), dict(species="A", transcript="t", verdict="not_found")]
        with tempfile.TemporaryDirectory() as d:
            n = junctions.discover_lists(cands, structs, d, ["star"], discover.insert_exons, discover._without_overlaps)
            with open(f"{d}/junctions.A.star.tsv") as fh:
                got = [tuple(l.split("\t")[1:3]) for l in fh]
            self.assertEqual(os.path.getsize(f"{d}/junctions.B.star.tsv"), 0)
        self.assertEqual(n, {"A": (5, 0), "B": (0, 0)})
        self.assertEqual(got, [("201", "300"), ("201", "500"), ("307", "500"), ("307", "1000"), ("510", "1000")])

    def test_warning_names_calls_that_rest_on_a_split_exon(self):
        structs = {"A": {}, "B": {"u": dict(segs=[(1, 90), (92, 120), (200, 300)])}}
        clusters = [dict(id="MX1", members=[dict(species="B", transcript="u", start=92, end=120)])]
        for cands, text in (([self.call(301, 306)], "check by hand: MX1 A t rests on such an exon of B|u"),
                            ([], "no missing_exon_in_genome call rests on one of them")):
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                discover.warn_short_gaps(clusters, cands, structs)
            self.assertIn("1 annotated exons", err.getvalue())
            self.assertIn(text, err.getvalue())

    def test_no_warning_for_real_introns(self):
        structs = {"B": {"u": dict(segs=[(1, 90), (111, 120), (200, 300)])}}  # 20-nt intron
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            discover.warn_short_gaps([dict(id="MX1", members=[dict(species="B", transcript="u", start=111, end=120)])],
                                     [], structs)
        self.assertEqual(err.getvalue(), "")


if __name__ == "__main__":
    unittest.main()
