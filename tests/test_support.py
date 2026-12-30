"""Tests of the support grade, cannot_judge.tsv and --relaxed: python -m unittest discover -s tests -v"""
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from mexverify import discover  # noqa: E402
from mexverify.cli import main  # noqa: E402


class Support(unittest.TestCase):
    def test_grade(self):
        self.assertEqual([discover.support_grade(n) for n in (1, 2, 3, 9)], ["single", "weak", "strong", "strong"])

    def test_support_counts_species_with_another_length(self):
        def row(sp, pep):
            return dict(families="F", exon_nt=3 * len(pep), species=sp, transcript=sp, left="MKTWYQ", right="GHLKRS",
                        peptide=pep)
        rows = [row("a", "DEFGHIKLMNPQ"), row("b", "DEFGHIKLMNPQ"), row("c", "DEFGHIKMNPQ")]
        self.assertEqual(discover.cluster_exons(rows), [])
        c = discover.cluster_exons(rows, 3, max_len_diff=0.2)
        self.assertEqual((c[0]["species"], c[0]["support"]), (["a", "b"], {"a", "b", "c"}))

    def test_cannot_judge(self):
        members = {"a": {"a1": "", "a2": ""}, "b": {"b1": ""}, "c": {"c1": ""}, "d": {"d1": ""}}
        groups = {("a", "a1"): "G1", ("b", "b1"): "G1", ("c", "c1"): "G1", ("d", "d1"): "G1"}
        rows = discover.cannot_judge(members, {}, groups)
        self.assertEqual([(r["transcript"], r["n_orthologue_species"]) for r in rows], [("a2", 0)])
        self.assertEqual(len(discover.cannot_judge(members, {}, groups, 4)), 5)
        first = (rows[0]["species"], rows[0]["transcript"])
        self.assertEqual(discover.cannot_judge(members, {}, groups, compared={first}), rows[1:])
        best = {("a", "a1"): {"b": (), "c": (), "d": ()}, ("a", "a2"): {"b": (), "c": ()}}
        rows = discover.cannot_judge({"a": members["a"]}, best, None)
        self.assertEqual([(r["transcript"], r["n_orthologue_species"], r["needed"]) for r in rows], [("a2", 2, 3)])

    def test_summary_counts_weak_and_single_together(self):
        calls = [dict(species="a", transcript=f"t{i}", verdict="missing_exon_in_genome", confidence="high", support_grade=g)
                 for i, g in enumerate(("strong", "weak", "weak", "single"))]
        with tempfile.TemporaryDirectory() as d:
            discover.write_species_summary(["a"], {"a": {}}, [], [], calls, [], d, [dict(species="a")])
            with open(os.path.join(d, "species_summary.tsv")) as f:
                head, row = (line.rstrip("\n").split("\t") for line in f)
        self.assertEqual((head[-2:], row[-2:]), (["missing_exons_not_strong", "cannot_judge"], ["3", "1"]))


class Relaxed(unittest.TestCase):
    def options(self, *extra):
        """(min_species, max_len_diff) that reach discover.run."""
        with mock.patch.object(discover, "run") as run, mock.patch("mexverify.cli.read_samples", return_value=[]), \
                mock.patch("mexverify.cli.check_tool"), mock.patch("mexverify.cli.runinfo"), \
                mock.patch("mexverify.cli.os.makedirs"):
            main(["discover", "--samples", "s", "--all-genes", "--out", "o", *extra])
        return run.call_args[0][4], run.call_args[0][15]

    def test_options(self):
        self.assertEqual(self.options(), (3, 0))
        self.assertEqual(self.options("--relaxed"), (2, 0.2))
        self.assertEqual(self.options("--relaxed", "--min-species", "3"), (3, 0.2))
        self.assertEqual(self.options("--relaxed", "--max-len-diff", "0"), (2, 0))
        self.assertEqual(self.options("--min-species", "4"), (4, 0))


if __name__ == "__main__":
    unittest.main()
