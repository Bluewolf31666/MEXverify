"""Tests of grade-alignments: python -m unittest discover -s tests -v"""
import contextlib
import csv
import io
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from mexverify import aligned  # noqa: E402
from mexverify.cli import main  # noqa: E402
from mexverify.seqio import translate  # noqa: E402
from test_evidence import flip, gene  # noqa: E402
from test_junctions import gff  # noqa: E402
from test_units import wr  # noqa: E402

LENS = [60, 61, 24, 80, 75]  # the 24-nt exon is the missing one


def rd(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def miniprot(models, strand="+", chrom="c1"):
    out = ["##gff-version 3", "##PAF\tq\t1"]
    for i, segs in enumerate(models):
        out.append(f"{chrom}\tminiprot\tmRNA\t{min(segs)[0]}\t{max(segs)[1]}\t9\t{strand}\t.\tID=MP{i};Target=q{i} 1 99")
        out += [f"{chrom}\tminiprot\tCDS\t{s}\t{e}\t9\t{strand}\t0\tParent=MP{i};Rank=1;Target=q{i} 1 9" for s, e in segs]
    return "\n".join(out) + "\n"


def spaln(models, strand="+", chrom="c1"):
    out = ["##gff-version\t3"]
    for i, segs in enumerate(models):
        out.append(f"{chrom}\tALN\tgene\t{min(segs)[0]}\t{max(segs)[1]}\t9\t{strand}\t.\tID=gene{i};Target=q{i}")
        out += [f"{chrom}\tALN\tcds\t{s}\t{e}\t9\t{strand}\t0\tID=cds{i};Parent=mRNA{i};Target=q{i} 1 9 +"
                for s, e in segs]
    return "\n".join(out) + "\n"


class GradeAlignments(unittest.TestCase):
    def grade(self, files, strand="+", drop=2, lens=LENS, opts=(), missing=None, annotated=None):
        """files: (relative, writer, function that turns the full gene's exons into the aligned models)."""
        seq, segs, cds = gene(lens)
        if strand == "-":
            seq, segs = flip(seq, segs)
        with tempfile.TemporaryDirectory() as d:
            wr(f"{d}/g.fa", f">c1\n{seq}\n>c2\n{seq}\n")
            wr(f"{d}/a.gff3", gff(annotated(segs) if annotated else {"t": segs[:drop] + segs[drop + 1:]}, strand))
            rows = []
            for i, (name, fmt, f) in enumerate(files):
                wr(f"{d}/{i}.gff3", fmt(f(segs), strand))
                rows.append(f"{name}\t{i}.gff3\n")
            wr(f"{d}/al.tsv", "# relative\tfile\n" + "".join(rows))
            if missing:
                wr(f"{d}/m.tsv", missing(segs))
                opts = [*opts, "--missing", f"{d}/m.tsv"]
            err = io.StringIO()
            with contextlib.redirect_stderr(err), contextlib.redirect_stdout(err):
                main(["grade-alignments", "--species", "sp", "--genome", f"{d}/g.fa", "--gff", f"{d}/a.gff3",
                      "--alignments", f"{d}/al.tsv", "--out", f"{d}/o.tsv", *opts])
            with open(f"{d}/o.run_info.tsv") as fh:
                self.assertIn("finished", fh.read())
            return rd(f"{d}/o.tsv"), err.getvalue(), segs, cds

    def test_both_formats_and_strands(self):
        full, skip = (lambda s: [s]), (lambda s: [s[:2] + s[3:]])
        for strand in "+-":
            for fmt, tool in ((miniprot, "miniprot"), (spaln, "spaln")):
                rows, _, segs, cds = self.grade([("a", fmt, full), ("b", fmt, full), ("c", fmt, full),
                                                 ("d", fmt, skip)], strand)
                self.assertEqual(len(rows), 1)
                r = rows[0]
                self.assertEqual((int(r["g_start"]), int(r["g_end"]), r["strand"]), (*segs[2], strand))
                self.assertEqual((r["grade"], r["n_support"], r["n_aligned"], r["support"], r["aligners"]),
                                 ("strong", "3", "4", "a,b,c", tool))
                self.assertEqual(r["found_nt"], cds[121:145])
                self.assertEqual(r["found_aa"], translate(cds[120:147]))  # one base before, two after: split codons
                self.assertEqual((r["verdict"], r["note"], r["in_discover"]), ("missing_exon_in_genome", "", ""))

    def test_grades(self):
        full, skip = (lambda s: [s]), (lambda s: [s[:2] + s[3:]])
        for n, m, want in ((3, 0, "strong"), (2, 1, "weak"), (1, 2, "single"), (2, 0, "cannot_judge"),
                           (1, 1, "cannot_judge")):
            rows = self.grade([(f"y{i}", miniprot, full) for i in range(n)] +
                              [(f"n{i}", spaln, skip) for i in range(m)])[0]
            self.assertEqual([(r["grade"], int(r["n_support"]), int(r["n_aligned"])) for r in rows], [(want, n, n + m)])

    def test_one_relative_counts_once(self):
        rows = self.grade([("a", miniprot, lambda s: [s, s]), ("a", spaln, lambda s: [s])])[0]
        self.assertEqual((rows[0]["n_support"], rows[0]["aligners"]), ("1", "miniprot,spaln"))

    def test_flanks_must_match(self):
        def shift(s):
            return [s[:1] + [(s[1][0], s[1][1] - 3)] + s[2:]]
        self.assertEqual(self.grade([("a", miniprot, shift)])[0], [])
        rows, err, *_ = self.grade([("a", lambda m, st: miniprot(m, st, "c2"), lambda s: [s])])
        self.assertEqual(rows, [])
        self.assertIn("same sequence names", err)

    def test_annotated_and_long_exons_are_no_calls(self):
        both = lambda s: {"t": s[:2] + s[3:], "u": s}  # noqa: E731
        self.assertEqual(self.grade([("a", miniprot, lambda s: [s])], annotated=both)[0], [])
        self.assertEqual(self.grade([("a", miniprot, lambda s: [s])], opts=["--max-exon", "23"])[0], [])

    def test_notes(self):
        rows = self.grade([("a", miniprot, lambda s: [s])], lens=[60, 61, 25, 79, 75])[0]
        self.assertEqual(rows[0]["note"], "frame_shift")

    def test_marks_discover(self):
        def table(s, off=0):
            return ("species\tverdict\tchrom\tg_start\tg_end\n"
                    f"sp\tmissing_exon_in_genome\tc1\t{s[2][0] + off}\t{s[2][1]}\n")
        one = [("a", miniprot, lambda s: [s])]
        self.assertEqual(self.grade(one, missing=table)[0][0]["in_discover"], "yes")
        self.assertEqual(self.grade(one, missing=lambda s: table(s, 3))[0][0]["in_discover"], "no")

    def test_empty_file_and_target_as_relative(self):
        rows, err, *_ = self.grade([("a", lambda m, st: "##gff-version 3\n", lambda s: [s])])
        self.assertEqual(rows, [])
        self.assertIn("no aligned model", err)
        with self.assertRaises(SystemExit):
            self.grade([("sp", miniprot, lambda s: [s])])

    def test_rna_reads_the_table(self):
        seq, segs, _ = gene(LENS)
        with tempfile.TemporaryDirectory() as d:
            wr(f"{d}/g.fa", f">c1\n{seq}\n")
            wr(f"{d}/a.gff3", gff({"t": segs[:2] + segs[3:]}))
            wr(f"{d}/x.gff3", spaln([segs]))
            wr(f"{d}/al.tsv", "a\tx.gff3\n")
            wr(f"{d}/j.tsv", f"c1\t{segs[1][1] + 1}\t{segs[2][0] - 1}\t30\nc1\t{segs[2][1] + 1}\t{segs[3][0] - 1}\t30\n")
            wr(f"{d}/s.tsv", "r1\tsp\tj.tsv\tyes\n")
            with contextlib.redirect_stderr(io.StringIO()):
                main(["grade-alignments", "--species", "sp", "--genome", f"{d}/g.fa", "--gff", f"{d}/a.gff3",
                      "--alignments", f"{d}/al.tsv", "--out", f"{d}/o.tsv"])
                main(["rna", "--missing", f"{d}/o.tsv", "--samples", f"{d}/s.tsv", "--out", f"{d}/r.tsv"])
            self.assertEqual([r["rna_class"] for r in rd(f"{d}/r.tsv")], ["annotation_error"])

    def test_overlap_search_sees_long_exons(self):
        ann = aligned.Annotation({"t": {"chrom": "c", "strand": "+", "segs": [(1, 5000), (6000, 6010)], "gene": "g"}})
        self.assertTrue(ann.overlaps("c", "+", 4990, 5020))
        self.assertFalse(ann.overlaps("c", "+", 5001, 5999))
        self.assertFalse(ann.overlaps("c", "-", 10, 20))


if __name__ == "__main__":
    unittest.main()
