"""Unit tests (standard library only): python -m unittest discover -s tests -v"""
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from mexverify import discover, rna, seqio  # noqa: E402
from mexverify.cli import read_samples  # noqa: E402

# A small gene: exon 1 (30 nt), an intron that hides a 9-nt exon AG-GTTTATCTT-GT (encodes VYL), exon 2 (30 nt).
EXON1 = "ATG" + "GCT" * 9                                        # M A A A A A A A A A
INTRON = "GT" + "A" * 30 + "AG" + "GTTTATCTT" + "GT" + "A" * 30 + "AG"
EXON2 = "GGC" * 9 + "TAA"                                        # G ... G stop
GENE = EXON1 + INTRON + EXON2
E1, I1 = (1, len(EXON1)), (len(EXON1) + 1, len(EXON1) + len(INTRON))
E2 = (I1[1] + 1, len(GENE))
HIDDEN = (len(EXON1) + 1 + 34, len(EXON1) + 34 + 9)            # genome coordinates of the hidden exon


def plus_case(intron=INTRON):
    gene = EXON1 + intron + EXON2
    e2 = (len(EXON1) + len(intron) + 1, len(gene))
    struct = {"t1": dict(segs=[E1, e2], strand="+", chrom="c", gene="g1", iso_segs=[E1, e2])}
    return struct, {"c": gene}


def minus_case():
    n = len(GENE)
    flip = lambda s, e: (n - e + 1, n - s + 1)  # noqa: E731
    struct = {"t1": dict(segs=[flip(*E1), flip(*E2)], strand="-", chrom="c", gene="g1", iso_segs=[])}
    return struct, {"c": seqio.revcomp(GENE)}


def rd(p):
    with open(p) as f:
        return f.read()


def wr(p, text):
    with open(p, "w") as f:
        f.write(text)


CAND = dict(transcript="t1", exon_nt=9, junction_aa=11, consensus="VYL")


class SeqTests(unittest.TestCase):
    def test_translate_revcomp(self):
        self.assertEqual(seqio.translate("ATGGTTTATCTTTAA"), "MVYL*")
        self.assertEqual(seqio.revcomp("AACGTN"), "NACGTT")

    def test_iter_fasta_gz(self):
        d = tempfile.mkdtemp()
        p = os.path.join(d, "x.fa.gz")
        with gzip.open(p, "wt") as f:
            f.write(">a desc\nacgt\nAC\n>b\nGGG\n")
        self.assertEqual(list(seqio.iter_fasta(p)), [("a", "ACGTAC"), ("b", "GGG")])
        self.assertEqual(list(seqio.iter_fasta(p, keep={"b"})), [("b", "GGG")])
        shutil.rmtree(d)


class GenomeCheckTests(unittest.TestCase):
    def test_plus_strand_hidden_exon(self):
        struct, genome = plus_case()
        r = discover.genome_check(dict(CAND), struct, genome)
        self.assertEqual(r["verdict"], "missing_exon_in_genome")
        self.assertEqual((r["g_start"], r["g_end"]), HIDDEN)
        self.assertEqual((r["found_aa"], r["score"]), ("VYL", 1.0))

    def test_minus_strand_hidden_exon(self):
        struct, genome = minus_case()
        r = discover.genome_check(dict(CAND), struct, genome)
        n = len(GENE)
        self.assertEqual(r["verdict"], "missing_exon_in_genome")
        self.assertEqual((r["g_start"], r["g_end"]), (n - HIDDEN[1] + 1, n - HIDDEN[0] + 1))
        self.assertEqual(r["found_aa"], "VYL")

    def test_no_exon_in_intron(self):
        struct, genome = plus_case(intron="GT" + "A" * 80 + "AG")
        self.assertEqual(discover.genome_check(dict(CAND), struct, genome)["verdict"], "not_found")

    def test_weak_match(self):
        struct, genome = plus_case()
        r = discover.genome_check(dict(CAND, consensus="VWW"), struct, genome)
        self.assertEqual((r["verdict"], r["score"]), ("weak_match", 0.33))

    def test_exon_already_in_other_isoform(self):
        struct, genome = plus_case()
        struct["t1"]["iso_segs"].append(HIDDEN)
        self.assertEqual(discover.genome_check(dict(CAND), struct, genome)["verdict"], "in_other_isoform")

    def test_no_intron_at_junction(self):
        struct, genome = plus_case()
        r = discover.genome_check(dict(CAND, junction_aa=3), struct, genome)
        self.assertEqual(r["verdict"], "no_intron_at_junction")

    def test_review_note(self):
        c = dict(verdict="missing_exon_in_genome", exon_nt=9, score=0.75)
        self.assertEqual(discover.review_note(c), "review_recommended")
        self.assertEqual(discover.review_note(dict(c, score=1.0)), "")
        self.assertEqual(discover.review_note(dict(c, exon_nt=15)), "")


class RepairTests(unittest.TestCase):
    def test_repaired_outputs_share_one_id(self):
        struct, genome = plus_case()
        r = struct["t1"]
        cand = dict(CAND, species="Sl", cluster="MX001", verdict="missing_exon_in_genome",
                    g_start=HIDDEN[0], g_end=HIDDEN[1], found_aa="VYL")
        r["prot"] = seqio.translate(EXON1 + EXON2).rstrip("*")
        d = tempfile.mkdtemp()
        discover.write_repaired([cand], {"Sl": struct}, {"Sl": {"t1": discover.Region(0, genome["c"])}}, d)
        faa = rd(os.path.join(d, "repaired.faa")).split("\n")
        self.assertEqual(faa[0].split()[0], ">t1.mexv")
        self.assertEqual("".join(faa[1:]), "MAAAAAAAAAVYLGGGGGGGGG")
        cds = rd(os.path.join(d, "repaired.cds.fa")).split()[0]
        self.assertEqual(cds, ">t1.mexv")
        gff = [l.split("\t") for l in rd(os.path.join(d, "repaired.gff3")).splitlines() if not l.startswith("#")]
        self.assertEqual([g[2] for g in gff], ["gene", "mRNA", "CDS", "CDS", "CDS"])
        self.assertIn("ID=g1", gff[0][8])
        self.assertIn("ID=t1.mexv;Parent=g1", gff[1][8])
        self.assertTrue(all(g[8].strip() == "Parent=t1.mexv" for g in gff[2:]))
        tsv = rd(os.path.join(d, "repaired.tsv")).splitlines()
        self.assertEqual(tsv[1].split("\t")[2], "t1.mexv")
        shutil.rmtree(d)


class RnaTests(unittest.TestCase):
    def test_count_and_classify(self):
        junc = [(10, 49, 30), (59, 99, 28), (10, 99, 1)]  # left, right, skip around exon 50..58
        self.assertEqual(rna.count(junc, 50, 58), (30, 28, 1))
        cls, best, q = rna.classify([("s1", (30, 28, 1), "yes")], 10, 0.9, 0.1)
        self.assertEqual(cls, "annotation_error")
        self.assertEqual(rna.classify([("s1", (10, 10, 10), "yes")], 10, 0.9, 0.1)[0],
                         "unannotated_alt_splicing_putative")
        self.assertEqual(rna.classify([("s1", (2, 2, 0), "yes")], 10, 0.9, 0.1)[0], "undetermined_rna")
        self.assertEqual(rna.classify([("s1", (0, 0, 0), "yes")], 10, 0.9, 0.1)[0], "no_rna")

    def test_psi_interval(self):
        lo, hi = rna.psi_ci(30, 0)
        self.assertTrue(0.9 < lo < 1.0 and hi == 1.0)
        lo, hi = rna.psi_ci(10, 10)  # PSI = 2*10/(2*10+10) = 0.67
        self.assertTrue(lo < 2 / 3 < hi)

    def test_min_reads_zero_and_bam_suffix(self):
        # --min-reads 0 must not divide by zero on a sample without informative reads
        cls, best, q = rna.classify([("s1", (0, 0, 0), "yes"), ("s2", (5, 0, 0), "yes")], 0, 0.9, 0.1)
        self.assertEqual(cls, "undetermined_rna")
        self.assertTrue(rna._is_bam("x.BAM") and rna._is_bam("x.bam") and not rna._is_bam("x.tsv"))

    def test_unknown_species_warning(self):
        import contextlib
        import io
        d = tempfile.mkdtemp()
        m, man, j = os.path.join(d, "missing.tsv"), os.path.join(d, "man.tsv"), os.path.join(d, "j.tsv")
        wr(m, "cluster\tspecies\ttranscript\texon_nt\tchrom\tg_start\tg_end\tverdict\n"
              "MX1\tSl\tt1\t9\tc\t50\t58\tmissing_exon_in_genome\n")
        wr(j, "chrom\tintron_start\tintron_end\treads\nc\t10\t49\t30\nc\t59\t99\t30\n")
        wr(man, "sample\tspecies\tjunctions\tcultivar_match\ns1\tSI\tj.tsv\tyes\n")
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            rows = rna.run(m, man, os.path.join(d, "rna.tsv"))
        self.assertIn("species 'SI' is not in", err.getvalue())
        self.assertEqual(rows[0][7], "no_rna")
        shutil.rmtree(d)

    def test_star_and_tsv_tables(self):
        d = tempfile.mkdtemp()
        sj, tsv = os.path.join(d, "SJ.out.tab"), os.path.join(d, "j.tsv")
        wr(sj, "c\t10\t49\t1\t1\t1\t30\t5\t40\n")
        wr(tsv, "chrom\tintron_start\tintron_end\treads\nc\t10\t49\t30\n")
        self.assertEqual(rna.load_table(sj, False)["c"], [(10, 49, 30)])
        self.assertEqual(rna.load_table(sj, True)["c"], [(10, 49, 35)])
        self.assertEqual(rna.load_table(tsv, False)["c"], [(10, 49, 30)])
        shutil.rmtree(d)


class CliTests(unittest.TestCase):
    def test_samples_errors(self):
        d = tempfile.mkdtemp()
        p = os.path.join(d, "s.tsv")
        wr(p, "Sl a.fa b.gff\n")
        with self.assertRaises(SystemExit):
            read_samples(p)
        wr(os.path.join(d, "a.fa"), ">c\nA\n")
        wr(os.path.join(d, "b.gff"), "")
        wr(p, "Sl\ta.fa\tb.gff\nSl\ta.fa\tb.gff\n")
        with self.assertRaises(SystemExit):  # duplicate species code
            read_samples(p)
        wr(p, "Sl\ta.fa\tb.gff\n")
        self.assertEqual(len(read_samples(p)), 1)
        shutil.rmtree(d)


class SeqidMismatchTest(unittest.TestCase):
    def test_error_exit_not_hang_with_workers(self):
        # GFF seqids that are not in the genome: clear error and non-zero exit, also with worker processes
        d = tempfile.mkdtemp()
        fa, gff = os.path.join(d, "g.fa"), os.path.join(d, "a.gff3")
        wr(fa, ">1\n" + "ATG" + "GCT" * 40 + "TAA\n")
        wr(gff, "##gff-version 3\nchr1\tt\tmRNA\t1\t126\t.\t+\t.\tID=t1;Parent=g1\n"
                "chr1\tt\tCDS\t1\t126\t.\t+\t0\tParent=t1\n")
        code = ("import sys; sys.path.insert(0, %r); from mexverify import discover; "
                "discover.run([('A', %r, %r), ('B', %r, %r)], 'x.hmm', %r, cpu=2)" % (ROOT, fa, gff, fa, gff, d))
        r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("0 proteins built", r.stderr)
        self.assertIn("'chr' prefix", r.stderr)
        shutil.rmtree(d)


class LocusCommandTest(unittest.TestCase):
    def _run(self, *a):
        env = dict(os.environ, PYTHONPATH=ROOT, MEXVERIFY_ENGINE="")
        return subprocess.run([sys.executable, "-m", "mexverify.cli", *a], cwd=ROOT, env=env,
                              capture_output=True, text=True)

    def test_locus_needs_engine(self):
        r = self._run("locus", "--genomes", "g", "--work", "w", "--out", "o")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("locus: set --engine", r.stderr)

    def test_verify_alias(self):
        r = self._run("verify", "--genomes", "g", "--work", "w", "--out", "o")
        self.assertIn("'verify' is now 'locus'", r.stderr)
        self.assertIn("locus: set --engine", r.stderr)


@unittest.skipUnless(shutil.which("hmmsearch") and shutil.which("diamond"), "needs hmmsearch and diamond on PATH")
class ExampleTest(unittest.TestCase):
    def test_bundled_example(self):
        out = tempfile.mkdtemp()
        env = dict(os.environ, PYTHONPATH=ROOT)
        run = lambda *a: subprocess.run([sys.executable, "-m", "mexverify.cli", *a], cwd=ROOT, env=env,  # noqa: E731
                                        check=True, capture_output=True)
        run("discover", "--samples", "example/samples.tsv", "--hmm", "presets/TF_PlantTFDB_noaux.hmm",
            "--out", out, "--cpu", "2")
        run("rna", "--missing", os.path.join(out, "missing.tsv"), "--samples", "example/rna_samples.tsv",
            "--out", os.path.join(out, "rna.tsv"))
        r = subprocess.run(["bash", os.path.join(ROOT, "example", "check.sh"), out], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout)
        shutil.rmtree(out)


if __name__ == "__main__":
    unittest.main()
