"""Tests of the identity limit, --next-partners and suggest-species: python -m unittest discover -s tests -v"""
import contextlib
import io
import os
import random
import sys
import tarfile
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from mexverify import discover, suggest  # noqa: E402
from mexverify.cli import main  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"
EXON = "WDEHKYNQ"


class IdentityLimit(unittest.TestCase):
    """The target t lacks an exon. Partner a (best score) differs near the exon, partner b does not."""

    def setUp(self):
        rng = random.Random(1)
        left, right = ("".join(rng.choice(AA) for _ in range(60)) for _ in range(2))
        # every other residue changed within 12 of the junction: about half of the +-15 residues differ
        far = lambda s, near: "".join(AA[(AA.index(c) + 7) % 20] if near(i) and i % 2 else c for i, c in enumerate(s))  # noqa: E731
        a_left, a_right = far(left, lambda i: i >= 46), far(right, lambda i: i < 14)
        self.proteins = {"t": {"t1": left + right}, "a": {"a1": a_left + EXON + a_right}, "b": {"b1": left + EXON + right}}
        member = dict(prot_from=61, prot_to=68, peptide=EXON)
        self.clusters = [dict(id="C1", exon_nt=24, consensus=EXON,
                              members=[dict(member, species="a", transcript="a1"), dict(member, species="b", transcript="b1")])]
        self.best = {("t", "t1"): {"a": ("a", "a1", 200, 1, 1), "b": ("b", "b1", 150, 1, 1)}}

    def find(self, **options):
        below = []
        return discover.find_missing_orth(self.clusters, self.proteins, self.best, below=below, **options), below

    def test_default_records_the_dropped_model(self):
        found, below = self.find()
        self.assertEqual(found, [])
        self.assertEqual([(r["species"], r["transcript"], r["partner"], r["n_partners"]) for r in below],
                         [("t", "t1", "a|a1", 2)])
        self.assertLess(below[0]["local_identity"], 0.55)

    def test_next_partners(self):
        found, below = self.find(next_partners=True)
        self.assertEqual([(r["partner"], r["junction_aa"], r["local_identity"]) for r in found], [("b|b1", 61, 1.0)])
        self.assertEqual(below, [])
        found, below = self.find(next_partners=True, min_local_id=1.01)
        self.assertEqual((found, [r["partner"] for r in below]), ([], ["b|b1"]))  # the closest one is reported

    def test_first_partner_that_passes_wins(self):
        low = self.find()[1][0]["local_identity"]
        for options in (dict(), dict(next_partners=True)):
            found, below = self.find(min_local_id=low - 0.01, **options)
            self.assertEqual(([r["partner"] for r in found], below), (["a|a1"], []))

    def test_same_score_keeps_the_first(self):
        self.best["t", "t1"]["b"] = ("b", "b1", 200, 1, 1)
        self.assertEqual(self.find()[1][0]["partner"], "a|a1")

    def test_table(self):
        below = self.find()[1]
        with tempfile.TemporaryDirectory() as d:
            at = dict(species="t", chrom="1", strand="+", g_start=10, g_end=33, verdict="missing_exon_in_genome")
            below[0].update(at)
            for cands, want, same in (([], "no", "no"), ([dict(species="t", transcript="t1", verdict="not_found")], "yes", "no"),
                                      ([dict(at, transcript="t1", g_start=99)], "yes", "no"),
                                      ([dict(at, transcript="t1")], "yes", "yes")):
                discover.write_below_limit(below, cands, 0.55, d)
                with open(os.path.join(d, "below_identity_limit.tsv")) as f:
                    head, row = (line.rstrip("\n").split("\t") for line in f)
                r = dict(zip(head, row))
                self.assertEqual((r["species"], r["limit"], r["junction_aa"], r["other_row_in_missing"]),
                                 ("t", "0.55", "61", want))
                self.assertEqual((r["genome_check"], r["g_start"], r["same_exon_in_missing"]),
                                 ("missing_exon_in_genome", "10", same))
            below[0].update(verdict="not_found")
            discover.write_below_limit(below, [], 0.55, d)
            with open(os.path.join(d, "below_identity_limit.tsv")) as f:
                head, row = (line.rstrip("\n").split("\t") for line in f)
            self.assertEqual(dict(zip(head, row))["same_exon_in_missing"], "")

    def test_options(self):
        def options(*extra):
            with mock.patch.object(discover, "run") as run, mock.patch("mexverify.cli.read_samples", return_value=[]), \
                    mock.patch("mexverify.cli.check_tool"), mock.patch("mexverify.cli.runinfo"), \
                    mock.patch("mexverify.cli.os.makedirs"):
                main(["discover", "--samples", "s", "--all-genes", "--out", "o", *extra])
            return run.call_args[0][20:]
        self.assertEqual(options(), (0.55, False))
        self.assertEqual(options("--next-partners", "--min-local-identity", "0.5"), (0.5, True))
        for bad in ("0", "55"):
            with self.assertRaises(SystemExit):
                options("--min-local-identity", bad)
        with self.assertRaises(SystemExit), mock.patch("mexverify.cli.read_samples", return_value=[]):
            main(["discover", "--samples", "s", "--hmm", "h", "--out", "o", "--mode", "flank", "--next-partners"])


NODES = [(1, 1, "no rank"), (10, 1, "family"), (20, 10, "genus"), (30, 10, "genus"), (21, 20, "species"),
         (22, 20, "species"), (23, 20, "species"), (31, 30, "species"), (32, 30, "species"), (33, 30, "species"),
         (24, 20, "species"), (211, 21, "subspecies"), (40, 1, "species"), (221, 22, "strain")]
NAMES = {1: "root", 10: "Familia", 20: "Aus", 30: "Bus", 21: "Aus unus", 22: "Aus duo", 23: "Aus tres", 31: "Bus unus",
         32: "Bus duo", 33: "Bus tres", 24: "Aus unus x Aus tres", 211: "Aus unus sativus", 40: "Cus unus", 221: "Aus duo s1"}
HEAD = ["#assembly_accession", *suggest.FIELDS]


def assembly(acc, taxid, level="Chromosome", provider="NCBI RefSeq", genes=20000, status="latest", category="na",
             date="2024-01-01"):
    return "\t".join(map(str, [acc, category, taxid, taxid, NAMES[taxid], status, level, "https://x", provider, date, genes]))


class SuggestSpecies(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = tmp.name
        text = {"nodes.dmp": "".join(f"{a}\t|\t{b}\t|\t{r}\t|\n" for a, b, r in NODES),
                "names.dmp": "".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in NAMES.items()) +
                "21\t|\tcommon plant\t|\t\t|\tcommon name\t|\n", "merged.dmp": "99\t|\t21\t|\n"}
        with tarfile.open(f"{self.d}/tax.tar.gz", "w:gz") as tar:
            for name, t in text.items():
                info = tarfile.TarInfo(name)
                info.size = len(t)
                tar.addfile(info, io.BytesIO(t.encode()))
                with open(f"{self.d}/{name}", "w") as f:
                    f.write(t)
        self.files = [self.write("refseq", assembly("GCF_1.1", 21), assembly("GCF_2.1", 31, "Scaffold"),
                                 assembly("GCF_3.1", 32), assembly("GCF_4.1", 40), assembly("GCF_5.1", 33, genes=900),
                                 assembly("GCF_6.1", 24), assembly("GCF_7.1", 23, status="replaced")),
                      self.write("genbank", assembly("GCA_1.1", 22, provider="A lab"), assembly("GCA_2.1", 32, provider="A lab"),
                                 assembly("GCA_3.1", 23, provider="na"), assembly("GCA_4.1", 22, provider="A lab",
                                                                                 date="2020-01-01"))]

    def write(self, name, *rows):
        with open(f"{self.d}/{name}.txt", "w") as f:
            f.write("##  a comment\n" + "\n".join(["\t".join(HEAD), *rows]) + "\n")
        return f.name

    def suggest(self, species, *extra, tax="tax.tar.gz", files=None):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            main(["suggest-species", "--species", species, "--taxonomy", os.path.join(self.d, tax), "--assemblies",
                  *(files or self.files), "--out", f"{self.d}/o.tsv", *extra])
        with open(f"{self.d}/o.tsv") as f:
            head, *rows = (line.rstrip("\n").split("\t") for line in f)
        return [dict(zip(head, r)) for r in rows], out.getvalue()

    def test_order_and_what_is_left_out(self):
        rows, text = self.suggest("Aus unus")
        # not listed: the target, its hybrid, an old assembly, too few genes, no annotation, nothing shared but the root
        self.assertEqual([(r["annotation"], r["species"], r["accession"], r["shared_taxon"], r["shared_rank"]) for r in rows],
                         [("RefSeq", "Bus duo", "GCF_3.1", "Familia", "family"),
                          ("RefSeq", "Bus unus", "GCF_2.1", "Familia", "family"),
                          ("GenBank only", "Aus duo", "GCA_1.1", "Aus", "genus")])
        self.assertIn("Aus unus itself has a RefSeq annotation (GCF_1.1)", text)
        self.assertTrue(os.path.exists(f"{self.d}/o.run_info.tsv"))

    def test_ways_to_name_the_target(self):
        want = self.suggest("Aus unus")[0]
        for q in ("21", "99", "aus unus", "common plant", "Aus unus sativus", "211"):
            self.assertEqual(self.suggest(q)[0], want, q)
        self.assertEqual(self.suggest("21", tax="")[0], want)  # an unpacked folder

    def test_ties_are_marked(self):
        rows, text = self.suggest("Aus unus", "--number", "1")
        self.assertEqual([(r["species"], r["suggested"], r["n_same_distance"]) for r in rows],
                         [("Bus duo", "yes", "2"), ("Bus unus", "tie", "2"), ("Aus duo", "yes", "1")])
        self.assertIn("1 more species are as near as the last one", text)

    def test_warning_for_too_many_genes(self):
        def files(genes):
            return [self.write("many", assembly("GCF_3.1", 32), assembly("GCF_2.1", 31, genes=genes),
                               assembly("GCA_1.1", 22, provider="A lab", genes=genes))]
        plain, text = self.suggest("Aus unus", files=files(200000))
        self.assertNotIn("Warning", text)
        rows, text = self.suggest("Aus unus", files=files(200001))
        self.assertIn("Aus duo (GCA_1.1): 200,001", text)
        self.assertIn("Bus unus (GCF_2.1): 200,001", text)
        self.assertNotIn("Bus duo (", text)
        self.assertEqual([r["species"] for r in rows], [r["species"] for r in plain])  # nothing dropped or moved
        rows, text = self.suggest("Aus unus", "--number", "1", files=files(200001))
        self.assertEqual([r["species"] for r in rows if r["suggested"] == "tie"], ["Bus unus"])
        self.assertIn("Bus unus (GCF_2.1)", text)  # a tie is named too, because it is in the --out table

    def test_far_genbank_species_are_left_out(self):
        rows, _ = self.suggest("Bus tres", "--number", "1")
        self.assertEqual([r["species"] for r in rows], ["Bus duo", "Bus unus"])

    def test_messages(self):
        for q, want in (("Nus nullus", "not in the taxonomy"), ("Aus", "not a species"), ("12345678", "not in the taxonomy")):
            with self.assertRaisesRegex(SystemExit, want):
                self.suggest(q)
        with self.assertRaisesRegex(SystemExit, "taxdump.tar.gz"):
            self.suggest("Aus unus", files=[f"{self.d}/none.txt"])
        with self.assertRaisesRegex(SystemExit, "not an NCBI assembly_summary"):
            self.suggest("Aus unus", files=[f"{self.d}/nodes.dmp"])
        with self.assertRaisesRegex(SystemExit, "not an NCBI taxdump"):
            self.suggest("Aus unus", tax="refseq.txt")


if __name__ == "__main__":
    unittest.main()
