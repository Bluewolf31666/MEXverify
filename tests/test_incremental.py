"""Tests of --incremental, species_summary.tsv, run_info.tsv, the MultiQC files, the message on earlier results and the progress messages: python -m unittest discover -s tests -v"""
import contextlib
import csv
import io
import json
import os
import random
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from mexverify import __version__, discover, multiqc, runinfo  # noqa: E402
from mexverify.cli import main  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"


def proteomes(species, n=12, length=150, seed=1):
    """n unrelated proteins, each with a copy of its own in every species (10% of the residues changed)."""
    rnd = random.Random(seed)
    base = ["".join(rnd.choices(AA, k=length)) for _ in range(n)]
    return {sp: {f"{sp}t{i}": "".join(rnd.choice(AA) if rnd.random() < 0.1 else a for a in p)
                 for i, p in enumerate(base)} for sp in species}


@unittest.skipUnless(shutil.which("diamond"), "needs diamond")
class Incremental(unittest.TestCase):
    def search(self, prots, d):
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            best = discover.best_hits_per_pair(prots, d, cpu=1)
        n = [l for l in err.getvalue().splitlines() if "pairs of species searched" in l][0].split()
        return list(best.items()), int(n[2]), int(n[7]), err.getvalue()

    def test_added_species_equals_scratch(self):
        four = proteomes("ABCD")
        three = {sp: four[sp] for sp in "ABC"}
        with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as e:
            self.assertEqual(self.search(three, d)[1:3], (6, 0))
            added, new, kept, log = self.search(four, d)
            self.assertEqual((new, kept), (6, 6))
            self.assertIn("DIAMOND against D: done (4 of 4 species; 3 of 3 searches run", log)
            scratch = self.search(four, e)[0]
            self.assertEqual(added, scratch)  # same hits in the same order
            self.assertEqual(self.search(four, d)[:3], (scratch, 0, 12))
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(list(discover.best_hits_per_species(four, e, cpu=1).items()), scratch)
            self.assertEqual(self.search({sp: four[sp] for sp in "DB"}, d)[1:3], (0, 2))  # fewer species, other order

    def test_changed_inputs_are_searched_again(self):
        prots = proteomes("ABC")
        with tempfile.TemporaryDirectory() as d:
            first = self.search(prots, d)[0]
            del prots["B"]["Bt0"]
            again, new, kept, _ = self.search(prots, d)
            self.assertEqual((new, kept), (4, 2))
            self.assertNotEqual(again, first)
            f = f"{d}/search_pairs/A/B.tsv.inputs"
            with open(f) as fh:
                text = fh.read()
            with open(f, "w") as fh:
                fh.write("diamond version 0.0\n" + text.split("\n", 1)[1])
            self.assertEqual(self.search(prots, d)[1:3], (1, 5))
            os.remove(f)  # as after a run that was stopped
            self.assertEqual(self.search(prots, d)[1:3], (1, 5))

    def test_options_that_do_not_fit(self):
        for extra in (["--search", "pooled"], ["--mode", "flank"]):
            with self.assertRaises(SystemExit) as e, contextlib.redirect_stderr(io.StringIO()):
                main(["discover", "--samples", "x", "--hmm", "x", "--out", "x", "--incremental", *extra])
            self.assertIn("--incremental needs", str(e.exception))


class Summary(unittest.TestCase):
    def test_counts(self):
        call = dict(species="A", transcript="t1", verdict="missing_exon_in_genome", confidence="high")
        cands = [call, dict(call, confidence="low"), dict(call, transcript="t2", confidence="unscored"),
                 dict(species="B", transcript="u1", verdict="not_found")]
        rep = [dict(species="A", status="ok"), dict(species="A", status="frame_shift")]
        clusters = [dict(members=[dict(species="B"), dict(species="B")])]
        with tempfile.TemporaryDirectory() as d:
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                discover.write_species_summary(["A", "B"], {"A": dict.fromkeys("abc"), "B": {}}, [dict(species="B")] * 2,
                                               clusters, cands, rep, d)
            with open(f"{d}/species_summary.tsv") as fh:
                a, b = csv.DictReader(fh, delimiter="\t")
        self.assertEqual([a[k] for k in ("models", "missing_exons", "missing_exons_not_high", "models_with_missing_exons",
                                         "repaired_ok", "repaired_not_ok", "not_found")], 
                         ["3", "3", "2", "2", "1", "1", "0"])
        self.assertEqual([b[k] for k in ("short_exons", "clusters_with_exon", "missing_exons", "not_found")],
                         ["2", "1", "0", "1"])
        self.assertIn("models_with_missing_exons", err.getvalue())


class RunInfo(unittest.TestCase):
    def test_record(self):
        with tempfile.TemporaryDirectory() as d:
            path = runinfo.path_for(d)
            argv = ["discover", "--out", "a b"]
            with runinfo.Record(path, argv, {"cmd": "discover", "hmm": None, "cpu": 2},
                                [("diamond", "no_such_program")], samples=[("A", "a.fa", "a.gff3")]):
                self.assertEqual(runinfo.read(path)["status"], "running")
            r = runinfo.read(path)
            self.assertEqual([r[k] for k in ("mexverify", "command", "status", "diamond", "option:cpu", "option:hmm",
                                             "species:A")],
                             [__version__, "mexverify discover --out 'a b'", "finished", "not found", "2", "",
                              "a.fa ; a.gff3"])
            self.assertTrue(r["started"] and r["finished"])
            with self.assertRaises(SystemExit), runinfo.Record(path, argv, {}):
                sys.exit("stopped")
            self.assertEqual(runinfo.read(path)["status"], "failed")

    def test_earlier_results_are_announced(self):
        def note(*a):
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                runinfo.note_earlier_results(*a)
            return err.getvalue()
        with tempfile.TemporaryDirectory() as d:
            table = os.path.join(d, "missing.tsv")
            self.assertEqual(note(d, table), "")
            open(table, "w").close()
            self.assertIn("warning: ", note(d, table))
            again = note(d, table, True)
            self.assertIn("finished searches are used again", again)
            self.assertNotIn("warning", again)


class MultiQC(unittest.TestCase):
    @staticmethod
    def read(path):
        with open(path) as fh:
            lines = fh.read().splitlines()
        head = dict(l[2:].split(": ", 1) for l in lines if l.startswith("# "))
        return ({k: json.loads(v) for k, v in head.items()},
                list(csv.DictReader([l for l in lines if not l.startswith("#")], delimiter="\t")))

    def test_species_files(self):
        row = dict(species="A", models=9, clusters_with_exon=5, missing_exons=3, missing_exons_not_high=1,
                   models_with_missing_exons=2, repaired_ok=2, repaired_not_ok=0)
        with tempfile.TemporaryDirectory() as d:
            multiqc.species(d + "/mexverify_", [row])
            table, bars = (self.read(f"{d}/mexverify_{x}_mqc.tsv") for x in ("species", "missing_exons"))
        self.assertEqual((table[0]["plot_type"], bars[0]["plot_type"]), ("table", "bargraph"))
        self.assertEqual((table[1][0]["Sample"], table[1][0]["models"]), ("A", "9"))
        self.assertEqual(bars[1], [dict(Sample="A", high="2", other="1")])

    def test_rna_samples(self):
        with tempfile.TemporaryDirectory() as d:
            with open(f"{d}/missing.tsv", "w") as w:
                w.write("cluster\tspecies\ttranscript\texon_nt\tverdict\tchrom\tg_start\tg_end\n"
                        "M1\tA\tt1\t9\tmissing_exon_in_genome\tc1\t101\t109\n"
                        "M2\tB\tu1\t9\tnot_found\t\t\t\n")
            reads = dict(full=(20, 20, 0), part=(20, 20, 20), skip=(0, 0, 30), few=(2, 2, 0), none=(0, 0, 0))
            with open(f"{d}/s.tsv", "w") as w:
                for name, (left, right, skip) in reads.items():
                    w.write(f"{name}\tA\t{name}.tsv\n")
                    with open(f"{d}/{name}.tsv", "w") as f:
                        for a, b, n in ((50, 100, left), (110, 200, right), (50, 200, skip)):
                            if n:
                                f.write(f"c1\t{a}\t{b}\t{n}\n")
            with contextlib.redirect_stderr(io.StringIO()):
                main(["rna", "--missing", f"{d}/missing.tsv", "--samples", f"{d}/s.tsv", "--out", f"{d}/rna.tsv"])
            rows = self.read(f"{d}/rna_mqc.tsv")[1]
        got = {r["Sample"]: [k for k, v in r.items() if v == "1"] for r in rows}
        self.assertEqual(got, dict(full=["included"], part=["partly"], skip=["skipped"], few=["few_reads"], none=["no_reads"]))


class Progress(unittest.TestCase):
    def test_every_species_is_counted_once(self):
        for jobs in (1, 2):
            seen = []
            res = list(discover._map_fresh(str.upper, ["a", "b", "c"], jobs, lambda arg, k: seen.append((arg, k))))
            self.assertEqual(res, ["A", "B", "C"])
            self.assertEqual((sorted(a for a, _ in seen), [k for _, k in seen]), (["a", "b", "c"], [1, 2, 3]))


if __name__ == "__main__":
    unittest.main()
