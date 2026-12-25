"""Tests of the optional evidence columns: python -m unittest discover -s tests -v"""
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from mexverify import evidence, pairs  # noqa: E402
from mexverify.cli import main  # noqa: E402
from mexverify.seqio import revcomp, translate  # noqa: E402
from test_units import rd, wr  # noqa: E402

ROOT = os.path.dirname(HERE)
SENSE = [c for c in (a + b + d for a in "ACGT" for b in "ACGT" for d in "ACGT") if translate(c) != "*"]


def gene(lens, seed=1, codons=100):
    """A gene on an 'x' genome: coding exons of the given lengths (sense codons, last one a stop) with 50-nt introns."""
    rng = random.Random(seed)
    cds = "ATG" + "".join(rng.choice(SENSE) for _ in range(sum(lens) // 3 - 2)) + "TAA"
    seq, segs, pos = "", [], 0
    for n in lens:
        seq += "GT" + "C" * 46 + "AG"
        segs.append((len(seq) + 1, len(seq) + n))
        seq += cds[pos:pos + n]
        pos += n
    return seq + "C" * 50, segs, cds


def flip(seq, segs):
    return revcomp(seq), [(len(seq) - e + 1, len(seq) - s + 1) for s, e in segs]


class EffectTests(unittest.TestCase):
    def effect(self, lens, less=None, drop=1, seed=1, phases=None):
        """Effect on both strands (must agree) of dropping exon number `drop`; less: other segments of the test model."""
        seq, segs, cds = gene(lens, seed)
        other = less(segs) if less else segs[:drop] + segs[drop + 1:]
        out = []
        for s, a, b, strand in ((seq, segs, other, "+"), (*flip(seq, segs), flip(seq, other)[1], "-")):
            full, m = evidence.Model(a, strand), evidence.Model(b, strand, phases)
            self.assertEqual(full.protein(s), translate(cds)[:-1])
            m.protein(s)
            out.append(evidence.protein_effect(full, m, a[drop]))
        self.assertEqual(out[0], out[1])
        return out[0]

    def test_whole_codons(self):
        r = self.effect([60, 9, 81])
        self.assertEqual((r["protein_effect"], r["aa_missing"], r["aa_affected"]), ("residues_only", 3, 3))
        self.assertEqual((r["protein_aa_with_exon"], r["protein_aa_without_exon"]), (49, 46))
        r = self.effect([61, 9, 80])  # split codons: 3 residues fewer, 4 touched by the exon
        self.assertEqual((r["protein_effect"], r["aa_missing"], r["aa_affected"]), ("residues_only", 3, 4))

    def test_frame_lost_to_the_end(self):
        r = self.effect([60, 10, 80])
        self.assertEqual((r["protein_effect"], r["aa_affected"]), ("c_terminus_changed", 29))
        self.assertEqual(r["aa_affected_pct"], round(100 * 29 / 49, 1))

    def test_frame_regained_by_a_second_change(self):
        less = lambda s: [s[0], s[2], (s[3][0] + 2, s[3][1])]  # noqa: E731  (10 nt and 2 nt missing)
        r = self.effect([60, 10, 50, 60], less)
        self.assertEqual(r["protein_effect"], "internal_segment_changed")
        self.assertEqual(r["aa_affected"], (10 + 50 + 2 + 2) // 3)

    def test_other_start(self):
        # the model without the exon starts two bases later, so that the frame after the exon is kept
        r = self.effect([60, 10, 80], lambda s: [(s[0][0] + 2, s[0][1]), s[2]])
        self.assertEqual((r["protein_effect"], r["aa_affected"]), ("n_terminus_changed", 24))
        r = self.effect([60, 10, 80], phases=[0, 2])  # the annotation's phase says that the frame is kept
        self.assertEqual((r["protein_effect"], r["aa_affected"]), ("residues_only", 4))

    def test_stop_before_the_exon(self):
        seq, segs, _ = gene([60, 9, 81])
        seq = seq[:segs[0][0] + 5] + "TAA" + seq[segs[0][0] + 8:]
        full = evidence.Model(segs, "+")
        self.assertEqual(len(full.protein(seq, stop_at_first=True)), 2)
        self.assertEqual(evidence.protein_effect(full, evidence.Model([segs[0], segs[2]], "+"), segs[1]),
                         dict(protein_effect="not_assessed"))


class ConservationTests(unittest.TestCase):
    def setUp(self):
        rng = random.Random(4)
        self.q = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(60))

    def test_judge(self):
        q, j = self.q, evidence.judge
        self.assertEqual(j(90, 18, 60, 1, q, q), "present")
        self.assertEqual(j(90, 18, 60, 1, q, q[:30] + "-" * 6 + q[36:]), "absent")
        self.assertEqual(j(90, 18, 60, 1, q, q[:30] + "-" * 3 + q[33:]), "other_length")
        self.assertEqual(j(90, 18, 60, 1, q, "".join("A" if x != "A" else "C" for x in q)), "low_identity")
        self.assertEqual(j(30, 18, 60, 1, q, q), "no_flank")
        self.assertEqual(j(90, 18, 60, 17, q[16:], q[16:]), "no_flank")
        ins = q[:33] + "---" + q[33:]  # residues that only the relative has are counted too
        self.assertEqual(j(90, 18, 60, 1, ins, q[:33] + "WWW" + q[33:]), "other_length")

    def test_summary(self):
        s = lambda nt, *v: evidence.summarise(nt, list(zip("abcde", v)))  # noqa: E731
        self.assertEqual(s(30, "present", "absent")["conservation"], "present")
        self.assertEqual(s(30, "present", "absent")["conservation_note"], "")
        r = s(12, "absent", "no_hit")
        self.assertEqual((r["conservation"], r["relatives_not_judged"]), ("absent", 1))
        self.assertEqual(r["conservation_note"], "reference_only_very_short_exon;absence_is_not_evidence_against_exon")
        self.assertEqual(s(6, "not_searched")["conservation"], "not_judged")

    def test_relatives_file(self):
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d)
        p = lambda x: os.path.join(d, x)  # noqa: E731
        wr(p("a.fa"), ">x\nMK\n")
        wr(p("r.tsv"), "# name\nA\ta.fa\nB\ta.fa\ts1, s2\n")
        self.assertEqual(evidence.read_relatives(p("r.tsv")), [("A", p("a.fa"), None), ("B", p("a.fa"), {"s1", "s2"})])
        for bad in ("A\tnone.fa\n", "A a.fa\n", "A\ta.fa\nA\ta.fa\n", ""):
            wr(p("bad.tsv"), bad)
            self.assertRaises(SystemExit, evidence.read_relatives, p("bad.tsv"))


@unittest.skipUnless(shutil.which("diamond"), "diamond not installed")
class CommandTests(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.d)
        self.p = lambda x: os.path.join(self.d, x)

    def table(self, name):
        rows = [x.split("\t") for x in rd(self.p(name)).splitlines()]
        return rows[0], [dict(zip(rows[0], r)) for r in rows[1:]]

    def test_pairs(self):
        genome, ref, test, prot, pos = "", "", "", [], 0
        for k, lens in enumerate(([150, 24, 150], [150, 10, 152])):
            seq, segs, cds = gene(lens, seed=k + 5)
            segs = [(a + pos, b + pos) for a, b in segs]
            genome, pos = genome + seq, pos + len(seq)
            line = lambda t, x: "".join(f"c\tx\tCDS\t{a}\t{b}\t.\t+\t.\tParent={t}\n" for a, b in x)  # noqa: E731
            ref += line(f"r{k}", segs)
            test += line(f"m{k}", [segs[0], segs[2]])
            prot.append(translate(cds)[:-1])
        wr(self.p("ref.gff3"), ref), wr(self.p("test.gff3"), test), wr(self.p("g.fa"), f">c\n{genome}\n")
        wr(self.p("with.fa"), f">p\n{prot[0]}\n")
        wr(self.p("without.fa"), f">p\n{prot[0][:50] + prot[0][58:]}\n")
        wr(self.p("rel.tsv"), "with\twith.fa\nwithout\twithout.fa\n")
        cds = pairs.read_cds(self.p("ref.gff3"), True)
        self.assertEqual(cds["r0"]["phases"], [None] * 3)
        rows, _ = pairs.compare(cds, pairs.read_cds(self.p("test.gff3")))
        cols = pairs.add_evidence(rows, cds, pairs.read_cds(self.p("test.gff3")), {"c": genome}, None, True,
                                  evidence.read_relatives(self.p("rel.tsv")), cpu=1)
        self.assertEqual(cols, ["compared_reference", "compared_test"] + evidence.EFFECT_COLS + evidence.CONSERVATION_COLS)
        self.assertEqual([r["protein_effect"] for r in rows], ["residues_only", "c_terminus_changed"])
        self.assertEqual([r["conservation_detail"] for r in rows], ["with=present;without=absent", "with=no_hit;without=no_hit"])
        base = ["pairs", "--reference", self.p("ref.gff3"), "--test", self.p("test.gff3"), "--out", self.p("o.tsv")]
        self.assertRaises(SystemExit, main, base + ["--protein-effect"])  # no --genome

    @unittest.skipUnless(shutil.which("hmmsearch"), "hmmsearch not installed")
    def test_discover_only_adds_columns(self):
        rel = "".join(f"rel{s}\t{self.p('off')}/species/{s}/proteins.faa\n" for s in ("At", "Vv"))
        wr(self.p("rel.tsv"), rel)
        for out, extra in (("off", []), ("on", ["--protein-effect", "--relatives", self.p("rel.tsv")])):
            subprocess.run([sys.executable, "-m", "mexverify.cli", "discover", "--samples",
                            os.path.join(ROOT, "example", "samples.tsv"), "--hmm",
                            os.path.join(ROOT, "presets", "TF_PlantTFDB_noaux.hmm"), "--out", self.p(out),
                            "--cpu", "2"] + extra, cwd=ROOT, check=True, capture_output=True)
        for f in ("exons.tsv", "clusters.tsv", "repaired.tsv", "repaired.faa", "repaired.cds.fa", "repaired.gff3"):
            self.assertEqual(rd(self.p("off/" + f)), rd(self.p("on/" + f)))
        h0, r0 = self.table("off/missing.tsv")
        h1, r1 = self.table("on/missing.tsv")
        self.assertEqual(h1, h0 + evidence.EFFECT_COLS + evidence.CONSERVATION_COLS)
        self.assertEqual(r0, [{k: r[k] for k in h0} for r in r1])
        calls = [r for r in r1 if r["verdict"] == "missing_exon_in_genome"]
        self.assertTrue(calls)
        new = {(r["species"], r["transcript"]): r for r in self.table("on/repaired.tsv")[1]}
        for r in calls:
            m = new[r["species"], r["transcript"]]
            self.assertEqual((r["protein_aa_without_exon"], r["protein_aa_with_exon"]), (m["old_aa"], m["new_aa"]))
        self.assertFalse(any(r["protein_effect"] or r["conservation"] for r in r1 if r not in calls))


if __name__ == "__main__":
    unittest.main()
