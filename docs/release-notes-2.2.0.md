# MEXverify 2.2.0

This release helps with two things that decide what `discover` can find: which species it compares with, and what happens to
gene models that differ too much from their partner. **With the default settings, `discover` gives the same calls, the same
repaired models and the same tables as 2.1.0.** One file is new, `below_identity_limit.tsv`. There are no new dependencies, and
nothing is downloaded.

## What is new

| Addition | What it does |
|---|---|
| `below_identity_limit.tsv` | Lists the gene models that `discover` leaves out because less than 55% of the residues around the expected exon agree with the partner. Until now they were dropped without a record. The column `genome_check` says whether the genome holds the exon, but makes no call |
| `discover --next-partners` | When the best-scoring partner does not show the gap or is below the limit, tries the partners in the other species in the order of their scores. Off by default |
| `discover --min-local-identity` | The limit as an option. The default stays 0.55; no other value is validated |
| `mexverify suggest-species` | Lists the nearest species with a RefSeq annotation, and beside them species at least as near that have a GenBank annotation only. Reads NCBI files that you downloaded |

## Models that were dropped without a record

For each conserved exon, `discover` compares a model without it with one partner that has it, the one with the best score. If
less than 55% of the aligned residues within 15 residues of the exon agree, the model was left out, and no table said so. In
19 species (whole gene sets), 820 genes were left out at this step for at least one exon. For 479 of them no table held any row.
These counts come from the test below and include 93 genes from which we had removed an exon.

We tested three changes on 21 plants and animals. The rules and pass marks were written down first, and grape and Amborella, which
prompted the test, are not counted. Test exons were 1,710 annotated exons that we removed from the models, and 427 real missing
exons, which RNA shows to be missing from public annotations.

![Test of the identity limit and of further partners](release-2.2.0/identity_limit.png)

**Figure 1. Further partners help a little; a lower limit adds little.** (a) Exons found beyond those of 2.1.0, in percentage
points, with 95% intervals from resampling 19 species. Of all 2,137 exons 2.1.0 found 894, further partners 950 (+2.6 points,
1.8 to 3.5), a limit of 0.50 alone 909 (+0.7, 0.4 to 1.2) and both together 959 (+3.0, 2.2 to 3.9). (b) Share of gene models for
which the genome holds the exon, by identity with the best partner; the dashed line is the limit. Models from which we removed an exon are included; without them the shares are lower
(1.5 to 10% below the limit, 15 to 68% above it). The share falls smoothly, and
nothing marks 0.50 as a better limit than 0.55. (c) Calls outside the test exons that had enough RNA reads. Confirmed: at least
3 fragments on both new junctions in at least 3 of 10 runs (6 runs in the plants and invertebrates). Further partners
30 of 54, limit 0.50 alone 4 of 7, calls of 2.1.0 itself 292 of 494, decoy exons 0 of 260. Bars: 95% Wilson intervals.

When the true exon was masked in the genome, so that every hit was wrong, there were 18 hits with each rule (of 1,082 to 1,222).
With the peptide of the exon shuffled there were hits in 7.8% of the rows of 2.1.0 (224 of 2,880) and 6.7% with further partners (230 of 3,449).

What this test does not show:

- **The RNA pass mark was missed at first.** We had set 40% confirmed in 6 runs. Further partners reached 17 of 51 (33%); the
  calls of 2.1.0 missed it too, with 174 of 441 (39%). The vertebrates were then given 10 runs, after we had seen this.
- The added calls may be somewhat worse than those of 2.1.0 in the same species (odds ratio 0.54, not clear, z = -1.8). Of the
  30 confirmed ones 27 come from the treeshrew and the hamster. In plants only two could be judged.
- **Further partners were hardly tested on the dropped models.** Of the 54 judged calls 50 come from models whose best partner
  shows no gap (29 confirmed), and only 4 from models below the limit (1 confirmed).
- **Gene copies, tested afterwards.** In *Brassica rapa*, whose genome was triplicated, we removed 2,500 exons from the RefSeq models and compared
  it with four other Brassicaceae. With the default settings 876 of 2,211 partners (40%) were outside the gene's own
  reciprocal-best-hit group, mostly other copies; 785 of the 786 exons called with them were at the right place. Further partners found 2,006 instead of 1,983 exons;
  all 23 added calls were right, 9 of them with a partner outside the group. With the exons masked in the genome there were 3 calls in 2,051 rows
  by default and none in the 23 added rows. This is one species with a good annotation. In the 19 species, RNA confirmed the calls of 2.1.0
  equally often with a partner outside the group (35 of 59) and inside it (257 of 435); of the added calls only 2 outside it could be judged.
- Most exons that `discover` misses are lost elsewhere: too few species share the exon, or the gap cannot be located. These
  changes do not touch that. `--relaxed` is a different setting: it found only 2 of the 56 exons gained by further partners.

For these reasons the table is always written, further partners are an option, and the limit keeps its value. A dropped model is
no call: without the models from which we removed an exon, the genome held the exon in 39 of 751 rows (5%), and `discover` had already
called 7 of these 39 through another cluster of the same exon. The new columns `genome_check` and `same_exon_in_missing` point to the
other 32. RNA confirmed 7 of the 15 such exons that could be judged, a small number, so they stay out of the calls.

## Which species to compare with

The advice in 2.1.0 was to use close relatives with good annotations. In that test the closer species also had the better
annotations, so we could not say which of the two mattered. The new test separates them. For 24 targets we took 14 to 20
relatives each; many of these have two annotations of one genome, by RefSeq and by the authors (GenBank).

![Test of the choice of relatives](release-2.2.0/relative_choice.png)

**Figure 2. Nearness and annotation both matter.** Real missing exons only. (a) The same relatives with either annotation,
the four nearest and the four farthest of each target by protein identity. `discover` (244 exons, 9 species): far and GenBank
23%, far and RefSeq 31%, near and GenBank 34%, near and RefSeq 49%. Spaln with at least three supporting relatives (262 exons, 16
species): 32, 44, 45 and 60%; with at least one: 63, 68, 68 and 75%. (b) Four random relatives against the four nearest by NCBI
taxonomy that have a RefSeq annotation, the rule of `suggest-species`. Numbers: gain in points. Panel b, `discover`: 279 and 112
exons. Bars and brackets: 95% intervals from resampling species.

The rule and its pass mark, at least 10 points more than random relatives with Spaln in species not used to develop it, were
fixed first. In the test, equally near species were drawn at random; the command lists chromosome-level assemblies first, then by name. It gained 11.7 points (8.1 to 14.4; 57 to 68% of 124 exons in 11 species) and passed. In the development species it
gained 4.0 (1.8 to 8.2). Calls in introns with a scrambled exon did not increase (3.2 against 3.0%).

What this test does not show:

- **RefSeq may be favoured.** The real missing exons are taken from RefSeq, and RefSeq relatives share its methods. RNA supports each
  exon, and for 13 RNA-confirmed exons that RefSeq lacks too, relatives with a RefSeq annotation still did better (73 against 36%
  of 75 comparisons). That is a small number.
- Random relatives were drawn by annotation, so species with two annotations came up more often. With every species drawn alike the gain is
  10.8 points.
- With GenBank annotations only, the rule gained 1.7 points in the test species, which is not clear.
- **Nearest by taxonomy without the RefSeq condition gained 9.9 points.** The two rules are not clearly different. The
  command therefore also lists near species with a GenBank annotation only. For carrot, caraway (GenBank only) gave 30 of 37
  exons and celery (RefSeq), equally near, 25.
- The `discover` results and panel a were added after the main result. False calls of `discover` were not measured again.
- Hamster, treeshrew and carrot give 158 of the 244 exons of the first plot.
- Nearness by taxonomy is coarse. When dozens of species share the same taxon with the target, the command says so and does not rank them.

That both distance and annotation quality matter for predicting genes from relatives was known (for example Keilwagen et al.
2018, [GeMoMa](https://pmc.ncbi.nlm.nih.gov/articles/PMC5975413/)). We did not find the two measured apart for short missing exons, but we searched only briefly.

## What `suggest-species` needs

Three files from NCBI, which you download: the taxonomy (`taxdump.tar.gz`, about 90 MB) and the two `assembly_summary.txt`
files, RefSeq and GenBank, of the group of your target (0.1 to 7 MB each). The command fetches nothing itself and prints the addresses when a file is
missing. The README has the commands. It took 15 s and 0.1 GB of memory.
It warns when a listed annotation has more than 200,000 protein-coding genes, which is unusually high, but leaves the species in the list.

## What we tested and did not add

- **Intron phase.** Where a relative has a short exon in an intron, does it help that the phase of the intron agrees? Hardly:
  the best rule had the same recall with the position alone as with position and phase (217 of 409 real missing exons, 53%), with 5 and 4 false calls in 4,821 normal introns.
- **A list of suspect introns,** in which a relative has a short exon at the same place. We checked whole gene sets of eight
  other species with RNA. Of 5,378 suspect introns with enough reads, 456 (8.5%) held a confirmed exon, against 6 of 9,550 other
  introns. Where Spaln proposes no exon, which is what such a list would add, it was 86 of 4,719 (1.8%). We had set 20% as the
  least useful share. Fifty introns to check for one exon is not a useful list.

## Guide

1. Run `suggest-species`, and choose at least three, better four, near species with good annotations. In our tests this gained more than any option of `discover`.
2. Run `discover` with the defaults. If a gene of interest has no call, look it up in `below_identity_limit.tsv` (first at `genome_check`) and `cannot_judge.tsv`
   before you conclude anything.
3. Add `--next-partners` when you can check the calls with RNA (`mexverify rna`).
4. Use `--min-local-identity` for single genes, and say in your methods when you changed it.

## Checks

- `discover` with the default settings, 2.1.0 against 2.2.0: identical in all 11 result tables, repaired models included, for the whole
  gene sets of 21 species (9 plants with 300,802 and 12 animals with 256,601 models, the test exons removed; `--all-genes`), and in the bundled example (`--hmm`, five plants). `run_info.tsv` and
  `runtime.tsv` differ in version and times.
- The two options gave the same result as the test program for all 2,320 test exons of the 21 species.
- `genome_check` and the warning were added after that comparison. The version with them gave the same 11 tables as 2.1.0 for the whole gene sets of
  four Brassicaceae and in the bundled example.
- Unit tests: 92, 12 of them new; all pass, one of them only where its tools are installed.
- The distances of the four species suggested for the 24 targets of the test were compared with those of the relatives used
  there: equal for 21, nearer for 2 (the test drew from a limited pool), and farther for walnut, because the command leaves out a hybrid of the target.

## Upgrading

No existing file or column changes. Scripts that read the 2.1.0 tables need no change.
