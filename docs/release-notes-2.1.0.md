# MEXverify 2.1.0

This release adds a command that grades the output of protein-to-genome aligners, a support grade for every
`discover` call, a list of genes about which `discover` can say little, and one switch for looser settings.
**With the default settings, `discover` gives the same calls and the same repaired models as 2.0.0.** Four columns are new
(two in `missing.tsv`, two in `species_summary.tsv`), and so is one file, `cannot_judge.tsv`. There are no new dependencies, and nothing is downloaded.

## What is new

| Addition | What it does |
|---|---|
| `mexverify grade-alignments` | Reads miniprot or Spaln alignments that you made, lists the short exons missing from your annotation and grades each by the number of relatives that support it: `strong` (3 or more), `weak` (2), `single` (1) or `cannot_judge` |
| `n_support`, `support_grade` in `missing.tsv` | The same grade for `discover` calls |
| `missing_exons_not_strong`, `cannot_judge` in `species_summary.tsv` | Per species: calls graded `weak` or `single`, and the number of transcripts in `cannot_judge.tsv` |
| `cannot_judge.tsv` | Transcripts with orthologues in fewer than `--min-species` other species (default 3; 2 with `--relaxed`) and no row in `missing.tsv`. No call there does not mean that the model is complete |
| `discover --relaxed` | Short for `--min-species 2 --max-len-diff 0.2`. Off by default |

## Why: `discover` misses exons that are there

"Real missing exons" below are short exons (<= 51 nt, in frame) that RNA shows to be missing from public annotations
of 24 plants and animals. "Removed" exons were annotated, and we deleted them as a test. Disordered means a mean
metapredict score of 0.5 or more over the exon, structured below 0.3.

![Recall of discover in structured and disordered regions](release-2.1.0/disorder_recall.png)

**Figure 1. `discover` finds fewer exons in disordered regions.** Default settings of 2.0. n: structured, disordered.
Bars: 95% Wilson intervals. Among real missing exons it found 79 of 223 (35%) in structured and 10 of 139 (7%) in
disordered regions. Most were lost because fewer than three species share the exon at the same length, not in the
genome search.

![Recall of discover, miniprot and Spaln](release-2.1.0/aligner_recall.png)

**Figure 2. Protein aligners recover more, with the same relatives.** An exon counts when at least one relative gives
the exact exon and both neighbouring boundaries. (a) Real missing exons, structured and disordered: `discover` 35 and
7%, miniprot 52 and 29%, Spaln 61 and 42%. (b) Up to 15 nt the aligners are not better. (c) The exon in the genome was
scrambled, so every call is false; Spaln was run on 867 of the 2,569 introns. (d) Four vertebrates with the relatives
of the panel and with closer ones. The closer ones also have better annotations. The proteins were aligned to the
locus of the gene, not to the whole genome, and the comparison favours aligners where the annotation that defines the
truth was itself built from protein alignments.

We therefore did not write another exon finder. The aligners exist; what they lack is a judgement of each exon.

## How far a grade can be trusted

![RNA confirmation by number of relatives](release-2.1.0/aligner_calls_rna.png)

**Figure 3. More supporting relatives, more often confirmed by RNA.** Seven vertebrates, 70 RNA-seq samples.
Confirmed: at least 3 reads on both new junctions in at least 3 samples, among exons with enough reads. (a) Exons that
Spaln found and `discover` did not propose: 29 of 37 (78%) with three or more relatives, 20 of 55 (36%) with two, 24
of 118 (20%) with one. Calls of `discover`: 35 of 58 (60%). Decoys: 0 of 187. miniprot also found 135 of the 210 Spaln
exons. (b) RNA-confirmed exons in the same sampled genes: 35 from `discover` alone, and 64, 84 and 108 when these
Spaln exons are added with at least three, two or one supporting relative. We chose the cut-off of three after seeing
these data, and 26 of the 37 strong exons are from two species, so we tested it again on new species (Figure 4).

![RNA confirmation in four new species](release-2.1.0/new_species_check.png)

**Figure 4. The strong grade held in four other species.** Cucumber, peach, a firefly and an apple snail, each with
five relatives and 10 RNA-seq samples. All numbers in this figure are from Spaln alignments alone. Cut-offs, species,
samples and the pass criterion were written down before the RNA result was seen; the shorter alignment of the two
animals (below) was decided after the start, also before it. Open symbols: single species. `strong`: 109 of 152 (72%,
95% interval 64 to 78%). `weak`: 32 of 79 (41%). `single`: 49 of 219 (22%). `cannot_judge`: 22 of 46 (48%). Decoys: 0
of 314. Strong calls were confirmed more often than weak and single ones within species (odds ratio 4.8, 95% interval
3.1 to 7.5); this met the criterion.

What this test does not show:

- The difference between `weak` and `single` is less certain (odds ratio within species 1.6, interval 0.9 to 2.8).
- The plants had few calls: 7 strong ones could be tested, 5 were confirmed. Of the 90 other plant calls only one was
  confirmed. In plants, treat `weak` and `single` calls with more doubt.
- `cannot_judge` does not mean wrong: about half of these exons were confirmed.
- In cucumber and peach whole genomes were aligned with Spaln and miniprot. In the firefly and the snail Spaln
  aligned each protein only to the locus of its best hit, and miniprot was not run, because of the computing time.
- 54 of the 109 confirmed strong exons are also skipped by a RefSeq transcript, so they are not all errors.

**Do not use the grade as a filter.** Keeping only exons with three relatives would have kept 17 of 33 RNA-confirmed exons
in structured regions but 7 of 28 in disordered ones in the seven vertebrates, and 68 of 109 against 29 of 76 in the four
new species. For this reason nothing is left out of the table.

## The `--relaxed` option

![RNA confirmation of the calls added by relaxed settings](release-2.1.0/relaxed_option.png)

**Figure 5. Looser settings add calls, and nearly half of them are confirmed by RNA.** Seven vertebrates, all genes.
Default calls: 208 of 312 (67%) confirmed in structured and 108 of 173 (62%) in disordered regions. Added by looser
settings: 67 of 158 (42%) and 94 of 191 (49%). Decoys: none of 457. Because about half of the added calls stay without
support, the option is off by default.

## What we tested and did not add

An exon that few relatives have annotated might still be present in their genomes. We tested whether searching those
genomes would tell right calls from wrong ones.

![Genome evidence test](release-2.1.0/genome_evidence.png)

**Figure 6. A hit in another genome does not show that a call is right.** (a) Exons of 3 to 12 nt hit by chance: 13.8%
of decoys. At 15 to 51 nt it is 0.4%. (b) `discover` calls of 15 to 51 nt shared by two species: RNA confirmed 82 of
194 (42%) with a hit at the same locus of a further relative and 16 of 32 (50%) without one. Bars: 95% Wilson
intervals. The group without a hit is small, so a modest benefit cannot be excluded. The search would also have
brought only 16 of 185 lost exons up to three species. MEXverify therefore does not count genome hits as support.

## Guide for your own study

1. **Compare with at least three close relatives that have good annotations.** In our test this helped every method
   (Figure 2d).
2. **Find with an aligner, grade with MEXverify.** Run miniprot or Spaln with the proteins of each relative, then
   `grade-alignments`. Run `discover` as well: it is as good for exons up to 15 nt and makes repaired models.
3. **Start with `strong` calls, and check `weak` and `single` ones with RNA** (`mexverify rna`). Do not discard them.
4. **Do not conclude that an exon is absent because no method finds it,** least of all in a disordered region or for a
   gene in `cannot_judge.tsv`.
5. **Do not call every confirmed exon an annotation error.** In Figure 5b, 61 of 202 confirmed exons in disordered regions
   were included in every sample; the others are skipped in part.
6. **Do not judge a single exon by the score of a protein language model.** Averaged over 500 exons, the scores of two
   models (ESM-2 and ProtGPT2) follow the RNA result, and less clearly in disordered regions. For individual exons the two
   agree in only 58%. MEXverify does not use such scores.

| Your aim | Suggested use |
|---|---|
| A few reliable corrections | `discover` with the defaults, and `strong` exons of `grade-alignments` |
| As many candidates as possible, RNA at hand | `grade-alignments` without selection, `discover --relaxed`, then `rna` |
| Proteins with long disordered regions | Closer relatives first, then as above; report how many genes could not be judged |
| Exons up to 15 nt | `discover`; look at `confidence` and check with RNA |

## Limits

- The RNA tests ask whether an exon is used, not whether a protein function is lost without it.
- RNA samples cover few tissues. An exon that is not confirmed is not shown to be wrong.
- The grades count relatives. They do not weigh how close these are to each other.
- Few calls could be tested in plants, and only two invertebrates were.

## Upgrading

Scripts that read `missing.tsv` or `species_summary.tsv` by column name need no change. Scripts that read the optional
evidence columns by position do, because the two new columns come before them.
