# Statistical analysis plan (fixed on 23 December 2026)

English translation of the plan, which was written in Korean. `statistical_plan_2026-12-23_original_ko.md` is the plan exactly as it was fixed, before any RNA-seq read of the 24 species was counted (SHA-256 `8e0b64dd1881cae5a22d5ab7002c0a2ee211e4cbe5f87d14d517c8c919bd9519`). If the two differ, the Korean text counts. The change log at the end was kept in Korean from then on and is given here in full in translation. Its table numbers have been replaced by the topic of the table, because the supplementary tables were renumbered later. Names of working files are left out where the file is not part of this folder. "Annotation error", "alternative" and "low inclusion" are the RNA classes explained in `../README.md`.

At the time of fixing we knew only the results of six pilot species, the numbers of candidates in the 24 species, the annotation dates and the list of RNA-seq runs. Later changes are added at the end with date and reason; nothing is deleted. The rules for choosing candidates are in appendix A.

## 1. Hypotheses

- **H1 (primary):** among classified candidates, the share of annotation errors differs between plants and animals.
- **H2 (key secondary):** this difference is not the same for exons of 30 nt or less and exons of 31–51 nt.
- H1 is tested first, two-sided at 5%. H2 is a confirmatory result only if H1 is significant; otherwise it is reported as exploratory. All other analyses are reported as estimates with 95% confidence intervals and without a verdict on significance.

## 2. Data

- The unit is a candidate exon of 51 nt or less. The denominator is the exons classified as annotation error, alternative splicing or low inclusion. Undetermined exons and exons without RNA are not in the denominator; their numbers are given separately.
- For every species: numerator, denominator and Wilson 95% interval.

## 3. Lineages (11)

| Kingdom | Lineage | Species |
|---|---|---|
| Plants | Rosids | *Glycine max*, *Vitis vinifera*, *Cucumis sativus*, *Prunus persica*, *Raphanus sativus*, *Juglans regia* |
| Plants | Asterids | *Daucus carota*, *Lactuca serriola* |
| Plants | Monocots | *Sorghum bicolor*, *Zingiber officinale* |
| Plants | Ranunculales | *Papaver somniferum* |
| Plants | Amborellales | *Amborella trichopoda* |
| Animals | Mammals | *Cricetulus griseus*, *Tupaia belangeri chinensis* |
| Animals | Reptiles and birds | *Struthio camelus*, *Caretta caretta* |
| Animals | Amphibians | *Xenopus tropicalis* |
| Animals | Ray-finned fishes | *Perca fluviatilis*, *Silurus meridionalis* |
| Animals | Arthropods | *Homarus americanus*, *Hermetia illucens*, *Photinus pyralis* |
| Animals | Molluscs | *Mizuhopecten yessoensis*, *Pomacea canaliculata* |

When the species were chosen, *Papaver* and *Amborella* formed one group, "early-diverging". They are not a clade, so the model separates them. The result with them joined (10 lineages) is a sensitivity analysis. The machine-readable list is `lineages.csv`.

## 4. Primary analysis (one)

- Binomial mixed model of individual exons: annotation error or not ~ kingdom + (1 | lineage) + (1 | species). `glmer` of the R package lme4, logit link.
- The kingdom coefficient is tested against a *t* distribution with 9 degrees of freedom (11 lineages − 2). The odds ratio and its 95% interval are reported.
- The difference in percentage points is the model estimate for a species whose random effects are 0; its interval comes from a parametric bootstrap with 2,000 replicates (seed 20261223).
- A comparison that gives every species the same weight is a sensitivity analysis, not the primary one: *Juglans* has only 4 candidates, so a single exon moves its share by 25 points or more.
- If the fit does not converge, bobyqa, nlminbwrap and Nelder_Mead are tried in this order, and if all fail, `blme::bglmer` with its default prior is used. A variance estimated as zero (singular fit) is not a failure; such cases were also kept in the simulations.

## 5. Key secondary analysis

- Interaction of kingdom and length (30 nt or less; 31–51 nt). (0 + length | species) is added so that the effect of length may differ between species. The test uses a *t* distribution with 22 degrees of freedom (24 species − 2).
- The shares for 15 nt or less, 16–30 nt and 31–51 nt are shown by species and by kingdom.

## 6. Covariates (one at a time)

With only 24 species, covariates are added to the primary model one at a time, to see how much the kingdom coefficient moves. They are never added together.

1. **Number of distinct organs** (4–10 per species; mean 6.25 in plants, 7.75 in animals)
2. Year in which the community annotation first became public
3. Years between the community and the RefSeq annotation, log2(1 + years)
4. Summed length of the two flanking introns, log10
5. Exon length
6. Number of informative runs of each exon

The years are the columns community_year and refseq_year of `annotation_dates_checked.csv` (here `../data/main/annotation_dates.csv`).

## 7. Sensitivity analyses

The primary model is fitted again to the data sets below. With fewer lineages, the degrees of freedom become the remaining number of lineages − 2.

1. **Equal numbers of organs:** see appendix B.
2. **Without species with fewer than 10 candidates:** *Juglans* (4), *Glycine* (7), *Cucumis* (9).
3. **Without species that lost more than half of their candidates:** *Zingiber* (23 of 322 left), *Papaver* (30 of 167), *Raphanus* (32 of 91), *Vitis* (10 of 22).
4. Without *Glycine* and *Vitis* (species also used in papers 1 and 2).
5. Only exons with at least 3 informative runs.
6. PSI thresholds 0.8 and 0.95; read thresholds 5 and 20.
7. Ten lineages (*Papaver* and *Amborella* as one).
8. Equal weight for every species: Welch *t* test and Wilcoxon rank-sum test on the shares of species with at least 5 classified candidates. These tests ignore the lineages and are for reference only.
9. Range of the results when each species and each lineage is left out in turn.

## 8. Candidates excluded because their sequence is not unique

- Exons whose junction sequences match another gene or another place in the genome are not counted. If duplicated genes have more annotation errors, this could bias the result.
- Therefore, besides item 3 of section 7, a supplementary table compares exon length and flanking intron length between the remaining and the excluded candidates of each species.
- A calculation that allows such matches is possible only as an exploration in 4 species. Reads of the copies mix, so it is not used as evidence for the conclusions.
- The *Zingiber* genome contains both sets of its 11 chromosome pairs (1A–11A and 1B–11B), so the two copies of one gene can match each other.
- We learned of this loss after the candidates had been listed and before RNA was counted. We do not write that it was expected.

## 9. Condition for adding plant species (last resort)

- **Trigger:** after counting, either of these holds.
  - Fewer than **100** classifiable candidates in all plants together.
  - Fewer than **8** plant species with at least 5 classifiable candidates.
- Only these numbers are counted first. Whether the condition is met is decided and written down with the date before the classes, the difference between the kingdoms or any *p* value is seen.
- **At most two species are added, once.** None of the 12 species is removed. Results before and after are both reported.
- **Species and order:** (1) *Populus trichocarpa* (GCF_000002775.5; Malpighiales, rosids); (2) *Asparagus officinalis* (GCF_001876935.1; Asparagales, monocots).
- These follow the criteria used for the 24 species: from the list of eligible species, without the orders already chosen, Solanaceae and the six pilot species, one species per order in descending number of organs and studies. Both belong to existing lineages, so there are still 11.
- For *Populus* we had already seen the number of candidates in an earlier comparison of annotations. The order was set only by the rule above.
- The ten RNA-seq runs are chosen by the same rules. If a species does not have ten suitable runs, the next one is *Tripterygium wilfordii* (GCF_013401445.1).

## 10. What the simulations showed

The simulations use the lineages and candidate numbers of the 24 species and the classified shares of the pilot data (64% in plants, 78% in animals). SD between species is on the logit scale. Code and results: `simulations.R`, `sim_*.csv`.

**Share of runs with p < 0.05 when there is no true difference (600 per condition, target 5%)**

| SD between species | Part due to lineage | Primary analysis | Mixed model without lineage | Welch | Wilcoxon |
|---|---|---|---|---|---|
| 0.5 | 0% | 3.3% | 4.8% | 4.7% | 4.3% |
| 0.5 | 50% | 6.2% | 11.3% | 9.8% | 9.3% |
| 1.0 | 0% | 3.3% | 6.2% | 4.3% | 4.2% |
| 1.0 | 50% | 6.8% | 14.0% | 12.5% | 12.5% |

If related species resemble each other, tests that ignore lineage give two to three times too many false positives. The model with lineage is therefore the primary analysis.

**Power**

- A difference as large as in the pilot data (81% vs 49%): 68–100% in the four conditions.
- About half of it (74% vs 58%): 24–58%. A small difference can be missed, so a non-significant result is not reported as "no difference".
- H2: false positives 3.4–6.4%. Power 84–99% for a difference as in the pilot data and 29–48% for about half of it (500 per condition).

**Number of classifiable plant exons and power (SD 0.7, 30% due to lineage, 1,000 per condition)**

| Classifiable plant exons (mean) | Species with at least 5 (mean) | Large difference, 81 vs 49% | Small difference, 74 vs 58% |
|---|---|---|---|
| 48 | 3.9 | 77% | 22% |
| 72 | 6.0 | 86% | 29% |
| 96 | 7.5 | 87% | 34% |
| 120 | 8.7 | 93% | 36% |
| 154 (expected) | 10.1 | 92% | 39% |

From about 100 downwards the power for the large difference falls below 90%, which fits the condition in section 9. Two more species with 20 candidates each raise the power at 96 exons from 87% to 92%, and for the small difference from 34% to 40%. This calculation treats the added species as new lineages, so the true gain may differ a little.

## 11. Running it

`Rscript primary_model.R classified.csv lineages.csv` (R 4.5.3, lme4 2.0.6) computes sections 4 and 5. It was run to the end on simulated data before fixing.

## 12. Limits of interpretation

- Plants and animals split once, so even a clear difference would not show its cause.
- An annotation error is defined as PSI of at least 0.9 in every informative run. Saying that variation between tissues explains this share would be circular.

---

# Change log

All entries are translated in full. "Requested" means requested by the author of the study.

**2026-12-23, after counting had begun and before any class was seen.** In the exploration that allows sequence matches, *Papaver* exons of 15 nt or less are reported separately. Reason: their share differed between remaining candidates (1 of 30, 3%) and excluded ones (36 of 137, 26%). The primary analysis and the text above are unchanged. SHA-256 of the file as fixed: 8e0b64dd1881cae5a22d5ab7002c0a2ee211e4cbe5f87d14d517c8c919bd9519. The values to report and the comparison follow addition 2 in appendix A.

**2026-12-23, when about 40 of 240 runs had been counted, before any class or PSI of a candidate was seen (requested).** Three items for exons of 3 nt or less. The primary and key secondary analyses are unchanged.

1. *A small separate table, without a test.* There are 65 countable candidates of 3 nt or less (59 animal, 6 plant). Because at most 100 candidates per species are drawn at random, 43 of them are classified with RNA (37 animal, 6 plant). The classes are given by species. The other 22 are all animal and are stated as not counted.
2. *An added sensitivity analysis:* the primary analysis without exons of 3 nt or less.
3. *The RAR1 case:* five 3-nt exons at the same position (*Cucumis* rs593, *Prunus* cs49, *Raphanus* cs199 and rs570, *Sorghum* rs587). Only *Prunus* cs49 and *Raphanus* cs199 are candidates; for the other three, RefSeq also has a transcript that skips the exon. For each we report (a) the junction reads L, R and S and the class, (b) whether the flanking introns have GT–AG ends, and (c) whether the same 3 nt can also be explained by another splice site of the neighbouring exons. All five are reported whatever the result.
   - Wording: without inclusion reads an exon is "unconfirmed", not "absent". Junction sequences are matched directly, so limits of alignment programs are not given as a reason.
   - Confirmed the same day: the primary analysis (1,158 sampled candidates) stays as it is, and the result without exons of 3 nt or less stands beside it. They are 43 of the 1,158 (3.7%).

**2026-12-23, after the results were seen (a record; no rule changed).**

- The primary analysis was run again with R 4.5.3 and lme4 2.0.6 and gave the same values. The covariates of section 6 and the remaining sensitivity analyses of section 7 were computed as planned (`../code/sensitivity.R`).
- The intervals of the covariates also use the *t* distribution with 9 degrees of freedom of the primary model. The plan had not said so.
- The 22 candidates of 3 nt or less that were not sampled had been described as "not counted", but their reads were counted in the same run. The paper says so and gives their classes; they are not in the primary analysis.

**2026-12-23, after the results were seen (found in our own independent check).** The wording of the candidate definition differed from the calculation.

- The wording meant that no RefSeq transcript skips the exon, but the code compares only RefSeq coding sequences (CDS). Therefore 14 exons (9 plant, 5 animal) that are skipped outside the CDS, mostly in non-coding transcripts, are among the 886 classified candidates.
- The primary analysis (25.4 points, −1.1 to 47.6, p = 0.087) and the candidates are unchanged. The wording in the paper was corrected to what was computed.
- Post hoc analyses were added to the supplement (requested). Without the 14: 31.2 points (4.8 to 52.7), p = 0.044. Without all exons inside an intron of any RefSeq transcript: 30.7 (2.8 to 53.4), p = 0.052. Without the 14 and the four plants with high losses: 23.1 (−9.5 to 49.8), p = 0.19. Without the 14 and adjusted for intron length: 16.9 (−14.8 to 45.6), p = 0.32. Values before and after are also given for the 52–200 nt candidates and the comparison exons.
- None of the 14 is an annotation error, so leaving them out can only raise both shares. The analysis was chosen after seeing the results. It does not replace the primary analysis and is not used as evidence for a difference between plants and animals.

**2026-12-23, after the results were seen (found while studying how the annotations were made).** The community annotations of *Juglans* and *Daucus* used earlier RefSeq models as input (doi:10.1093/gigascience/giaa050, doi:10.1038/s41477-023-01526-6). The statement that the two annotations are independent was corrected in the paper.

- Both species stay, and the primary analysis is unchanged. Post hoc sensitivity analyses were added. Without both species: 23.8 points (−0.7 to 44.5), p = 0.087. Only the 17 species without signs of RefSeq input: 22.0 (−5.8 to 45.3), p = 0.159. Without *Juglans* only: 3.1 to 48.5, p = 0.063. Without *Daucus* only: −2.6 to 43.3, p = 0.125.
- The comparison with four features of how the annotations were made is exploratory and not corrected for multiple testing. No relation with the share of errors was confirmed.
- None of these replaces the primary analysis.

**2026-12-23, after the results were seen (requested).** The effect of the skipped exons on the protein models was added as a post hoc exploratory analysis. The primary analysis is unchanged.

- We then learned that 84–92% of the candidates have a length that is a multiple of 3 (44–46% of the short exons that both annotations have). We regard this as a bias of the candidate definition, which requires an intron that joins the two neighbours directly, and state it as a limitation. The definition and the shares are unchanged.
- The definition of an effect on a protein domain was corrected after the first result, so values under both definitions are given.

**2026-12-23, after reading the full text of the *Raphanus* paper.** *Raphanus* was confirmed not to use RefSeq as input, so the group of 17 species above became 18. The result moved from 22.0 points (−5.8 to 45.3), p = 0.159, to 28.4 points (2.1 to 51.4), p = 0.078. One species moves it a lot, so both values are given. It is not used as evidence for a difference; the primary analysis is unchanged.

**2026-12-23, after the results were seen (comments from a check by readers).** Two post hoc checks were added. The primary analysis, candidates and rules for the classes are unchanged.

- *Background correction:* the share of exons that RefSeq also skips but that were always included in our runs (plants 343/1,272, animals 525/5,436) is taken as background. (observed − background) / (share of shared exons always included − background), after Rogan and Gladen 1978. Plants 76% to 69%, animals 47% to 43%.
- *Two extremes for the unclassified candidates:* none is an error, 109/240 vs 352/918, odds ratio 1.17 (0.50–2.78); all are errors, 205/240 vs 528/918, odds ratio 3.69 (1.25–10.92). The second interval excludes 1, but the assumption is unrealistic, so it is not used as evidence for a difference.
- Two class names were changed, not the rules: Undetermined is now "Too few reads" and No RNA is "No junction reads".

**2026-12-23, after the results were seen (from the literature).** Two cases were added that place the two kingdoms at opposite extremes (Gamble and Hollis 2005). All errors in animals only: 109/240 vs 528/918, odds ratio 0.46 (0.19–1.12). All errors in plants only: 205/240 vs 352/918, odds ratio 9.72 (3.46–27.32). The assumptions are unrealistic and not evidence for a difference. The primary analysis is unchanged.

**2026-12-24, after the results were seen (requested).** Results of checking the classes with long-read RNA and with proteins of related species were added. The primary analysis, candidates and classes are unchanged.

- 54 of 61 errors and 2 of 24 alternative exons were also always included in long reads. Only 61 of 461 errors (13%) could be checked, and 27 of them are from *Cricetulus* cell lines. In proteins, 294 of 338 errors and 88 of 267 alternative exons occur in at least half of the related species.
- The paper states that the runs listed at the start were all counted to the end after an interim result of 28 runs had been seen, and that one criterion was corrected on the basis of control exons only.
- Most skipping that RefSeq records does exist (204/242). The 61 exons cannot show whether the size of the background correction is right. This is not used as evidence for a difference between plants and animals.

**2026-12-24, after the results were seen (requested).** The candidates of *Zingiber* were counted again within one set of chromosomes. The primary analysis and the *Zingiber* values in it (14/16) are unchanged.

- Set A 77/83 (92.8%, 85.1–96.6), set B 71/73 (97.3%, 90.5–99.2). By the criterion set beforehand (set A within 64.0–96.5%) the value is judged unchanged. The two sets are not added together and are not independent confirmations.
- With only *Zingiber* replaced in the primary model, p = 0.068 (A) and 0.062 (B). We knew beforehand that the share of *Zingiber* is high, so this is not evidence for a difference between plants and animals.

**2026-12-24, after the results were seen (requested).** 119 new RNA-seq runs were added for the 272 unclassified candidates. The primary analysis (109/144 vs 352/742, p = 0.087) and the two extremes are unchanged.

- With all 1,158 classified again: plants 128/168 (76.2%), animals 360/781 (46.1%); 209 remain unclassified. The extremes are 53.3–83.3% in plants and 39.2–54.1% in animals.
- The primary model gives an odds ratio of 3.17 (0.98–10.28) and a difference of 27.0 points (3.2–47.2). The two intervals lead to different conclusions, and the runs are not a random sample, so this is not evidence for a difference.
- 42 of the 45 newly classified errors have only one or two informative runs. For 51 of the remaining candidates, "fewer reads than expected" is an exploration made after seeing the result.

**2026-12-24, after the results were seen (after a review comment).** The rules of the analysis with 119 added runs said that no *p* value would be given. Because reviewers will ask, they are noted under the supplementary table: all classified again p = 0.054; only the unclassified ones filled in p = 0.070 (computed from the saved odds ratios and intervals with a *t* distribution with 9 degrees of freedom). They do not replace the primary p = 0.087. The share of candidates still unclassified (plants 72/240, animals 137/918) is also given in the text.

**2026-12-24, after the results were seen (requested).** The RNA check of the 1,267 exons of 51 nt or less proposed by MEXverify was added. The primary analysis (p = 0.087) and its denominator are unchanged.

- 131 lie inside a RefSeq intron and are absent from RefSeq. Of the 111 that could be tested, 64 were supported (58%, 48–66); without *Cricetulus*, 25 of 64 (39%). Proposals with the same coding exon in RefSeq: 551/638 (86%).
- In the paper, "an exon with the same coordinates" became "a coding exon with the same coordinates", and "not tested with RNA" was replaced by the new result. This is not used to compare plants and animals.

**2026-12-24, after the results were seen (found while testing MEXverify).** 13 of the 2,975 candidates of 51 nt or less, all animal, are separated from the neighbouring exon in RefSeq by a gap of only 1–2 nt, which is not a real intron. Eight are in the sample: seven are unclassified, and one (*Pomacea* LOC112566838, 33 nt, cs1384) was counted as an annotation error. The primary analysis stays as fixed, and the paper states this as a limitation. Without that exon, animals change from 352/742 to 351/741, both 47.4%. The primary model was not run again.

**2026-12-24, after the results were seen (numbering only).** The supplementary tables were renumbered in order of first mention, and two supplementary figures were swapped. No analysis changed.

**2026-12-24, after the results were seen (requested).** The RNA check of 22,793 exons of 51 nt or less that are missing or altered in other ways was added. The primary analysis (109/144 vs 352/742, p = 0.087) and its denominator are unchanged, and plants and animals are not tested against each other.

- 13,510 differ in structure. Of 3,034 sampled, 1,687 were classified. Only the RefSeq form: exons skipped together with changes of their neighbours, plants 174/208 and animals 375/533; exons replaced by an exon with other ends, plants 213/348 and animals 382/598, or 261/313 and 459/548 without the reads that run on across the boundary.

One more post hoc analysis, of short exons that only the community annotation has, was done on 2026-12-24 under its own rules, which were fixed before its reads were counted. Its data are in `../data/community_only/`.

---

# Appendix A. Rules for the candidates

Translation. Fixed on 23 December 2026, before the candidates of the 24 species were listed. For *Glycine*, *Prunus*, *Sorghum* and *Struthio* we had already seen the number of candidates in an earlier comparison of annotations.

1. **Candidates of the primary analysis (as in the pilot):** internal coding exons of 51 nt or less that no RefSeq transcript ever skips, that have no exon with the same coordinates in the community models, and whose two neighbouring exons are joined directly by an intron of a community model. *(See addition 4: the calculation compares coding sequences.)*
2. **Only countable ones:** three 32-nt junction sequences (L, R, S) can be made, and none matches another gene or another place in the genome with at most one mismatch.
3. **Sampling:** one per gene, at most 100 per species at random (seed 20261223); all if there are fewer.
4. **Extension:** up to 100 candidates of 52–200 nt per species by the same definition, never mixed with the primary analysis.
5. **Comparison exons:** up to 1,000 exons per species that both annotations have, in each of the two length classes, and up to 500 each that RefSeq also skips. They were asked for by the tissue part and also serve to check the method.
6. **MEXverify 1.1.0rc1** (a pre-release of 2.0.0) with the community annotations, run separately on the 12 plants and the 12 animals: `--all-genes --max-exon 200 --max-len-diff 0.2 --aligner numba --min-species 3`. Three species is the default used in paper 2; the result with five is reported as a sensitivity analysis. These proposals are supporting evidence and never enter the denominator of the primary analysis.
7. Counting of RNA reads starts only after the statistics plan is fixed.

**Addition 1 (2026-12-23, before any RNA was counted).** The statistics plan was fixed and counting began; rules 1–7 are unchanged. All reads of every run are counted; the pilot had read at most 40 million pairs in plants. The 32-nt sequences may differ by one letter, and the two reads of a pair count once, as in the pilot. In *Zingiber*, *Papaver*, *Raphanus* and *Vitis*, candidates of 51 nt or less that were excluded for matching another gene or place are also counted (ids starting with x), for exploration only. MEXverify stopped once with `--jobs 2` and was run again with `--jobs 1`; the other options are unchanged, and `--jobs` 1 and 4 gave the same result in 7 plants.

**Addition 2 (2026-12-23 06:16 UTC, 11 of 240 runs counted, no class or PSI seen).** One supplementary item was set: in the calculation that allows matches, the 36 excluded *Papaver* candidates of 15 nt or less are reported on their own line, as the number of annotation errors among classified exons with the Wilson 95% interval, beside the excluded *Papaver* candidates of 16–51 nt and the 30 remaining candidates. Reads of the copies mix, so this is for reference only and, whatever the result, does not change the primary analysis or the conclusions.

**Addition 3 (2026-12-23 09:11 UTC): the condition for adding plant species.** After all 120 plant runs had been counted, only the number of classifiable candidates was counted. The numbers of errors, alternative and low-inclusion exons were not looked at, and animals were still being counted (1 of 120). Classifiable: **144** of 240 (condition: at least 100). Species with at least 5: **10** (condition: at least 8). **Decision: no species is added.** By species: *Daucus* 41, *Sorghum* 17, *Zingiber* 16, *Papaver* 16, *Raphanus* 14, *Amborella* 11, *Cucumis* 6, *Prunus* 6, *Vitis* 6, *Lactuca* 5, *Glycine* 4, *Juglans* 2.

**Addition 4 (2026-12-23 12:37 UTC, after the results): wording of rule 1.** The code compares skipping in RefSeq only between coding sequences, so rule 1 should read "that no RefSeq **coding sequence** ever skips". Exons skipped by other RefSeq transcripts, such as non-coding ones: 28 of the 2,975 candidates of 51 nt or less (15 sampled, 14 classified), 39 of the 10,919 candidates of 52–200 nt (18 sampled, 17 classified) and 111 of the 40,444 exons that both annotations have. The primary analysis and the list of candidates stay as they are, the wording is corrected, and the result without these exons is a post hoc sensitivity analysis.

# Appendix B. Sensitivity analysis with equal numbers of organs

Summary of the rules, which were also fixed on 23 December 2026 before any RNA read of the 24 species was counted. Code: `../code/organ_matched.py` and `../code/organ_matched_model.R`.

- **Question:** with few organs, an exon can more easily reach "PSI of at least 0.9 in every informative run" by chance. Does the difference remain when every species has the same number of organs and runs?
- **M1 (main version):** 4 organs per species and one run per organ. Four is the number available in the species with the fewest. Instead of random draws, the average over every possible combination is computed exactly.
- **M2:** without `embryo/larva`, 3 organs with one run each. **M3:** exactly 3 organs that are informative for the exon, one informative run each.
- The two `gonad` runs of *Caretta* are left out, because their sex is not given and they could duplicate testis or ovary.
- **Model:** that of the primary analysis, with fractional counts. `glmer` rounds fractional counts, so the same likelihood is written out in `organ_matched_model.R`; intervals come from the delta method. The number of combinations is never used as a sample size.
- **Reported:** the difference, its interval, the *p* value, the shares by species, the spread over combinations, read depth, and the ratio of the M1 difference to the primary difference with a species bootstrap interval. Verdicts such as "retained" were to be used only if the primary difference was significant. It was not, so only the difference and its interval are reported, and this analysis cannot overturn the primary result.
