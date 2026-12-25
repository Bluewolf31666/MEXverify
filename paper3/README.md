# Data and code of the study of short exons in 24 species

This folder belongs to the paper that compares RefSeq with a second, community-made annotation of the same genome in 12 plants and 12 animals, and uses public RNA-seq to tell which short exons (51 nt or less) that the community models skip are annotation errors. It holds the statistics plan, the lists of candidates, the RNA junction counts, the results for every exon, and the code and tables of all figures.

MEXverify itself does not need this folder, and `pip install` leaves it out. It is about 27 MB.

| Folder | Holds |
|---|---|
| [`plan/`](plan) | The statistics plan as fixed before counting, its English translation with the full change log, the primary model and the simulations |
| [`data/`](data) | Candidates, junction counts and results of the main analysis and of the added analyses |
| [`code/`](code) | From the genomes to the candidates, and from the counts to the primary result |
| [`figures/`](figures) | Code and tables that draw every figure, with its own README |

## Reproducing the results

**All figures** (Python 3.12 or later, about half a minute):

```
cd paper3/figures
pip install -r requirements.txt
python make_all.py
```

**Primary result from the junction counts** (Python with numpy and pandas, R with lme4, about one minute), from the folder `paper3`:

```
python code/run_main_analysis.py
```

It classifies all 68,240 exons again from their counts, compares every class with the published table and fits the primary model. Expected: 109 of 144 classified candidates in plants and 352 of 742 in animals are annotation errors, odds ratio 2.99, p = 0.087, difference 25.4 percentage points. The paper used R 4.5.3 and lme4 2.0.6, with a bootstrap interval of −1.1 to 47.6 (`data/main/primary_model_output.txt`). With R 4.3.3 and lme4 1.1-35.1 everything but this interval was the same to at least five digits; the interval, which rests on random draws, was −1.9 to 48.1.

**Sensitivity analyses** (R; many bootstraps, about 15 minutes on 4 cores):

```
Rscript code/sensitivity.R data/main/sensitivity_inputs plan/lineages.csv OUTPUT_FOLDER
```

**Candidates from the genomes.** `code/select_candidates.py` lists the candidates and their junction windows for one species from the NCBI files named in `data/main/ncbi_files.csv`; `code/count_junctions.c` (`gcc -O3 -o count_junctions code/count_junctions.c`) counts the windows in reads:

```
fastq-dump --split-spot --skip-technical --fasta 0 -Z RUN | ./count_junctions WINDOWS.tsv r > RUN.tsv
```

`WINDOWS.tsv` has two columns without a header, `id|junction` and the 32-nt sequence, as `select_candidates.py` writes it. Reads and genomes are not included; the runs are listed in `data/main/rna_runs.csv`.

## Words and columns used in many tables

- **L, R, S**: read pairs (fragments) that contain the 32-nt sequence of the upstream inclusion junction, the downstream inclusion junction or the skipping junction, with at most one mismatch.
- **PSI** = 2·min(L, R) / (2·min(L, R) + S). A run is **informative** for an exon if the denominator is at least 10. `samples` is the number of informative runs, `min_psi` and `max_psi` are taken over them, `m` is the sum of min(L, R) and `tot` the sum of L, R and S over all runs. `pooled_psi` is computed from the sums.
- **class**: `error` = annotation error, PSI of at least 0.9 in every informative run; `low` = low inclusion, at most 0.1 in every one; `alternative` = the rest; `undetermined` = no informative run ("Too few reads" in the paper); `no_rna` = no junction read at all.
- **kind**: `candidate` = RefSeq has the exon and the community models skip it; `shared` = both annotations have it; `refseq_skips` = RefSeq also skips it; `excluded_overlap` = candidate whose sequence matches another gene or place, counted only for exploration.
- **sampled**: drawn for the analysis (at most 100 candidates per species, one per gene). The primary analysis uses the sampled candidates of length class `1-51`.
- `start`, `end`: exon on the RefSeq assembly, 1-based and inclusive. `up_end`, `down_start`: last base of the exon before and first base of the exon after it, in genome order. `lo`, `hi`: 95% interval (Wilson for shares).
- `id` is unique only within one species and one analysis folder.

Shares of annotation errors are shares **of the exons that RNA could classify**. They are not error rates of whole annotations. The primary difference between plants and animals is not significant (p = 0.087), and no other analysis here replaces it.

## Tables

### `data/main/`: main analysis

| File | Rows |
|---|---|
| `species.csv`, `annotation_dates.csv` | The 24 species, both assemblies, and when their annotations were made |
| `ncbi_files.csv` | Address, size and MD5 of every NCBI file used |
| `candidates_all.csv.gz` | All candidates up to 200 nt; `status` usable or excluded, with the `reason` |
| `candidate_counts_by_species.csv`, `tested_vs_excluded_by_species.csv` | Numbers of candidates, and how the excluded ones differ |
| `junction_windows.tsv.gz` | The 32-nt sequence of each junction |
| `rna_runs.csv`, `rna_runs_counted.csv` | The 240 RNA-seq runs, and the fragments counted in each |
| `junction_counts.tsv.gz` | L, R and S of every exon in every run |
| `classified_all_exons.csv.gz` | Class of every counted exon |
| `primary_candidates.csv`, `classified.csv` | The 1,158 sampled candidates, and the 886 that could be classified (input of the primary model) |
| `result_by_species.csv`, `result_by_length.csv`, `result_52_200nt_by_species.csv` | Numbers in each class |
| `primary_model_output.txt`, `sensitivity_models.csv`, `leave_one_out.csv`, `sensitivity_inputs/` | Output of the models and the input of the sensitivity analyses |
| `skipped_outside_coding_sequence.csv` | Counted exons that a RefSeq transcript skips outside the coding sequence |

### Other analyses

| Folder | Holds |
|---|---|
| `data/tissues/` | Tissue panel of eight species: runs, exons, junction counts (first 75 nt of each read) and the comparison of one tissue with several at equal reads |
| `data/organ_matched/` | Main analysis with equal numbers of organs |
| `data/added_rna/` | 119 more runs for the 272 unclassified candidates. `*_old` = the 240 runs, `*_new` = the added runs alone, `*_all` = all runs together, `class_fill` = old class, or the class from all runs if there was none. In `rna_runs.csv`, `use` and `reason` tell which runs were counted |
| `data/long_reads_and_proteins/` | Long reads: `I`, `S`, `U` = molecules that include the exon, skip it or cannot tell. Exons with fewer than 10 molecules are `too few`. Species marked `ref_only` (*Raphanus*, *Amborella*) are not in the totals of the paper, because their long reads were public before the annotations and are not independent evidence. The totals are, for example, 54 of 61 errors always included. Proteins: `p`, `a` = related species with and without the exon, `n` = related species that could be judged |
| `data/mexverify_calls/` | RNA check of the 1,267 exons of 51 nt or less that MEXverify proposed. `calls_annotation.csv.gz` has all, `calls_result.csv.gz` the ones that could be tested; `confirmed` = both inclusion junctions seen in at least three runs, with at least three reads each; shares are given among the `evaluable` ones, which have an informative run |
| `data/changed_in_other_ways/` | 22,793 RefSeq exons that the community models lack together with changes of the neighbours (`skipped`) or replace by an exon with other ends (`boundary`) |
| `data/community_only/` | The opposite case: short exons that only the community annotation has. Set `A` = a RefSeq intron skips just this exon, `B` = the neighbours differ too, `A_noncoding` = RefSeq has it only in another form, `decoy` = random AG–GT sites, `control_community_skips` = other community transcripts also skip it |
| `data/ginger_one_set/` | *Zingiber officinale* counted within one set of chromosomes (sets `A` and `B`, never added together) |
| `data/protein_effect/` | Effect of each skipped exon on the protein model |

All of these except the tissue panel and the organ-matched analysis were added after the main result was known (post hoc).

In `changed_in_other_ways` and `community_only` there are more junctions than L, R and S. `K` is a further intron that skips the exon. `P` and `Q` are the left and right ends of the community exon where they differ from RefSeq, and `cP` and `cQ` the sequence that runs on across the RefSeq boundary. `ref` and `alt` are the summed reads for the RefSeq form and for the other form.

## Sources and licence

All tables were computed by us from public data: NCBI RefSeq and GenBank annotations (`data/main/ncbi_files.csv`) and runs of the Sequence Read Archive (the `rna_runs.csv` and `long_read_runs.csv` files). Please also cite the original data sets if you use them. This folder is under the licence of the repository. Two of the species, *Glycine max* and *Vitis vinifera*, were also used in our earlier papers.
