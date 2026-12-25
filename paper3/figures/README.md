# Code and tables for the figures

This folder draws all figures of our study of short exons (51 nt or less) that RefSeq has and a second annotation of the same genome skips, in 12 plants and 12 animals. It takes about half a minute and needs no other folder and no internet connection.

```
pip install -r requirements.txt
python make_all.py                 # all figures, PNG and PDF, in output/
python make_all.py fig2 figS5      # only some
python make_all.py --out DIR       # another output folder
```

Tested with the versions in `requirements.txt` on Python 3.13 under Linux; these versions need Python 3.12 or later. Figures are 174 mm wide with no text below 8 pt (`WIDTH_MM` and `MIN_PT` in `style.py`). Text is drawn in Arial if it is installed, otherwise in Liberation Sans, Helvetica or DejaVu Sans, so letters can differ slightly from the published figures.

The scripts only draw. The tables in `data/` hold results that were computed before, as described in the Methods of the paper. No model is fitted here; two scripts compute simple intervals from counts (Wilson intervals in Figs 5, S4 and S5, and a species bootstrap for the first type in Fig. S5d).

## Figures

| Figure | Script | Shows | Tables in `data/` |
|---|---|---|---|
| Fig. 1 | `fig1_workflow.py` | Definition, counting and classes of candidates | `main/candidate_counts_by_species.csv` |
| Fig. 2 | `fig2_species_candidates.py` | The 24 species and their candidates | `main/candidate_counts_by_species.csv`, `main/stats-plan/lineages.csv`, `variant-exons/figure_table_by_species.csv` |
| Fig. 3 | `fig3_classes_by_species.py` | RNA classes in each species | `main/result_by_species.csv`, `main/stats-plan/lineages.csv` |
| Fig. 4 | `fig4_species_ranked.py` | Species ranked, and the model difference | `main/result_by_species.csv`, `main/model_output/*.txt` |
| Fig. 5 | `fig5_exon_intron_length.py` | Exon length, intron length, years between annotations | `main/primary_candidates_all_classes.csv.gz`, `main/result_by_species.csv`, `main/result_by_length.csv`, `main/annotation_dates_checked.csv` |
| Fig. 6 | `fig6_tissues.py` | One tissue or several at equal sequencing depth | `tissue/results/equal_reads.csv`, `brain_excluded_and_split.csv`, `depth_intervals.csv` |
| Fig. 7 | `fig7_cases.py` | Eight exons, run by run | `main/fig7_junction_counts.csv`, `main/fig7_exons.csv`, `main/fig7_runs.csv` |
| Fig. 8 | `fig8_proposals_rna.py` | RNA support for the exons that MEXverify proposes | `mexverify-rna/*` |
| Fig. S1 | `figS1_sensitivity.py` | Sensitivity analyses | `main/sensitivity_r453/*.csv`, `main/stats-plan/lineages.csv`, `organ-matched/result24/result24.model.csv`, `validation/effect_of_refseq_skip_definition.csv` |
| Fig. S2 | `figS2_fly_datasets.py` | The fly result in three data sets | `tissue/results/fly_datasets_supplement.csv` |
| Fig. S3 | `figS3_tissue_conditions.py` | The tissue result under other conditions | `tissue/results/equal_reads.csv`, `brain_excluded_and_split.csv` |
| Fig. S4 | `figS4_protein_effect.py` | Effect of skipped exons on the protein models | `protein-impact/*` |
| Fig. S5 | `figS5_other_shapes_rna.py` | Short exons skipped or changed in other ways | `variant-exons/*` |

`style.py` holds the colours, fonts and marker shapes shared by all figures. To add a figure, put `figN_name.py` here and its tables in `data/`; `make_all.py` finds it.

## Reading the numbers

- Shares of annotation errors are shares **of the candidates that RNA could classify**. They are not error rates of whole annotations.
- PSI = 2·min(L, R) / (2·min(L, R) + S), where L, R and S are the reads on the upstream, downstream and skipping junction. A run is informative if the denominator is at least 10.
- In the class columns, `error` is an annotation error (PSI of at least 0.9 in every informative run), `alternative` putative alternative splicing and `low` low inclusion (PSI of at most 0.1 in every informative run). `undetermined` is "Too few reads" and `no_rna` is "No junction reads" in the figures.
- The primary difference between plants and animals is not significant (p = 0.087). The other rows of Figs 4b and S1 are sensitivity analyses and do not replace it.
- Fig. 8, Fig. S4, Fig. S5 and the last group of Fig. S1a are post hoc.
- *Glycine max* and *Vitis vinifera* were also used in our earlier papers.
- The runs in Fig. 1d are made-up examples.
- The Fig. 7 tables hold only the rows of the eight exons shown, and `protein_effect_per_exon.csv.gz` only the columns that Fig. S4 uses.

## Tree in Fig. 2

Branching order only, without branch lengths, after the NCBI Taxonomy (December 2026) with two changes: *Vitis* is placed outside the other rosids (Zuntini et al. 2024, doi:10.1038/s41586-024-07324-0) and *Papaver* as sister to the other eudicots (Xu et al. 2022, doi:10.1111/tpj.15788). The order among *Glycine*, *Prunus*, *Cucumis* and *Juglans* is left open.
