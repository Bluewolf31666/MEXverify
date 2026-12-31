<p align="center">
  <img src="docs/assets/mexverify-banner.svg" alt="MEXverify: Find and verify missing microexons" width="720" />
</p>

<h1 align="center">MEXverify</h1>

<p align="center">
  Genome-level detection of missing short exons in gene annotations, for gene families or all genes of plants and animals.
</p>

<p align="center">
  <img alt="License: AGPL-3.0" src="https://img.shields.io/badge/license-AGPL--3.0-blue.svg">
  <img alt="Python ≥3.9" src="https://img.shields.io/badge/python-%E2%89%A53.9-3776AB.svg?logo=python&amp;logoColor=white">
  <img alt="Python deps: none" src="https://img.shields.io/badge/python%20deps-none-success.svg">
  <img alt="Version 2.2.0" src="https://img.shields.io/badge/version-2.2.0-blue.svg">
  <a href="https://doi.org/10.5281/zenodo.25828060"><img alt="DOI: 10.5281/zenodo.25828060 (v2.2.0)" src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25828060-1682D4.svg"></a>
  <a href="https://doi.org/10.5281/zenodo.25791082"><img alt="DOI: 10.5281/zenodo.25791082 (v2.1.0)" src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25791082-1682D4.svg"></a>
  <a href="https://github.com/Bluewolf31666/MEXverify/actions/workflows/tests.yml"><img alt="Tests" src="https://github.com/Bluewolf31666/MEXverify/actions/workflows/tests.yml/badge.svg"></a>
  <a href="https://colab.research.google.com/github/Bluewolf31666/MEXverify/blob/main/colab/mexverify_2.2_colab.ipynb"><img alt="Open MEXverify 2.2 in Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
  <a href="https://colab.research.google.com/github/Bluewolf31666/MEXverify/blob/main/colab/mexverify_2.1_colab.ipynb"><img alt="Open MEXverify 2.1 in Colab" src="https://img.shields.io/badge/Colab-2.1-F9AB00.svg?logo=googlecolab&amp;logoColor=white"></a>
</p>

<p align="center">
  <a href="#overview">Overview</a> · <a href="#how-it-works">How it works</a> · <a href="#installation">Installation</a> · <a href="#quick-start">Quick start</a> · <a href="#outputs">Outputs</a> · <a href="#performance">Performance</a> · <a href="#citation">Citation</a>
</p>

---

> **📄 Looking for Paper 2 (MEXverify v2.0.0)?** This branch shows **MEXverify 2.2.0** (archived on Zenodo: [`10.5281/zenodo.25828060`](https://doi.org/10.5281/zenodo.25828060) · [record 25828060](https://zenodo.org/records/25828060); v2.1.0: [`10.5281/zenodo.25791082`](https://doi.org/10.5281/zenodo.25791082) · [record 25791082](https://zenodo.org/records/25791082); all versions: [concept DOI `10.5281/zenodo.25525111`](https://doi.org/10.5281/zenodo.25525111)).
> The exact code, figures and workflow schematic of the MEXverify preprint (Paper 2) are preserved at tag [`v2.0.0`](https://github.com/Bluewolf31666/MEXverify/tree/v2.0.0) — [v2.0.0 README](https://github.com/Bluewolf31666/MEXverify/blob/v2.0.0/README.md) · [v2.0.0 workflow schematic](https://github.com/Bluewolf31666/MEXverify/blob/v2.0.0/docs/mexverify_workflow.png) — and archived on Zenodo: [`10.5281/zenodo.25619144`](https://doi.org/10.5281/zenodo.25619144).
> With the default settings, 2.1.0 `discover` gives the same calls and repaired models as 2.0.0; new in 2.1.0 are `grade-alignments`, support grades, `cannot_judge.tsv` and `--relaxed`. 2.2.0 again gives the same calls and repaired models by default; new are `suggest-species`, `below_identity_limit.tsv`, `--next-partners` and `--min-local-identity`.

> **Looking for the 1.0.x version used in the nine-species plant TF study?**
> This branch shows **MEXverify 2.2.0** (plants and animals, all genes).
> The original 1.0.x code, README and workflow diagram remain permanently available at tag [`v1.0.0`](https://github.com/Bluewolf31666/MEXverify/tree/v1.0.0) ([README](https://github.com/Bluewolf31666/MEXverify/blob/v1.0.0/README.md) · Zenodo [`10.5281/zenodo.25525112`](https://doi.org/10.5281/zenodo.25525112)) and the final 1.0.x patch [`v1.0.2`](https://github.com/Bluewolf31666/MEXverify/tree/v1.0.2) ([README](https://github.com/Bluewolf31666/MEXverify/blob/v1.0.2/README.md) · Zenodo [`10.5281/zenodo.25550441`](https://doi.org/10.5281/zenodo.25550441)).
> In 2.x, use `--splice off --search pooled` to reproduce 1.0.2 results.

## Overview

MEXverify finds short coding exons (≤ 51 nt by default) that are missing from gene models, in chosen gene families or
in all genes, in plants and animals. `discover` compares gene models across species, identifies short exons conserved
among them, and checks the genome of every model that lacks one for an in-frame, splice-site-flanked copy of the exon.
`pairs` compares two annotations of the same genome. The calls are proposals to check, for example with RNA.

### What's new in 2.2.0

Released 2026-12-31. **With the default settings, `discover` gives the same calls, the same repaired models and the same tables as 2.1.0.** One file is new, `below_identity_limit.tsv`; there are no new dependencies, and nothing is downloaded.

| Addition | What it does |
|---|---|
| `below_identity_limit.tsv` | Lists the gene models that `discover` leaves out because less than 55% of the residues around the expected exon agree with the partner. Until now they were dropped without a record. The column `genome_check` says whether the genome holds the exon, but makes no call |
| `discover --next-partners` | When the best-scoring partner does not show the gap or is below the limit, tries the partners in the other species in the order of their scores. Off by default |
| `discover --min-local-identity` | The limit as an option. The default stays 0.55; no other value is validated |
| `mexverify suggest-species` | Lists the nearest species with a RefSeq annotation, and beside them species at least as near that have a GenBank annotation only. Reads NCBI files that you downloaded |

Evidence, figures and the limits of the tests: [docs/release-notes-2.2.0.md](docs/release-notes-2.2.0.md) · [GitHub Release v2.2.0](https://github.com/Bluewolf31666/MEXverify/releases/tag/v2.2.0).

### Key benchmark results

Measured with 1.0.x in the nine-species plant transcription-factor study. For 2.0 see [all genes](#all-genes-new-in-20).

| Metric | Result |
|---|---|
| Plant panel | 9 species (moss to maize; pepper 3.1 Gb, maize 2.2 Gb) |
| Genome-confirmed missing exons | 34 across 5 TF families |
| *In silico* deletion benchmark | 253 / 322 recovered (79%), no new calls on untouched genes |
| Negative control (*WRKY*) | 0 calls |
| Runtime & memory (4 CPU cores, no GPU) | 125 s · 1.1 GB peak memory per process |

## How it works

<p align="center">
  <img src="docs/mexverify_workflow_2.2.png" alt="MEXverify 2.2 workflow. suggest-species: optional, lists the nearest annotated species from NCBI files that you downloaded. discover: group the genes (--hmm or --all-genes), find conserved short exons (--relaxed widens to at least 2 species), find gene models that lack one (at least 55% identity around the expected exon; --next-partners also tries the next-best species, --min-local-identity sets another limit), look for the exon in the genome (--max-len-diff for exons of 31 nt or more); outputs missing.tsv with support_grade, cannot_judge.tsv, below_identity_limit.tsv and repaired models. pairs: table of skipped exons for two annotations of one assembly, with optional evidence columns (--protein-effect, --relatives) and junction lists (--star-junctions, --hisat2-junctions, --bed-junctions). rna: splice-junction reads give one class per call. grade-alignments: grades short exons missing from your annotation from your miniprot or Spaln alignments (strong, weak, single, cannot_judge). locus is a separate command." width="720">
</p>

**MEXverify 2.2.** Solid lines: default. Dashed lines: optional, off by default. Blue: commands and their steps. Green: optional columns that change no verdict. Orange: files made from the exons found (repaired models, junction lists). New in 2.2: `suggest-species`, `below_identity_limit.tsv`, `--next-partners` and `--min-local-identity`. Earlier figures: [MEXverify 2.1](docs/mexverify_workflow_2.1.jpg) and [MEXverify 2.0 (Paper 2)](docs/mexverify_workflow.png); the 2.0 figure remains permanently pinned at tag [`v2.0.0`](https://github.com/Bluewolf31666/MEXverify/blob/v2.0.0/docs/mexverify_workflow.png).

- **`suggest-species`** is optional and comes before `discover`. It lists the nearest species that have an annotation, from NCBI files that you downloaded. You choose the species and download their genomes yourself (see [suggesting species](#suggesting-species-to-compare-with-new-in-22)).
- **`discover`** (1) groups the genes, either with profile HMMs (`--hmm`, hmmsearch) or for every gene from reciprocal best DIAMOND hits between species (`--all-genes`); one of the two must be given. (2) It keeps internal coding exons of up to 51 nt (`--max-exon`) that have the same length and a similar peptide in at least 3 species (`--min-species`). (3) It aligns each gene model without the exon to its best match in another species that has it, and looks for a gap where the exon should be. At least 55% of the residues around that place must be identical; gene models under this limit are listed in `below_identity_limit.tsv` with the result of the genome search, but they are not called (see [the identity limit](#the-identity-limit-and-further-partners-new-in-22)). (4) It searches the intron at that place for a copy of the exon between AG and GT that keeps the reading frame, has no stop codon and encodes a similar peptide. A splice-site score learned from each species' own annotation labels exons of up to 15 nt `high` or `low` confidence (`unscored` when no score can be made). For exons of at least 31 nt, `--max-len-diff` also searches for copies whose length differs by whole codons.
- **`missing.tsv`** has one verdict for each gene model and exon. Only `missing_exon_in_genome` calls go into the repaired models, get the optional columns and are checked by `rna`. Of two overlapping calls in one transcript, only the better one is inserted.
- **`pairs`** compares two annotations of the same assembly, for example RefSeq and the one the genome authors submitted, and lists the short exons of the first that the second splices over. With `--genome` it adds splice-site scores.
- **Optional evidence** adds columns to both tables and changes no call; `pairs` then needs `--genome`. `--protein-effect`: does the protein lose only the residues of the exon, or does the reading frame change, and how many residues are affected? `--relatives`: do proteins of related species, which you supply, have the exon? This is supporting information only.
- **Junction lists** (`--star-junctions`, `--hisat2-junctions`, `--bed-junctions`) are extra files with the introns on both sides of each proposed exon: the `missing_exon_in_genome` calls of `discover` and the exons listed by `pairs`. You give them to an RNA-seq aligner; MEXverify does not run it. The resulting alignments can then be used in `rna`. No table or call changes (see [junction lists](#junction-lists-for-rna-seq-aligners-new-in-20)).
- **`rna`** is a further, optional command. It reads `missing.tsv` and splice-junction files that you already have (BAM, STAR `SJ.out.tab` or a 4-column TSV) and gives each call one class. A sample counts when it has at least 10 informative reads.
- **`locus`** is a separate command, not part of the steps above. It checks AP2/ERF genes locus by locus with the rules of Choi (2026) and needs the pipeline of that study (ap2-annotation-check).

The figure above describes 2.2. The nine-species plant study used 1.0.x, whose figure is in the 1.0.2 release.

## Modes

| Mode | What it does |
|---|---|
| `mexverify discover` | Finds short coding exons conserved across species in a gene family (`--hmm`) or in all genes (`--all-genes`), lists members whose models lack them, and looks in the genome for the missing exon. |
| `mexverify pairs` | Compares two annotations of the same genome assembly and lists the short coding exons of one that the other splices over (see [pairs](#pairs-mode)). |
| `mexverify grade-alignments` | Reads miniprot or Spaln alignments that you made yourself and grades the missing short exons in them by the number of relatives that support them (see [grading alignments](#grading-your-own-protein-alignments-new-in-21)). |
| `mexverify suggest-species` | Before `discover`: lists the nearest annotated species of your target from NCBI files that you downloaded (see [suggesting species](#suggesting-species-to-compare-with-new-in-22)). |
| `mexverify rna` | Optional: splice-junction reads at the calls of discover (see [RNA-seq](#optional-rna-seq-junction-evidence)). |
| `mexverify locus` | Per-locus check, independent of discover: calls each locus (annotation error / real degeneration / undetermined / consistent) with the AP2 ruleset (Choi 2026), written to `all_calls.tsv`. Needs the pipeline v2 engine (see [locus](#locus-mode)). |

## Installation

With pip from [PyPI](https://pypi.org/project/mexverify/), which installs MEXverify only (HMMER and DIAMOND must be installed separately). Version 2.2.0 (PyPI carries 2.1.0 until the 2.2.0 upload; 2.2.0 is on GitHub at tag `v2.2.0`):

```bash
pip install mexverify
# or, to upgrade an older install to 2.2.0
pip install --upgrade mexverify
# or 2.2.0 straight from the v2.2.0 tag
pip install "git+https://github.com/Bluewolf31666/MEXverify.git@v2.2.0"
```

The conda/mamba package is not yet available: the Bioconda recipe is pending ([bioconda-recipes PR #74051](https://github.com/bioconda/bioconda-recipes/pull/74051)).

The profile HMMs (`presets/`), the example data (`example/`) and the helper scripts named below are in this repository. To get everything from source:

```bash
git clone https://github.com/Bluewolf31666/MEXverify.git
cd MEXverify
pip install .
```

External tools (must be on `PATH`):

| Tool | Version used for the reference results |
|---|---|
| [HMMER](http://hmmer.org/) (`hmmsearch`) | 3.4 |
| [DIAMOND](https://github.com/bbuchfink/diamond) | 2.2.9 |

```bash
# for example with conda/mamba
mamba install -c conda-forge -c bioconda hmmer=3.4 diamond=2.2.9
```

MEXverify itself has **no Python package dependencies**.

Tested on Linux (Ubuntu 24.04 cloud VM, Python 3.13) and Google Colab (Ubuntu 24.04, Python 3.13). GitHub Actions runs the unit tests on Ubuntu 22.04
(Python 3.9 and 3.12) and the bundled example on `ubuntu-latest` (Python 3.12).

## Quick start

1. Write a `samples.tsv` (tab-separated; paths may be relative to the TSV). Annotations must be GFF3 (GTF is not
   supported; convert it first, e.g. with gffread or AGAT):

   ```tsv
   species	genome	gff
   Sl	genomes/tomato.fa.gz	annotation/tomato.gff3.gz
   At	genomes/arabidopsis.fa.gz	annotation/arabidopsis.gff3.gz
   Os	genomes/rice.fa	annotation/rice.gff3
   ```

2. Run discover with a family HMM set (the plant TF set ships in `presets/`):

   ```bash
   mexverify discover \
       --samples samples.tsv \
       --hmm presets/TF_PlantTFDB_noaux.hmm \
       --out results/ \
       --cpu 4
   ```

### Example data

A small bundled example (5 species, gene-region slices, about 150 KB; discover takes under 1 s on 2 vCPUs):

```bash
mexverify discover --samples example/samples.tsv --hmm presets/TF_PlantTFDB_noaux.hmm --out example_out --cpu 2
bash example/check.sh example_out
```

See [`example/README.md`](example/README.md) for the expected calls.

### Google Colab

There is one notebook for each version. Each installs its tools with micromamba (no conda installation needed) and runs on
the bundled example or on inputs from Google Drive.

| Version | Notebook | Modes |
|---|---|---|
| 2.2.0 | [`mexverify_2.2_colab.ipynb`](https://colab.research.google.com/github/Bluewolf31666/MEXverify/blob/main/colab/mexverify_2.2_colab.ipynb) | `discover`, `pairs`, `grade` (miniprot, then `grade-alignments`), `suggest` (`suggest-species`; downloads the NCBI files for you) |
| 2.1.0 | [`mexverify_2.1_colab.ipynb`](https://colab.research.google.com/github/Bluewolf31666/MEXverify/blob/main/colab/mexverify_2.1_colab.ipynb) | `discover`, `pairs`, `grade` |
| 2.0.0 | [`mexverify_2.0_colab.ipynb`](https://colab.research.google.com/github/Bluewolf31666/MEXverify/blob/main/colab/mexverify_2.0_colab.ipynb) | `discover`, `pairs` |

`discover` runs all genes or gene families, with junction lists if you want them. Runs of all genes of many species are
better done on your own computer or a server: a free runtime has 2 cores and can disconnect.

[`colab/mexverify_discover_colab.ipynb`](colab/mexverify_discover_colab.ipynb) stays on version 1.0.2, the version line
of the nine-species plant study.

## Outputs

| File | Content |
|---|---|
| `exons.tsv` | All short internal coding exons of family members |
| `clusters.tsv` | Exons conserved in ≥ `--min-species` species (`MX001`, `MX002`, ...) with consensus peptide |
| `missing.tsv` | Family members lacking a conserved exon, with partner, junction and genome-check verdict |
| `cannot_judge.tsv` | Transcripts with orthologues in too few species and no row in `missing.tsv`. See [support grades](#support-grades-and-exons-that-cannot-be-judged-new-in-21) |
| `below_identity_limit.tsv` | Gene models that `discover` left out because they are too different from the partner around the exon. See [the identity limit](#the-identity-limit-and-further-partners-new-in-22) |
| `repaired.tsv` | One row per model with a `missing_exon_in_genome` call: repaired ID, inserted exon(s), old and new protein length, status (`ok`, `frame_shift`, `internal_stop`, `not_inserted`) |
| `repaired.faa`, `repaired.cds.fa` | Repaired protein and CDS sequences (all confirmed exons of a model inserted together). Header: `>ID species=<sp> repaired_from=<transcript> status=<status>` |
| `repaired.gff3` | Repaired models: gene (original gene ID), mRNA (`ID=<transcript>.mexv`, `Parent=<gene>`, `repaired_from=<transcript>`) and CDS lines with phase |
| `junctions.<species>.*` | Only with the [junction list](#junction-lists-for-rna-seq-aligners-new-in-20) options |
| `species_summary.tsv` | One row per species, counted from the other tables: gene models examined, missing exons, models with missing exons, repaired models and the other verdicts. The main columns are also shown at the end of the run |
| `mexverify_species_mqc.tsv`, `mexverify_missing_exons_mqc.tsv` | The same counts for [MultiQC](#multiqc-report-new-in-20). `rna` writes `<out>_mqc.tsv` |
| `run_info.tsv` | Record of the run: MEXverify version, the command, start and end time, versions of DIAMOND and HMMER, all option values and the input files. `pairs` and `rna` write it beside their table as `<out>.run_info.tsv` |
| `runtime.tsv` | Wall time and peak memory per step and per species (peak resident memory of the MEXverify process or of its largest child process such as `hmmsearch`, whichever is larger; not a sum over parallel workers) |
| `species/<sp>/` | Proteins (`proteins.faa`), HMM hits (`family.domtbl`) and the MD5 of their inputs (`family.domtbl.inputs`, used by `--reuse`) per species |

The repaired ID `<transcript>.mexv` is the same in `repaired.tsv`, both FASTA files and `repaired.gff3`.

`run_info.tsv` holds the folder names of your computer as you typed them and the working directory; look at it before you
share a results folder. Its `status` is `finished`, `failed`, or `running` when the run was cut off. When `--out` already
has results, a message says so and the run goes on and overwrites them.

In `species_summary.tsv`, `models` counts the family members with `--hmm` and all protein-coding genes with
`--all-genes` (one transcript per gene). `clusters_with_exon` is the number of conserved exons that at least one model
of the species has. `missing_exons_not_high` counts the calls labelled `low` or `unscored`. `repaired_not_ok` counts the
repaired models with another status than `ok`. These are counts of proposals, not an error rate of an annotation: they
depend on which species are compared.

Genome-check verdicts in `missing.tsv`:

| Verdict | Meaning |
|---|---|
| `missing_exon_in_genome` | An in-frame AG-[exon]-GT segment encoding a peptide similar to the reference peptide (score ≥ 0.5) is present in the intron |
| `in_other_isoform` | The exon exists, and another annotated isoform of the same gene already uses it |
| `weak_match` | A candidate segment exists but is only weakly similar (0.3–0.5) |
| `not_found` | No suitable segment in the intron |
| `no_intron_at_junction` | The model has no intron where the exon would sit |

Columns of `missing.tsv` worth knowing:

- `consensus`: the reference peptide used in the genome check. In `--mode ortholog` (default) this is the peptide of
  the partner's exon (the best orthologue that has the exon); in `--mode flank` it is the cluster consensus from
  `clusters.tsv`.
- `found_aa`, `score`: the peptide encoded by the candidate segment and its identity to the reference peptide. The
  peptide includes the codons split by the two flanking junctions, so for a 9-nt exon it has 4 residues, and two of
  them are partly fixed by the existing model. Short exons therefore reach 0.5 more easily: in a test on 4,841
  intron junctions of Arabidopsis TF models (assumed to hold no hidden exon), the 9-nt VYLG reference gave
  score ≥ 0.5 at 1.1% of junctions (all at 0.5 or 0.75, none at 1.0); 15-nt references at 0.04%, 45-nt at 0%.
  Treat 9-nt calls with a score below 1.0 as needing RNA or orthologue support.
- `note`: `review_recommended` on a `missing_exon_in_genome` call for a 9-nt exon with a score below 1.0, i.e. the
  calls the test above says need RNA or orthologue support; empty otherwise. It does not change `verdict` or `score`.

## Reproducing the nine-species panel

`panel/fetch_panel.sh` downloads the genomes and annotations of the nine-species panel used in the paper (tomato,
potato, pepper, Arabidopsis, rice, maize, soybean, grape, *P. patens*; about 4.5 GB), checks each file against the
MD5 of its decompressed content in `panel/panel_files.tsv`, and writes `samples.tsv`:

```bash
bash panel/fetch_panel.sh panel_data
mexverify discover --samples panel_data/samples.tsv --hmm presets/TF_PlantTFDB_noaux.hmm --out panel_out --cpu 4 \
    --splice off --search pooled        # the settings of 1.0.x; leave this line out in 1.0.x itself
bash panel/check_panel.sh panel_out     # 34 missing_exon_in_genome calls expected
```

The paper used 1.0.x. For an exact reproduction, install 1.0.2, or use the two options above in 2.0: every column of 1.0.2 was then
identical. Without them, `check_panel.sh` reports a difference in five rows that are not calls.

Sources: Ensembl Plants release 63 (tomato, potato, pepper), NCBI (Arabidopsis TAIR10.1, *P. patens* V3), RAP-DB
(rice IRGSP-1.0, representative annotation 2026-02-05), MaizeGDB (B73 NAM-5.0, Zm00001eb.1), LegumeInfo (soybean
Wm82.gnm6), Zenodo 10969867 (grape PN40024 T2T). If a source has re-released a file, the script reports the
checksum difference.

## Tests

```bash
python -m unittest discover -s tests -v
```

Unit tests use the standard library only; the bundled-example test runs when `hmmsearch` and `diamond` are on
`PATH`. GitHub Actions (`.github/workflows/tests.yml`) runs the unit tests on Python 3.9 and 3.12 and the example
with HMMER 3.4 and DIAMOND 2.2.9. `tests/regression_ap2.sh` checks the 383 AP2/ERF locus calls (needs the engine and
data, see locus mode).

## locus mode

`mexverify locus` runs the AP2/ERF pipeline v2 engine (Choi 2026, ap2-annotation-check v1.0.0,
DOI 10.5281/zenodo.25186565) with the AP2 ruleset (Choi 2026), given as `--preset AP2-VYL`. The engine is not bundled:

```bash
git clone --branch v1.0.0 https://github.com/Bluewolf31666/ap2-annotation-check.git engine
bash engine/setup_env.sh        # miniprot, samtools, minimap2, HMMER and Python packages (see the engine README)
mexverify locus --engine engine --genomes <prepared genomes> --work work --out out \
       --preset AP2-VYL --config presets/paper.env
```

`--preset` takes a preset name in `<engine>/presets/` or a path to an `.env` file. `--config` paths are looked up in
the current directory first, then in the engine folder. `presets/AP2-VYL.env` and `presets/paper.env` in this
repository are identical to the engine v1.0.0 files. `tests/regression_ap2.sh` checks that the 383 locus calls of
the AP2/ERF study are reproduced; it needs the engine and the six genomes listed in the engine README.

## Optional: RNA-seq junction evidence

`mexverify rna` checks splice-junction reads at each `missing_exon_in_genome` call. It is optional: it reads
`missing.tsv` and junction files you already have, writes one extra table, and leaves discover output unchanged.
Read download and alignment are not part of the tool.

```bash
mexverify rna --missing results/missing.tsv --samples rna_samples.tsv --out results/rna.tsv
```

`rna_samples.tsv` (tab-separated, header optional):

| Column | Content |
|---|---|
| `sample` | Sample name |
| `species` | Species code as in `--samples` of discover |
| `junctions` | STAR `SJ.out.tab`, a 4-column TSV (`chrom`, `intron_start`, `intron_end`, `reads`; 1-based, inclusive intron), or an indexed BAM (needs `pip install pysam`) |
| `cultivar_match` | `yes` if the sample comes from the reference genome's cultivar or accession; anything else, or blank (= `unknown`), counts as mismatched |

Per sample, RL and RR are the inclusion junction reads on each side of the short exon and S the skip reads.
PSI = 2·min(RL, RR) / (2·min(RL, RR) + S) (Song et al. 2019), and a sample counts when 2·min(RL, RR) + S ≥
`--min-reads` (10). This PSI is a ratio of balanced inclusion reads to skip reads, not an isoform fraction: a 1:1 mix
of inclusion and skipping isoforms gives about 0.67.

| `rna_class` | Rule |
|---|---|
| `annotation_error` | All counted samples have PSI ≥ `--psi-high` (0.9) |
| `unannotated_alt_splicing_putative` | A counted sample has PSI between `--psi-low` (0.1) and `--psi-high`, or some samples are high and others low |
| `review_low_inclusion` | All counted samples have PSI ≤ `--psi-low` |
| `undetermined_rna` | Junction reads present, but no sample reaches `--min-reads` |
| `no_rna` | No junction reads |

`flag` is `borderline` when, in any counted sample with skip reads, the 95% interval of PSI contains `--psi-high`.
The interval is a Wilson interval on min(RL, RR) / (min(RL, RR) + S), mapped to the PSI scale (approximate).
`cultivar_note` marks evidence from samples of another cultivar: the full note when every counted sample is
mismatched, an "includes cultivar-mismatched samples" note when only some are.
BAM input counts primary, non-duplicate alignments only. For STAR files, unique reads are used, and `--multi` adds
multi-mapping reads.

Exons of up to about 15 nt need care: an aligner that does not know such an exon usually aligns its reads without it,
and a real exon then looks skipped. Give the aligner a [junction list](#junction-lists-for-rna-seq-aligners-new-in-20)
before you count.

The example includes junction tables:

```bash
mexverify rna --missing example_out/missing.tsv --samples example/rna_samples.tsv --out example_out/rna.tsv
bash example/check.sh example_out
```

## Options

| Option | Default | Description |
|---|---|---|
| `--max-exon` | 51 | Maximum coding exon length (nt) |
| `--min-species` | 3 | Minimum number of species carrying an exon for it to count as conserved |
| `--relaxed` | off | Same as `--min-species 2 --max-len-diff 0.2`. More calls, fewer of them right. See [weak calls](#support-grades-and-exons-that-cannot-be-judged-new-in-21) |
| `--next-partners` | off | Try further partners when the best-scoring one does not show the gap or is too different. See [the identity limit](#the-identity-limit-and-further-partners-new-in-22) |
| `--min-local-identity` | 0.55 | Least identity with the partner around the expected exon. Lower values are not validated |
| `--cpu` | 4 | CPU cores. Results do not depend on it |
| `--jobs` | = `--cpu` | Species processed in parallel. Lower it if memory is short |
| `--mode` | `ortholog` | `ortholog` (DIAMOND best partners + alignment) or `flank` (flank motifs) |
| `--aligner` | `python` | `python` (built-in), `numba` (the same alignments, compiled) or `parasail` (`pip install parasail`). `parasail` scores are identical; among co-optimal alignments parasail may choose a different one, which can change calls |
| `--reuse` | off | Reuse the `hmmsearch` and per-species DIAMOND results in `--out` whose inputs are unchanged (checked by MD5). With `--search pooled` DIAMOND runs again |
| `--incremental` | off | Keep the DIAMOND result of every pair of species, so that a species added later costs only its own pairs. See [adding a species](#adding-a-species-later-new-in-20). Includes `--reuse` |

## MultiQC report (new in 2.0)

[MultiQC](https://multiqc.info) collects the results of many tools in one HTML page. `discover` and `rna` write small
`*_mqc.tsv` files that it finds by itself, so MEXverify appears beside STAR, FastQC and others without any setting:

```bash
pip install multiqc
multiqc results/        # add the folders of your other tools
```

<p align="center"><img src="docs/multiqc_report.png" width="700" alt="MEXverify part of a MultiQC report: a table by species, missing exons by confidence, and RNA reads at the missing exons for each sample"></p>

The picture is the MEXverify part of a real report (MultiQC 1.35) of the bundled example: a few genes of five species and
eight RNA samples. MultiQC merges rows of the same name, so use different species codes when you put several `discover`
runs in one report.

## Adding a species later (new in 2.0)

With `--incremental`, DIAMOND searches each pair of species on its own and keeps the result in `--out/search_pairs/`.
To add a species, add its line to `samples.tsv` and run the same command with the same `--out`: only the pairs with the
new species are searched. A pair is searched again when the proteins of one of its species or the DIAMOND version have
changed.

```bash
mexverify discover --samples samples.tsv --all-genes --out results --incremental   # first run
mexverify discover --samples samples.tsv --all-genes --out results --incremental   # after adding a line to samples.tsv
```

- Use the option from the first run on. Results of runs without it cannot be taken over.
- The steps after the search run again for all species, because a new species can make more exons count as conserved.
  The tables in `--out` are overwritten, so copy them first if you want to compare.

All genes on 4 CPU cores, one run each:

| | From scratch with `--incremental` | One species added |
|---|---|---|
| Seven plants (rice added to six) | 42 searches, 1287 s; whole run 22.5 min | 12 searches, 337 s; whole run 6.6 min |
| Four vertebrates (zebrafish added to three) | 12 searches, 433 s | 6 searches, 225 s |

The more species there are, the more is saved. In both sets, and in the nine-species plant panel, the best hits and all
result files of three runs were identical: without the option, with it from scratch, and with the species added.

## Performance

These times were measured with 1.0.x. For all genes with 2.0, see [all genes](#all-genes-new-in-20).

9-species plant panel (tomato, potato, pepper, Arabidopsis, rice, maize, soybean, grape, *P. patens*;
47 TF Pfam profiles), all nine species including pepper (3.1 Gb) and maize (2.2 Gb). Linux VM, Intel Xeon 2.30 GHz,
15 GB RAM, no GPU. Warm file cache (first run after a restart: up to 206 s on 4 cores and 276 s on 2 cores).
Peak memory is per process, not summed over workers.

| CPU cores | Wall time | Peak memory per process |
|---|---|---|
| 4 | 125 s | 1.1 GB |
| 2 | 235 s | 1.1 GB |

On a Google Colab runtime (2 vCPUs, Intel Xeon 2.20 GHz, 12.7 GB RAM) with MEXverify 1.0.0 the same run took
1303 s (about 22 min; 907 s of it in DIAMOND) with 1.1 GB peak memory per process, and `missing.tsv` was identical
to the run above.

Each genome is read once, one chromosome at a time.

## All genes (new in 2.0)

    mexverify discover --samples samples.tsv --all-genes --max-exon 200 --max-len-diff 0.2 --aligner numba --out out

| Option | Default | Meaning |
|---|---|---|
| `--all-genes` | off | Search every gene. Groups come from reciprocal best DIAMOND hits between species; replaces `--hmm` |
| `--search` | per-species | One DIAMOND search per target species, or `pooled` as in 1.0.2 |
| `--max-len-diff` | 0 | Also find exons (>= 31 nt) whose length differs from the partner's by up to this share, in whole codons |
| `--splice` | label | Splice-site score: `label` calls of exons <= 15 nt with a confidence, `filter` candidates, or `off` |
| `--min-exon` | 1 | Minimum coding exon length (nt) |
| `--aligner numba` | python | The same alignments, compiled (`pip install '.[fast]'`) |

`--splice off --search pooled` gives the results of 1.0.2. `missing.tsv` has three more columns than in 1.0.x:
`length_diff`, `splice_score` and `confidence`. On the nine-species panel the default settings also gave the same 34
calls and repaired models as 1.0.2; five other rows of `missing.tsv` differed.

A `high` confidence is not a confirmation, and `low` does not mean wrong; check calls with RNA. `--splice filter` loses
real exons: on that panel it dropped 3 of the 34 calls, one of them confirmed by RNA.

All genes of seven plants took about 20 minutes and all genes of four vertebrates about 7 minutes on 4 CPU cores, with
1.5 GB peak memory per process. In a deletion test, exons of 52 to 200 nt were removed from gene models and searched
for again with `--max-len-diff 0.2`: 80 to 93% were recovered in five species pairs. Exons up to 15 nt need care, most
of all in vertebrates: when the exon was also cut out of the human genome, so that every call was wrong, a call was
still made for 20 of 59 exons (chicken as partner) and 8 of 32 (zebrafish); 23 of these 28 were labelled `low`.

## pairs mode

```bash
mexverify pairs --reference refseq.gff3 --test submitted.gff3 --out pairs.tsv --genome genome.fa --seqmap assembly_report.txt
```

Lists each internal coding exon of the reference (up to `--max-exon`, 51 nt) whose two neighbours the tested
annotation joins directly. `reference_also_skips` is `yes` when a reference transcript joins them too, so that the
exon may be alternatively spliced. `--genome` adds splice-site scores; they stay empty, with a warning, when the
reference has too few exons to learn them from (200 internal coding exons, 50 of them up to `--max-exon`). `--seqmap`
is needed when the two files name the sequences differently: two columns (test name, reference name) or an NCBI
`*_assembly_report.txt`. The reference is a yardstick, not the truth: a listed exon still needs RNA or cross-species
evidence.

## Support grades and exons that cannot be judged (new in 2.1)

`discover` proposes the same calls as in 2.0.0. Three things are added.

**How many species support a call.** `missing.tsv` has two more columns:

| Column | Meaning |
|---|---|
| `n_support` | Number of species, without the target, in which the exon is annotated (with `--max-len-diff`, exons of a similar length count) |
| `support_grade` | `strong`: 3 or more. `weak`: 2. `single`: 1 |

`--min-species` counts every species with the exon, also one in which another copy of the gene has it. The default of
3 therefore gives mostly `strong` calls; `weak` ones appear when the target species itself is one of the three, or
with `--relaxed`. `support_grade` and `confidence` answer different questions: `confidence` is about the splice sites
of exons <= 15 nt.

**Genes about which little can be said.** `cannot_judge.tsv` lists the transcripts with orthologues in fewer than
`--min-species` other species and no row in `missing.tsv`. `discover` had too little to compare them with, so no call for
such a gene is not a sign that its model is complete. `species_summary.tsv` counts them (`cannot_judge`) beside the calls
graded `weak` or `single` (`missing_exons_not_strong`). Not written with `--mode flank`.

**`--relaxed`** accepts exons shared by two species and exons whose length differs from the partner's by up to 20%.
It is off by default. In seven vertebrates it nearly doubled the RNA-confirmed exons in disordered regions, but fewer
of the extra calls were right:

| Calls with enough RNA reads | Confirmed, structured regions | Confirmed, disordered regions |
|---|---|---|
| Default settings | 208 of 312 (67%) | 108 of 173 (62%) |
| Added by `--relaxed` | 67 of 158 (42%) | 94 of 191 (49%) |
| Decoy exons | 0 of 267 | 0 of 190 |

Use it when you can check the calls with RNA.

## The identity limit and further partners (new in 2.2)

`discover` compares a gene model with its best-scoring partner, the model with the exon in another species. The two must
agree in at least 55% of the aligned residues within 15 residues of the expected exon. Models below this limit were left
out before 2.2 without a record. They are now listed; the calls are unchanged.

**`below_identity_limit.tsv`**, always written (not with `--mode flank`), has one row per gene model and conserved exon:

| Column | Meaning |
|---|---|
| `cluster`, `exon_nt`, `consensus` | The conserved exon, as in `clusters.tsv` |
| `species`, `transcript`, `junction_aa`, `gap` | The model and the place where the exon would be |
| `partner`, `local_identity`, `limit` | The partner, the identity around the exon and the limit of this run. With `--next-partners`, the partner with the highest identity |
| `n_partners` | Partners with the exon that the model has. With more than 1, `--next-partners` may find another one |
| `other_row_in_missing` | `yes` if the transcript has any row in `missing.tsv` |
| `genome_check` | What the search in the genome gives for this model, with the verdicts of `missing.tsv`. For information only, not a call |
| `score`, `found_aa`, `chrom`, `g_start`, `g_end`, `strand`, `confidence` | The best match in the intron, as in `missing.tsv`; empty when there is none |
| `same_exon_in_missing` | For `missing_exon_in_genome` only: `yes` if `missing.tsv` already calls the exon at this place through another cluster |

A row is neither a call nor a sign that the exon is absent: these models are not counted in `species_summary.tsv` and not repaired.
Look first at the rows with `missing_exon_in_genome` in `genome_check` and `no` in `same_exon_in_missing`. In 19 species these were
32 of 751 rows (4%). RNA confirmed 7 of the 15 such exons that could be judged, which is a small number.

**`--next-partners`** (off by default) goes on to the partners in the other species, in the order of their scores, and uses the first
one that shows the gap and reaches the limit. In 19 species it found 950 instead of 894 of 2,137 test exons. RNA confirmed
30 of the 54 other calls that it added and that could be judged. Most of the confirmed ones come from two mammals, so do
not expect the same rate everywhere. The mark set beforehand (40% confirmed in 6 runs) was missed, with 17 of 51; more runs were
added for the vertebrates afterwards. The gain comes mostly from models whose best partner shows no gap (50 of the 54). For models in
`below_identity_limit.tsv` the option is hardly tested: only 4 of the 54, of which RNA confirmed 1.

**Gene copies.** After genome duplications the best partner is often another copy of the gene, with the default settings too. In
*Brassica rapa*, from which we removed 2,500 exons, 40% of the partners were outside the gene's own reciprocal-best-hit group. The place
found was still right for 785 of the 786 exons called with such a partner. `--next-partners` added 23 calls, all at the right
place. This is one species with a good annotation, so check calls in large gene families with RNA.

**`--min-local-identity`** changes the limit. The default stays 0.55. **No other value has been validated**: with 0.50 only 7 added
calls could be judged by RNA (4 confirmed). Use it to look at a gene that you found in the table, not for a whole study.

Figures and limits of the test: [release notes](docs/release-notes-2.2.0.md).

## Suggesting species to compare with (new in 2.2)

```bash
# you download three files, once (here for a plant; other groups: vertebrate_mammalian, vertebrate_other, invertebrate)
wget https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
wget -O refseq.plant.txt  https://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/assembly_summary.txt
wget -O genbank.plant.txt https://ftp.ncbi.nlm.nih.gov/genomes/genbank/plant/assembly_summary.txt

mexverify suggest-species --species "Daucus carota" --taxonomy taxdump.tar.gz \
    --assemblies refseq.plant.txt genbank.plant.txt --out suggested.tsv
```

`suggest-species` lists the species to download for `--samples`. It works from these files alone: it fetches nothing and looks at no
genome. It is not the option `--relatives`, which adds [evidence columns](#optional-evidence-columns-new-in-20) to calls.

- **With a RefSeq annotation**: the 4 nearest species (`--number`), by the lowest taxon that they share with the target in the
  NCBI taxonomy. This is the rule that we tested, except that the test drew equally near species at random.
- **GenBank annotation only**: up to the same number of species that are at least as near as the last one above. Look at these too: a near one
  can be the better choice. For carrot, caraway (GenBank only) gave 30 of 37 real missing exons and celery (RefSeq), equally
  near, 25.
- An assembly counts as annotated from 5,000 protein-coding genes. The target itself and its hybrids are left out.
- Above 200,000 protein-coding genes a warning asks you to check the annotation. The species stays in the list, because polyploids can
  have many genes.
- **Species in the same taxon cannot be ordered.** Chromosome-level assemblies come first, then names. For a target without near
  relatives dozens of species can be equally near; `--out` lists them all (`suggested`: `yes` or `tie`), and the choice is yours.
- `--species` takes a scientific name or an NCBI taxid. `ftp_path` in the table is the folder with the genome
  (`*_genomic.fna.gz`) and the annotation (`*_genomic.gff.gz`).

With four species chosen by this rule, Spaln found 68% of the real missing exons, with four random relatives 57% (test species,
124 exons). Whether the RefSeq condition adds to nearness in this rule is not clear. See the
[release notes](docs/release-notes-2.2.0.md).

## Choosing species, and what a result does not say (new in 2.1)

1. **Compare with close relatives, at least three, with good annotations.** This matters more than any option. In four
   vertebrates, `discover` found 44% of the real missing exons in structured regions with the distant species of the
   panel and 71% with closer ones; in disordered regions 13% and 51%. The closer species also had better annotations,
   so distance alone does not explain all of this. In a second test both mattered, about equally.
   [`suggest-species`](#suggesting-species-to-compare-with-new-in-22) lists candidates.
2. **Find with a protein aligner, grade with MEXverify.** miniprot and Spaln recover more missing exons than
   `discover`, except exons <= 15 nt. See [grading](#grading-your-own-protein-alignments-new-in-21).
3. **Do not read "not found" as "not there".** Every method we tested finds fewer exons in disordered regions
   (real missing exons, structured and disordered: `discover` 35 and 7%, miniprot 52 and 29%, Spaln 61 and 42%).
4. **Do not filter by grade.** Keeping only exons with three supporting relatives kept 52% of the RNA-confirmed exons
   in structured regions but 25% of those in disordered regions in seven vertebrates, and 62% against 38% in four other
   species. Grade, then check with RNA.
5. **A confirmed exon is not always an annotation error.** Many are skipped in some samples. `rna` separates exons that
   are always included from alternative ones.
6. **Do not judge a single exon by a protein language model score.** Averaged over many exons, such scores follow the
   RNA result, but two models agreed on only 58% of individual exons.

The figures and numbers behind this advice are in the [release notes](docs/release-notes-2.1.0.md).

## Grading your own protein alignments (new in 2.1)

```bash
# you run the aligner, once per relative (its proteins against the genome of the target)
miniprot --gff target.fa relative1.faa > relative1.gff3

# or with Spaln: build the index of the target genome once, then align each relative
spaln -W -KP target.fa
spaln -Q7 -O0 -d target relative1.faa > relative1.gff3

# list the alignment files, one line per relative
printf 'relative1\trelative1.gff3\nrelative2\trelative2.gff3\nrelative3\trelative3.gff3\n' > alignments.tsv

mexverify grade-alignments --species target --genome target.fa --gff target.gff3 \
    --alignments alignments.tsv --out aligned_exons.tsv --missing out/missing.tsv
```

Protein-to-genome aligners recover many short exons that `discover` misses. A single aligned protein is weak evidence,
though. This command does not run an aligner and downloads nothing. It lists each aligned coding segment of
<= `--max-exon` nt whose two neighbours end exactly at the boundaries of one annotated intron and that overlaps no
annotated coding exon on the same strand. It counts the relatives behind each such exon:

| `grade` | Meaning |
|---|---|
| `strong` | 3 or more relatives have the exon |
| `weak` | 2 relatives have it |
| `single` | 1 relative has it |
| `cannot_judge` | 1 or 2 relatives have it, and fewer than 3 have a model across this intron, so the count says little |

No exon is left out because of its grade. Exons in disordered regions of a protein are supported by fewer relatives, so
keeping only `strong` would drop them more often than others. Check `weak` and `single` exons with RNA instead of
discarding them.

- A relative counts once, however many of its proteins, files or aligners support the exon (`support`, `aligners`).
  `n_aligned` is the number of relatives with a model that reaches both boundaries of the intron.
- Use at least three relatives, [as close as you can get](#choosing-species-and-what-a-result-does-not-say-new-in-21).
  The alignments and the annotation must use the sequence names of the target genome.
- `splice_score` and `splice_ok` are those of `pairs`. `in_discover` (with `--missing`) says whether `discover` proposes
  the same exon. `note` can hold `frame_shift` (length not a multiple of 3), `internal_stop` and `short_gap` (a gap
  < 20 nt beside the segment, which is not an intron).
- `rna --missing aligned_exons.tsv` reads the table. The `species` there is the name given with `--species`.
- Keep `discover` as well: for exons <= 15 nt the aligners are not better.

RNA check with cut-offs fixed in advance, in four species that were not used to choose the cut-offs (cucumber, peach, a firefly
and an apple snail; Spaln, five relatives each):

| `grade` | Confirmed by RNA |
|---|---|
| `strong` | 109 of 152 (72%) |
| `weak` | 32 of 79 (41%) |
| `single` | 49 of 219 (22%) |
| `cannot_judge` | 22 of 46 (48%) |
| Decoy exons | 0 of 314 |

The difference between `weak` and `single` is less certain than that between `strong` and the rest. Plants had few
calls: 5 of 7 strong ones were confirmed, and one of the 90 others. See the [release notes](docs/release-notes-2.1.0.md).

## Optional evidence columns (new in 2.0)

Two options, both off by default, for `discover` and `pairs` (`pairs` also needs `--genome`). They describe each
missing exon in extra columns at the end of the table. No call is added, dropped or changed, and the existing columns
stay the same.

    mexverify discover ... --protein-effect --relatives relatives.tsv

**`--protein-effect`**: what the protein loses without the exon. The model with the exon (`discover`: the repaired
model; `pairs`: the reference) is compared codon by codon with the model without it.

| Column | Meaning |
|---|---|
| `protein_effect` | `residues_only`: the reading frame is kept. `internal_segment_changed`: another frame is read from the junction to a place where it is regained. `c_terminus_changed`, `n_terminus_changed`: it is not regained. `both_sides_changed`: the frame differs on both sides, which the exon alone cannot cause. `not_assessed`: the exon could not be read in the model |
| `aa_missing` | Residues whose codon starts in the exon |
| `aa_affected`, `aa_affected_pct` | Residues touched by the exon (codons split at its ends included) or read in another frame because of it, and their share of the protein with the exon |
| `protein_aa_with_exon`, `protein_aa_without_exon` | Length of the two proteins |

These columns compare models. They do not show that a function is lost. In `discover`, a changed frame can also mean
that the call is wrong; see `status` in `repaired.tsv`. `pairs` adds `compared_reference` and `compared_test`, the two
transcripts compared: those that share the most coding bases.

**`--relatives TSV`**: whether related species have the exon in their proteins. Each line of the file is
`name<TAB>proteins.fa[.gz]`, with an optional third column of species codes (comma-separated) that the relative is
used for. The best DIAMOND hit in each relative is aligned to the protein with the exon, and its residues at the place
of the exon are counted, provided that 15 residues on each side align with at least 40% identity.

| Column | Meaning |
|---|---|
| `conservation` | `present` if at least half of the judged relatives have the exon, `absent` if fewer do, `not_judged` if none could be judged |
| `relatives_with_exon`, `relatives_without_exon`, `relatives_not_judged` | Numbers of relatives |
| `conservation_detail` | Result for each relative: `present`, `absent`, or why it was not judged |
| `conservation_note` | `reference_only_very_short_exon` (9 to 15 nt), `exon_under_9_nt` (not judged), `absence_is_not_evidence_against_exon` |

Use conservation as supporting information only. Annotations of related species miss short exons too, most of all
those up to 15 nt, so `absent` does not speak against a call. `present` shows that the exon is used, not that it is
always included: alternatively spliced exons are conserved as well. In `discover`, choose relatives that are not in
`--samples`, because a call already starts from an exon that several samples share.

## Junction lists for RNA-seq aligners (new in 2.0)

Three options, off by default, for `discover` and `pairs`. They write the two introns beside each proposed exon and
change no other file. `discover` writes one list per species; an exon is listed both alone and together with the other
exons proposed for the same transcript.

| Option | File in `discover` (`pairs`: `<out>.junctions...`) | Columns |
|---|---|---|
| `--star-junctions` | `junctions.<species>.star.tsv` | chrom, first intron base, last intron base, strand (1-based) |
| `--hisat2-junctions` | `junctions.<species>.hisat2.tsv` | chrom, last base of the left exon, first base of the right exon, strand (0-based) |
| `--bed-junctions` | `junctions.<species>.bed` | BED6, 0-based half-open intron |

**The STAR and HISAT2 files use different coordinates and cannot be exchanged.** Both are read at the mapping step;
the index need not be built again.

```bash
STAR --genomeDir index --readFilesIn reads.fq --sjdbFileChrStartEnd results/junctions.Sl.star.tsv ...
cat annotation.ss results/junctions.Sl.hisat2.tsv > all.ss    # HISAT2 takes one file; annotation.ss: hisat2_extract_splice_sites.py
hisat2 -x index -U reads.fq --known-splicesite-infile all.ss ...
```

Keep the annotated junctions in the index or in the list, so that reads without the exon can be placed as well.

Why it matters: we took annotated exons of up to 15 nt that are always included when the junction sequences are counted
directly in the reads, and mapped the same reads with an annotation that lacks them. STAR agreed for 21 of 133 exons
(cucumber, *Arabidopsis*, human, chicken, apple snail) and, with the list, for 132 of 133. HISAT2 agreed for 46 of 66
(the first four species) and, with the list, for 59 of 66. A list can also attract reads to a wrong exon, but rarely:
of 798 random AG-GT segments, none got 5 reads on both sides with STAR and one did with HISAT2. The lists in this test
held the exact exons of the RefSeq annotation. It measures the aligners, not how often an exon proposed by MEXverify
is right.

**Gaps that are not introns.** Some annotations split one exon by a gap of 1 or 2 nt, for example RefSeq models that
correct an insertion or deletion in the genome. No read is spliced there, so such a piece can look like a short exon
that is never included. Gaps shorter than 20 nt are never written to a list, and `discover` and `pairs` print a warning
when an exon they use borders one. The tables themselves are unchanged: leave the exons named in the warning out of
counts of short exons.

## Data and code of the 24-species study

[`paper3/`](paper3) holds the data of the study of short exons in 12 plants and 12 animals for which 2.0 was made: the
statistics plan fixed before counting, the candidates, the RNA junction counts, the results per exon, and the code and
tables of all figures. MEXverify does not need this folder, and `pip install` leaves it out.

## Status

Version 2.2.0 (see [CHANGELOG](CHANGELOG.md)). Not yet included: conda recipe (Bioconda PR [#74051](https://github.com/bioconda/bioconda-recipes/pull/74051) pending).

## Citation

MEXverify generalises the AP2/ERF annotation-check pipeline of:

> Choi HH (2026). Annotation errors masquerade as domain defects: gene-level verification of AP2/ERF classification in six Solanaceae genomes. Research Square preprint. https://doi.org/10.21203/rs.3.rs-12112418/v1. Code: [ap2-annotation-check v1.0.0](https://github.com/Bluewolf31666/ap2-annotation-check), Zenodo [10.5281/zenodo.25186565](https://doi.org/10.5281/zenodo.25186565).

MEXverify is described in:

> Choi HH (2026). MEXverify: genome-level detection of missing microexons in plant transcription factor annotations. Research Square preprint. https://doi.org/10.21203/rs.3.rs-12212612/v1.

The 24-species study of short exons ([`paper3/`](paper3)) is described in:

> Choi HH (2026). Short exons skipped by gene models in plants and animals: frequent annotation errors and wide variation among species. Research Square preprint. https://doi.org/10.21203/rs.3.rs-12240112/v1.

To cite the software itself, use [`CITATION.cff`](CITATION.cff) ("Cite this repository" on GitHub). Archived releases on Zenodo: v2.2.0 [`10.5281/zenodo.25828060`](https://doi.org/10.5281/zenodo.25828060) ([record](https://zenodo.org/records/25828060)); v2.1.0 [`10.5281/zenodo.25791082`](https://doi.org/10.5281/zenodo.25791082) ([record](https://zenodo.org/records/25791082)); v2.0.0 (Paper 2) [`10.5281/zenodo.25619144`](https://doi.org/10.5281/zenodo.25619144); all versions via the concept DOI [`10.5281/zenodo.25525111`](https://doi.org/10.5281/zenodo.25525111).

## Related work by the author

> Choi HH (2026). Within human genes, the more-used exon of a mutually exclusive pair evolves under stronger constraint. Research Square preprint. https://doi.org/10.21203/rs.3.rs-12244768/v1. A separate study on evolutionary constraint in human mutually exclusive exons (MXE), not built with MEXverify. Data and code: [mutually-exclusive-exon-constraint](https://github.com/Bluewolf31666/mutually-exclusive-exon-constraint) ([website](https://bluewolf31666.github.io/mutually-exclusive-exon-constraint/)).

## License

[GNU Affero General Public License v3.0](LICENSE) (AGPL-3.0-only).

For commercial or proprietary use without the obligations of AGPL-3.0 (such as integrating MEXverify into closed-source software or internal commercial services), a separate commercial license is available upon request: `chh6632@gmail.com`.

Patent notice: Aspects of the exon-verification workflow in MEXverify (through v2.0.0) are the subject of Korean Patent Application No. 10-2026-0278640 (filed 29 December 2026, pending). Non-commercial/open-source use remains under AGPL-3.0-only; for commercial licensing inquiries, contact `chh6632@gmail.com`.

Note on contributions: to preserve dual-licensing, external pull requests require prior written agreement (CLA) before merging.
