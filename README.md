<h1 align="center">MEXverify</h1>

<p align="center">
  <b>Find the microexons your gene models forgot.</b><br>
  Gene-level check of gene-family annotations against the genome, centred on short conserved coding exons.
</p>

<p align="center">
  <img alt="License: AGPL-3.0" src="https://img.shields.io/badge/license-AGPL--3.0-blue.svg">
  <img alt="Python >= 3.9" src="https://img.shields.io/badge/python-%E2%89%A53.9-3776AB.svg?logo=python&logoColor=white">
  <img alt="Pure Python" src="https://img.shields.io/badge/python%20deps-none-success.svg">
  <img alt="Status: development" src="https://img.shields.io/badge/status-development-orange.svg">
  <a href="https://colab.research.google.com/github/Bluewolf31666/MEXverify/blob/main/colab/mexverify_discover_colab.ipynb"><img alt="Open in Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
</p>

---

## Why

Short coding exons (≤ 51 nt, often only 9–15 nt) are easy for gene predictors to skip. When a family member
drops a conserved microexon, the protein loses a motif and the gene can look degenerated, truncated or
lineage-specific when the genome is in fact intact. MEXverify compares gene models across species,
finds microexons that are conserved within a gene family, and checks the genome of every model that lacks
one.

## How it works

```mermaid
flowchart LR
    A["Genomes + GFF3<br/>(several species)"] --> B["Proteins of<br/>primary isoforms"]
    H["Family profile HMMs"] --> C
    B --> C["hmmsearch:<br/>family members"]
    C --> D["Short internal<br/>coding exons ≤ 51 nt"]
    D --> E["Clusters conserved<br/>in ≥ 3 species"]
    C --> F["DIAMOND all-vs-all:<br/>best partner per species"]
    E --> G["Local alignment:<br/>member lacks the exon?"]
    F --> G
    G --> I["Genome check:<br/>AG-[exon]-GT in the intron,<br/>in frame, peptide matches"]
    I --> J["missing.tsv<br/>verdict per model"]
```

## Modes

| Mode | What it does |
|---|---|
| `mexverify discover` | Finds short coding exons conserved across species in a gene family, lists members whose models lack them, and looks in the genome for the missing exon. |
| `mexverify verify` | Gene-by-gene verification of family models (annotation error / real degeneration / undetermined) with a family preset (`presets/*.env`). Needs the pipeline v2 engine. |

## Installation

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

## Quick start

1. Write a `samples.tsv` (tab-separated; paths may be relative to the TSV):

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

### Google Colab

Open [`colab/mexverify_discover_colab.ipynb`](colab/mexverify_discover_colab.ipynb) in Colab. It installs HMMER and
DIAMOND without conda (about 20 s) and runs discover on inputs from your Google Drive. The free tier
(2 cores, ~12 GB RAM) is enough for a 9-species plant panel.

> While the repository is private, add a GitHub token with read access as a Colab secret named `GITHUB_TOKEN`.

## Outputs

| File | Content |
|---|---|
| `exons.tsv` | All short internal coding exons of family members |
| `clusters.tsv` | Exons conserved in ≥ `--min-species` species (`MX001`, `MX002`, ...) with consensus peptide |
| `missing.tsv` | Family members lacking a conserved exon, with partner, junction and genome-check verdict |
| `runtime.tsv` | Wall time and peak memory per step and per species |
| `species/<sp>/` | Proteins (`proteins.faa`) and HMM hits (`family.domtbl`) per species |

Genome-check verdicts in `missing.tsv`:

| Verdict | Meaning |
|---|---|
| `missing_exon_in_genome` | An in-frame AG-[exon]-GT segment encoding a peptide similar to the consensus (≥ 0.5) sits in the intron: likely an annotation error |
| `in_other_isoform` | The exon exists, and another annotated isoform of the same gene already uses it |
| `weak_match` | A candidate segment exists but is only weakly similar (0.3–0.5) |
| `not_found` | No suitable segment in the intron: possible real loss or sequence divergence |
| `no_intron_at_junction` | The model has no intron where the exon would sit |

## Options

| Option | Default | Description |
|---|---|---|
| `--max-exon` | 51 | Maximum coding exon length (nt) |
| `--min-species` | 3 | Minimum number of species carrying an exon for it to count as conserved |
| `--cpu` | 4 | CPU cores. Results do not depend on it |
| `--jobs` | = `--cpu` | Species processed in parallel. Lower it if memory is short |
| `--mode` | `ortholog` | `ortholog` (DIAMOND best partners + alignment) or `flank` (flank motifs) |
| `--aligner` | `python` | `parasail` is an optional SIMD aligner (`pip install parasail`). Same scores, but it may pick a different co-optimal alignment and change calls; the built-in aligner is the reference |
| `--reuse` | off | Reuse existing per-species `hmmsearch` results in `--out` |

## Performance

9-species plant panel (tomato, potato, pepper, Arabidopsis, rice, maize, soybean, grape, *P. patens*;
47 TF Pfam profiles):

| Machine | Wall time | Peak memory per process |
|---|---|---|
| 4 cores, 15 GB RAM (cloud VM) | ~2 min | 1.1 GB |
| 2 cores (Colab-like) | ~4 min | 1.1 GB |

Each genome is streamed once, one chromosome at a time, so memory stays low even for 2–3 Gb genomes.

## Status

Development version (see [CHANGELOG](CHANGELOG.md)). Planned: bundled example data and tests,
orthogroup-aware conservation, RNA-seq evidence layer, conda recipe.

## Citation

MEXverify generalises the AP2/ERF annotation-check pipeline of:

> Choi HH (2026). Preprint. Code: [ap2-annotation-check v1.0.0](https://github.com/Bluewolf31666/ap2-annotation-check),
> Zenodo [10.5281/zenodo.25186565](https://doi.org/10.5281/zenodo.25186565).

A citation for MEXverify itself will be added on publication.

## License

[GNU Affero General Public License v3.0](LICENSE) (AGPL-3.0-only).
