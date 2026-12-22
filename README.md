<h1 align="center">MEXverify</h1>

<p align="center">
  Genome-level detection of missing microexons in gene-family annotations, tested on plant transcription factors.
</p>

<p align="center">
  <img alt="License: AGPL-3.0" src="https://img.shields.io/badge/license-AGPL--3.0-blue.svg">
  <img alt="Python ≥3.9" src="https://img.shields.io/badge/python-%E2%89%A53.9-3776AB.svg?logo=python&amp;logoColor=white">
  <img alt="Python deps: none" src="https://img.shields.io/badge/python%20deps-none-success.svg">
  <img alt="Version 1.0.0" src="https://img.shields.io/badge/version-1.0.0-blue.svg">
  <a href="https://github.com/Bluewolf31666/MEXverify/actions/workflows/tests.yml"><img alt="Tests" src="https://github.com/Bluewolf31666/MEXverify/actions/workflows/tests.yml/badge.svg"></a>
  <a href="https://colab.research.google.com/github/Bluewolf31666/MEXverify/blob/main/colab/mexverify_discover_colab.ipynb"><img alt="Open in Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
</p>

<p align="center">
  <a href="#overview">Overview</a> · <a href="#how-it-works">How it works</a> · <a href="#installation">Installation</a> · <a href="#quick-start">Quick start</a> · <a href="#outputs">Outputs</a> · <a href="#performance">Performance</a> · <a href="#citation">Citation</a>
</p>

---

## Overview

MEXverify targets short coding exons (≤ 51 nt; default) in gene families. It compares gene models across
species, identifies short exons conserved within a family, and checks the genome of every model that lacks
one for an in-frame, splice-site-flanked copy of the exon.

### Key benchmark results

| Metric | Result |
|---|---|
| Plant panel | 9 species (moss to maize; pepper 3.1 Gb, maize 2.2 Gb) |
| Genome-confirmed missing exons | 34 across 5 TF families |
| *In silico* deletion benchmark | 253 / 322 recovered (79%), no new calls on untouched genes |
| Negative control (*WRKY*) | 0 calls |
| Runtime & memory (4 CPU cores, no GPU) | 125 s · 1.1 GB peak memory per process |

## How it works

<p align="center">
  <img src="docs/mexverify_workflow.png" alt="MEXverify workflow: discover (family members, conserved short exons, members lacking the exon, genome check), locus, and the optional rna layer" width="720">
</p>

## Modes

| Mode | What it does |
|---|---|
| `mexverify discover` | Finds short coding exons conserved across species in a gene family, lists members whose models lack them, and looks in the genome for the missing exon. |
| `mexverify locus` | Per-locus check, independent of discover: calls each locus (annotation error / real degeneration / undetermined / consistent) with the AP2 ruleset (Choi 2026), written to `all_calls.tsv`. Needs the pipeline v2 engine (see [locus](#locus-mode)). |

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

Open [`colab/mexverify_discover_colab.ipynb`](colab/mexverify_discover_colab.ipynb) in Colab. It installs HMMER and
DIAMOND with micromamba (no conda installation needed) and runs discover on inputs from Google Drive, or on the
bundled example (`USE_EXAMPLE = True`).

## Outputs

| File | Content |
|---|---|
| `exons.tsv` | All short internal coding exons of family members |
| `clusters.tsv` | Exons conserved in ≥ `--min-species` species (`MX001`, `MX002`, ...) with consensus peptide |
| `missing.tsv` | Family members lacking a conserved exon, with partner, junction and genome-check verdict |
| `repaired.tsv` | One row per model with a `missing_exon_in_genome` call: repaired ID, inserted exon(s), old and new protein length, status (`ok`, `frame_shift`, `internal_stop`, `not_inserted`) |
| `repaired.faa`, `repaired.cds.fa` | Repaired protein and CDS sequences (all confirmed exons of a model inserted together). Header: `>ID species=<sp> repaired_from=<transcript> status=<status>` |
| `repaired.gff3` | Repaired models: gene (original gene ID), mRNA (`ID=<transcript>.mexv`, `Parent=<gene>`, `repaired_from=<transcript>`) and CDS lines with phase |
| `runtime.tsv` | Wall time and peak memory per step and per species (peak resident memory of the MEXverify process or of its largest child process such as `hmmsearch`, whichever is larger; not a sum over parallel workers) |
| `species/<sp>/` | Proteins (`proteins.faa`), HMM hits (`family.domtbl`) and the MD5 of their inputs (`family.domtbl.inputs`, used by `--reuse`) per species |

The repaired ID `<transcript>.mexv` is the same in `repaired.tsv`, both FASTA files and `repaired.gff3`.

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
mexverify discover --samples panel_data/samples.tsv --hmm presets/TF_PlantTFDB_noaux.hmm --out panel_out --cpu 4
bash panel/check_panel.sh panel_out     # 34 missing_exon_in_genome calls expected
```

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
| `unannotated_alt_splicing_putative` | A counted sample has PSI between `--psi-low` (0.1) and `--psi-high` |
| `review_low_inclusion` | All counted samples have PSI ≤ `--psi-low` |
| `undetermined_rna` | Junction reads present, but no sample reaches `--min-reads` |
| `no_rna` | No junction reads |

`flag` is `borderline` when, in any counted sample with skip reads, the 95% interval of PSI contains `--psi-high`.
The interval is a Wilson interval on min(RL, RR) / (min(RL, RR) + S), mapped to the PSI scale (approximate).
`cultivar_note` marks evidence from samples of another cultivar: the full note when every counted sample is
mismatched, an "includes cultivar-mismatched samples" note when only some are.
BAM input counts primary, non-duplicate alignments only. For STAR files, unique reads are used, and `--multi` adds
multi-mapping reads.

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
| `--cpu` | 4 | CPU cores. Results do not depend on it |
| `--jobs` | = `--cpu` | Species processed in parallel. Lower it if memory is short |
| `--mode` | `ortholog` | `ortholog` (DIAMOND best partners + alignment) or `flank` (flank motifs) |
| `--aligner` | `python` | `python` (built-in) or `parasail` (`pip install parasail`). Scores are identical; among co-optimal alignments parasail may choose a different one, which can change calls |
| `--reuse` | off | Reuse existing per-species `hmmsearch` results in `--out` (only when proteins and HMM file are unchanged; checked by MD5) |

## Performance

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

## Status

Version 1.0.0 (see [CHANGELOG](CHANGELOG.md)). Not yet included: orthogroup-aware conservation, conda recipe.

## Citation

MEXverify generalises the AP2/ERF annotation-check pipeline of:

> Choi HH (2026). Preprint. Code: [ap2-annotation-check v1.0.0](https://github.com/Bluewolf31666/ap2-annotation-check),
> Zenodo [10.5281/zenodo.25186565](https://doi.org/10.5281/zenodo.25186565).

To cite MEXverify itself, use [`CITATION.cff`](CITATION.cff) ("Cite this repository" on GitHub). A paper citation
will be added on publication.

## License

[GNU Affero General Public License v3.0](LICENSE) (AGPL-3.0-only).
