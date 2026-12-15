# MEXverify

Gene-level check of gene-family annotations, generalised from the AP2/ERF pipeline of
Choi (preprint, 2026; code: github.com/Bluewolf31666/ap2-annotation-check v1.0.0, Zenodo 10.5281/zenodo.25186565).

Two modes:
- `mexverify discover` – from genome + GFF3 of several species and a family profile HMM, find short coding
  exons (<= 51 nt) conserved across species, list family members whose models lack them, and look in the
  genome for the missing exon (AG..GT-flanked, in frame, peptide similar to the consensus).
- `mexverify verify` – gene-by-gene verification of family models (annotation error / real degeneration /
  undetermined) with the pipeline v2 engine and a family preset (`presets/*.env`).

Requirements: Python >= 3.9 (no Python packages), HMMER 3 (`hmmsearch`). verify additionally needs the
pipeline v2 tools (miniprot, HMMER, samtools, minimap2; see `presets/` and the engine's environment.yml).

```
pip install .
mexverify discover --samples samples.tsv --hmm family.hmm --out out_dir
```
samples.tsv: `species<TAB>genome.fa[.gz]<TAB>annotation.gff3[.gz]` (paths relative to the TSV allowed).

Performance options (results do not depend on them): `--cpu N` (default 4) and `--jobs N` (species processed in
parallel, default = --cpu; lower it if memory is short). Each genome is streamed once, one chromosome at a time
(about 0.3-1.2 GB per species for plant genomes up to 3 Gb). `runtime.tsv` records wall time and peak memory per
step and per species. `--aligner parasail` (optional, `pip install parasail`) uses a SIMD aligner with the same
scores; it can choose a different co-optimal alignment and therefore change calls, so the built-in aligner stays the
reference default. Google Colab (free tier): `colab/mexverify_discover_colab.ipynb`.

Outputs: `exons.tsv` (all short internal coding exons of family members), `clusters.tsv` (exons conserved in
>= --min-species species), `missing.tsv` (members lacking a conserved exon, with the genome check verdict).

Tests and example data: to be added (the AP2 regression test lives in the development copy for now).

Status: development (2026-12-15). Not yet: orthogroup-aware conservation, RNA layer in discover,
bundled example data, conda recipe.

License: GNU Affero General Public License v3.0 (AGPL-3.0-only), see LICENSE.
