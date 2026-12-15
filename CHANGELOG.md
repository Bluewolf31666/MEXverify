# Changelog

## Unreleased
- discover: repaired models for every `missing_exon_in_genome` call (`repaired.tsv`, `repaired.faa`,
  `repaired.cds.fa`, `repaired.gff3`). Existing outputs unchanged (exons/clusters/missing.tsv byte-identical on the
  9-species panel). Check: 34/34 repaired without frame shift or internal stop; AP2 VYL-only repairs identical to
  the AP2 pipeline v2 final models (10 loci) and matching at the VYL junction where those models carry further
  corrections; potato bHLH AN1 repair matches mRNA JX848660 around the SARIQ exon.

## 0.1.0.dev0 - 2026-12-15 (speed-up)
- discover: genomes streamed once in large blocks (no second read for the genome check; gene regions kept from the
  first pass), species processed in parallel (`--jobs`), faster built-in Smith-Waterman (same algorithm and
  tie-breaking), ortholog step parallel over clusters. `runtime.tsv` added.
- `--aligner parasail` optional (not default: different tie-breaking changed 8 rows of the 9-species panel).
- Outputs unchanged: exons.tsv, clusters.tsv, missing.tsv byte-identical to the previous version on the 9-species
  panel in both --mode ortholog and --mode flank; verify mode untouched.
- 9-species panel: 263 s -> 125 s on 4 cores; 232 s on 2 cores (Colab-like); peak memory 4.4 GB -> 1.1 GB per process.
