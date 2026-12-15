# Changelog

## 0.1.0.dev0 - 2026-12-15 (speed-up)
- discover: genomes streamed once in large blocks (no second read for the genome check; gene regions kept from the
  first pass), species processed in parallel (`--jobs`), faster built-in Smith-Waterman (same algorithm and
  tie-breaking), ortholog step parallel over clusters. `runtime.tsv` added.
- `--aligner parasail` optional (not default: different tie-breaking changed 8 rows of the 9-species panel).
- Outputs unchanged: exons.tsv, clusters.tsv, missing.tsv byte-identical to the previous version on the 9-species
  panel in both --mode ortholog and --mode flank; verify mode untouched.
- 9-species panel: 263 s -> 125 s on 4 cores; 232 s on 2 cores (Colab-like); peak memory 4.4 GB -> 1.1 GB per process.
