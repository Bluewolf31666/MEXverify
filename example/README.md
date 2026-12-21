# MEXverify example data

Gene-region slices (gene ± 2 kb) of five plant genomes, cut from the 9-species development panel. Each slice
is a contig named `<chromosome>_<start>`; the original coordinates are in the FASTA header. GFF3 files keep
the original transcript and gene IDs (mRNA + CDS only).

| Species | Genome / annotation |
|---|---|
| Sl tomato | SL4.0 / ITAG4.0 (Ensembl Plants) |
| St potato | SolTub_3.0 / PGSC (Ensembl Plants) |
| Ca pepper | CM334 ASM51225v2 (Ensembl Plants release 63) |
| At Arabidopsis | TAIR10.1 / RefSeq GCF_000001735.4 |
| Vv grape | PN40024 T2T (PN_T2T) |

Contents: the members of four conserved short-exon clusters (AP2/ERF VYL 9 nt, bHLH IIIf 15 nt, MADS K-box
45 nt, E2F 51 nt) in these species, plus five test models.

## Run

```bash
mexverify discover --samples example/samples.tsv --hmm presets/TF_PlantTFDB_noaux.hmm --out example_out --cpu 2
bash example/check.sh example_out
```

Takes under 1 s on 2 cores (about 0.6 s).

## Expected calls (`expected_missing.tsv`)

| Species | Model | Exon | Verdict |
|---|---|---|---|
| Sl | Solyc07g018290.4.1 (AP2/ERF) | VYL 9 nt | missing_exon_in_genome |
| St | PGSC0003DMT400033569 (bHLH AN1) | SARIQ 15 nt | missing_exon_in_genome |
| Ca | PHT84884 (MADS) | 45 nt | missing_exon_in_genome |
| Ca | PHT92393 (bHLH JAF13) | 15 nt | not_found |
| At | NM_201881.2 (E2F3, AT2G36010) | 51 nt | in_other_isoform |

All other family members in the example carry their conserved exons. `expected_repaired.faa` holds the three repaired
proteins.

## Optional RNA layer

`rna/` holds splice-junction tables (slice coordinates) for the three `missing_exon_in_genome` calls, taken from public
RNA-seq runs of the development panel. `rna_samples.tsv` lists them. `expected_rna.tsv` gives the expected result:
all three are `annotation_error`. The potato call is supported only by samples of another cultivar, so it carries
the cultivar note.
