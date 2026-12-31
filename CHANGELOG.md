# Changelog

## 2.2.0 (2026-12-31)
- discover writes below_identity_limit.tsv: gene models left out because less than 55% of the residues around the expected
  exon agree with the partner. Until now they were dropped without a record. The column genome_check says whether the genome holds
  the exon; it makes no call.
- discover `--next-partners` (off by default): when the best-scoring partner does not show the gap or is below the limit, the
  partners in the other species are tried in the order of their scores.
- discover `--min-local-identity` (default 0.55, as before): the limit as an option. Other values are not validated.
- New command `suggest-species`: lists the nearest species with a RefSeq annotation, and equally near or nearer ones with a
  GenBank annotation only, from NCBI taxonomy and assembly files that the user downloaded. It fetches nothing. It warns when a listed
  annotation has more than 200,000 protein-coding genes.
- With the default settings the calls, the repaired models and all other tables are those of 2.1.0.
- Evidence and figures: docs/release-notes-2.2.0.md.

## 2.1.0 (2026-12-30)
- New command `grade-alignments`: reads the user's own miniprot or Spaln alignments of related species' proteins and
  grades the short exons missing from an annotation by the number of relatives that support them (`strong`, `weak`,
  `single`, `cannot_judge`). No exon is dropped for its grade, no aligner is run and nothing is downloaded. The table
  can be read by `rna`.
- discover: missing.tsv has two more columns, n_support (species with the exon, without the target) and support_grade
  (`strong` 3 or more, `weak` 2, `single` 1). They follow `confidence`; with the optional evidence columns they come
  before those.
- discover writes cannot_judge.tsv: transcripts with orthologues in fewer than `--min-species` species and no row in
  missing.tsv. Finding nothing there says little. species_summary.tsv has two more columns at the end,
  missing_exons_not_strong (calls graded `weak` or `single`) and cannot_judge.
- discover `--relaxed` (off by default): short for `--min-species 2 --max-len-diff 0.2`.
- With the default settings the calls and repaired models are those of 2.0.0.
- README: how to choose species, and what a result does not say. Evidence and figures: docs/release-notes-2.1.0.md.

## 2.0.0 (2026-12-25)
Based on 1.0.2. The first major version made for all genes of plants and animals; 1.0.x stays the version of the
nine-species plant transcription-factor study.
- discover `--splice {label,filter,off}` (default label): splice-site score trained on each species' own annotation
  (cut-off: 95% of annotated exons <= 51 nt reach it). It breaks ties between equally similar candidates and labels
  calls of exons <= 15 nt with a confidence (`high`/`low`); `filter` drops candidates below the cut-off
  (on the nine-species panel 3 of 34 calls, one of them confirmed by RNA).
- discover `--max-len-diff SHARE` (default 0): also finds missing exons >= 31 nt whose length differs from the
  partner's by whole codons, and counts species with such exons towards `--min-species`.
- missing.tsv has three more columns at the end: length_diff, splice_score, confidence.
- repaired models: of two overlapping calls in one transcript only the better one is inserted.
- New command `pairs`: compares two annotations of the same assembly and lists short exons of the
  reference that the tested annotation splices over, and whether the reference also has a transcript without them.
- Includes 1.0.1 (sequence-name mismatches) and 1.0.2 (no DIAMOND subject limit); too few exons for `--splice` is reported the same way.
- discover `--min-exon` (default 1 = no lower limit, as before).
- discover: gene regions are kept in species/<sp>/regions.bin instead of memory; exons are clustered within
  family set and length; `--aligner numba` (optional) gives the same alignments compiled; isal is used for gzip
  when installed. Outputs unchanged.
- discover: DIAMOND now searches one target species at a time and keeps the best subject, which keeps the output
  small when all genes are searched. A few candidates can differ from the search of all species together
  (`--search pooled`, as in 1.0.2). On the nine-species panel all 34 calls are the same with either.
- discover `--all-genes`: every gene, grouped by reciprocal best hits between species, no HMM needed.
- benchmarks/: deletion benchmarks (exons up to 51 and up to 200 nt) and intron chance-match test. With `--splice off --search pooled` the calls are those of 1.0.2.
- discover, pairs: two options that add columns and change no call, both off by default. `--protein-effect`: whether
  the missing exon changes only its own residues or the reading frame, and how many residues. `--relatives TSV`:
  whether the best-matching proteins of related species carry the exon (supporting information, weak for exons
  <= 15 nt).
- discover, pairs: `--star-junctions`, `--hisat2-junctions` and `--bed-junctions` (off by default) write the introns
  beside each proposed exon for RNA-seq aligners, which otherwise often miss exons of a few nucleotides.
- pairs `--genome`: when the reference has too few exons to learn splice sites, a warning is given and the score
  columns stay empty.
- discover, pairs: a warning when an exon in use borders a gap shorter than 20 nt, which is not an intron. Such gaps
  are never written to the junction lists; tables are unchanged.
- discover: species are read in processes started from the main thread, and one that dies, for example when memory
  runs out, ends the run with a message.
- discover `--incremental` (off by default): DIAMOND searches every pair of species on its own and keeps the results,
  so that a species added later costs only the searches it is part of. Results were the same as without the option in all tests.
- discover writes species_summary.tsv (one row per species: models, missing exons, repaired models, other verdicts).
- discover, pairs, rna write run_info.tsv (version, command, options, versions of DIAMOND and HMMER, time, input files)
  and say so in one line when the output of an earlier run is about to be overwritten.
- discover and rna write their counts as *_mqc.tsv as well, which MultiQC shows without any setting.
- discover: messages show how many species are done ("3 of 7 species").
- colab/: new notebook mexverify_2.0_colab.ipynb (all genes, `pairs`, junction lists); mexverify_discover_colab.ipynb is
  now fixed to 1.0.2.
- panel/fetch_panel.sh goes on when a file cannot be downloaded and lists what is missing.
- docs/: new workflow figure for 2.0, with the optional steps dashed.
- paper3/: data and code of the study of short exons in 24 species (statistics plan, candidates, RNA junction counts,
  results per exon, and the code and tables of all figures). Not part of the installed package.


## 1.0.2 (2026-12-23)
- discover: the all-vs-all DIAMOND search no longer stops at 500 targets per query (`--max-target-seqs 0`). In
  large families, same-species paralogs could otherwise fill the list and hide another species' best hit without
  a warning. On the 9-species panel 38% of queries reached 500, but no best hit per species changed: all outputs
  and the deletion benchmark are byte-identical to 1.0.1 (and 1.0.0). Cost: DIAMOND step about 20% longer, same memory.


## 1.0.1 (2026-12-23)
- discover: when none of the sequence names in a species' GFF3 matches a sequence name in its genome FASTA
  (for example `chr1` in one file and `1` in the other), the run now stops with an error message that names the
  problem, shows example names from both files and exits with code 1. In 1.0.0 this case hung without a message
  when species ran in parallel (`--cpu`/`--jobs` 2 or more with 2 or more species); with one worker it already
  exited with a shorter message.
- Outputs are unchanged: example and 9-species panel exons/clusters/missing/repaired files are byte-identical
  to 1.0.0. The 1.0.0 benchmark results are not affected (all panel annotations use the genome's sequence names).


## 1.0.0 (2026-12-22)
- Fixes after code review (outputs unchanged: example exons/clusters/missing/repaired/rna and the 9-species rna
  table byte-identical to the previous commit):
  - rna: `--min-reads 0` no longer divides by zero; a warning when a manifest species is not in missing.tsv
    (previously silent `no_rna`); `.BAM` recognised in any letter case.
  - discover `--reuse`: reuses hmmsearch results only when proteins and HMM file are unchanged (MD5 saved in
    `species/<sp>/family.domtbl.inputs`); otherwise hmmsearch runs again.
  - Annotation input documented as GFF3 only (GTF not supported).
  - pyproject.toml: SPDX license expression (setuptools >= 77).
- First release. Version set to 1.0.0; `CITATION.cff` added (author, ORCID, license). Colab notebooks no
  longer need a GitHub token.
- The `verify` command is renamed `locus` (per-locus calls with the AP2 ruleset, Choi 2026). `mexverify verify` is still
  accepted and runs `locus`. Arguments, engine and outputs are unchanged.
- panel/: fetch_panel.sh downloads the nine-species panel (18 files, MD5 of decompressed content in
  panel_files.tsv) and writes samples.tsv; check_panel.sh compares missing.tsv with the paper's calls. Checked: all
  files match the inputs of the reference run; discover on the generated samples.tsv reproduces exons.tsv,
  clusters.tsv and missing.tsv (34 missing_exon_in_genome calls).
- tests/test_units.py (standard library unittest: sequence utilities, genome check on synthetic genes for both
  strands and all verdicts, review note, repaired-output IDs, RNA counting/classes/intervals/junction formats,
  samples parsing, bundled example when HMMER/DIAMOND are present) and a GitHub Actions workflow.
- repaired outputs: one ID per repaired model (`<transcript>.mexv`) in repaired.faa, repaired.cds.fa, repaired.gff3
  and a new `repaired_id` column in repaired.tsv. FASTA headers changed from `<sp>|<transcript>|repaired` to
  `<transcript>.mexv species=<sp> repaired_from=<transcript> status=<status>`. repaired.gff3 gains a gene line
  (original gene ID, spanning its repaired mRNAs) so every mRNA Parent resolves. Sequences, CDS coordinates and
  phases unchanged; exons/clusters/missing.tsv unchanged.
- discover: new last column `note` in `missing.tsv`: `review_recommended` for `missing_exon_in_genome` calls on a 9-nt
  exon with score < 1.0. Verdicts, scores and all other columns and files are unchanged (9-species panel: columns
  1-19 of missing.tsv and exons/clusters/repaired files byte-identical; 2 of 34 calls flagged).
- Usability fixes after the reviewer-style test (2026-12-16); outputs unchanged (example: exons, clusters,
  missing, repaired.* byte-identical):
  - Pre-flight checks with clear messages: samples file missing, columns not tab-separated, input files missing,
    duplicate species codes, HMM file missing, hmmsearch/diamond not on PATH, fewer species than --min-species
    (warning), 0 proteins built for a species (GFF3 seqids vs FASTA headers).
  - verify: --preset also accepts a path to an .env file; relative --config paths are looked up in the current
    directory first, then in the engine. README gains a "verify mode" section (engine v1.0.0, setup, regression).
  - example/check.sh now exits 1 when a comparison fails.
  - runtime.tsv: per-species peak memory now includes child processes (hmmsearch).
  - README: `consensus` column = partner exon peptide in ortholog mode (cluster consensus in flank mode);
    found_aa/score explained, with the short-exon chance-match rate; Colab wording; test status.
  - Colab notebook: USE_EXAMPLE toggle runs the bundled example and check.sh.
- rna (new, optional subcommand): PSI per sample from splice-junction reads at `missing_exon_in_genome` calls
  (STAR SJ.out.tab, 4-column junction TSV, or indexed BAM via optional pysam); classes annotation_error /
  unannotated_alt_splicing_putative / review_low_inclusion / undetermined_rna / no_rna, borderline flag, cultivar
  note. Writes only `rna.tsv`; discover code and outputs unchanged (example check passes).
  Check against the development RNA classification (9-species panel, 34 confirmed calls, round 1-4 junction
  tables): class, best-sample PSI and per-sample counts identical 34/34. Intentional differences from the
  development script, after review (2026-12-16):
  - 95% interval: Wilson on the junction-level proportion min/(min+S), mapped to the PSI scale (the development
    script counted inclusion reads twice, giving too-narrow intervals). Lower bounds move by <= 0.04.
  - borderline is tested in every qualifying sample, not only the deepest one: adds Zm00001eb144510
    (SRR1170972, PSI 0.96); St 018306 and Ca PHT74855 stay flagged. Classes unchanged.
  - cultivar note also for mixed evidence ("includes cultivar-mismatched samples: ..."): Sl 05g051380,
    St 018306, Vv 023549; blank cultivar_match now means "unknown" and counts as mismatched.
  Example data gains `rna_samples.tsv`, `rna/` junction tables and `expected_rna.tsv`.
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
