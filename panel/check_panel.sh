#!/bin/bash
# usage: check_panel.sh <discover output dir>  -> compares the nine-species calls with the paper's; exits 1 on difference
here=$(cd "$(dirname "$0")" && pwd); out=$1
[ -f "$out/missing.tsv" ] || { echo "missing.tsv not found in '$out'"; exit 1; }
if cut -f1-4,10,11,14-16 "$out/missing.tsv" | diff - "$here/expected_missing.tsv"; then
  echo "missing.tsv: OK ($(awk -F'\t' '$5=="missing_exon_in_genome"' "$here/expected_missing.tsv" | wc -l) missing_exon_in_genome calls)"
else echo "missing.tsv: DIFFER"; exit 1; fi
