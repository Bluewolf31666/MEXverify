#!/bin/bash
# usage: check.sh <discover output dir>  -> compares calls and repaired proteins with the expected files
# exits 1 if any comparison fails
here=$(cd "$(dirname "$0")" && pwd); out=$1; fail=0
if [ ! -f "$out/missing.tsv" ]; then echo "missing.tsv not found in '$out'"; exit 1; fi
if cut -f2,3,4,10,12,13 "$out/missing.tsv" | diff - "$here/expected_missing.tsv"; then echo "missing.tsv calls: OK"; else echo "missing.tsv calls: DIFFER"; fail=1; fi
if diff "$out/repaired.faa" "$here/expected_repaired.faa"; then echo "repaired.faa: OK"; else echo "repaired.faa: DIFFER"; fail=1; fi
# optional RNA layer: checked only if <out>/rna.tsv exists
if [ -f "$out/rna.tsv" ]; then
  if cut -f1-12,14,15 "$out/rna.tsv" | diff - "$here/expected_rna.tsv"; then echo "rna.tsv calls: OK"; else echo "rna.tsv calls: DIFFER"; fail=1; fi
fi
exit $fail
