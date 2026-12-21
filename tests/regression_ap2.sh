#!/bin/bash
# AP2 regression test: mexverify verify on the 6 Solanaceae inputs must reproduce the preprint calls
# (genome-only layer, 383 loci: annotation_error 62, consistent 294, real_degeneration 11, undetermined 16;
#  after the RNA layer the preprint reports 63/13/11/296 - see ap2_preprint_calls_afterRNA.tsv).
# usage: regression_ap2.sh <engine=pipeline v2 folder> <genomes_dir> <work_dir>
set -e
ENGINE=$1; GD=$2; WORK=$3; HERE=$(cd "$(dirname "$0")"; pwd)
mexverify verify --engine "$ENGINE" --genomes "$GD" --work "$WORK/work" --out "$WORK/out" --preset AP2-VYL --config presets/paper.env
python3 - "$HERE/reference/ap2_preprint_calls_genome_only.tsv" "$WORK/out/all_calls.tsv" <<'P'
import sys, csv
ref = {(r['species'], r['locus_id']): (r['call'], r['error_type']) for r in csv.DictReader(open(sys.argv[1]), delimiter='\t')}
new = {(r['species'], r['locus_id']): (r['call'], r['error_type']) for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
diff = [(k, ref.get(k), new.get(k)) for k in sorted(set(ref) | set(new)) if ref.get(k) != new.get(k)]
for d in diff: print('DIFF', *d, sep='\t')
print(f'{len(ref)} reference loci, {len(new)} new loci, {len(diff)} differences')
sys.exit(1 if diff else 0)
P
