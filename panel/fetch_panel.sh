#!/bin/bash
# Download the nine-species panel used in the MEXverify paper, check every file and write samples.tsv.
# usage: bash panel/fetch_panel.sh <target_dir>
# About 4.5 GB of downloads. Checksums are MD5 of the decompressed content (robust to re-compression).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
dest=${1:?usage: fetch_panel.sh <target_dir>}
mkdir -p "$dest"; dest=$(cd "$dest" && pwd)
fail=0
while IFS=$'\t' read -r sp role file md5 url; do
  [ "$sp" = "species" ] && continue
  mkdir -p "$dest/$sp"
  out="$dest/$sp/$file"
  if [ ! -s "$out" ]; then
    echo "downloading $sp $file"
    curl -fsSL --retry 3 -o "$out.part" "$url" && mv "$out.part" "$out"
  fi
  if [ "$role" = "gff_tar" ]; then
    # RAP-DB representative annotation: transcripts.gff inside the archive is the annotation used
    tar -xzf "$out" -C "$dest/$sp" IRGSP-1.0_representative/transcripts.gff
    got=$(md5sum < "$dest/$sp/IRGSP-1.0_representative/transcripts.gff" | cut -c1-32)
  else
    got=$(gzip -cdf "$out" | md5sum | cut -c1-32)
  fi
  if [ "$got" = "$md5" ]; then echo "  $sp $role OK"; else echo "  $sp $role CHECKSUM DIFFERS ($got, expected $md5)"; fail=1; fi
done < "$here/panel_files.tsv"
python3 - "$here/panel_files.tsv" "$dest" <<'P'
import sys, csv, collections
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
d = collections.OrderedDict()
for r in rows:
    f = r["file"] if r["role"] != "gff_tar" else "IRGSP-1.0_representative/transcripts.gff"
    d.setdefault(r["species"], {})["gff" if r["role"].startswith("gff") else "genome"] = f"{r['species']}/{f}"
with open(f"{sys.argv[2]}/samples.tsv", "w") as w:
    w.write("species\tgenome\tannotation\n")
    for sp, x in d.items():
        w.write(f"{sp}\t{x['genome']}\t{x['gff']}\n")
print(f"wrote {sys.argv[2]}/samples.tsv")
P
if [ $fail -ne 0 ]; then
  echo "Some files differ from the versions used in the paper (a source may have re-released them); results may differ."
  exit 1
fi
echo "All files match. Run:"
echo "  mexverify discover --samples $dest/samples.tsv --hmm presets/TF_PlantTFDB_noaux.hmm --out panel_out --cpu 4"
echo "  bash panel/check_panel.sh panel_out"
