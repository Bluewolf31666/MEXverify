#!/bin/bash
# Download the nine-species panel used in the MEXverify paper, check every file and write samples.tsv.
# usage: bash panel/fetch_panel.sh <target_dir>
# About 4.5 GB of downloads. Checksums are MD5 of the decompressed content (robust to re-compression).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
dest=${1:?usage: fetch_panel.sh <target_dir>}
mkdir -p "$dest"; dest=$(cd "$dest" && pwd)
fail=0; missing=""
OS_ENSEMBL=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz
OS_UPPER_MD5=95a24b485e944dbc189521dcaecf8275
ZM_ENSEMBL=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/fasta/zea_mays/dna/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.gz
while IFS=$'\t' read -r sp role file md5 url; do
  [ "$sp" = "species" ] && continue
  mkdir -p "$dest/$sp"
  out="$dest/$sp/$file"
  if [ ! -s "$out" ]; then
    echo "downloading $sp $file"
    curl -fsSL --retry 3 -o "$out.part" "$url" && mv "$out.part" "$out" || echo "  download failed: $url"
  fi
  if [ ! -s "$out" ] && [ "$sp" = "Zm" ] && [ "$role" = "genome" ]; then
    # MaizeGDB unreachable: the same B73 NAM-5.0 assembly from Ensembl Plants release 63 (chr 1-10 renamed chr1-chr10,
    # 80 nt per line) is byte-identical to the MaizeGDB file after decompression, so the normal check below applies.
    echo "  using Ensembl Plants copy of Zm-B73-REFERENCE-NAM-5.0"
    curl -fsSL --retry 3 -o "$out.ens.gz" "$ZM_ENSEMBL" && python3 - "$out.ens.gz" "$out" <<'P' || { echo "  download failed: $ZM_ENSEMBL"; rm -f "$out"; }
import sys, gzip
with gzip.open(sys.argv[1], "rt") as f, gzip.open(sys.argv[2], "wt", compresslevel=1) as w:
    buf, name = [], None
    def flush():
        if name is None:
            return
        s = "".join(buf); w.write(">" + name + "\n")
        for j in range(0, len(s), 80): w.write(s[j:j + 80] + "\n")
    for line in f:
        if line[0] == ">":
            flush(); n = line[1:].split()[0]; name = "chr" + n if n.isdigit() else n; buf = []
        else:
            buf.append(line.strip())
    flush()
P
    rm -f "$out.ens.gz"
  fi
  if [ ! -s "$out" ] && [ "$sp" = "Os" ] && [ "$role" = "genome" ]; then
    # RAP-DB unreachable: take the same IRGSP-1.0 assembly from Ensembl Plants release 63 (chr 1-12 renamed
    # chr01-chr12, 60 nt per line). RAP-DB soft-masks repeats and Ensembl does not, so this copy is checked
    # against the upper-case md5 of the RAP-DB file. MEXverify reads genomes in upper case.
    echo "  using Ensembl Plants copy of IRGSP-1.0"
    curl -fsSL --retry 3 -o "$out.ens.gz" "$OS_ENSEMBL" && python3 - "$out.ens.gz" "$out" <<'P' || { echo "  download failed: $OS_ENSEMBL"; rm -f "$out"; }
import sys, gzip
recs, cur = {}, None
for line in gzip.open(sys.argv[1], "rt"):
    if line[0] == ">":
        n = line[1:].split()[0]; cur = n if n.isdigit() else None
        if cur: recs[cur] = []
    elif cur: recs[cur].append(line.strip())
with gzip.open(sys.argv[2], "wt", compresslevel=1) as w:
    for i in range(1, 13):
        s = "".join(recs[str(i)]); w.write(">chr%02d\n" % i)
        for j in range(0, len(s), 60): w.write(s[j:j + 60] + "\n")
P
    rm -f "$out.ens.gz"
  fi
  if [ ! -s "$out" ]; then  # go on with the other files
    echo "  $sp $role MISSING"; missing="$missing $sp/$file"; continue
  fi
  if [ "$role" = "gff_tar" ]; then
    # RAP-DB representative annotation: transcripts.gff inside the archive is the annotation used
    tar -xzf "$out" -C "$dest/$sp" IRGSP-1.0_representative/transcripts.gff
    got=$(md5sum < "$dest/$sp/IRGSP-1.0_representative/transcripts.gff" | cut -c1-32)
  else
    got=$(gzip -cdf "$out" | md5sum | cut -c1-32)
    if [ "$sp" = "Os" ] && [ "$role" = "genome" ] && [ "$got" != "$md5" ] && \
       [ "$(gzip -cdf "$out" | tr a-z A-Z | md5sum | cut -c1-32)" = "$OS_UPPER_MD5" ]; then
      echo "  Os genome sequence identical to RAP-DB (upper-case md5)"; got=$md5
    fi
  fi
  if [ "$got" = "$md5" ]; then echo "  $sp $role OK"; else echo "  $sp $role CHECKSUM DIFFERS ($got, expected $md5)"; fail=1; fi
done < "$here/panel_files.tsv"
if [ -n "$missing" ]; then
  echo "Not downloaded:$missing"
  echo "Run this script again later (files already there are kept), or put these files in $dest yourself."
  exit 1
fi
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
echo "  mexverify discover --samples $dest/samples.tsv --hmm presets/TF_PlantTFDB_noaux.hmm --out panel_out --cpu 4 --splice off --search pooled   # without the last two options in 1.0.x"
echo "  bash panel/check_panel.sh panel_out"
