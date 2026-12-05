#!/usr/bin/env bash
# Resumable: a file is kept only if its checksum matches; run again after any interruption. One curl at a time.
# Order: CODE-15% parts (Zenodo, fast) -> raw files of the 26 vasodilator records -> all other raw files
# (PhysioNet serves about 250 kB/s per client in total, so the order decides what is usable first).
set -u; cd "$(dirname "$0")/.."; mkdir -p data/raw/code15 data/raw/scg_rhc/raw_data/{macLabData,wearable_patch}
B=https://physionet.org/files/scg-rhc-wearable-database/1.0.0
get(){ curl -fL --retry 10 --retry-delay 5 -C - -o "$2" "$1"; }
for p in "0 2bed0dc753d16beef8c2f7627e2b6ea4" "1 b32446cdb93247d07550509a204a061d" "2 e2862a75eeb6245b148c6c520245c0e0"; do set -- $p
  o=data/raw/code15/exams_part$1.zip; [ -f $o ] && [ "$(md5sum $o | cut -c1-32)" = "$2" ] && { echo "part$1 OK"; continue; }
  get "https://zenodo.org/api/records/4916206/files/exams_part$1.zip/content" $o
  [ "$(md5sum $o | cut -c1-32)" = "$2" ] && echo "part$1 OK" || echo "FAILED part$1"
done
VASO='TRM152.RHC1|TRM158.RHC2|TRM163.RHC1|TRM164.RHC1|TRM166.RHC1|TRM172.RHC1|TRM181.RHC1|TRM198.RHC1|TRM199.RHC1|TRM203.RHC1|TRM215.RHC1|TRM234.RHC1|TRM235.RHC1|TRM243.RHC1|TRM248.RHC1|TRM253.RHC1|TRM254.RHC1|TRM255.RHC1|TRM267.RHC1|TRM268.RHC1|TRM272.RHC1|TRM273.RHC1|TRM274.RHC1|TRM276.RHC1|TRM278.RHC1|TRM279.RHC1'
L=$(tr -d '\r' < data/raw/scg_rhc/SHA256SUMS.txt | grep -E ' raw_data/(macLabData|wearable_patch)/')
PAT="/($VASO)(_macLabData\.txt|\.mat)\$"
{ echo "$L" | grep -E "$PAT"; echo "$L" | grep -vE "$PAT"; } | while read -r h f; do
  o=data/raw/scg_rhc/$f; ok(){ [ -f "$o" ] && [ "$(sha256sum "$o" | cut -c1-64)" = "$h" ]; }
  ok && continue; echo "$f"; get "$B/$f" "$o"
  ok || { rm -f "$o"; get "$B/$f" "$o"; }   # bad partial: one clean retry
  ok && echo "OK $f" || echo "FAILED $f"
done
echo "DONE: check for FAILED lines above"
