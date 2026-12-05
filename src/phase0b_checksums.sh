#!/usr/bin/env bash
# Verify raw SCG-RHC files (sha256, PhysioNet SHA256SUMS.txt) and CODE-15% parts 0-2 (md5, Zenodo) that are on disk now.
# Writes results/phase0b_checksums.txt. Files still downloading are listed as missing or mismatched.
cd "$(dirname "$0")/.."; o=results/phase0b_checksums.txt; : > $o
for k in macLabData wearable_patch; do
  ok=0; bad=0; miss=0; badl=""
  while read -r h f; do
    p=data/raw/scg_rhc/$f
    if [ ! -f "$p" ]; then miss=$((miss+1)); elif [ "$(sha256sum "$p" | cut -c1-64)" = "$h" ]; then ok=$((ok+1)); else bad=$((bad+1)); badl="$badl ${f##*/}"; fi
  done < <(tr -d '\r' < data/raw/scg_rhc/SHA256SUMS.txt | grep " raw_data/$k/")
  echo "$k: listed $((ok+bad+miss)), sha256 OK $ok, mismatch or partial $bad [$badl ], not on disk $miss" >> $o
done
for p in "0 2bed0dc753d16beef8c2f7627e2b6ea4" "1 b32446cdb93247d07550509a204a061d" "2 e2862a75eeb6245b148c6c520245c0e0"; do set -- $p
  f=data/raw/code15/exams_part$1.zip; [ "$(md5sum $f | cut -c1-32)" = "$2" ] && echo "CODE-15% part$1: md5 OK" >> $o || echo "CODE-15% part$1: md5 MISMATCH" >> $o
done
echo "checked $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> $o; cat $o
