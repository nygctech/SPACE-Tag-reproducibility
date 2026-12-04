#!/bin/bash
# Equal-depth counts of one library in the peak set of its mark. Each in-tissue fragment (step 02) is kept with
# probability depth_target / in_tissue_fragments (step 03; GNU awk rand(), seed 20261005), then fragments are counted
# per peak (bedtools intersect -c). Output: one count per line, in the order of the peak BED (step 04).
# A library whose in-tissue depth equals the target is kept whole (probability 1).
#
# Usage: 05_subsample_count.sh IN_TISSUE.bed in_tissue_fragments depth_target PEAKS.bed mm10.fa.fai OUT_counts.txt
# Needs: GNU awk 5.1.0 (the subsample depends on the awk random number generator), bedtools 2.31.1, python3
set -euo pipefail
IN=$1; n=$2; N=$3; PK=$4; FAI=$5; OUT=$6
for f in "$IN" "$PK" "$FAI"; do [[ -s $f ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done
awk --version 2>/dev/null | head -1 | grep -q "GNU Awk" || { echo "ERROR: GNU awk required" >&2; exit 1; }
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
awk '$1 ~ /^chr([0-9]+|X|Y)$/' "$FAI" | cut -f1,2 | sort -k1,1 > "$TMP/genome.txt"
p=$(python3 -c "print($N/$n)")
awk -v p="$p" 'BEGIN{srand(20261005)} rand()<p' "$IN" > "$TMP/sub.bed"
bedtools intersect -c -sorted -g "$TMP/genome.txt" -a "$PK" -b "$TMP/sub.bed" | cut -f4 > "$OUT"
echo "kept $(wc -l < "$TMP/sub.bed") of $n fragments (target $N)"
