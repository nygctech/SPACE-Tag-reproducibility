#!/bin/bash
# Peak set of one mark: union of the MACS2 broad peaks of the four selected libraries (step 03), standard
# chromosomes only, overlapping peaks merged, ENCODE mm10 blacklist v2 regions removed.
# The broadPeak files are written by the spatial_multiome_processing pipeline for each library
# (<pipeline_output>/<library>/macs2_callpeak/<library>_peaks.broadPeak), with
#   macs2 callpeak --SPMR -B -q 0.05 --keep-dup all -g 1.87e9 -f BAM --slocal 5000 --llocal 50000 --broad
#                  --max-gap 1000 -t <library>.sorted.dedup.bam -n <library>
#
# Usage: 04_union_peaks.sh mm10-blacklist.v2.bed OUT.bed A_peaks.broadPeak B_peaks.broadPeak C_peaks.broadPeak D_peaks.broadPeak
# Needs: bedtools 2.31.1, GNU coreutils, GNU awk
set -euo pipefail
BL=$1; OUT=$2; shift 2
[[ $# -eq 4 ]] || { echo "ERROR: give the four broadPeak files of the mark" >&2; exit 1; }
for f in "$BL" "$@"; do [[ -s $f ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done
cat "$@" | cut -f1-3 | awk '$1 ~ /^chr([0-9]+|X|Y)$/' | sort -k1,1 -k2,2n | bedtools merge -i - \
  | bedtools intersect -v -a - -b "$BL" > "$OUT"
echo "$(wc -l < "$OUT") peaks"
