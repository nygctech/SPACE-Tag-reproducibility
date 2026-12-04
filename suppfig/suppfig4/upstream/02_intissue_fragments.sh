#!/bin/bash
# In-tissue fragments of one library. Keeps the fragments (output of 01_filter_fragments.sh) whose spot barcode is in
# the in-tissue list of the spatial_multiome_processing pipeline (<pipeline_output>/<library>/filtered_peak_bc_matrix/
# barcodes.tsv; a trailing "-1" is removed) and that lie on chr1-19, chrX or chrY. Prints the number of fragments kept:
# the in-tissue depth of the library used in step 03.
#
# Usage: 02_intissue_fragments.sh <library>.frags.q30bl.bed.gz barcodes.tsv OUT.bed
# Needs: GNU awk, gzip
set -euo pipefail
FR=$1; BC=$2; OUT=$3
for f in "$FR" "$BC"; do [[ -s $f ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done
zcat "$FR" | awk -F'\t' -v B="$BC" 'BEGIN{while((getline l<B)>0){sub(/-1$/,"",l);k[l]=1}} ($4 in k) && $1 ~ /^chr([0-9]+|X|Y)$/' > "$OUT"
wc -l < "$OUT"
