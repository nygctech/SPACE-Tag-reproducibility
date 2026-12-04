#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --time=04:00:00
#SBATCH --no-requeue
# Supp Fig 7 k-means version. Peak set = union (deduplicated) of the top N narrow peaks by each of five rankings:
# fold enrichment (col7), width, -log10 p (col8), -log10 q (col9), FE x width.
# Inputs: SPACE-Tag bigWig (03_bam_to_bigwig.sh), SPACE-Tag narrowPeak (04_call_peaks.sh), ATAC-seq bigWig (ATAC_BW).
# Outputs: <out_dir>/union_peaks.bed, n_union.txt, matrix.gz. Software: deepTools 3.5.6 (computeMatrix), GNU coreutils.
# Usage: sbatch 05_make_matrix_union.sh <space_tag_bw> <peaks.narrowPeak> <out_dir> [N]
set -eo pipefail
input_bw=$1; peaks=$2; out=$3; N=${4:-20000}
ref_bw=${ATAC_BW:-"<path to SRR6819238.5.bw from 01_atac_reprocess>"}  # ATAC-seq bigWig (set ATAC_BW)
for f in "$input_bw" "$peaks" "$ref_bw"; do [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }; done
# deepTools 3.5.6 (Lmod module; with deepTools 3.5.6 already on PATH, remove this line)
module load deeptools/3.5.6
mkdir -p "$out"; t="$out/tmp_rank"; mkdir -p "$t"
set +o pipefail
sort -k7,7gr "$peaks" | head -n "$N" | cut -f1-3 > "$t/fe.bed"
awk -v OFS='\t' '{print $1,$2,$3,$3-$2}' "$peaks" | sort -k4,4nr | head -n "$N" | cut -f1-3 > "$t/width.bed"
sort -k8,8gr "$peaks" | head -n "$N" | cut -f1-3 > "$t/p.bed"
sort -k9,9gr "$peaks" | head -n "$N" | cut -f1-3 > "$t/q.bed"
awk -v OFS='\t' '{print $1,$2,$3,$7*($3-$2)}' "$peaks" | sort -k4,4gr | head -n "$N" | cut -f1-3 > "$t/fexw.bed"
set -o pipefail
for b in fe width p q fexw; do [ "$(wc -l < "$t/$b.bed")" -eq "$N" ] || { echo "bad $b" >&2; exit 1; }; done
cat "$t"/{fe,width,p,q,fexw}.bed | sort -k1,1 -k2,2n -u | awk -v OFS='\t' '{print $1,$2,$3,"pk"NR}' > "$out/union_peaks.bed"
wc -l < "$out/union_peaks.bed" > "$out/n_union.txt"
computeMatrix reference-point --referencePoint center -R "$out/union_peaks.bed" -S "$ref_bw" "$input_bw" \
  -b 3000 -a 3000 --binSize 50 --skipZeros --samplesLabel ATAC SPACE-Tag -p 8 -o "$out/matrix.gz"
echo done
