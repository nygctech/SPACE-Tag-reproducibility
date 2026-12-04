#!/bin/bash
#SBATCH --job-name=call_peaks
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
# Purpose: narrow peaks on the pooled, topic-filtered SPACE-Tag reads (no control). The two marks use different
#   peak callers and settings, one branch per mark.
# Input: combined_topic_<topics>_merged.bam from 02_filter_bams_by_topic.sh. Output: narrowPeak, xls, summits in OUTDIR.
# Software: H3K27ac MACS2 2.2.9.1 (Lmod 'macs2'); H3K27me3 MACS3 3.0.3b (Lmod MACS3/3.0.3).
# Usage: sbatch 04_call_peaks.sh H3K27ac|H3K27me3 <combined_topic_*_merged.bam> [OUTDIR]

MARK=$1
if [ -z "$2" ]; then echo "Error: No BAM file provided." >&2; exit 1; fi
case "$MARK" in
  H3K27ac)
    BAM_FILE=$2                                               # combined_topic_3_5_6_merged.bam
    BASENAME=$(basename "${BAM_FILE}" .bam)
    OUT_PEAKS=${3:-$(dirname "${BAM_FILE}")/peaks_macs2}     # default: <BAM folder>/peaks_macs2
    OUT_QC=${3:-$(dirname "${BAM_FILE}")/qc_metrics}         # default: <BAM folder>/qc_metrics (MACS2 log)
    # Human (hg38) Effective Genome Size for MACS2
    MACS2_GENOMESIZE="2.7e9"
    FRAGMENT_EXT_SIZE=200
    mkdir -p ${OUT_PEAKS} ${OUT_QC}
    module load macs2
    macs2 callpeak \
        -t "${BAM_FILE}" \
        -f BAM \
        -g "${MACS2_GENOMESIZE}" \
        -n "${BASENAME}" \
        --outdir "${OUT_PEAKS}" \
        -q 0.05 \
        --keep-dup all \
        --call-summits \
        --nomodel --extsize "${FRAGMENT_EXT_SIZE}" 2> "${OUT_QC}/${BASENAME}_macs2.log"
    ;;
  H3K27me3)
    BAM_INPUT=$2                                              # combined_topic_7_merged.bam
    # the .dedup.bam suffix does not match, so SAMPLE keeps ".bam": output prefix combined_topic_7_merged.bam_narrow
    SAMPLE=$(basename "$BAM_INPUT" .dedup.bam)
    OUTDIR=${3:-$(dirname "$BAM_INPUT")}                      # default: folder of the BAM
    GENOME_SIZE="mm"
    FDR="0.05"
    mkdir -p "$OUTDIR"
    module load MACS3/3.0.3 || echo "Warning: Module load failed."
    macs3 callpeak \
        -t "$BAM_INPUT" \
        -f BAM \
        -g "$GENOME_SIZE" \
        -q "$FDR" \
        --nolambda \
        --nomodel \
        --extsize 147 \
        --outdir "$OUTDIR" \
        -n "${SAMPLE}_narrow"
    ;;
  *) echo "usage: sbatch 04_call_peaks.sh H3K27ac|H3K27me3 <bam> [OUTDIR]" >&2; exit 1 ;;
esac
