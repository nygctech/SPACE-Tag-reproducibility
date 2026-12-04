#!/bin/bash
#SBATCH --job-name=bam2bw_v4
#SBATCH --mem=64G
#SBATCH --cpus-per-task=10
# Purpose: RPGC-normalised, smoothed bigWig from a merged SPACE-Tag BAM.
# Input: combined_topic_<topics>_merged.bam from 02_filter_bams_by_topic.sh (argument 1).
# Output: combined_topic_<topics>_merged.5.bw next to the BAM. Software: deepTools 3.5.6 (bamCoverage).

module load deeptools/3.5.6
module load samtools

sortbam=$1
bw4file=${sortbam%.bam}.5.bw

echo "Generating Smooth-Intense BigWig: $bw4file"

# binSize 20 bp, smoothLength 300 bp
bamCoverage -p 10 \
    --bam "$sortbam" \
    -o "$bw4file" \
    --binSize 20 \
    --smoothLength 300 \
    --normalizeUsing RPGC \
    --effectiveGenomeSize 2150570000 \
    --ignoreForNormalization chrX

echo "Done!"