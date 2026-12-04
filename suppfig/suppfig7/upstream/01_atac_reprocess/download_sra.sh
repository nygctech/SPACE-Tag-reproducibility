#!/bin/bash
# Purpose: download the ATAC-seq run from SRA as split FASTQ files.
# Usage: sbatch download_sra.sh SRR6819238 <RAW_DATA_DIR of config.yaml>. Outputs: SRR6819238_1.fastq, SRR6819238_2.fastq.
# Software: sratoolkit (fastq-dump).
#SBATCH --job-name=sra_download
#SBATCH --mem=10G
#SBATCH --cpus-per-task=1

module load sratoolkit
geonumber=$1
outfolder=$2
fastq-dump --split-files -A $geonumber -O $outfolder