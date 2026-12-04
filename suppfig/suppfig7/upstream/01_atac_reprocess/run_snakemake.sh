#!/bin/bash
# Purpose: run the ATAC-seq Snakefile in this folder (run from this folder). Inputs: config.yaml, FASTQ files.
# Output: results/04_bigwigs/SRR6819238.5.bw (plus QC, BAMs). Software: Snakemake 7.32.4 in the conda env
#   'spatial_multiome' (environment.yml). Add results/04_bigwigs/SRR6819238.5.bw as the target: rule macs3_callpeak
#   declares an output it never writes, so a run of rule all ends with MissingOutputException.
#SBATCH --job-name=ATAC_Snakemake_Pipeline
#SBATCH --time=24:00:00        # Max time for the entire workflow (e.g., 24 hours)
#SBATCH --mem=64G              # Total memory for the primary Snakemake process
#SBATCH --cpus-per-task=10     # Total cores available to Snakemake for parallel jobs
#SBATCH --nodes=1              # Request a single node
#SBATCH --output=slurm_logs/snakemake_%j.out
#SBATCH --error=slurm_logs/snakemake_%j.err

# --- IMPORTANT: Environment Setup (Simplified for Micromamba Run) ---

# 1. We remove 'source' and 'activate'. The 'micromamba run' command 
#    handles loading the environment and executing the command in one step.

# 2. Create a directory for Slurm logs (if it doesn't exist)
mkdir -p slurm_logs
module load singularity/4.2.2
# --- Snakemake Execution ---

echo "Starting Snakemake workflow..."
echo "Using ${SLURM_CPUS_PER_TASK} cores for the master process and job distribution."

# The main Snakemake command is now wrapped by 'micromamba run'.
# This avoids the "can't modify parent shell" warning and ensures Snakemake
# runs inside the 'spatial_multiome' environment.

# ... (inside run_snakemake.sh)

micromamba run -n spatial_multiome bash -c "snakemake \
    --cores ${SLURM_CPUS_PER_TASK} \
    --rerun-incomplete \
    --latency-wait 300 \
    --reason"
        
# --- Explanation of Micromamba Run ---
# micromamba run -n spatial_multiome: Executes the following command (snakemake)
#                                     while loaded in the 'spatial_multiome' environment.
#                                     This is the cleanest approach for non-interactive scripts.

echo "Snakemake finished."