#!/bin/bash
# Runs the Snakemake controller as a long, light job so it is not killed on the login node.
# Submit from the workflow/ folder of the clone:  sbatch profiles/roar/run_controller.sbatch
#SBATCH --job-name=kenya-smk
#SBATCH --account=open
#SBATCH --partition=open
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/evk5387/kenya-amr-2026/logs/controller_%j.out

set -euo pipefail
module load anaconda
conda activate workflow_env
mkdir -p /scratch/evk5387/kenya-amr-2026/logs
snakemake --profile profiles/roar --configfile config/roar.yaml
