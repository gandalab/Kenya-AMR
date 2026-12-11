#!/bin/bash
# Runs the Snakemake controller as a long, light job so it is not killed on the login node.
# Submit from the workflow/ folder of the clone:  sbatch profiles/roar/run_controller.sbatch
#SBATCH --job-name=kenya-smk
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/evk5387/kenya-amr-2026/logs/controller_%j.out

set -euo pipefail
# Miniforge (conda >= 24.7.1, needed by Snakemake 9 --use-conda); the Roar anaconda module has conda 4.11
source /storage/work/evk5387/miniforge3/etc/profile.d/conda.sh
conda activate smk9   # env lives at /storage/work/evk5387/.conda/envs/smk9
# The old Anaconda conda 4.11 (conda init in ~/.bashrc) otherwise shadows Miniforge's conda for Snakemake
export PATH=/storage/work/evk5387/miniforge3/condabin:$PATH
export CONDA_EXE=/storage/work/evk5387/miniforge3/bin/conda
mkdir -p /scratch/evk5387/kenya-amr-2026/logs
snakemake --profile profiles/roar --configfile config/roar.yaml
