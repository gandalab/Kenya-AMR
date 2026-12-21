#!/bin/bash
# Runs Snakemake itself as a small, long job. Works from any folder:
#   sbatch /storage/group/evk5387/default/kenya-amr-final/profiles/roar/submit.sbatch
#SBATCH --job-name=kenya-final
#SBATCH --account=one_sc_default
#SBATCH --partition=sla-prio
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/evk5387/kenya-amr-final/controller_%j.out

set -eo pipefail
cd /storage/group/evk5387/default/kenya-amr-final
source /storage/work/evk5387/miniforge3/bin/activate
conda activate smk9
export PATH=/storage/work/evk5387/miniforge3/condabin:$PATH
export CONDA_EXE=/storage/work/evk5387/miniforge3/bin/conda
snakemake --profile profiles/roar
