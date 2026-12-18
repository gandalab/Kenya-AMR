#!/bin/bash
# Runs Snakemake itself as a small, long job. From any folder:  sbatch /storage/group/evk5387/default/kenya-amr-hosttest/profiles/roar/submit.sbatch
#SBATCH --job-name=kenya-hosttest
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/evk5387/kenya-amr-hosttest/controller_%j.out

set -eo pipefail
cd /storage/group/evk5387/default/kenya-amr-hosttest
source /storage/work/evk5387/miniforge3/bin/activate
conda activate smk9
export PATH=/storage/work/evk5387/miniforge3/condabin:$PATH
export CONDA_EXE=/storage/work/evk5387/miniforge3/bin/conda
snakemake --profile profiles/roar
