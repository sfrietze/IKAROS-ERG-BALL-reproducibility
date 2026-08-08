#!/bin/bash
#SBATCH --job-name=PECA_IK1_diff
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/PECA_IK1_diff_%j.out
#SBATCH --error=logs/PECA_IK1_diff_%j.err

set -eo pipefail

cd /netfiles/fcarr_lab/ATC/PECA/PECA-master
mkdir -p logs

module load matlab
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate peca_env

export PATH="/gpfs1/home/s/f/sfrietze/mambaforge/envs/peca_env/bin:${PATH}"

echo "Starting MXP5 differential comparison"
date
bash PECA_compare_dif.sh MXP5_CON MXP5_IK1 human
date

echo "Starting PDX2 differential comparison"
date
bash PECA_compare_dif.sh PDX2_CON PDX2_IK1 human
date

echo "All IK1 versus control comparisons complete"
