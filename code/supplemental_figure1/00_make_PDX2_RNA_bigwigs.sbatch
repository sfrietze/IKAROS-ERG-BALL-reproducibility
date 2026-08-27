#!/bin/bash
#SBATCH --job-name=S1B_PDX2_RNA
#SBATCH --output=output/supplemental_figure1/S1B_PDX2_RNA_%j.out
#SBATCH --error=output/supplemental_figure1/S1B_PDX2_RNA_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G

set -eo pipefail

source /slipstream_old/home/sethandy/miniconda3/etc/profile.d/conda.sh
conda activate deepToolsEnv2

cd ~/projects/BALL/ms_repo/ms_repo_rebuild

bash code/supplemental_figure1/00_make_PDX2_RNA_bigwigs.sh
