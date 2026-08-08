#!/usr/bin/env bash
#SBATCH --job-name=atac_counts
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/figure1/03_make_atac_counts.%j.log

set -euo pipefail

cd /slipstream_old/home/sethandy/projects/BALL/ms_repo/ms_repo_rebuild

source /slipstream_old/home/sethandy/miniconda3/etc/profile.d/conda.sh
conda activate atac_counts

which bedtools
which featureCounts

bash code/figure1/03_make_atac_counts.sh
