#!/bin/bash
#SBATCH --job-name=F7G_comotif
#SBATCH --output=output/figure7/final/Figure7G_comotif_%j.out
#SBATCH --error=output/figure7/final/Figure7G_comotif_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

set -euo pipefail

cd ~/projects/BALL/ms_repo/ms_repo_rebuild

Rscript code/figure7/final/04t_compare_Figure7G_ERG_comotif_context.R
