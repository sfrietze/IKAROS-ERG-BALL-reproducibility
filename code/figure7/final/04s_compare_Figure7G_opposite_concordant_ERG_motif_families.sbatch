#!/bin/bash
#SBATCH --job-name=F7G_motiffam
#SBATCH --output=output/figure7/final/Figure7G_motif_family_%j.out
#SBATCH --error=output/figure7/final/Figure7G_motif_family_%j.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

set -euo pipefail

cd ~/projects/BALL/ms_repo/ms_repo_rebuild

Rscript code/figure7/final/04s_compare_Figure7G_opposite_concordant_ERG_motif_families.R
