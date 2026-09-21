#!/usr/bin/env bash
#SBATCH --job-name=Fig4B_heatmap
#SBATCH --output=logs/Fig4B_heatmap_%j.out
#SBATCH --error=logs/Fig4B_heatmap_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G

set -euo pipefail

mkdir -p logs

command -v plotHeatmap >/dev/null 2>&1 || {
  echo "ERROR: plotHeatmap is not available on PATH"
  exit 1
}

echo "Host: $(hostname)"
echo "Started: $(date)"
echo "plotHeatmap: $(command -v plotHeatmap)"
plotHeatmap --version
echo

bash code/figure4_chromatin/figures/05_plot_Figure4B_signal_heatmap.sh

echo
echo "Finished: $(date)"
