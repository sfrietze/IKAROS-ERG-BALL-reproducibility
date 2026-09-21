#!/usr/bin/env bash
#SBATCH --job-name=Fig4B_matrix
#SBATCH --output=logs/Fig4B_matrix_%j.out
#SBATCH --error=logs/Fig4B_matrix_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00

set -euo pipefail

mkdir -p logs

command -v computeMatrix >/dev/null 2>&1 || {
  echo "ERROR: computeMatrix is not available on PATH"
  exit 1
}

echo "Host: $(hostname)"
echo "Started: $(date)"
echo "computeMatrix: $(command -v computeMatrix)"
computeMatrix --version
echo

bash code/figure4_chromatin/signal/04_compute_Figure4B_signal_matrix.sh

echo
echo "Finished: $(date)"
