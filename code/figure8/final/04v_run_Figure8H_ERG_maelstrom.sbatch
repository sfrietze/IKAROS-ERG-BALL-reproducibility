#!/bin/bash
#SBATCH --job-name=F7G_maelstrom
#SBATCH --output=output/figure8/final/Figure8H_maelstrom_%j.out
#SBATCH --error=output/figure8/final/Figure8H_maelstrom_%j.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G

set -euo pipefail

cd ~/projects/BALL/ms_repo/ms_repo_rebuild

source /slipstream_old/home/sethandy/miniconda3/etc/profile.d/conda.sh
conda activate gimme_env

INPUT="output/figure8/final/source_data/Figure8H_ERG_Opposite_vs_Concordant_maelstrom_input.tsv"
OUT="output/figure8/final/maelstrom_ERG_Opposite_vs_Concordant"

rm -rf "$OUT"

echo "===== GIMMEMOTIFS VERSION ====="
gimme --version || true

echo "===== INPUT ====="
wc -l "$INPUT"
head "$INPUT"

echo "===== MAELSTROM ====="
gimme maelstrom \
    "$INPUT" \
    hg38 \
    "$OUT"

echo "===== OUTPUT ====="
ls -lh "$OUT"

echo "===== FINAL RESULTS ====="
head -30 "$OUT/final.out.txt"
