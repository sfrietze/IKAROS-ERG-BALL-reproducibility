#!/bin/bash
#SBATCH --job-name=PECA_bulk_diff
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=logs/PECA_bulk_diff_%j.out
#SBATCH --error=logs/PECA_bulk_diff_%j.err

set -euo pipefail

BASE="/netfiles/fcarr_lab/ATC/PECA/PECA-master"
cd "$BASE"

mkdir -p logs

module load matlab

GROUP1="bulk_IK6.txt"
GROUP2="bulk_WT.txt"
RESULT_DIR="Results/CompareGroup_${GROUP1}_${GROUP2}"

if [[ -e "$RESULT_DIR" ]]; then
    echo "Result directory already exists: $RESULT_DIR"
    echo "Move or rename it before rerunning."
    exit 1
fi

for SAMPLE in PDX2 MXP5 LAX7 LAX7R MXP2 SF05 IAH8R ICN1 JFK10R
do
    test -f "Results/${SAMPLE}/TFName.txt"
    test -f "Results/${SAMPLE}/TGName.txt"
    test -f "Results/${SAMPLE}/TFTG_regulationScore.txt"
    test -f "Input/${SAMPLE}.txt"
done

echo "Starting bulk IK6 versus WT PECA comparison"
date

bash PECA_compare_dif_multiple.sh \
    "$GROUP1" \
    "$GROUP2" \
    human

echo "Finished bulk IK6 versus WT PECA comparison"
date

echo
echo "Generated networks:"
find "$RESULT_DIR" -maxdepth 1 -type f \
    \( -name '*network.txt' -o -name '*module.txt' \) \
    -printf '%f\n' | sort

echo
echo "Edge counts:"
wc -l \
    "$RESULT_DIR/${GROUP1}_specific_network.txt" \
    "$RESULT_DIR/${GROUP2}_specific_network.txt" \
    "$RESULT_DIR/${GROUP1}_${GROUP2}_common_network.txt"
