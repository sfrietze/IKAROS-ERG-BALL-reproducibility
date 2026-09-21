#!/usr/bin/env bash
set -euo pipefail

# Figure 4B uses the validated Figure 3A peak classifications.
#
# C1 = IKAROS CON-specific
# C2 = IKAROS IK1-specific
# C3 = IKAROS shared
# C4 = ERG CON-specific
# C5 = ERG IK1-specific
# C6 = ERG shared
#
# ERG "shared" is represented by overlap instances,
# matching the Figure 3A count of 1107.

out="data/figure4_chromatin/regions"
mkdir -p "$out"

cp data/figure4_chromatin/ikaros/IKAROS_CON_specific.bed \
   "$out/C1_IKAROS_CON_specific.bed"

cp data/figure4_chromatin/ikaros/IKAROS_IK1_specific.bed \
   "$out/C2_IKAROS_IK1_specific.bed"

cp data/figure4_chromatin/ikaros/IKAROS_shared.bed \
   "$out/C3_IKAROS_shared.bed"

cp output/figure4_chromatin/peak_groups/ERG_CON_specific.bed \
   "$out/C4_ERG_CON_specific.bed"

cp output/figure4_chromatin/peak_groups/ERG_IK1_specific.bed \
   "$out/C5_ERG_IK1_specific.bed"

cp output/figure4_chromatin/peak_groups/ERG_shared_overlap_instances.bed \
   "$out/C6_ERG_shared.bed"

echo
echo "Figure 4B region counts"
echo "======================="

for f in "$out"/*.bed; do
    printf "%-55s %8d\n" "$(basename "$f")" "$(wc -l < "$f")"
done

# Fail loudly if Figure 3A provenance changes.
expected=(1228 2253 881 996 155 1107)

files=(
  "$out/C1_IKAROS_CON_specific.bed"
  "$out/C2_IKAROS_IK1_specific.bed"
  "$out/C3_IKAROS_shared.bed"
  "$out/C4_ERG_CON_specific.bed"
  "$out/C5_ERG_IK1_specific.bed"
  "$out/C6_ERG_shared.bed"
)

for i in "${!files[@]}"; do
    observed=$(wc -l < "${files[$i]}")
    if [[ "$observed" -ne "${expected[$i]}" ]]; then
        echo "ERROR: $(basename "${files[$i]}") has $observed regions; expected ${expected[$i]}" >&2
        exit 1
    fi
done

echo
echo "All Figure 4B region counts validated."
