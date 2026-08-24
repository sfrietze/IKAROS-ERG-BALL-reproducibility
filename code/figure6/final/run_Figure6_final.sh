#!/usr/bin/env bash
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

mkdir -p logs/figure6/final

run_r() {
  local script="$1"
  local log="logs/figure6/final/$(basename "${script%.R}").log"
  echo "===== $script ====="
  Rscript "$script" 2>&1 | tee "$log"
}

run_r code/figure6/final/01_plot_Figure6A_differential_loop_heatmap.R
run_r code/figure6/final/02a_build_Figure6BC_RNA_loop_integration.R
run_r code/figure6/final/02b_plot_Figure6B_RNA_MA.R
run_r code/figure6/final/04_plot_Figure6D_MSigDB_pathways.R
run_r code/figure6/final/05_plot_Figure6E_ranked_differential_domains.R
run_r code/figure6/final/06a_analyze_Figure6F_differential_enhancer_anchors.R
run_r code/figure6/final/06b_analyze_Figure6F_TF_peak_states.R
run_r code/figure6/final/06bb_add_Figure6E_CTCF_peak_states.R
run_r code/figure6/final/05d_export_TableS10_enhancer_anchor_statistics.R
run_r code/figure6/final/06c_plot_Figure6F_enhancer_anchor_states.R
run_r code/figure6/final/06d_plot_Figure6E_enhancer_anchor_states.R
run_r code/figure6/final/10_plot_Figure6G_ITGA6_locus.R
run_r code/figure6/final/11_plot_Figure6H_ITGA6_TPM.R
run_r code/figure6/final/11_plot_FigureS6L_anchor_enrichment_forest.R
