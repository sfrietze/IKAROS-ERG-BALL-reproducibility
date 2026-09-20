#!/usr/bin/env bash
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

mkdir -p logs/figure7/final

run_r() {
  local script="$1"
  local log="logs/figure7/final/$(basename "${script%.R}").log"
  echo "===== $script ====="
  Rscript "$script" 2>&1 | tee "$log"
}

run_r code/figure7/final/01_plot_Figure7A_differential_loop_heatmap.R
run_r code/figure7/final/02a_build_Figure7BC_RNA_loop_integration.R
run_r code/figure7/final/02b_plot_Figure7B_RNA_MA.R
run_r code/figure7/final/04_plot_Figure7D_MSigDB_pathways.R
run_r code/figure7/final/05_plot_Figure7B_ranked_differential_domains.R
run_r code/figure7/final/06a_analyze_Figure7F_differential_enhancer_anchors.R
run_r code/figure7/final/06b_analyze_Figure7F_TF_peak_states.R
run_r code/figure7/final/06bb_add_Figure7E_CTCF_peak_states.R
run_r code/figure7/final/05d_export_TableS10_enhancer_anchor_statistics.R
run_r code/figure7/final/06c_plot_Figure7F_enhancer_anchor_states.R
run_r code/figure7/final/06d_plot_Figure7E_enhancer_anchor_states.R
run_r code/figure7/final/10_plot_Figure7G_ITGA6_locus.R
run_r code/figure7/final/11_plot_Figure7H_ITGA6_TPM.R
