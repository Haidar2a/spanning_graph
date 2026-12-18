#!/bin/bash
set -e
cd "$(dirname "$0")/.."

python3 code/simulation/make_regular_types_k10.py

for kappa in 4 8 16; do
  out=results/simulation/kappa$kappa
  mkdir -p $out
  KAPPA=$kappa OUTPUT_DIR=$out/all_graphs_k4_7 Rscript code/simulation/all_graphs_k4_7.R > $out/run_log_all_graphs_k4_7.txt 2>&1
  KAPPA=$kappa OUTPUT_DIR=$out/all_connected_6_9_7_14 Rscript code/simulation/all_connected_6_9_7_14.R > $out/run_log_6_9_7_14.txt 2>&1
  KAPPA=$kappa OUTPUT_DIR=$out/VT_vs_nonVT_8_9 Rscript code/simulation/vt_vs_nonvt_8_9.R > $out/run_log_8_9.txt 2>&1
  KAPPA=$kappa OUTPUT_DIR=$out/VT_vs_nonVT_10 Rscript code/simulation/vt_vs_nonvt_10.R > $out/run_log_10.txt 2>&1
done

Rscript code/simulation/summarise_k4_9.R
Rscript code/simulation/summarise_k10.R
Rscript code/simulation/run_means_6_9_7_14.R
