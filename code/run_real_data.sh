#!/bin/bash
set -e
cd "$(dirname "$0")/.."

Rscript code/real_data/vt_catalog_10.R
Rscript code/real_data/vt_catalog_26.R
Rscript code/real_data/vt_catalog_26_dedup.R

configs() { Rscript -e "k <- $1; cat(paste0(k, '_', $2), sep = ',')"; }

run() {
  local name=$1 data=$2 label=$3 cfg=$4 all=$5
  local out=results/real/$name
  ALL_GRAPHS=$all WRITE_CSV=FALSE RUN_CONFIGS=$cfg DATA_NAME=$data OUTPUT_DIR=$out \
    Rscript code/real_data/coupling_experiment.R > $out.log 2>&1
  mv $out.log $out/run_log.txt
  ALL_GRAPHS=$all IN_DIR=$out DATA_LABEL="$label" Rscript code/real_data/analysis.R > $out/stats_log.txt 2>&1
  Rscript code/real_data/equivalence_vs_complete.R $name > $out/equivalence_log.txt 2>&1
  Rscript code/real_data/figures_per_dataset.R $out "$label" > $out/figures_log.txt 2>&1
}

run dry_bean drybean  "Dry Bean, 5 classes"    "$(configs 5 '4:10')"   TRUE
run satimage satimage "Satimage, 6 classes"    "$(configs 6 '5:15')"   TRUE
run segment  segment  "Segment, 7 classes"     "$(configs 7 '6:21')"   TRUE
run mnist    mnist    "MNIST, 10 classes"      "$(configs 10 'seq(10, 45, 5)')" FALSE
run catalan  catalan  "Catalan, 10 speakers"   "$(configs 10 'seq(10, 45, 5)')" FALSE
run letter   letter   "Letter, 26 classes"     "$(configs 26 'seq(26, 325, 13)')" FALSE

Rscript code/real_data/summary_by_config.R
Rscript code/real_data/l1_vs_l2.R
