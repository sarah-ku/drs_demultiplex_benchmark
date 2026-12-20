#!/bin/bash
# Rebuilds the tables behind the paper from the files of the Zenodo record. About ten minutes.
# The Zenodo files are looked for in ../data; set MM_DATA to read them from somewhere else. Tables are written to tables/
# and the working drawings some steps make to figures/ (the published figures are drawn by the code in ../figures).
# Usage: bash run_all.sh      (PY=/path/to/python bash run_all.sh to choose the Python)
set -euo pipefail
cd "$(dirname "$0")"
PY="${PY:-python}"
export MM_REF="${MM_REF:-aln80}" MM_LAYOUT="${MM_LAYOUT:-B}"      # the ground truth and settings of the paper
OUT="${MM_OUT:-$(pwd)}"; case "$OUT" in /*) ;; *) OUT="$(pwd)/$OUT" ;; esac; export MM_OUT="$OUT"   # a relative MM_OUT is taken from this folder
cd scripts
mkdir -p "$OUT/tables" "$OUT/figures" "$OUT/draft"
rm -f "$OUT/tables/numbers.json"           # the register of numbers is rebuilt from nothing
$PY 01_build_cache.py                         # the per-read table, from the files of the Zenodo record
$PY 02_cubes.py                               # read counts by run, true barcode, call and score
$PY 03_calibration.py                         # IVT normalisation and its variants
$PY 04_verify_and_explain.py                  # the same recomputed read by read, as a check
$PY f01_design.py
$PY a15_removed_reads_evidence.py
$PY fS2_removed_reads.py
$PY a16_shipped_vs_rules.py
$PY a17_target_sweep.py
$PY a22_greedy_curves.py
$PY a19_balanced_mirror.py
$PY a21_spikein_recommendation.py
$PY fS9_balanced_mirror.py
$PY f02_defaults.py
$PY f03_offpanel.py
$PY f04_quality.py
$PY a05_tradeoff_tables.py
$PY f05_tradeoff.py
$PY a06_calibration_boot.py
$PY f06_calibration.py
$PY fS8_predicted_curves.py
$PY f07_yield.py
$PY fS1_prep.py
$PY fS1_qc.py
$PY fS2_confusion.py
$PY fS5_calibration_supp.py
$PY a08_prediction_error_all_cutoffs.py
$PY a10_composition_shift.py                  # libraries with one sample thinned
$PY a10_composition_shift.py ivt
$PY a10_composition_shift.py equalised        # the same from equal shares (Figure 6)
$PY a10_composition_shift.py equalised ivt
$PY fS6_composition_shift.py
$PY a09_extra_numbers.py
$PY a11_referee_checks.py
$PY fS1_qc.py
$PY a13_further_checks.py
$PY a18_label_ceiling.py
$PY a20_adapter_labels_checks.py              # the alignment segment tables checked against the per-read table
$PY a12_more_numbers.py
$PY a14_run_level_tests.py
$PY a23_tiers_by_truth.py                    # Figure 4C at every tier, under the ground truth of this run (Supplementary Figure 11)
$PY a24_rates_between_runs.py                # IVT transfer rates between runs and between models (Supplementary Figure 8)
