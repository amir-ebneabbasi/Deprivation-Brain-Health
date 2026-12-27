#!/usr/bin/env bash
set -euo pipefail

# =====================================================================
# Configuration
# =====================================================================
SCRIPT_PATH="/Users/amir/Thesis/deprivation/dep.py"
BASE_DIR="/Users/amir/Thesis/deprivation/ICD"
RESULTS_DIR="${BASE_DIR}/results"

# Data files
ABCD_DATA_FILE="data/Data_ABCD_ComBat.csv"
UKB_MED_DATA_FILE="data/Data_UKB_Imaging_Post_ComBat.csv"
UKB_TOT_DATA_FILE="data/Data_UKB.csv"

# Info files
ABCD_MED_INFO="info/mediation_abcd_50.csv"
ABCD_TOT_INFO="info/mediation_abcd_50_total.csv"
UKB_MED_INFO="info/mediation_50_imd.csv"
UKB_TOT_INFO="info/mediation_50_imd_total.csv"

# Base covariates
ABCD_MED_COVS=(
  PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10
  sex age age2 sex_age age2_sex
  SurfaceHoles
  eTIV
  FD
  FD_max
  income
  education
)

UKB_MED_COVS=(
  PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10
  sex age age2 sex_age age2_sex
  SurfaceHoles
  eTIV
  income
  education
)

ABCD_TOT_COVS=(
  PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10
  sex age age2 sex_age age2_sex
)

UKB_TOT_COVS=(
  PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10
  sex age age2 sex_age age2_sex
)

# Extra covariates: lifestyle
UKB_EXTRA_COVS=(
  diet
  sun
  activity
  sedentary
  social
  sleep
  smoking
  alcohol
)

# Extra covariates: socioeconomic status
SES_EXTRA_COVS=(
  income
  education
)

# Monte Carlo settings
N_DRAWS=100000
MIN_CASES=50
SEED=1
CONTROL_GROUP="no_disease"

mkdir -p "${RESULTS_DIR}"

# =====================================================================
# 1. Core runs
# =====================================================================
OUT_FILE="${RESULTS_DIR}/mc_mediation_abcd.csv"
if [[ -s "${OUT_FILE}" ]]; then
  echo "=== [1/7] ABCD mediation — SKIPPED ==="
else
  echo "=== [1/7] ABCD mediation ==="
  python "${SCRIPT_PATH}" \
    --analysis mediation \
    --dataset abcd \
    --control-group "${CONTROL_GROUP}" \
    --data-dir "${BASE_DIR}" \
    --info-file "${ABCD_MED_INFO}" \
    --data-file "${ABCD_DATA_FILE}" \
    --output-file "${OUT_FILE}" \
    --covariates "${ABCD_MED_COVS[@]}" \
    --n-draws "${N_DRAWS}" \
    --min-cases "${MIN_CASES}" \
    --cluster-col family_id \
    --seed "${SEED}"
fi

OUT_FILE="${RESULTS_DIR}/mc_total_abcd.csv"
if [[ -s "${OUT_FILE}" ]]; then
  echo "=== [2/7] ABCD total — SKIPPED ==="
else
  echo "=== [2/7] ABCD total ==="
  python "${SCRIPT_PATH}" \
    --analysis total \
    --dataset abcd \
    --control-group "${CONTROL_GROUP}" \
    --data-dir "${BASE_DIR}" \
    --info-file "${ABCD_TOT_INFO}" \
    --data-file "${ABCD_DATA_FILE}" \
    --output-file "${OUT_FILE}" \
    --covariates "${ABCD_TOT_COVS[@]}" \
    --n-draws "${N_DRAWS}" \
    --min-cases "${MIN_CASES}" \
    --cluster-col family_id \
    --seed "${SEED}"
fi

OUT_FILE="${RESULTS_DIR}/mc_mediation_ukb.csv"
if [[ -s "${OUT_FILE}" ]]; then
  echo "=== [3/7] UKB mediation — SKIPPED ==="
else
  echo "=== [3/7] UKB mediation ==="
  python "${SCRIPT_PATH}" \
    --analysis mediation \
    --dataset ukb \
    --control-group "${CONTROL_GROUP}" \
    --data-dir "${BASE_DIR}" \
    --info-file "${UKB_MED_INFO}" \
    --data-file "${UKB_MED_DATA_FILE}" \
    --output-file "${OUT_FILE}" \
    --covariates "${UKB_MED_COVS[@]}" \
    --n-draws "${N_DRAWS}" \
    --min-cases "${MIN_CASES}" \
    --seed "${SEED}"
fi

OUT_FILE="${RESULTS_DIR}/mc_total_ukb.csv"
if [[ -s "${OUT_FILE}" ]]; then
  echo "=== [4/7] UKB total — SKIPPED ==="
else
  echo "=== [4/7] UKB total ==="
  python "${SCRIPT_PATH}" \
    --analysis total \
    --dataset ukb \
    --control-group "${CONTROL_GROUP}" \
    --data-dir "${BASE_DIR}" \
    --info-file "${UKB_TOT_INFO}" \
    --data-file "${UKB_TOT_DATA_FILE}" \
    --output-file "${OUT_FILE}" \
    --covariates "${UKB_TOT_COVS[@]}" \
    --n-draws "${N_DRAWS}" \
    --min-cases "${MIN_CASES}" \
    --seed "${SEED}"
fi

# =====================================================================
# 2. Lifestyle attenuation run
# =====================================================================
OUT_FILE="${RESULTS_DIR}/mc_total_extra_ukb.csv"
if [[ -s "${OUT_FILE}" ]]; then
  echo "=== [5/7] UKB total + lifestyle — SKIPPED ==="
else
  echo "=== [5/7] UKB total + lifestyle ==="
  python "${SCRIPT_PATH}" \
    --analysis total \
    --dataset ukb \
    --control-group "${CONTROL_GROUP}" \
    --data-dir "${BASE_DIR}" \
    --info-file "${UKB_TOT_INFO}" \
    --data-file "${UKB_TOT_DATA_FILE}" \
    --output-file "${OUT_FILE}" \
    --covariates "${UKB_TOT_COVS[@]}" \
    --extra-covariates "${UKB_EXTRA_COVS[@]}" \
    --n-draws "${N_DRAWS}" \
    --min-cases "${MIN_CASES}" \
    --seed "${SEED}"
fi

# =====================================================================
# 3. Income and education attenuation runs
# =====================================================================
OUT_FILE="${RESULTS_DIR}/mc_total_extra_abcd.csv"
if [[ -s "${OUT_FILE}" ]]; then
  echo "=== [6/7] ABCD total + income/education — SKIPPED ==="
else
  echo "=== [6/7] ABCD total + income/education ==="
  python "${SCRIPT_PATH}" \
    --analysis total \
    --dataset abcd \
    --control-group "${CONTROL_GROUP}" \
    --data-dir "${BASE_DIR}" \
    --info-file "${ABCD_TOT_INFO}" \
    --data-file "${ABCD_DATA_FILE}" \
    --output-file "${OUT_FILE}" \
    --covariates "${ABCD_TOT_COVS[@]}" \
    --extra-covariates "${SES_EXTRA_COVS[@]}" \
    --n-draws "${N_DRAWS}" \
    --min-cases "${MIN_CASES}" \
    --cluster-col family_id \
    --seed "${SEED}"
fi

OUT_FILE="${RESULTS_DIR}/mc_total_extra_ukb_ses.csv"
if [[ -s "${OUT_FILE}" ]]; then
  echo "=== [7/7] UKB total + income/education — SKIPPED ==="
else
  echo "=== [7/7] UKB total + income/education ==="
  python "${SCRIPT_PATH}" \
    --analysis total \
    --dataset ukb \
    --control-group "${CONTROL_GROUP}" \
    --data-dir "${BASE_DIR}" \
    --info-file "${UKB_TOT_INFO}" \
    --data-file "${UKB_TOT_DATA_FILE}" \
    --output-file "${OUT_FILE}" \
    --covariates "${UKB_TOT_COVS[@]}" \
    --extra-covariates "${SES_EXTRA_COVS[@]}" \
    --n-draws "${N_DRAWS}" \
    --min-cases "${MIN_CASES}" \
    --seed "${SEED}"
fi

echo "All 7 runs completed (existing non-empty outputs skipped). Results saved in ${RESULTS_DIR}"