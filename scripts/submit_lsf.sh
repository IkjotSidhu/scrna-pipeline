#!/usr/bin/env bash
# =============================================================================
# LSF job body for scrna-pipeline (Minerva / Rocky 9).
# Normally submitted via run_pipeline.sh, which sets SCRNA_PIPELINE_DIR,
# SCRNA_CONFIG, and SCRNA_MODE and auto-scales memory from metrics_summary.csv.
# =============================================================================
#BSUB -P acc_naiklab
#BSUB -q premium
#BSUB -n 4
#BSUB -W 04:00
#BSUB -R "rusage[mem=16000]"
#BSUB -R "span[hosts=1]"
#BSUB -J scrna-pipeline
#BSUB -oo logs/scrna-%J.out
#BSUB -eo logs/scrna-%J.err

# No `set -e`: `module` is a shell function whose nonzero returns can abort the job
set -uo pipefail

PIPELINE_DIR="${SCRNA_PIPELINE_DIR:?SCRNA_PIPELINE_DIR not set}"
CONFIG_PATH="${SCRNA_CONFIG:?SCRNA_CONFIG not set}"
MODE="${SCRNA_MODE:-run}"

echo "Job ${LSB_JOBID:-local} | mode=${MODE} | config=${CONFIG_PATH} | host=$(hostname) | $(date)"

if command -v module >/dev/null 2>&1; then
  export SCRNA_PIPELINE_DIR="$PIPELINE_DIR"
  # shellcheck source=scripts/minerva_r_env.sh
  source "${PIPELINE_DIR}/scripts/minerva_r_env.sh"
else
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLAS_NUM_THREADS=1
fi

cd "$PIPELINE_DIR" || exit 1
Rscript "${PIPELINE_DIR}/run.R" "${MODE}" "${CONFIG_PATH}"
EXIT_CODE=$?
echo "Exit code: ${EXIT_CODE} | $(date)"
exit "${EXIT_CODE}"
