#!/usr/bin/env bash
# =============================================================================
# Hardened CLI & Minerva LSF launcher for scrna-pipeline (antigravitydev).
#
# Usage:
#   bash run_pipeline.sh config/project.yml -c            # preflight check + auto-scaled LSF plan
#   bash run_pipeline.sh config/project.yml -n [-m run]   # dry-run: print bsub command only
#   bash run_pipeline.sh config/project.yml [-m qc|run]   # submit to LSF (or run locally with -l)
# =============================================================================
set -uo pipefail

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  cat <<'EOF'
Usage: bash run_pipeline.sh <config.yml> [options]

Options:
  -m <mode>   Pipeline mode: qc | run (default: run)
  -t <frac>   Smoke-test mode: subsample fraction (0 < frac <= 1) per library -> <output>_test/
  -c          Preflight check only: validate config, manifest, paths, and LSF memory plan
  -n          Dry-run: print exact bsub command without submitting
  -l          Run locally instead of submitting via LSF bsub
  -h          Show this help message
EOF
}

if [[ $# -eq 0 ]]; then
  usage
  exit 2
fi

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
  usage
  exit 0
fi

CONFIG=""
MODE="run"
TEST_FRACTION=""
CHECK_ONLY=0
DRY_RUN=0
LOCAL_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help)
      usage
      exit 0
      ;;
    -m)
      if [[ $# -lt 2 ]]; then
        echo "Error: -m requires a mode (qc or run)" >&2
        exit 2
      fi
      MODE="$2"
      shift 2
      ;;
    -t)
      if [[ $# -lt 2 ]]; then
        echo "Error: -t requires a fraction in (0, 1] (e.g. 0.1)" >&2
        exit 2
      fi
      TEST_FRACTION="$2"
      shift 2
      ;;
    -c)
      CHECK_ONLY=1
      shift
      ;;
    -n)
      DRY_RUN=1
      shift
      ;;
    -l)
      LOCAL_RUN=1
      shift
      ;;
    -*)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
    *)
      if [[ -z "$CONFIG" ]]; then
        CONFIG="$1"
      else
        echo "Unexpected argument: $1" >&2
        usage >&2
        exit 2
      fi
      shift
      ;;
  esac
done

if [[ -n "$TEST_FRACTION" ]]; then
  export SCRNA_TEST_FRACTION="$TEST_FRACTION"
fi

if [[ -z "$CONFIG" ]]; then
  echo "Error: missing config YAML path" >&2
  usage >&2
  exit 2
fi

if [[ "$MODE" != "qc" && "$MODE" != "run" ]]; then
  echo "Error: mode must be 'qc' or 'run' (got '$MODE')" >&2
  exit 2
fi

if [[ ! -f "$CONFIG" ]]; then
  echo "Error: config file not found: $CONFIG" >&2
  exit 1
fi

CONFIG_ABS="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"

# On Minerva, load the isolated R/4.4.1 environment if module is available
if command -v module >/dev/null 2>&1; then
  export SCRNA_PIPELINE_DIR="$PIPELINE_DIR"
  # shellcheck source=scripts/minerva_r_env.sh
  source "$PIPELINE_DIR/scripts/minerva_r_env.sh"
fi

# Always run preflight validation + compute auto-scaled LSF resources
# shellcheck disable=SC2016
PLAN_JSON="$(Rscript -e '
  args <- commandArgs(trailingOnly = TRUE)
  root <- args[1]; cfg_path <- args[2]; mode <- args[3]
  for (f in c("config.R", "import.R", "downstream_analytics.R")) source(file.path(root, "R", f))
  res <- validate_project(cfg_path, mode = mode)
  cat("__PLAN_JSON__", jsonlite::toJSON(list(
    project = res$config$project,
    output = res$config$output,
    plan = res$lsf_plan
  ), auto_unbox = TRUE), "\n", sep = "")
' "$PIPELINE_DIR" "$CONFIG_ABS" "$MODE")" || exit $?

# Print human-readable validation summary (everything before __PLAN_JSON__)
printf '%s\n' "$PLAN_JSON" | grep -v '^__PLAN_JSON__'
JSON_LINE="$(printf '%s\n' "$PLAN_JSON" | grep '^__PLAN_JSON__' | sed 's/^__PLAN_JSON__//')"

if [[ "$CHECK_ONLY" -eq 1 ]]; then
  echo "Preflight check passed."
  exit 0
fi

if [[ "$LOCAL_RUN" -eq 1 ]]; then
  echo "Running locally: Rscript ${PIPELINE_DIR}/run.R ${MODE} ${CONFIG_ABS}"
  exec Rscript "${PIPELINE_DIR}/run.R" "${MODE}" "${CONFIG_ABS}"
fi

# Extract LSF plan fields cleanly via R/jsonlite (no jq dependency required)
# shellcheck disable=SC2016
read -r PROJECT OUTPUT_DIR ACCOUNT QUEUE CORES WALLTIME MEM_MB < <(
  Rscript -e '
    x <- jsonlite::fromJSON(commandArgs(trailingOnly = TRUE)[1])
    cat(gsub("[^A-Za-z0-9._-]", "_", x$project), x$output,
        x$plan$account, x$plan$queue, x$plan$cores, x$plan$walltime, x$plan$mem_mb, "\n")
  ' "$JSON_LINE"
)

LOG_DIR="${OUTPUT_DIR}/logs"
JOB_NAME="scrna_${PROJECT}_${MODE}"

ENV_STR="all, SCRNA_PIPELINE_DIR=${PIPELINE_DIR}, SCRNA_CONFIG=${CONFIG_ABS}, SCRNA_MODE=${MODE}"
if [[ -n "$TEST_FRACTION" ]]; then
  ENV_STR="${ENV_STR}, SCRNA_TEST_FRACTION=${TEST_FRACTION}"
fi

BSUB_CMD=(
  bsub
  -P "$ACCOUNT"
  -q "$QUEUE"
  -n "$CORES"
  -W "$WALLTIME"
  -R "rusage[mem=${MEM_MB}]"
  -R "span[hosts=1]"
  -J "$JOB_NAME"
  -oo "${LOG_DIR}/${JOB_NAME}-%J.out"
  -eo "${LOG_DIR}/${JOB_NAME}-%J.err"
  -env "$ENV_STR"
)

if [[ "$DRY_RUN" -eq 1 ]]; then
  printf 'Dry-run command:\n  %s < %s/scripts/submit_lsf.sh\n' "${BSUB_CMD[*]}" "$PIPELINE_DIR"
  exit 0
fi

if ! command -v bsub >/dev/null 2>&1; then
  echo "Error: bsub not found on PATH. Use -l to run locally or -n for dry-run." >&2
  exit 1
fi

mkdir -p "$LOG_DIR"
"${BSUB_CMD[@]}" < "${PIPELINE_DIR}/scripts/submit_lsf.sh"
