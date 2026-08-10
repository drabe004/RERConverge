#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100g
#SBATCH --tmp=50g
#SBATCH -p mcgaughs_2t
#SBATCH -A mcgaughs
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH -J RERconverge_STANDARD

set -euo pipefail

###############################################################################
# CONFIG
#
# Config must be passed explicitly:
#
# sbatch 05_RERconverge_standard.sh config.yml
###############################################################################

if [[ $# -ne 1 ]]; then
    echo "ERROR: A config file must be provided." >&2
    echo "Usage: sbatch 05_RERconverge_standard.sh <config.yml>" >&2
    exit 1
fi

CONFIG="$1"

if [[ ! -f "$CONFIG" ]]; then
    echo "ERROR: Config file not found: $CONFIG" >&2
    exit 1
fi

echo "Using config: $CONFIG"

###############################################################################
# ENVIRONMENT
###############################################################################

module purge
unset R_HOME

export PATH="$HOME/software/R-4.0.4/bin:$PATH"
export R_LIBS_USER="/projects/standard/mcgaughs/drabe004/R/x86_64-pc-linux-gnu-library/4.0"

###############################################################################
# YAML HELPER
###############################################################################

yaml_get() {

    python - "$CONFIG" "$1" <<'PY'
import sys
import yaml

config_file = sys.argv[1]
key = sys.argv[2]

with open(config_file) as f:
    data = yaml.safe_load(f)

value = data

for part in key.split("."):
    value = value[part]

print(value)
PY
}

###############################################################################
# READ CONFIG
###############################################################################

R_SCRIPT="$(yaml_get r_script)"

FIXED_TOYTREES="$(yaml_get input.fixed_toytrees_rds)"

OUTPUT_DIR="$(yaml_get output.dir)"

DATASET_LABEL="$(yaml_get dataset.label)"

MIN_SP="$(yaml_get analysis.min_sp)"
MIN_POS="$(yaml_get analysis.min_pos)"

N_PERM="$(yaml_get permulations.n)"
RANDOM_SEED="$(yaml_get permulations.seed)"

###############################################################################
# VALIDATE
###############################################################################

if [[ ! -f "$R_SCRIPT" ]]; then
    echo "ERROR: R script not found:"
    echo "  $R_SCRIPT"
    exit 1
fi

if [[ ! -f "$FIXED_TOYTREES" ]]; then
    echo "ERROR: Fixed toyTrees RDS not found:"
    echo "  $FIXED_TOYTREES"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

###############################################################################
# REPORT
###############################################################################

echo
echo "============================================================"
echo "RERCONVERGE STANDARD ANALYSIS"
echo "============================================================"
echo "Dataset:          $DATASET_LABEL"
echo "R script:         $R_SCRIPT"
echo "Fixed toyTrees:   $FIXED_TOYTREES"
echo "Output directory: $OUTPUT_DIR"
echo "min.sp:           $MIN_SP"
echo "min.pos:          $MIN_POS"
echo "Permulations:     $N_PERM"
echo "Random seed:      $RANDOM_SEED"
echo "============================================================"
echo

###############################################################################
# RUN
###############################################################################

Rscript "$R_SCRIPT" \
    "$FIXED_TOYTREES" \
    "$OUTPUT_DIR" \
    "$DATASET_LABEL" \
    "$MIN_SP" \
    "$MIN_POS" \
    "$N_PERM" \
    "$RANDOM_SEED"