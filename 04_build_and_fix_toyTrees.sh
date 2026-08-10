#!/bin/bash -l
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100g
#SBATCH --tmp=50g
#SBATCH -p mcgaughs_2t
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu

set -euo pipefail

########################################################################
## CONFIG
########################################################################

if [[ $# -ne 1 ]]; then
    echo "Usage:"
    echo "  sbatch 04_build_and_fix_toyTrees.sh <config.yml>"
    exit 1
fi

CONFIG="$1"

if [[ ! -f "$CONFIG" ]]; then
    echo "ERROR: Config file not found:"
    echo "  $CONFIG"
    exit 1
fi

echo "Using config: $CONFIG"

########################################################################
## R environment
########################################################################

module purge
unset R_HOME

export PATH="$HOME/software/R-4.0.4/bin:$PATH"
export R_LIBS_USER="/projects/standard/mcgaughs/drabe004/R/x86_64-pc-linux-gnu-library/4.0"

########################################################################
## Read YAML
########################################################################

read_yaml() {
    python - "$CONFIG" "$1" <<'PY'
import sys
import yaml

config_file = sys.argv[1]
key = sys.argv[2]

with open(config_file, "r") as handle:
    cfg = yaml.safe_load(handle)

if key not in cfg:
    raise SystemExit(f"ERROR: Missing required YAML key: {key}")

value = cfg[key]

if value is None or str(value).strip() == "":
    raise SystemExit(f"ERROR: Empty YAML value for: {key}")

print(value)
PY
}

R_SCRIPT="$(read_yaml r_script)"

GENE_TREES="$(read_yaml gene_tree_file)"
RAW_TOYTREES="$(read_yaml raw_toytrees_rds)"
FIXED_TOYTREES="$(read_yaml fixed_toytrees_rds)"
STATUS_CSV="$(read_yaml status_csv)"
FIX_SUMMARY_CSV="$(read_yaml fix_summary_csv)"
BAD_NAMES_TXT="$(read_yaml bad_names_txt)"

########################################################################
## Validate input
########################################################################

if [[ ! -f "$R_SCRIPT" ]]; then
    echo "ERROR: R script not found:"
    echo "  $R_SCRIPT"
    exit 1
fi

if [[ ! -f "$GENE_TREES" ]]; then
    echo "ERROR: Gene-tree file not found:"
    echo "  $GENE_TREES"
    exit 1
fi

########################################################################
## Create output directories
########################################################################

mkdir -p "$(dirname "$RAW_TOYTREES")"
mkdir -p "$(dirname "$FIXED_TOYTREES")"
mkdir -p "$(dirname "$STATUS_CSV")"
mkdir -p "$(dirname "$FIX_SUMMARY_CSV")"
mkdir -p "$(dirname "$BAD_NAMES_TXT")"

########################################################################
## Report configuration
########################################################################

echo
echo "R script:            $R_SCRIPT"
echo "Gene-tree file:      $GENE_TREES"
echo "Raw toyTrees:        $RAW_TOYTREES"
echo "Fixed toyTrees:      $FIXED_TOYTREES"
echo "Tree status CSV:     $STATUS_CSV"
echo "Fix summary CSV:     $FIX_SUMMARY_CSV"
echo "Bad-tree names file: $BAD_NAMES_TXT"
echo

########################################################################
## Run
########################################################################

Rscript "$R_SCRIPT" \
    "$GENE_TREES" \
    "$RAW_TOYTREES" \
    "$FIXED_TOYTREES" \
    "$STATUS_CSV" \
    "$FIX_SUMMARY_CSV" \
    "$BAD_NAMES_TXT"