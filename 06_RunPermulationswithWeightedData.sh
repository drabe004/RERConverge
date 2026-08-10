#!/bin/bash -l
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100g
#SBATCH --tmp=50g
#SBATCH -p mcgaughs_2t
#SBATCH -A mcgaughs
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH -J RER_WeightedPermulations

set -euo pipefail

CONFIG="${1:?Usage: sbatch 06_RunPermulationswithWeightedData.sh <config.yml>}"

module load conda
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate orthocaller

yaml_get() {
    python - "$CONFIG" "$1" <<'PY'
import sys
import yaml

with open(sys.argv[1], "r") as f:
    value = yaml.safe_load(f)

for key in sys.argv[2].split("."):
    value = value[key]

print(value)
PY
}

R_SCRIPT="$(yaml_get r_script)"
WEIGHTED_CORRELATIONS="$(yaml_get input.weighted_correlations_csv)"
PERMULATIONS_RDS="$(yaml_get input.permulations_rds)"
RAW_OUTPUT_RDS="$(yaml_get output.raw_output_rds)"
FINAL_OUTPUT_CSV="$(yaml_get output.final_output_csv)"

module load R

Rscript "$R_SCRIPT" \
    "$WEIGHTED_CORRELATIONS" \
    "$PERMULATIONS_RDS" \
    "$RAW_OUTPUT_RDS" \
    "$FINAL_OUTPUT_CSV"