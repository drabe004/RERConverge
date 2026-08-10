#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100g
#SBATCH --tmp=50g
#SBATCH -p mcgaughs_2t
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH --job-name=FindSharedSpeciesCoverage

set -euo pipefail

########################################################################
## CONFIG
########################################################################

if [[ $# -ne 1 ]]; then
  echo "ERROR: A config file must be provided." >&2
  echo "Usage: sbatch FindSharedSpeciesCoverage.sh <config.yml>" >&2
  exit 1
fi

CONFIG="$1"

if [[ ! -f "$CONFIG" ]]; then
  echo "ERROR: Config file not found: $CONFIG" >&2
  exit 1
fi

########################################################################
## YAML helper
########################################################################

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

########################################################################
## Read config
########################################################################

DATASET=$(yaml_get dataset)
RER_DIR=$(yaml_get rer_dir)

COMBINED_TREE_FILE=$(yaml_get output.combined_tree_file)

OUTDIR=$(yaml_get species_coverage.output_dir)

MIN_COMPLETE=$(yaml_get species_coverage.min_complete_genes)

GENE_TREES="$RER_DIR/$COMBINED_TREE_FILE"

########################################################################
## Create output directory
########################################################################

mkdir -p "$OUTDIR"

########################################################################
## R environment
########################################################################

module purge
unset R_HOME

export PATH="$HOME/software/R-4.0.4/bin:$PATH"
export R_LIBS_USER="/projects/standard/mcgaughs/drabe004/R/x86_64-pc-linux-gnu-library/4.0"

########################################################################
## Run
########################################################################

cd "$RER_DIR"

echo "Dataset:                $DATASET"
echo "Gene trees:             $GENE_TREES"
echo "Output directory:       $OUTDIR"
echo "Minimum complete genes: $MIN_COMPLETE"

Rscript 02_FindSharedSpeciesCoverage.R \
  "$GENE_TREES" \
  "$OUTDIR" \
  "$MIN_COMPLETE"