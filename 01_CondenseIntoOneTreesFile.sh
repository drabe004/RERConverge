#!/bin/bash -l
#SBATCH -J CondenseTrees
#SBATCH -p mcgaughs_2t
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --time=96:00:00
#SBATCH --mem=8g
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu

set -euo pipefail

########################################################################
## CONFIG
########################################################################

if [[ $# -ne 1 ]]; then
  echo "ERROR: A config file must be provided." >&2
  echo "Usage: sbatch CondenseIntoOneTreesFile.sh <config.yml>" >&2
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

TREE_DIR=$(yaml_get input.tree_dir)

OUTPUT_FILE=$(yaml_get output.combined_tree_file)

CONDA_ENV=$(yaml_get conda.env)

########################################################################
## Environment
########################################################################

module load conda
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"

########################################################################
## Run
########################################################################

cd "$RER_DIR"

echo "Dataset:     $DATASET"
echo "Tree dir:    $TREE_DIR"
echo "Output file: $RER_DIR/$OUTPUT_FILE"

python 01_CondenseIntoOneTreesFile.py \
  "$TREE_DIR" \
  "$OUTPUT_FILE"

echo "Finished condensing trees for $DATASET"