#!/bin/bash -l
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --tmp=50G
#SBATCH -p mcgaughs_2t
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH --job-name=PruneGeneTrees
#SBATCH --output=Prune_%j.out
#SBATCH --error=Prune_%j.err

set -euo pipefail

########################################################################
## CONFIG
########################################################################

if [[ $# -ne 1 ]]; then
  echo "ERROR: A config file must be provided." >&2
  echo "Usage: sbatch PruneGeneTreesToSpeciesSet.sh <config.yml>" >&2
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

GENE_TREE_FILE=$(yaml_get input.gene_tree_file)
SPECIES_LIST_FILE=$(yaml_get input.species_list_file)

PRUNED_TREE_FILE=$(yaml_get output.pruned_tree_file)

GENE_TREES="$RER_DIR/$GENE_TREE_FILE"
SPECIES_LIST="$RER_DIR/$SPECIES_LIST_FILE"
OUTPUT_TREES="$RER_DIR/$PRUNED_TREE_FILE"

########################################################################
## R environment
########################################################################

module purge
module load gcc/13.1.0
module load curl/7.88.1-gcc-13.1.0-scoqh2j

unset R_HOME

export PATH="$HOME/software/R-4.0.4/bin:$PATH"
export R_LIBS_USER="/projects/standard/mcgaughs/drabe004/R/x86_64-pc-linux-gnu-library/4.0"

########################################################################
## Run
########################################################################

cd "$RER_DIR"

echo "Dataset:       $DATASET"
echo "Gene trees:    $GENE_TREES"
echo "Species list:  $SPECIES_LIST"
echo "Output trees:  $OUTPUT_TREES"

which R
R --version

Rscript 03_PruneGeneTreesToSharedCoverageSpecies.R \
  "$GENE_TREES" \
  "$SPECIES_LIST" \
  "$OUTPUT_TREES"