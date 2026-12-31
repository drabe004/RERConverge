#!/bin/bash -l
#SBATCH -J IQTREE_AA_fixed
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=96:00:00
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH --mail-type=ALL
#SBATCH -o logs/iqtree_%A_%a.out
#SBATCH -e logs/iqtree_%A_%a.err

# Step 00. Estimate branch lengths on the fixed HyPhy tree for each gene.
# Example adapted from the August 2026 cavefish Slurm arrays.
# Use separate matching ReTranslated and HF_Trees directories for each dataset.
# protein_alignments.list must contain one filename per line, with no header.
#
# From the submission directory, set these paths and run:
#   aln=/path/to/ReTranslated
#   trees=/path/to/HF_Trees
#   mkdir -p logs
#   n=$(awk 'END {print NR}' "$aln/protein_alignments.list")
#   sbatch --array="1-$n" 00_IQTREE_fixed_topology.sh "$aln" "$trees"
# For large submissions, split the array into batches (e.g. --array=5001-6450).
# Add site-specific account and partition flags to sbatch as needed.

set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 ReTranslated_directory HF_Trees_directory" >&2
    exit 2
fi

ALIGN_DIR="$1"
TREE_DIR="$2"
LIST="$ALIGN_DIR/protein_alignments.list"
OUTDIR="$ALIGN_DIR/IQTREE_Species_Constrained_Topology"
TASK="${SLURM_ARRAY_TASK_ID:?Submit as a 1-based Slurm array}"
[[ "$TASK" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid task: $TASK" >&2; exit 2; }
[[ -s "$LIST" ]] || { echo "Missing or empty list: $LIST" >&2; exit 1; }

FILE="$(sed -n "${TASK}p" "$LIST")"
FILE="${FILE%$'\r'}"
if [[ "$FILE" != *.translated.faa || "$FILE" == */* ]]; then
    echo "Expected a .translated.faa filename on line $TASK of $LIST" >&2
    exit 1
fi

ALIGNMENT="$ALIGN_DIR/$FILE"
BASE="${FILE%.translated.faa}"
PRUNED_TREE="$TREE_DIR/${BASE}.tre"
PREFIX="$OUTDIR/${BASE}"

for input in "$ALIGNMENT" "$PRUNED_TREE"; do
    [[ -s "$input" ]] || { echo "Missing or empty input: $input" >&2; exit 1; }
done

mkdir -p "$OUTDIR"
if [[ -s "${PREFIX}.treefile" ]]; then
    echo "Already complete: ${PREFIX}.treefile"
    exit 0
fi

# Original MSI module. Adjust this line for other IQ-TREE 2.1.2 installations.
module load iqtree2/2.1.2-gcc-13.1.0-xsnl63s

# The supplied tree is already pruned to the taxa in this alignment.
# Keep its topology fixed and estimate protein branch lengths under LG+G4.
iqtree \
    -s "$ALIGNMENT" \
    -te "$PRUNED_TREE" \
    -st AA \
    -m LG+G4 \
    -nt 1 \
    -keep-ident \
    -pre "$PREFIX"

# Use OUTDIR as input.tree_dir in the Step 01 configuration.
