# RERconverge Cavefish Pipeline

This directory contains the RERconverge workflow used to test for convergent evolutionary-rate shifts associated with cavefish evolution.

The pipeline is designed to apply the same analysis workflow to multiple gene-tree datasets. Dataset-specific paths, filenames, and run settings are stored in private YAML configuration files rather than hard-coded in the analysis scripts.

## Cavefish master trees

Each directory contains the rooted RERconverge master tree in Newick format, its exact tip labels (one per line), and a PDF highlighting the cavefishes.

| Orthology dataset | Total taxa | Cavefishes | Background taxa |
| --- | ---: | ---: | ---: |
| [Permissive](Master_Trees/Permissive/) | 99 | 13 | 86 |
| [Conservative](Master_Trees/Conservative/) | 100 | 12 | 88 |

These files come from the standard analyses. Steps 2–4 select the species separately for each dataset and estimate master-tree branch lengths using genes present in every retained species. Individual genes with incomplete coverage can then be tested. The two datasets share 95 taxa, including 12 cavefishes.

## Pipeline Overview

```text
0. Estimate branch lengths on fixed gene-specific trees with IQ-TREE
            |
            v
1. Condense gene trees into one multi-tree file
            |
            v
2. Identify shared species coverage
            |
            v
3. Prune gene trees to the selected shared species set
            |
            v
4. Build RERconverge toyTrees object
   and correct pseudoroot inconsistencies
            |
            v
5. Calculate RERs and test association
   with cavefish evolution
```

---

# 0. Estimate branch lengths with IQ-TREE

[00_IQTREE_fixed_topology.sh](00_IQTREE_fixed_topology.sh) is a reusable Slurm example adapted from the original array jobs. If you already have the IQ-TREE outputs, start at Step 1.

For each dataset, supply the protein alignments translated from the HyPhy codon alignments and the corresponding fixed trees from `HF_Trees`. Each entry in `protein_alignments.list` must be a filename ending in `.translated.faa`. For example, `gene.translated.faa` is paired with `gene.tre`. The tree and alignment must contain the same taxa. The script expects an existing tree for each gene.

IQ-TREE 2.1.2 estimates branch lengths using LG+G4 with the supplied topology fixed (`-te`) and retains identical sequences (`-keep-ident`). Follow the submission example in the script, adapting the module, email and Slurm settings to your system. Use the resulting `IQTREE_Species_Constrained_Topology` directory as `input.tree_dir` in Step 1.

---

# 1. Condense Gene Trees

### Scripts

```text
01_CondenseIntoOneTreesFile.py
01_CondenseIntoOneTreesFile.sh
```

### Purpose

Collect individual species-constrained IQ-TREE gene trees and combine them into a single multi-tree file for RERconverge preprocessing.

### General flow

```text
IQ-TREE gene trees
        |
        v
01_CondenseIntoOneTreesFile
        |
        v
Combined RERconverge gene-tree file
```

The SLURM wrapper reads dataset-specific paths and settings from a private YAML configuration file and passes the required arguments to the Python script.

---

# 2. Identify Shared Species Coverage

### Scripts

```text
02_FindSharedSpeciesCoverage.R
02_FindSharedSpeciesCoverage.sh
```

### Purpose

RERconverge requires sufficient shared species coverage among gene trees to construct a useful `toyTrees` object.

In these datasets, very few gene trees contain every species. Requiring complete representation of the full species set would therefore discard nearly all genes.

This step identifies the largest compatible species set represented by at least a user-defined minimum number of complete gene trees.

The goal is to maximize retained species coverage while maintaining enough shared gene-tree coverage for downstream RERconverge analysis.

### General flow

```text
Combined gene-tree file
        |
        v
02_FindSharedSpeciesCoverage
        |
        v
SpeciesCoverageResults/
        |
        +-- recommended shared species set
        +-- species coverage summaries
```

The minimum shared-gene requirement is configurable. The analyses developed here use a default minimum of 20 complete gene trees.

The number of retained species is determined from the data and is not hard-coded in downstream scripts.

---

# 3. Prune Gene Trees to Shared-Coverage Species

### Scripts

```text
03_PruneGeneTreesToSharedCoverageSpecies.R
03_PruneGeneTreesToSharedCoverageSpecies.sh
```

### Purpose

Prune all gene trees to the species set selected in Step 2.

Species not included in the recommended shared-coverage set are removed while retaining gene trees containing sufficient taxa for downstream analysis.

### General flow

```text
Combined gene-tree file
            +
Recommended shared species set
            |
            v
03_PruneGeneTreesToSharedCoverageSpecies
            |
            v
Shared-species pruned gene-tree file
```

This produces the gene-tree collection used to construct the final RERconverge tree object.

---

# 4. Build and Correct the RERconverge toyTrees Object

### Scripts

```text
04_build_and_fix_toyTrees.R
04_build_and_fix_toyTrees.sh
```

### Purpose

Build the standard RERconverge `toyTrees` object and correct gene trees that fail internal node matching because of pseudoroot placement.

The object is initially constructed using:

```r
RERconverge::readTrees()
```

Pruning species from a gene tree can leave multiple topologically equivalent root placements. `RERconverge::readTrees()` can therefore assign a pseudoroot to an individual gene tree that differs from the corresponding pruned master tree.

The underlying unrooted topology can still be identical, but the differing pseudoroot placement causes:

```r
RERconverge:::matchNodesInject()
```

to fail.

This step:

```text
Build toyTrees with readTrees()
        |
        v
Test every gene tree with matchNodesInject()
        |
        +-- VALID --> retain unchanged
        |
        +-- INVALID
               |
               v
        Compare with corresponding
        pruned master-tree topology
               |
               v
        Correct pseudoroot placement
               |
               v
        Re-run matchNodesInject()
               |
               v
             VALID
```

Only trees that fail node matching are repaired.

Before performing a pseudoroot correction, the script verifies that the unrooted gene-tree topology is equivalent to the corresponding pruned master-tree topology. This prevents genuine topological differences from being treated as pseudoroot artifacts.

### Major outputs

The build-and-fix step produces:

```text
*_toyTrees_species_PRUNEDSET_unfixed.rds
*_toyTrees_species_PRUNEDSET_fixedPseudoroots.rds

*_tree_pseudoroot_status.csv
*_pseudoroot_fix_summary.csv
*_pseudoroot_bad_tree_names.txt
```

The primary downstream input is:

```text
*_toyTrees_species_PRUNEDSET_fixedPseudoroots.rds
```

The unfixed object, status table, repair summary, and failed-tree list are retained for QC and reproducibility.

The number of trees requiring pseudoroot correction is dataset-dependent rather than hard-coded.

---

# 5. Run RERconverge Analysis

### Scripts

```text
05_Run_RER_after_build_and_fix_toytrees.R
05_Run_RER_after_build_and_fix_toytrees.sh
```

### Input

The primary input is the corrected object produced in Step 4:

```text
*_toyTrees_species_PRUNEDSET_fixedPseudoroots.rds
```

Tree reading and pseudoroot correction are not repeated during this stage.

### Analysis

```text
Corrected toyTrees object
        |
        v
getAllResiduals()
        |
        v
Weighted + scaled relative evolutionary rates
        |
        +-----------------------------+
        |                             |
        v                             v
Weighted cavefish              Clade-aware cavefish
phenotype analysis             phenotype analysis
        |                             |
        v                             v
RER correlations               RER correlations
                                      |
                                      v
                         Phylogenetic permulations
                                      |
                                      v
                         Empirical P-values + FDR
```

The analysis includes:

* weighted and scaled relative evolutionary rates using `getAllResiduals()`
* cavefish foreground identification
* weighted all-branch cavefish phenotype analysis
* clade-aware cavefish phenotype analysis
* RER/phenotype correlations
* complete-case binary phylogenetic permulations
* empirical permulation P-values
* Benjamini-Hochberg multiple-testing correction

The current standard analysis uses 10,000 permulations.

---

# 6. Calculate adjusted P values for the weighted analysis

[06_RunPermulationswithWeightedData.R](06_RunPermulationswithWeightedData.R) uses the weighted correlations and saved permulations to calculate empirical P values and apply the Benjamini–Hochberg correction. The standard analysis settings were `min.sp = 50`, `min.pos = 5` and 10,000 permulations. See the [Step 5 example](05_Run_RER_after_build_and_fix_toytrees_example.yml) and [Step 6 example](06_RunPermulationswithWeightedData_example.yml).

---

# Configuration

Each stage from Step 1 onward is controlled by a YAML configuration file supplied to the corresponding SLURM wrapper.

The general architecture is:

```text
Private YAML configuration
          |
          v
SLURM/bash wrapper
          |
          v
Python or R analysis script
```

Dataset-specific YAML files contain local filesystem paths and other run-specific configuration and are intentionally excluded from version control.

This allows the same shared analysis scripts to be used for different datasets without modifying the source code.

A pipeline stage is generally submitted as:

```bash
sbatch <pipeline_step>.sh <config.yml>
```

The YAML configuration controls the appropriate input paths, output paths, dataset identifiers, and analysis parameters for that run.

---

# Repository Files

The shared pipeline code consists of:

```text
00_IQTREE_fixed_topology.sh

01_CondenseIntoOneTreesFile.py
01_CondenseIntoOneTreesFile.sh

02_FindSharedSpeciesCoverage.R
02_FindSharedSpeciesCoverage.sh

03_PruneGeneTreesToSharedCoverageSpecies.R
03_PruneGeneTreesToSharedCoverageSpecies.sh

04_build_and_fix_toyTrees.R
04_build_and_fix_toyTrees.sh

05_Run_RER_after_build_and_fix_toytrees.R
05_Run_RER_after_build_and_fix_toytrees.sh

06_RunPermulationswithWeightedData.R
06_RunPermulationswithWeightedData.sh

README.md
```

Dataset-specific YAML configuration files are intentionally not tracked in the repository.

---

# Complete Workflow

```text
00_IQTREE_fixed_topology.sh
        |
        v
01_CondenseIntoOneTreesFile
        |
        v
Combined multi-tree file
        |
        v
02_FindSharedSpeciesCoverage
        |
        v
Recommended shared species set
        |
        v
03_PruneGeneTreesToSharedCoverageSpecies
        |
        v
Shared-species pruned gene trees
        |
        v
04_build_and_fix_toyTrees
        |
        +-- RERconverge::readTrees()
        +-- matchNodesInject() QC
        +-- pseudoroot correction where necessary
        +-- validation
        |
        v
Corrected toyTrees object
        |
        v
05_Run_RER_after_build_and_fix_toytrees
        |
        +-- relative evolutionary rates
        +-- weighted cavefish analysis
        +-- clade-aware cavefish analysis
        +-- phylogenetic permulations
        |
        v
06_RunPermulationswithWeightedData (weighted results)
```
