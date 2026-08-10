#!/usr/bin/env Rscript

########################################################################
## Build and pseudoroot-correct an RERconverge trees object
########################################################################

.libPaths(
  "/projects/standard/mcgaughs/drabe004/R/x86_64-pc-linux-gnu-library/4.0"
)

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(phytools)
  library(RERconverge)
})

########################################################################
## Command-line arguments
########################################################################

args <- commandArgs(
  trailingOnly = TRUE
)

if (length(args) != 6) {
  stop(
    paste0(
      "Usage:\n",
      "Rscript 04_BuildAndFixToyTrees.R ",
      "<gene_tree_file> ",
      "<raw_toytrees_rds> ",
      "<fixed_toytrees_rds> ",
      "<status_csv> ",
      "<fix_summary_csv> ",
      "<bad_names_txt>\n"
    )
  )
}

geneTreeFile <- normalizePath(
  args[1],
  mustWork = TRUE
)

rawToyTreesFile <- args[2]
fixedToyTreesFile <- args[3]
statusFile <- args[4]
fixSummaryFile <- args[5]
badNamesFile <- args[6]

outputDir <- dirname(
  fixedToyTreesFile
)

dir.create(
  outputDir,
  recursive = TRUE,
  showWarnings = FALSE
)

checkpointFile <- file.path(
  outputDir,
  paste0(
    tools::file_path_sans_ext(
      basename(fixedToyTreesFile)
    ),
    "_checkpoint.rds"
  )
)

cat(
  "Gene-tree file:      ",
  geneTreeFile,
  "\n",
  sep = ""
)

cat(
  "Raw toyTrees:        ",
  rawToyTreesFile,
  "\n",
  sep = ""
)

cat(
  "Fixed toyTrees:      ",
  fixedToyTreesFile,
  "\n",
  sep = ""
)

cat(
  "Checkpoint file:     ",
  checkpointFile,
  "\n",
  sep = ""
)

cat(
  "Tree status CSV:     ",
  statusFile,
  "\n",
  sep = ""
)

cat(
  "Fix summary CSV:     ",
  fixSummaryFile,
  "\n",
  sep = ""
)

cat(
  "Bad-tree names file: ",
  badNamesFile,
  "\n",
  sep = ""
)

########################################################################
## Helper functions
########################################################################

getDescendantTips <- function(tree, node) {

  if (node <= ape::Ntip(tree)) {
    return(
      tree$tip.label[node]
    )
  }

  children <- tree$edge[
    tree$edge[, 1] == node,
    2
  ]

  unlist(
    lapply(
      children,
      function(child) {
        getDescendantTips(
          tree,
          child
        )
      }
    ),
    use.names = FALSE
  )
}

fixGenePseudoroot <- function(geneTree, masterTree) {

  missingSpecies <- setdiff(
    geneTree$tip.label,
    masterTree$tip.label
  )

  if (length(missingSpecies) > 0) {
    stop(
      "Gene-tree species missing from master tree: ",
      paste(
        missingSpecies,
        collapse = ", "
      )
    )
  }

  localMaster <- ape::keep.tip(
    masterTree,
    geneTree$tip.label
  )

  rfDistance <- phangorn::RF.dist(
    ape::unroot(geneTree),
    ape::unroot(localMaster),
    normalize = FALSE
  )

  if (rfDistance != 0) {
    stop(
      "Gene-tree topology differs from the corresponding ",
      "pruned master tree."
    )
  }

  localRoot <- setdiff(
    localMaster$edge[, 1],
    localMaster$edge[, 2]
  )

  if (length(localRoot) != 1) {
    stop(
      "Could not identify exactly one root in the pruned master tree."
    )
  }

  rootChildren <- localMaster$edge[
    localMaster$edge[, 1] == localRoot,
    2
  ]

  if (length(rootChildren) != 2) {
    stop(
      "Pruned master-tree root does not have exactly two children."
    )
  }

  rootClades <- lapply(
    rootChildren,
    function(node) {
      getDescendantTips(
        localMaster,
        node
      )
    }
  )

  outgroupTips <- rootClades[[
    which.min(
      lengths(rootClades)
    )
  ]]

  correctedTree <- ape::root(
    geneTree,
    outgroup = outgroupTips,
    resolve.root = FALSE
  )

  correctedTree <- ape::unroot(
    correctedTree
  )

  # Throws an error if node matching is still invalid.
  RERconverge:::matchNodesInject(
    correctedTree,
    masterTree
  )

  correctedTree
}

checkTree <- function(tree, masterTree) {

  tryCatch(
    {
      RERconverge:::matchNodesInject(
        tree,
        masterTree
      )

      "VALID"
    },
    error = function(e) {
      conditionMessage(e)
    }
  )
}

########################################################################
## Build the original trees object
########################################################################

cat(
  "\nReading trees with RERconverge::readTrees()...\n"
)

toyTrees <- RERconverge::readTrees(
  file = geneTreeFile,
  max.read = NA,
  minTreesAll = 20
)

cat(
  "Trees loaded:      ",
  toyTrees$numTrees,
  "\n",
  sep = ""
)

cat(
  "Master-tree tips:  ",
  ape::Ntip(toyTrees$masterTree),
  "\n",
  sep = ""
)

saveRDS(
  toyTrees,
  rawToyTreesFile
)

########################################################################
## Identify trees with node-matching problems
########################################################################

cat(
  "\nChecking all trees for node-matching problems...\n"
)

status <- character(
  length(toyTrees$trees)
)

for (i in seq_along(toyTrees$trees)) {

  status[i] <- checkTree(
    toyTrees$trees[[i]],
    toyTrees$masterTree
  )

  if (i %% 100 == 0) {
    cat(
      "Checked ",
      i,
      " of ",
      length(toyTrees$trees),
      "\n",
      sep = ""
    )
  }
}

statusTable <- data.frame(
  index = seq_along(toyTrees$trees),
  gene = names(toyTrees$trees),
  status = status,
  stringsAsFactors = FALSE
)

write.csv(
  statusTable,
  statusFile,
  row.names = FALSE
)

badIndices <- which(
  status != "VALID"
)

badGeneNames <- names(
  toyTrees$trees
)[badIndices]

writeLines(
  badGeneNames,
  badNamesFile
)

cat(
  "\nInitial tree status:\n"
)

print(
  table(status)
)

cat(
  "\nTrees requiring repair: ",
  length(badIndices),
  "\n",
  sep = ""
)

########################################################################
## Repair failed trees
########################################################################

fixedTrees <- toyTrees$trees

fixResults <- vector(
  mode = "list",
  length = length(badIndices)
)

if (length(badIndices) > 0) {

  for (j in seq_along(badIndices)) {

    i <- badIndices[j]

    cat(
      "Fixing ",
      j,
      " of ",
      length(badIndices),
      ": ",
      names(toyTrees$trees)[i],
      "\n",
      sep = ""
    )

    fixResults[[j]] <- tryCatch(
      {
        correctedTree <- fixGenePseudoroot(
          geneTree = toyTrees$trees[[i]],
          masterTree = toyTrees$masterTree
        )

        fixedTrees[[i]] <- correctedTree

        data.frame(
          index = i,
          gene = names(toyTrees$trees)[i],
          original_status = status[i],
          repair_status = "FIXED",
          validation_status = "VALID",
          error = "",
          stringsAsFactors = FALSE
        )
      },
      error = function(e) {
        data.frame(
          index = i,
          gene = names(toyTrees$trees)[i],
          original_status = status[i],
          repair_status = "FAILED",
          validation_status = "INVALID",
          error = conditionMessage(e),
          stringsAsFactors = FALSE
        )
      }
    )

    # Checkpoint every 10 attempted repairs.
    if (j %% 10 == 0) {

      checkpointTrees <- toyTrees
      checkpointTrees$trees <- fixedTrees

      saveRDS(
        checkpointTrees,
        checkpointFile
      )

      write.csv(
        do.call(
          rbind,
          fixResults[seq_len(j)]
        ),
        fixSummaryFile,
        row.names = FALSE
      )
    }
  }

  fixSummary <- do.call(
    rbind,
    fixResults
  )

} else {

  fixSummary <- data.frame(
    index = integer(0),
    gene = character(0),
    original_status = character(0),
    repair_status = character(0),
    validation_status = character(0),
    error = character(0),
    stringsAsFactors = FALSE
  )
}

write.csv(
  fixSummary,
  fixSummaryFile,
  row.names = FALSE
)

cat(
  "\nRepair summary:\n"
)

if (nrow(fixSummary) > 0) {
  print(
    table(fixSummary$repair_status)
  )
} else {
  cat(
    "No trees required repair.\n"
  )
}

########################################################################
## Require all attempted repairs to succeed
########################################################################

failedRepairs <- fixSummary[
  fixSummary$repair_status != "FIXED",
  ,
  drop = FALSE
]

if (nrow(failedRepairs) > 0) {
  stop(
    nrow(failedRepairs),
    " trees could not be repaired. See:\n",
    fixSummaryFile
  )
}

########################################################################
## Save corrected trees object
########################################################################

toyTrees$trees <- fixedTrees

saveRDS(
  toyTrees,
  fixedToyTreesFile
)

cat(
  "\nSaved corrected trees object:\n",
  fixedToyTreesFile,
  "\n",
  sep = ""
)

########################################################################
## Final validation of repaired trees
########################################################################

if (length(badIndices) > 0) {

  cat(
    "\nValidating repaired trees...\n"
  )

  finalRepairStatus <- vapply(
    badIndices,
    function(i) {
      checkTree(
        toyTrees$trees[[i]],
        toyTrees$masterTree
      )
    },
    character(1)
  )

  print(
    table(finalRepairStatus)
  )

  if (any(finalRepairStatus != "VALID")) {
    stop(
      "One or more repaired trees failed final validation."
    )
  }

} else {

  cat(
    "\nNo repaired trees require final validation.\n"
  )
}

########################################################################
## Final object checks
########################################################################

if (length(toyTrees$trees) != toyTrees$numTrees) {
  stop(
    "The corrected object contains an unexpected number of trees."
  )
}

if (length(toyTrees$lengths) != toyTrees$numTrees) {
  stop(
    "The corrected object contains an unexpected number of ",
    "tree-length records."
  )
}

if (ape::Ntip(toyTrees$masterTree) < 2) {
  stop(
    "The master tree contains fewer than two tips."
  )
}

masterTips <- toyTrees$masterTree$tip.label

treesWithUnexpectedTips <- which(
  vapply(
    toyTrees$trees,
    function(tree) {
      any(
        !tree$tip.label %in% masterTips
      )
    },
    logical(1)
  )
)

if (length(treesWithUnexpectedTips) > 0) {
  stop(
    length(treesWithUnexpectedTips),
    " gene trees contain species not present in the master tree."
  )
}

########################################################################
## Completion summary
########################################################################

cat(
  "\nTree preprocessing completed successfully.\n",
  "Total trees:       ", toyTrees$numTrees, "\n",
  "Master-tree tips:  ", ape::Ntip(toyTrees$masterTree), "\n",
  "Corrected trees:   ", length(badIndices), "\n",
  "Output object:     ", fixedToyTreesFile, "\n",
  sep = ""
)