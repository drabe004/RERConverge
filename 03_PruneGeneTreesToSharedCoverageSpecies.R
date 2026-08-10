#!/usr/bin/env Rscript

########################################################################
## Libraries
########################################################################

.libPaths(
  "/projects/standard/mcgaughs/drabe004/R/x86_64-pc-linux-gnu-library/4.0"
)

suppressPackageStartupMessages({
  library(ape)
})

########################################################################
## Command-line arguments
########################################################################

args <- commandArgs(
  trailingOnly = TRUE
)

if (length(args) < 3) {
  stop(
    paste0(
      "Usage:\n",
      "Rscript PruneGeneTreesToSpeciesSet.R ",
      "<gene_tree_file> <species_list_file> <output_tree_file>\n"
    )
  )
}

geneTreeFile <- normalizePath(
  args[1],
  mustWork = TRUE
)

speciesListFile <- normalizePath(
  args[2],
  mustWork = TRUE
)

prunedTreeFile <- args[3]


########################################################################
## Report inputs
########################################################################

cat(
  "Gene-tree file:   ",
  geneTreeFile,
  "\n",
  sep = ""
)

cat(
  "Species list:     ",
  speciesListFile,
  "\n",
  sep = ""
)

cat(
  "Output tree file: ",
  prunedTreeFile,
  "\n",
  sep = ""
)

########################################################################
## Read selected species
########################################################################

speciesList <- scan(
  speciesListFile,
  what = character(),
  quiet = TRUE
)

if (length(speciesList) < 2) {
  stop(
    "Species list must contain at least 2 species, but found ",
    length(speciesList),
    "."
  )
}

if (anyDuplicated(speciesList)) {
  stop("Duplicate species names found in species list.")
}

cat(
  "Selected species: ",
  length(speciesList),
  "\n",
  sep = ""
)
########################################################################
## Read original gene-tree file
########################################################################

treeLines <- readLines(geneTreeFile)
treeLines <- treeLines[nzchar(trimws(treeLines))]

if (length(treeLines) == 0) {
  stop("Gene-tree file contains no non-empty lines.")
}

if (any(!grepl("\t", treeLines))) {
  stop(
    "At least one line lacks the tab separating gene ID and tree."
  )
}

geneNames <- sub("\t.*$", "", treeLines)
treeStrings <- sub("^[^\t]+\t", "", treeLines)

cat("Original gene trees:", length(treeStrings), "\n")

########################################################################
## Prune gene trees to the selected 99 species
########################################################################

prunedTrees <- lapply(
  treeStrings,
  function(treeText) {

    tree <- ape::read.tree(text = treeText)

    keep <- intersect(
      tree$tip.label,
      speciesList
    )

    if (length(keep) < 2) {
      return(NULL)
    }

    ape::keep.tip(
      tree,
      keep
    )
  }
)

keepTrees <- !vapply(
  prunedTrees,
  is.null,
  logical(1)
)

prunedTrees <- prunedTrees[keepTrees]
geneNames <- geneNames[keepTrees]

if (length(prunedTrees) == 0) {
  stop("No gene trees remained after pruning.")
}

speciesCounts <- vapply(
  prunedTrees,
  ape::Ntip,
  integer(1)
)

completeTreeCount <- sum(
  speciesCounts == length(speciesList)
)

cat("Trees retained:", length(prunedTrees), "\n")
cat("Maximum tips:", max(speciesCounts), "\n")
cat("Complete 99-species trees:", completeTreeCount, "\n")

if (completeTreeCount < 20) {
  stop(
    "Only ",
    completeTreeCount,
    " trees contain all 99 species; at least 20 are required."
  )
}

########################################################################
## Write pruned gene trees
########################################################################

writeLines(
  paste(
    geneNames,
    vapply(
      prunedTrees,
      ape::write.tree,
      character(1)
    ),
    sep = "\t"
  ),
  prunedTreeFile
)

cat("Wrote:", prunedTreeFile, "\n")