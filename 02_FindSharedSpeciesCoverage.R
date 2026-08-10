#!/usr/bin/env Rscript

########################################################################
## Libraries
########################################################################

suppressPackageStartupMessages({
  library(ape)
})

########################################################################
## Command-line arguments
########################################################################

args <- commandArgs(
  trailingOnly = TRUE
)

if (length(args) < 2) {
  stop(
    paste0(
      "Usage:\n",
      "Rscript FindSharedSpeciesCoverage.R ",
      "<gene_tree_file> <output_dir> [minimum_complete_genes]\n"
    )
  )
}

geneTreeFile <- normalizePath(
  args[1],
  mustWork = TRUE
)

outputDir <- args[2]

minimumCompleteGenes <- if (length(args) >= 3) {
  as.integer(args[3])
} else {
  20L
}


########################################################################
## Configuration derived from inputs
########################################################################

workingDir <- dirname(
  geneTreeFile
)

dir.create(
  outputDir,
  recursive = TRUE,
  showWarnings = FALSE
)

speciesSetDir <- file.path(
  outputDir,
  "SpeciesSets"
)

completeGeneDir <- file.path(
  outputDir,
  "CompleteGeneLists"
)

dir.create(
  speciesSetDir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  completeGeneDir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat(
  "Gene-tree file:         ",
  geneTreeFile,
  "\n",
  sep = ""
)

cat(
  "Output directory:       ",
  normalizePath(
    outputDir,
    mustWork = FALSE
  ),
  "\n",
  sep = ""
)

cat(
  "Minimum complete genes: ",
  minimumCompleteGenes,
  "\n",
  sep = ""
)
########################################################################
## Read gene trees
########################################################################

cat("Reading gene-tree file:\n")
cat(geneTreeFile, "\n\n")

treeLines <- readLines(geneTreeFile)
treeLines <- treeLines[nzchar(trimws(treeLines))]

if (length(treeLines) == 0) {
  stop("The gene-tree file contains no non-empty lines.")
}

if (any(!grepl("\t", treeLines))) {
  stop(
    paste(
      "At least one line does not contain a tab separating",
      "the gene ID from the Newick tree."
    )
  )
}

geneIDs <- sub("\t.*$", "", treeLines)
treeStrings <- sub("^[^\t]+\t", "", treeLines)

geneTrees <- lapply(
  treeStrings,
  function(treeString) {
    read.tree(text = treeString)
  }
)

names(geneTrees) <- geneIDs

cat("Gene trees read:", length(geneTrees), "\n")

########################################################################
## Check for duplicate gene IDs
########################################################################

duplicatedGeneIDs <- unique(
  geneIDs[duplicated(geneIDs)]
)

if (length(duplicatedGeneIDs) > 0) {
  warning(
    paste(
      "Duplicate gene IDs were found:",
      paste(duplicatedGeneIDs, collapse = ", ")
    )
  )
}

########################################################################
## Create gene-by-species presence matrix
########################################################################

allSpecies <- sort(
  unique(
    unlist(
      lapply(
        geneTrees,
        function(tree) tree$tip.label
      )
    )
  )
)

cat("Unique species represented:", length(allSpecies), "\n\n")

presenceMatrix <- matrix(
  FALSE,
  nrow = length(geneTrees),
  ncol = length(allSpecies),
  dimnames = list(
    geneIDs,
    allSpecies
  )
)

for (i in seq_along(geneTrees)) {
  presenceMatrix[
    i,
    geneTrees[[i]]$tip.label
  ] <- TRUE
}

saveRDS(
  presenceMatrix,
  file.path(
    outputDir,
    "GeneSpeciesPresenceMatrix.rds"
  )
)

write.csv(
  data.frame(
    GeneID = rownames(presenceMatrix),
    presenceMatrix,
    check.names = FALSE
  ),
  file.path(
    outputDir,
    "GeneSpeciesPresenceMatrix.csv"
  ),
  row.names = FALSE
)

########################################################################
## Write species occurrence frequencies
########################################################################

speciesFrequency <- colSums(presenceMatrix)

speciesFrequencyTable <- data.frame(
  Species = names(speciesFrequency),
  GenesPresent = as.integer(speciesFrequency),
  PercentGenesPresent = round(
    100 * speciesFrequency / nrow(presenceMatrix),
    4
  ),
  stringsAsFactors = FALSE
)

speciesFrequencyTable <- speciesFrequencyTable[
  order(
    speciesFrequencyTable$GenesPresent,
    decreasing = TRUE
  ),
]

write.csv(
  speciesFrequencyTable,
  file.path(
    outputDir,
    "SpeciesFrequencyAcrossGenes.csv"
  ),
  row.names = FALSE
)

########################################################################
## Helper function
########################################################################

getCompleteGeneIndexes <- function(speciesSet) {

  if (length(speciesSet) == 0) {
    return(seq_len(nrow(presenceMatrix)))
  }

  which(
    rowSums(
      presenceMatrix[
        ,
        speciesSet,
        drop = FALSE
      ]
    ) == length(speciesSet)
  )
}

########################################################################
## Greedy species-removal search
########################################################################

currentSpecies <- allSpecies

coverageResults <- data.frame(
  SpeciesCount = integer(),
  CompleteGenes = integer(),
  SpeciesRemoved = character(),
  stringsAsFactors = FALSE
)

speciesSets <- list()
completeGeneSets <- list()

cat("Beginning greedy species-removal search...\n\n")

while (length(currentSpecies) >= 1) {

  speciesCount <- length(currentSpecies)

  completeIndexes <- getCompleteGeneIndexes(
    currentSpecies
  )

  completeGeneIDs <- rownames(
    presenceMatrix
  )[completeIndexes]

  speciesSets[[as.character(speciesCount)]] <- currentSpecies
  completeGeneSets[[as.character(speciesCount)]] <- completeGeneIDs

  speciesSetFile <- file.path(
    speciesSetDir,
    paste0(
      "SpeciesSet_",
      speciesCount,
      ".txt"
    )
  )

  writeLines(
    currentSpecies,
    speciesSetFile
  )

  completeGeneFile <- file.path(
    completeGeneDir,
    paste0(
      "CompleteGenes_",
      speciesCount,
      "_species.txt"
    )
  )

  writeLines(
    completeGeneIDs,
    completeGeneFile
  )

  if (speciesCount == length(allSpecies)) {
    speciesRemoved <- NA_character_
  }

  coverageResults <- rbind(
    coverageResults,
    data.frame(
      SpeciesCount = speciesCount,
      CompleteGenes = length(completeGeneIDs),
      SpeciesRemoved = if (
        exists("speciesRemoved")
      ) {
        speciesRemoved
      } else {
        NA_character_
      },
      stringsAsFactors = FALSE
    )
  )

  cat(
    "Species:",
    speciesCount,
    "| Complete genes:",
    length(completeGeneIDs),
    "\n"
  )

  if (speciesCount == 1) {
    break
  }

  ######################################################################
  ## Test removal of each remaining species
  ######################################################################

  candidateCoverage <- vapply(
    currentSpecies,
    function(speciesToRemove) {

      candidateSpecies <- currentSpecies[
        currentSpecies != speciesToRemove
      ]

      length(
        getCompleteGeneIndexes(
          candidateSpecies
        )
      )
    },
    integer(1)
  )

  ######################################################################
  ## Tie-breaking
  ##
  ## 1. Choose removal giving maximum complete-gene coverage.
  ## 2. If tied, remove the species occurring in the fewest genes.
  ## 3. If still tied, use alphabetical order for reproducibility.
  ######################################################################

  maximumCoverage <- max(candidateCoverage)

  tiedSpecies <- names(
    candidateCoverage[
      candidateCoverage == maximumCoverage
    ]
  )

  if (length(tiedSpecies) > 1) {

    tiedFrequencies <- speciesFrequency[
      tiedSpecies
    ]

    minimumFrequency <- min(
      tiedFrequencies
    )

    tiedSpecies <- tiedSpecies[
      tiedFrequencies == minimumFrequency
    ]
  }

  speciesRemoved <- sort(
    tiedSpecies
  )[1]

  currentSpecies <- currentSpecies[
    currentSpecies != speciesRemoved
  ]
}

########################################################################
## Correct SpeciesRemoved so each row records the species removed
## to reach that row's species set
########################################################################

coverageResults$SpeciesRemoved <- c(
  NA_character_,
  vapply(
    seq_len(nrow(coverageResults) - 1),
    function(i) {

      previousSet <- speciesSets[[
        as.character(coverageResults$SpeciesCount[i])
      ]]

      currentSet <- speciesSets[[
        as.character(coverageResults$SpeciesCount[i + 1])
      ]]

      setdiff(
        previousSet,
        currentSet
      )[1]
    },
    character(1)
  )
)

########################################################################
## Add output paths and retained-species strings
########################################################################

coverageResults$SpeciesSetFile <- file.path(
  "SpeciesSets",
  paste0(
    "SpeciesSet_",
    coverageResults$SpeciesCount,
    ".txt"
  )
)

coverageResults$CompleteGeneFile <- file.path(
  "CompleteGeneLists",
  paste0(
    "CompleteGenes_",
    coverageResults$SpeciesCount,
    "_species.txt"
  )
)

coverageResults$SpeciesRemaining <- vapply(
  coverageResults$SpeciesCount,
  function(speciesCount) {
    paste(
      speciesSets[[as.character(speciesCount)]],
      collapse = ";"
    )
  },
  character(1)
)

########################################################################
## Write full coverage summary
########################################################################

coverageSummaryFile <- file.path(
  outputDir,
  "CompleteGeneCoverageBySpeciesCount.csv"
)

write.csv(
  coverageResults,
  coverageSummaryFile,
  row.names = FALSE
)

saveRDS(
  speciesSets,
  file.path(
    outputDir,
    "SpeciesSetsByCount.rds"
  )
)

saveRDS(
  completeGeneSets,
  file.path(
    outputDir,
    "CompleteGeneSetsBySpeciesCount.rds"
  )
)

########################################################################
## Identify largest species set with minimum required complete genes
########################################################################

eligibleRows <- coverageResults[
  coverageResults$CompleteGenes >= minimumCompleteGenes,
  ,
  drop = FALSE
]

if (nrow(eligibleRows) == 0) {

  warning(
    paste(
      "No species set had at least",
      minimumCompleteGenes,
      "complete genes."
    )
  )

} else {

  recommendedRow <- eligibleRows[
    which.max(eligibleRows$SpeciesCount),
    ,
    drop = FALSE
  ]

  recommendedSpeciesCount <- recommendedRow$SpeciesCount[1]

  recommendedSpecies <- speciesSets[[
    as.character(recommendedSpeciesCount)
  ]]

  recommendedGenes <- completeGeneSets[[
    as.character(recommendedSpeciesCount)
  ]]

  writeLines(
    recommendedSpecies,
    file.path(
      outputDir,
      paste0(
        "RecommendedSpeciesSet_",
        recommendedSpeciesCount,
        "_species_min_",
        minimumCompleteGenes,
        "_genes.txt"
      )
    )
  )

  writeLines(
    recommendedGenes,
    file.path(
      outputDir,
      paste0(
        "RecommendedCompleteGenes_",
        recommendedSpeciesCount,
        "_species.txt"
      )
    )
  )

  write.csv(
    recommendedRow,
    file.path(
      outputDir,
      "RecommendedSpeciesSetSummary.csv"
    ),
    row.names = FALSE
  )

  cat("\nRecommended species set:\n")
  cat(
    "Species:",
    recommendedSpeciesCount,
    "\n"
  )
  cat(
    "Complete genes:",
    length(recommendedGenes),
    "\n"
  )
}

########################################################################
## Write a compact threshold table
########################################################################

thresholds <- c(
  1,
  5,
  10,
  20,
  50,
  100,
  250,
  500,
  1000
)

thresholdResults <- do.call(
  rbind,
  lapply(
    thresholds,
    function(threshold) {

      eligible <- coverageResults[
        coverageResults$CompleteGenes >= threshold,
        ,
        drop = FALSE
      ]

      if (nrow(eligible) == 0) {
        return(
          data.frame(
            MinimumCompleteGenes = threshold,
            MaximumSpeciesCount = NA_integer_,
            CompleteGenes = NA_integer_
          )
        )
      }

      best <- eligible[
        which.max(eligible$SpeciesCount),
        ,
        drop = FALSE
      ]

      data.frame(
        MinimumCompleteGenes = threshold,
        MaximumSpeciesCount = best$SpeciesCount[1],
        CompleteGenes = best$CompleteGenes[1]
      )
    }
  )
)

write.csv(
  thresholdResults,
  file.path(
    outputDir,
    "CoverageThresholdSummary.csv"
  ),
  row.names = FALSE
)

########################################################################
## Finish
########################################################################

cat("\nAnalysis complete.\n")
cat("Outputs written to:\n")
cat(outputDir, "\n")