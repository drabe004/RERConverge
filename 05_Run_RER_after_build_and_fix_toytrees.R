#!/usr/bin/env Rscript

########################################################################
## Standard RERconverge analysis from a pseudoroot-corrected toyTrees
## object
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

if (length(args) != 7) {
  stop(
    paste0(
      "Usage:\n",
      "Rscript 05_RERconverge_standard.R ",
      "<fixed_toytrees_rds> ",
      "<output_dir> ",
      "<dataset_label> ",
      "<min_sp> ",
      "<min_pos> ",
      "<n_perm> ",
      "<random_seed>\n"
    )
  )
}

fixedToyTreesFile <- normalizePath(
  args[1],
  mustWork = TRUE
)

outputDir <- args[2]

datasetLabel <- args[3]

minSp <- as.integer(
  args[4]
)

minPos <- as.integer(
  args[5]
)

nPerm <- as.integer(
  args[6]
)

randomSeed <- as.integer(
  args[7]
)

########################################################################
## Output directory
########################################################################

dir.create(
  outputDir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(outputDir)) {
  stop(
    "Could not create output directory: ",
    outputDir
  )
}

outputDir <- normalizePath(
  outputDir,
  mustWork = TRUE
)

setwd(
  outputDir
)

cat(
  "Fixed toyTrees:      ",
  fixedToyTreesFile,
  "\n",
  sep = ""
)

cat(
  "Output directory:    ",
  outputDir,
  "\n",
  sep = ""
)

cat(
  "Dataset label:       ",
  datasetLabel,
  "\n",
  sep = ""
)

cat(
  "Minimum species:     ",
  minSp,
  "\n",
  sep = ""
)

cat(
  "Minimum foreground:  ",
  minPos,
  "\n",
  sep = ""
)

cat(
  "Permulations:        ",
  nPerm,
  "\n",
  sep = ""
)

cat(
  "Random seed:         ",
  randomSeed,
  "\n",
  sep = ""
)

cat(
  "RERconverge version: ",
  as.character(
    packageVersion("RERconverge")
  ),
  "\n",
  sep = ""
)

########################################################################
## Output filenames
########################################################################

toyTreesFile <- paste0(
  datasetLabel,
  "_toyTrees_fixedPseudoroots.rds"
)

rerFile <- paste0(
  datasetLabel,
  "_weighted_scaled_residuals.rds"
)

masterTipFile <- paste0(
  datasetLabel,
  "_masterTree_tip_labels.txt"
)

masterTreeFile <- paste0(
  datasetLabel,
  "_MasterTree_Rooted.tre"
)

masterTreePDF <- paste0(
  datasetLabel,
  "_MasterTree_Rooted.pdf"
)

highlightedTreePDF <- paste0(
  datasetLabel,
  "_MasterTree_CavefishHighlighted.pdf"
)

weightedTraitTreeFile <- paste0(
  datasetLabel,
  "_cavefish_weighted_trait_tree.tre"
)

weightedTraitTreePDF <- paste0(
  datasetLabel,
  "_cavefish_weighted_trait_tree.pdf"
)

weightedCorrelationFile <- paste0(
  datasetLabel,
  "_cavefish_weighted_RER_correlations.csv"
)

weightedHistogramFile <- paste0(
  datasetLabel,
  "_cavefish_weighted_correlation_pvalue_histograms.pdf"
)

cladeTraitTreeFile <- paste0(
  datasetLabel,
  "_cavefish_clade_trait_tree.tre"
)

cladeTraitTreePDF <- paste0(
  datasetLabel,
  "_cavefish_clade_trait_tree.pdf"
)

cladeCorrelationFile <- paste0(
  datasetLabel,
  "_cavefish_clade_RER_correlations.csv"
)

permFile <- paste0(
  datasetLabel,
  "_cavefish_",
  nPerm,
  "_CC_permulations.rds"
)

permPvalueFile <- paste0(
  datasetLabel,
  "_cavefish_",
  nPerm,
  "_CC_permulations_adjPvals.csv"
)

permHistogramFile <- paste0(
  datasetLabel,
  "_cavefish_permulation_pvalue_histograms.pdf"
)

########################################################################
## Load pseudoroot-corrected trees object
########################################################################

cat(
  "\nLoading pseudoroot-corrected trees object...\n"
)

toyTrees <- readRDS(
  fixedToyTreesFile
)

########################################################################
## Validate trees object
########################################################################

cat(
  "Gene trees loaded:   ",
  toyTrees$numTrees,
  "\n",
  sep = ""
)

cat(
  "Maximum species:     ",
  toyTrees$maxSp,
  "\n",
  sep = ""
)

cat(
  "Master-tree tips:    ",
  ape::Ntip(toyTrees$masterTree),
  "\n",
  sep = ""
)

cat(
  "Trees stored:        ",
  length(toyTrees$trees),
  "\n",
  sep = ""
)

cat(
  "Tree lengths stored: ",
  length(toyTrees$lengths),
  "\n",
  sep = ""
)

if (length(toyTrees$trees) != toyTrees$numTrees) {
  stop(
    "Mismatch between toyTrees$numTrees and ",
    "length(toyTrees$trees)."
  )
}

if (length(toyTrees$lengths) != toyTrees$numTrees) {
  stop(
    "Mismatch between toyTrees$numTrees and ",
    "length(toyTrees$lengths)."
  )
}

if (is.null(toyTrees$masterTree$edge.length)) {
  stop(
    "The RERconverge master tree has no branch lengths."
  )
}

if (anyNA(toyTrees$masterTree$edge.length)) {
  stop(
    "The RERconverge master tree contains missing branch lengths."
  )
}

########################################################################
## Save working trees object
########################################################################

saveRDS(
  toyTrees,
  file = toyTreesFile
)

########################################################################
## Save master-tree tip labels
########################################################################

writeLines(
  toyTrees$masterTree$tip.label,
  con = masterTipFile
)

########################################################################
## Calculate weighted and scaled relative evolutionary rates
########################################################################

cat(
  "\nCalculating weighted and scaled RERs...\n"
)

RERw <- RERconverge::getAllResiduals(
  toyTrees,
  transform = "sqrt",
  weighted = TRUE,
  scale = TRUE
)

saveRDS(
  RERw,
  file = rerFile
)

cat(
  "RER matrix dimensions: ",
  paste(
    dim(RERw),
    collapse = " x "
  ),
  "\n",
  sep = ""
)

########################################################################
## Define candidate cavefish foreground species
########################################################################

candidateCavefish <- c(
  "TeleostOtophysaCharaciformesCharacidaeAstyanaxmexicanus1",
  "TeleostOtophysaSiluriformesHeptapteridaeRhamdiazongolicensis",
  "TeleostOtophysaSiluriformesHeptapteridaeRhamdiareddelli",
  "TeleostOtophysaSiluriformesHeptapteridaeRhamdialaluchensis",
  "TeleostOtophysaSiluriformesHeptapteridaeRhamdiamacuspanensis",
  "TeleostOtophysaSiluriformesIctaluridaePrietellaphreatophila",
  "TeleostOtophysaCypriniformesNemacheilidaeSchisturaspiesi",
  "TeleostOtophysaCypriniformesNemacheilidaeSchisturakaysonei",
  "TeleostOtophysaCypriniformesNemacheilidaeNemacheilustroglocateractus",
  "TeleostOtophysaCypriniformesNemacheilidaeSchisturaoedipus",
  "TeleostOtophysaCypriniformesCyprinidaeSinocyclocheilusanshuiensis",
  "TeleostOtophysaCypriniformesCyprinidaeSinocyclocheilusrhinocerous",
  "TeleostEuteleostOphidiariaOphidiiformesBythitidaeTyphliasanapearsei",
  "TeleostEuteleostAnabantariaSynbranchiformesSynbranchidaeOphisternoninfernale",
  "TeleostEuteleostAnabantariaSynbranchiformesMastacembelidaeMastacembelusbrichardi",
  "TeleostOsteoglossiformesOsteoglossiformesMormyridaeStomatorhinusmicrops",
  "TeleostEuteleostOphidiariaOphidiiformesBythidaeLucifugadentata"
)

########################################################################
## Retain cavefish present in this master tree
########################################################################

cavefish <- intersect(
  candidateCavefish,
  toyTrees$masterTree$tip.label
)

excludedCavefish <- setdiff(
  candidateCavefish,
  cavefish
)

cat(
  "\nCandidate cavefish: ",
  length(candidateCavefish),
  "\n",
  sep = ""
)

cat(
  "Cavefish retained:  ",
  length(cavefish),
  "\n",
  sep = ""
)

cat(
  "Cavefish excluded:  ",
  length(excludedCavefish),
  "\n",
  sep = ""
)

if (length(excludedCavefish) > 0) {

  cat(
    "\nCavefish excluded from this analysis:\n"
  )

  cat(
    paste(
      excludedCavefish,
      collapse = "\n"
    ),
    "\n"
  )
}

if (length(cavefish) < minPos) {
  stop(
    "Only ",
    length(cavefish),
    " cavefish were retained, which is below min_pos = ",
    minPos,
    "."
  )
}

########################################################################
## Define and verify outgroup
########################################################################

fishOutgroup <- paste0(
  "LepisosteiformesLepisosteiformes",
  "LepisosteidaeLepisosteusoculatus"
)

if (!fishOutgroup %in% toyTrees$masterTree$tip.label) {
  stop(
    "Requested outgroup is absent from the master tree:\n",
    fishOutgroup
  )
}

########################################################################
## Root and save master tree
########################################################################

rootedMasterTree <- ape::root(
  toyTrees$masterTree,
  outgroup = fishOutgroup,
  resolve.root = TRUE
)

ape::write.tree(
  rootedMasterTree,
  file = masterTreeFile
)

pdf(
  masterTreePDF,
  width = 14,
  height = 28
)

plot.phylo(
  rootedMasterTree,
  y.lim = 150,
  cex = 0.5,
  font = 1,
  no.margin = TRUE
)

dev.off()

########################################################################
## Plot master tree with cavefish highlighted
########################################################################

pdf(
  highlightedTreePDF,
  width = 14,
  height = 28
)

plotTreeHighlightBranches(
  rootedMasterTree,
  hlspecies = cavefish,
  hlcols = "purple",
  main = paste0(
    datasetLabel,
    ": cavefish foreground"
  )
)

dev.off()

########################################################################
## Build weighted all-branches phenotype tree
########################################################################

cavefishWeightedTree <- foreground2Tree(
  cavefish,
  toyTrees,
  clade = "all",
  weighted = TRUE
)

ape::write.tree(
  cavefishWeightedTree,
  file = weightedTraitTreeFile
)

pdf(
  weightedTraitTreePDF,
  width = 14,
  height = 28
)

plot(
  cavefishWeightedTree,
  cex = 0.35,
  no.margin = TRUE,
  main = paste0(
    datasetLabel,
    ": cavefish weighted phenotype tree"
  )
)

weightedLabels <- round(
  cavefishWeightedTree$edge.length,
  3
)

weightedLabels[
  weightedLabels == 0
] <- NA

edgelabels(
  weightedLabels,
  col = "black",
  bg = "transparent",
  adj = c(0.5, -0.5),
  cex = 0.25,
  frame = "n"
)

dev.off()

########################################################################
## Weighted cavefish correlation analysis
########################################################################

cat(
  "\nRunning weighted cavefish correlation analysis...\n"
)

weightedCavefishPaths <- tree2Paths(
  cavefishWeightedTree,
  toyTrees
)

weightedCorrelation <- correlateWithBinaryPhenotype(
  RERw,
  weightedCavefishPaths,
  min.sp = minSp,
  min.pos = minPos,
  weighted = "auto"
)

weightedCorrelation <- weightedCorrelation[
  order(weightedCorrelation$P),
]

write.csv(
  weightedCorrelation,
  file = weightedCorrelationFile,
  row.names = TRUE
)

########################################################################
## Plot weighted correlation p-value distributions
########################################################################

pdf(
  weightedHistogramFile,
  width = 12,
  height = 6
)

par(
  mfrow = c(1, 2)
)

hist(
  weightedCorrelation$P,
  breaks = 20,
  xlab = "P-value",
  main = "Cavefish RER correlation P-values"
)

hist(
  weightedCorrelation$p.adj,
  breaks = 20,
  xlab = "Adjusted P-value",
  main = "Cavefish adjusted P-values"
)

dev.off()

########################################################################
## Define cavefish clades for phylogenetic permulations
########################################################################

cavefishClades <- list(

  rhamdiaPair1 = c(
    "TeleostOtophysaSiluriformesHeptapteridaeRhamdiazongolicensis",
    "TeleostOtophysaSiluriformesHeptapteridaeRhamdiareddelli"
  ),

  rhamdiaPair2 = c(
    "TeleostOtophysaSiluriformesHeptapteridaeRhamdialaluchensis",
    "TeleostOtophysaSiluriformesHeptapteridaeRhamdiamacuspanensis"
  ),

  rhamdiaClade = c(
    "rhamdiaPair1",
    "rhamdiaPair2"
  ),

  schisturaClade = c(
    "TeleostOtophysaCypriniformesNemacheilidaeSchisturaspiesi",
    "TeleostOtophysaCypriniformesNemacheilidaeSchisturakaysonei"
  ),

  nemacheilusOedipusClade = c(
    "TeleostOtophysaCypriniformesNemacheilidaeNemacheilustroglocateractus",
    "TeleostOtophysaCypriniformesNemacheilidaeSchisturaoedipus"
  )
)

########################################################################
## Verify clade species
########################################################################

cladeEntries <- unique(
  unlist(
    cavefishClades,
    use.names = FALSE
  )
)

missingCladeSpecies <- setdiff(
  cladeEntries,
  c(
    toyTrees$masterTree$tip.label,
    names(cavefishClades)
  )
)

if (length(missingCladeSpecies) > 0) {
  stop(
    paste0(
      "One or more cavefish-clade species are absent ",
      "from the master tree:\n",
      paste(
        missingCladeSpecies,
        collapse = "\n"
      )
    )
  )
}

########################################################################
## Construct clade-aware phenotype tree
########################################################################

cavefishFgTree <- foreground2TreeClades(
  cavefish,
  cavefishClades,
  toyTrees,
  plotTree = FALSE
)

ape::write.tree(
  cavefishFgTree,
  file = cladeTraitTreeFile
)

pdf(
  cladeTraitTreePDF,
  width = 14,
  height = 28
)

plotTreeHighlightBranches(
  cavefishFgTree,
  hlspecies = which(
    cavefishFgTree$edge.length == 1
  ),
  hlcols = "blue",
  main = paste0(
    datasetLabel,
    ": cavefish clade-aware phenotype tree"
  )
)

dev.off()

########################################################################
## Calculate clade-aware paths and correlations
########################################################################

cat(
  "\nRunning clade-aware cavefish correlation analysis...\n"
)

cavefishCladePaths <- tree2PathsClades(
  cavefishFgTree,
  toyTrees
)

cladeCorrelation <- correlateWithBinaryPhenotype(
  RERw,
  cavefishCladePaths,
  min.sp = minSp,
  min.pos = minPos,
  weighted = "auto"
)

cladeCorrelation <- cladeCorrelation[
  order(cladeCorrelation$P),
]

write.csv(
  cladeCorrelation,
  file = cladeCorrelationFile,
  row.names = TRUE
)

########################################################################
## Complete-case binary phylogenetic permulations
########################################################################

rootSpecies <- fishOutgroup
masterTree <- rootedMasterTree

set.seed(
  randomSeed
)

cat(
  "\nRunning ",
  nPerm,
  " complete-case permulations...\n",
  sep = ""
)

permCC <- getPermsBinary(
  nPerm,
  cavefish,
  cavefishClades,
  rootSpecies,
  RERw,
  toyTrees,
  masterTree,
  permmode = "cc"
)

saveRDS(
  permCC,
  file = permFile
)

########################################################################
## Calculate empirical permulation p-values
########################################################################

permPvals <- permpvalcor(
  cladeCorrelation,
  permCC
)

permPvalCC <- data.frame(
  Gene = names(permPvals),
  permpval = as.numeric(permPvals),
  stringsAsFactors = FALSE
)

permPvalCC$Adjpval <- p.adjust(
  permPvalCC$permpval,
  method = "BH"
)

permPvalCC <- permPvalCC[
  order(permPvalCC$permpval),
]

write.csv(
  permPvalCC,
  file = permPvalueFile,
  row.names = FALSE
)

########################################################################
## Plot permulation p-value distributions
########################################################################

pdf(
  permHistogramFile,
  width = 12,
  height = 6
)

par(
  mfrow = c(1, 2)
)

hist(
  permPvalCC$permpval,
  breaks = 20,
  xlab = "Permulation P-value",
  main = "Cavefish permulation P-values"
)

hist(
  permPvalCC$Adjpval,
  breaks = 20,
  xlab = "BH-adjusted permulation P-value",
  main = "Adjusted cavefish permulation P-values"
)

dev.off()

########################################################################
## Finish
########################################################################

cat(
  "\nRERconverge analysis completed successfully.\n"
)

cat(
  "Dataset:          ",
  datasetLabel,
  "\n",
  sep = ""
)

cat(
  "Master-tree tips: ",
  ape::Ntip(toyTrees$masterTree),
  "\n",
  sep = ""
)

cat(
  "Output directory: ",
  outputDir,
  "\n",
  sep = ""
)

cat(
  "RER matrix:       ",
  rerFile,
  "\n",
  sep = ""
)

cat(
  "Permulations:     ",
  permFile,
  "\n",
  sep = ""
)