#!/usr/bin/env Rscript

.libPaths(
  "/projects/standard/mcgaughs/drabe004/R/x86_64-pc-linux-gnu-library/4.0"
)

suppressPackageStartupMessages({
  library(RERconverge)
})

args <- commandArgs(
  trailingOnly = TRUE
)

if (length(args) != 4) {
  stop(
    paste0(
      "Usage:\n",
      "Rscript 06_RunPermulationswithWeightedData.R ",
      "<weighted_correlations_csv> ",
      "<permulations_rds> ",
      "<raw_output_rds> ",
      "<final_output_csv>\n"
    )
  )
}

weightedCorrelationFile <- args[1]
permulationsFile <- args[2]
rawOutputFile <- args[3]
finalOutputFile <- args[4]

weightedCorrelation <- read.csv(
  weightedCorrelationFile,
  row.names = 1,
  check.names = FALSE
)

permCC <- readRDS(
  permulationsFile
)

cat("Loaded weighted correlations and permulations.\n")

permPvals <- permpvalcor(
  weightedCorrelation,
  permCC
)

saveRDS(
  permPvals,
  rawOutputFile
)

permResults <- data.frame(
  GeneTreeID = names(permPvals),
  Permulation_P = as.numeric(permPvals),
  stringsAsFactors = FALSE
)

permResults$Permulation_BH <- p.adjust(
  permResults$Permulation_P,
  method = "BH"
)

permResults <- permResults[
  order(permResults$Permulation_P),
]

write.csv(
  permResults,
  finalOutputFile,
  row.names = FALSE
)

cat(
  "Wrote ",
  nrow(permResults),
  " weighted permulation results.\n",
  sep = ""
)

cat(
  "Output: ",
  finalOutputFile,
  "\n",
  sep = ""
)