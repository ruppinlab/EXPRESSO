# Rscript to run EXPRESSO

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

# -------------------------------
# Parse CLI arguments
# -------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("
Usage:
  Rscript expresso_cli.R <intervention> <cohort> <biomarker_file> <mode> [normalization] [response_weights]

Arguments:
  intervention     Drug/intervention name 
  cohort           Cohort identifier 
  biomarker_file   Path to TSV with biomarkers
  mode             Either 'target' or 'biomarker'
  normalization    (optional) normalization method [default: ranked]
  response_weights (optional) TRUE/FALSE [default: TRUE]
")
}

intervention_     <- args[1]
coh_              <- args[2]
biom              <- args[3]
mode              <- args[4]
normalization_    <- ifelse(length(args) >= 5, args[5], "ranked")
response_weights_ <- ifelse(length(args) >= 6, as.logical(args[6]), TRUE)

### file paths
cohort_ <- paste0("data/",coh_)
fbiom <- paste0("data/biomarkers/",biom)

gene_cohort_cutoff_ <- 3

# -------------------------------
# Source helper functions
# -------------------------------
source("source_EXPRESSO_func.R")

# -------------------------------
# Read data
# -------------------------------
dt <- read_dataset(cohort_)
dt <- extract_cohorts(dt, dt$cohort_metadata)
#    %>% filter(drug == intervention_))

fb <- read_tsv(fbiom, show_col_types = FALSE)

if (mode == "target") {
  ngn <- fb$target
  names(ngn) <- fb$test_id
} else if (mode == "biomarker") {
  ngn <- fb$biomarkers
  names(ngn) <- fb$test_id
} else if (mode == "noTarget") {
  ngn <- ''
} else {
  stop("Mode must be 'target' or 'biomarker' or 'noTarget' ")
}

aucs <- NULL
features <- NULL

# -------------------------------
# Cross-validation loop
# -------------------------------
for (test_id in dt$cohort_metadata$cohort) {
  train_ <- dt$cohort_metadata$cohort[dt$cohort_metadata$cohort != test_id]
  test_sz <- dt$cohort_metadata$sample[dt$cohort_metadata$cohort == test_id]

  if(mode == "noTarget") {
    aucs.all <- do_cohort_OR_noT(
      cohort_, train_, normalization_
    )
  } else if (mode == "target" | mode == "biomarker") {
    gg <- unlist(strsplit(ngn[test_id], ","))
    names(gg) <- NULL
    target_ <- gg
    
    aucs.all <- do_cohort_OR_withT(
      target_, cohort_, train_, normalization_
    )
  }
  # aucs.all <- do_cohort_OR_withT(
  #   target_, cohort_, train_, intervention_, normalization_
  # )
  aucs.median <- aucs.all$aucs.median
  aucs.median$cohsize <- test_sz
  aucs <- dplyr::bind_rows(aucs, aucs.median)

  ff <- aucs.all$features
  if (!is.null(ff) && length(ff) > 0) {
    feat <- data.frame(
      gene = names(ff),
      weight = ff,
      test = test_id
    )
    
    features <- dplyr::bind_rows(features, feat)
  }
  # feat <- data.frame(gene = names(ff), weight = ff, test = test_id)
  # features <- dplyr::bind_rows(features, feat)
}

# -------------------------------
# Summaries
# -------------------------------

aucs.stat <- aucs %>%
  add_row(cohort = "Mean_all",
          AUC = mean(aucs$AUC, na.rm = TRUE),
          mid.OR = mean(aucs$mid.OR, na.rm = TRUE), cohsize = NA) %>%
  add_row(cohort = "Median_all",
          AUC = median(aucs$AUC, na.rm = TRUE),
          mid.OR = median(aucs$mid.OR, na.rm = TRUE), cohsize = NA)


feat.freq <- as.data.frame(table(features$gene))
colnames(feat.freq) <- c("gene", "freq")
feat.freq <- feat.freq %>% arrange(-freq)

# -------------------------------
# Outputs
# -------------------------------
prefix <- paste0("results/",intervention_, "_", coh_, "_", mode)

outf   <- paste0(prefix, "_expresso_AUCs.tsv")
of     <- paste0(prefix, "_expresso_features.tsv")
of.fr  <- paste0(prefix, "_expresso_features_frequency.tsv")

write_tsv(aucs.stat, outf)
write_tsv(features, of)
write_tsv(feat.freq, of.fr)

# cat("For drugs with cohorts containing dbGaP data (restricted, need permission), the results will not match with the results in the manuscript.\n")
cat("Results written to:\n", outf, "\n", of, "\n", of.fr, "\n")


