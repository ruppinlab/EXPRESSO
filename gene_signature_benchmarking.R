## EXPRESSO Gene Signature Prospective Evaluator — CLI version
##
## Evaluates a set of pre-defined gene signatures (from a TSV index file)
## against every cohort in a leave-one-in (prospective) manner:
##   For each cohort, build the expression matrix and score each signature
##   by the mean expression of its member genes, then compute AUC vs response.
##
## Usage:
##   Rscript gene_signature_prospec.R <intervention> <cohort> <signatures_file> [options]

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(pROC)
  library(caret)
})

# -----------------------------------------------------------------------
# Parse CLI arguments
# -----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("
Usage:
  Rscript gene_signature_prospec.R <intervention> <cohort> <signatures_file> [options]

Required arguments:
  intervention       Drug/intervention label used in output filenames (e.g. trastuzumab)
  cohort             Cohort identifier (e.g. tras, pd1mel)
  signatures_file    Path to TSV file listing signatures to evaluate
                     (must have a column named 'signatures' with signature names)

Optional arguments:
  --sig_dir          Directory containing per-signature TSV files  [default: comparisons]
  --data_dir         Root directory for cohort data                [default: data]
  --result_dir       Directory for output TSV files                [default: comparisons]
  --source_file      Path to EXPRESSO source R file                [default: source_EXPRESSO_func_merged.R]
  --normalization    Normalization method: ranked / NPN / raw      [default: ranked]
  --gene_cutoff      Min cohorts a gene must appear in             [default: 3]
  --drug_label       Human-readable drug label for output table    [default: same as intervention]

Examples:
  Rscript gene_signature_prospec.R trastuzumab tras comparisons/final_signatures.tsv

  Rscript gene_signature_prospec.R ICB pd1mel data/signatures/icb_sigs.tsv \\
    --sig_dir data/signatures \\
    --data_dir data \\
    --result_dir results \\
    --drug_label 'Anti-PD1'

  Rscript gene_signature_prospec.R chemo breastca comparisons/chemo_signatures.tsv \\
    --gene_cutoff 3 --normalization ranked
")
}

# --- Required ---
intervention  <- args[1]
coh_          <- args[2]
signatures_file <- args[3]

# --- Optional (--flag value) ---
parse_opt <- function(args, flag, default) {
  idx <- which(args == flag)
  if (length(idx) > 0 && idx + 1 <= length(args)) args[idx + 1] else default
}

sig_dir_       <- parse_opt(args, "--sig_dir",      "comparisons")
data_dir_      <- parse_opt(args, "--data_dir",     "data")
result_dir_    <- parse_opt(args, "--result_dir",   "comparisons")
source_file_   <- parse_opt(args, "--source_file",  "source_EXPRESSO_func_merged.R")
normalization_ <- parse_opt(args, "--normalization","ranked")
gene_cutoff_   <- as.integer(parse_opt(args, "--gene_cutoff", "3"))
drug_label_    <- parse_opt(args, "--drug_label",   intervention)

coh <- file.path(data_dir_, coh_)

# -----------------------------------------------------------------------
# Print run configuration
# -----------------------------------------------------------------------
cat("==============================================\n")
cat("EXPRESSO Gene Signature Prospective Evaluator\n")
cat("==============================================\n")
cat("Intervention      :", intervention,     "\n")
cat("Cohort            :", coh_,             "\n")
cat("Drug label        :", drug_label_,      "\n")
cat("Signatures file   :", signatures_file,  "\n")
cat("Signature dir     :", sig_dir_,         "\n")
cat("Data directory    :", coh,              "\n")
cat("Result directory  :", result_dir_,      "\n")
cat("Source file       :", source_file_,     "\n")
cat("Normalization     :", normalization_,   "\n")
cat("Gene cohort cutoff:", gene_cutoff_,     "\n")
cat("==============================================\n\n")

# -----------------------------------------------------------------------
# Setup
# -----------------------------------------------------------------------
dir.create(result_dir_, showWarnings = FALSE, recursive = TRUE)

source(source_file_)

# -----------------------------------------------------------------------
# Local helper: build expression matrix without glmnet scaling
# (keeps raw rank-normalised values for mean-expression scoring)
# -----------------------------------------------------------------------
build_target_exp_matrix <- function(dataset, requested_genes, normalization = "ranked") {
  raw_expr   <- dataset$target_expr
  genes      <- unique(requested_genes)
  gene_frame <- enframe(genes, value = "gene")
  expr       <- list()
  y          <- double()
  origin     <- character()

  for (cohort in names(raw_expr)) {
    res <- dataset$response %>%
      filter(cohort == !!cohort) %>%
      select(sample, response)

    this_expr <- as_tibble(raw_expr[[cohort]][, res$sample], rownames = "gene") %>%
      distinct(gene, .keep_all = TRUE)
    this_expr <- left_join(gene_frame, this_expr, by = "gene")

    expr[[cohort]] <- as.matrix(this_expr[, -c(1, 2)])

    yy     <- ifelse(res$response == "Non-responder", 0, 1)
    y      <- c(y, yy)
    origin <- c(origin, rep(cohort, length(yy)))
  }

  if (length(expr) != 0) {
    expr <- do.call(cbind, expr)
    if (normalization == "ranked") {
      expr <- t(column_normalize(expr))
    } else if (normalization == "NPN") {
      expr <- column_normalize(expr) * (length(y) / (length(y) + 1))
      expr <- t(apply(expr, 2, qnorm))
    } else if (normalization == "raw") {
      expr <- t(expr)
    } else {
      stop("Unknown normalization: ", normalization)
    }
  } else {
    expr <- matrix(nrow = 0, ncol = length(genes))
  }

  colnames(expr) <- genes
  ret     <- list(y = y, X = expr, cohort = origin)
  ret$X[is.na(ret$X)] <- 0
  ret
}

# Safely average columns: handles vector (1 gene), single-col matrix, or multi-col matrix
safe_rowMeans <- function(x) {
  if (is.null(dim(x)))  return(x)
  if (ncol(x) == 1)     return(x[, 1])
  rowMeans(x)
}

# -----------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------
if (!file.exists(signatures_file)) {
  stop("Signatures index file not found: ", signatures_file)
}
fsign <- read_tsv(signatures_file, show_col_types = FALSE)

if (!"signatures" %in% colnames(fsign)) {
  stop("Signatures file must contain a column named 'signatures'. Found: ",
       paste(colnames(fsign), collapse = ", "))
}

dataset_ <- read_dataset(coh)
dataset_ <- extract_cohorts(dataset_, dataset_$cohort_metadata)

genes <- common_genes(dataset_$target_expr, gene_cutoff_)
cat("Common genes across cohorts:", length(genes), "\n\n")

# -----------------------------------------------------------------------
# Main loop: evaluate each signature across all cohorts
# -----------------------------------------------------------------------
all_sig <- NULL

for (sig in fsign$signatures) {
  sig_file <- file.path(sig_dir_, paste0(sig, ".tsv"))

  if (!file.exists(sig_file)) {
    warning("Signature file not found, skipping: ", sig_file)
    next
  }

  fs     <- read_tsv(sig_file, show_col_types = FALSE)
  target <- as.vector(unlist(fs[, 1]))

  cat("Evaluating signature:", sig,
      "(", length(target), "genes )\n")

  aucs <- double()

  for (cohort in dataset_$cohort_metadata$cohort) {
    cohort_meta <- dataset_$cohort_metadata %>% filter(cohort == !!cohort)
    train_      <- extract_cohorts(dataset_, cohort_meta)
    train_mat   <- build_target_exp_matrix(train_, genes, normalization_)

    missing_genes  <- setdiff(target, colnames(train_mat$X))
    if (length(missing_genes) > 0) {
      warning("  Cohort [", cohort, "] — genes not found: ",
              paste(missing_genes, collapse = ", "))
    }

    target_present <- intersect(target, colnames(train_mat$X))

    if (length(target_present) == 0) {
      warning("  Cohort [", cohort, "] — no signature genes present; AUC set to NA.")
      aucs[[cohort]] <- NA
      next
    }

    pp      <- train_mat$X[, target_present, drop = TRUE]
    score   <- safe_rowMeans(as.matrix(pp))
    roc_obj <- pROC::roc(train_mat$y, score,
                         levels = c(0, 1), direction = "<",
                         quiet = TRUE)
    aucs[[cohort]] <- as.numeric(pROC::auc(roc_obj))
  }

  aucs_df           <- enframe(aucs, name = "cohort", value = "AUC")
  aucs_df$drug      <- drug_label_
  aucs_df$predictor <- sig

  all_sig <- rbind(all_sig, aucs_df)
}

# -----------------------------------------------------------------------
# Save output
# -----------------------------------------------------------------------
if (is.null(all_sig) || nrow(all_sig) == 0) {
  stop("No signature results were produced. Check signature files and paths.")
}

all_sig  <- as.data.frame(all_sig)
out_file <- file.path(
  result_dir_,
  paste0(intervention, "_", coh_, "_aucs_comparison_gene_signatures_long_loco_pros.tsv")
)

write_tsv(all_sig, file = out_file)

cat("\n==============================================\n")
cat("Done.\n")
cat("Signatures evaluated :", nrow(fsign), "\n")
cat("Output written to    :", out_file, "\n")
cat("==============================================\n")



