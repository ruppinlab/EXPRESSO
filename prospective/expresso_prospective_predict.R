# =============================================================================
# expresso_prospective_predict.R
# =============================================================================
# Apply a saved EXPRESSO pooled model to prospective test cohorts.
#
# Replicates do_cohort_OR_withT_prosp() / summarize_ORs() exactly:
#   - Reads test cohort data via read_dataset()
#   - Uses gene order from the saved model coefficients (not gene_list.tsv)
#   - Calls summarize_ORs() from source_EXPRESSO_func.R
#
# Usage:
#   Rscript expresso_prospective_predict.R \
#     <model_rds> <gene_list_tsv> <data_dir> [cohort_names] [normalization]
#
# Arguments:
#   model_rds      Model RDS saved by expresso_pooled_model_save.R
#   gene_list_tsv  Gene list TSV saved by expresso_pooled_model_save.R
#   data_dir       Directory with metadata.tsv, response.tsv, mrna/
#                  for the test cohorts
#   cohort_names   (optional) comma-separated cohort IDs to report
#                  [default: all cohorts in the directory]
#   normalization  (optional) ranked (default) | NPN | raw
#
# Examples:
#   Rscript expresso_prospective_predict.R \
#     pooled_models/ICB_pd1oth_target_expresso_pooled_model.rds \
#     pooled_models/ICB_pd1oth_target_gene_list.tsv \
#     prospec_data/pd1oth
#
#   Rscript expresso_prospective_predict.R \
#     pooled_models/ICB_pd1oth_target_expresso_pooled_model.rds \
#     pooled_models/ICB_pd1oth_target_gene_list.tsv \
#     prospec_data/pd1oth \
#     GSE281729_p1,GSE281729_p2,GSE274975
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(caret)
})

# -------------------------------
# Parse CLI arguments
# -------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("
Usage:
  Rscript expresso_prospective_predict.R <model_rds> <gene_list_tsv> <data_dir> [cohort_names] [normalization]
")
}

model_rds_       <- args[1]
gene_list_tsv_   <- args[2]
data_dir_        <- args[3]
cohort_names_arg <- ifelse(length(args) >= 4, args[4], "all")
normalization_   <- ifelse(length(args) >= 5, args[5], "ranked")

# -------------------------------
# Source — loads all pipeline functions
# -------------------------------
source("source_EXPRESSO_func.R")

cat("==============================================\n")
cat("EXPRESSO Prospective Prediction\n")
cat("==============================================\n")
cat("Model RDS      :", model_rds_,     "\n")
cat("Gene list      :", gene_list_tsv_, "\n")
cat("Data directory :", data_dir_,      "\n")
cat("Cohorts        :", cohort_names_arg,"\n")
cat("Normalization  :", normalization_,  "\n")
cat("==============================================\n\n")

# -------------------------------
# Load model
# -------------------------------
cat("Loading model...\n")
if (!file.exists(model_rds_)) stop("Model RDS not found: ", model_rds_)
mod <- readRDS(model_rds_)
if (!inherits(mod, "cv.glmnet")) stop("Model RDS must contain a cv.glmnet object.")
cat("  lambda.min:", round(mod$lambda.min, 6), "\n")

# Derive gene list from model coefficients — exact order the model expects
# This avoids any mismatch with the saved gene_list.tsv ordering
model_coef <- coef(mod, s = "lambda.min")
all_genes  <- rownames(model_coef)[-1]   # drop intercept
cat("  Genes in model:", length(all_genes), "\n\n")

# -------------------------------
# Load test cohort data
# -------------------------------
cat("Loading cohort data from:", data_dir_, "\n")
dt <- read_dataset(data_dir_)
dt <- extract_cohorts(dt, dt$cohort_metadata)

available <- dt$cohort_metadata$cohort
cat("  Cohorts found:", paste(available, collapse = ", "), "\n\n")

# Determine which cohorts to report
if (cohort_names_arg == "all") {
  report_cohorts <- available
} else {
  report_cohorts <- trimws(unlist(strsplit(cohort_names_arg, ",")))
  missing <- setdiff(report_cohorts, available)
  if (length(missing) > 0)
    stop("Cohort(s) not found in ", data_dir_, "/metadata.tsv: ",
         paste(missing, collapse = ", "),
         "\nAvailable: ", paste(available, collapse = ", "))
}

# Subset to report cohorts only
dt_report <- extract_cohorts(
  dt,
  dt$cohort_metadata %>% filter(cohort %in% report_cohorts)
)

# -------------------------------
# Evaluate using summarize_ORs — exactly as do_cohort_OR_withT_prosp() does
# Each cohort is processed individually with its own build_expression_matrix
# call, matching the original pipeline exactly.
# -------------------------------
cat("Running predictions across", length(report_cohorts), "cohort(s)...\n\n")

res_df <- summarize_ORs(mod, dt_report, all_genes)

# -------------------------------
# Print results
# -------------------------------
cat("Results:\n")
for (i in seq_len(nrow(res_df))) {
  cat(sprintf("  %-25s  AUC: %.4f  OR: %.4f\n",
              res_df$cohort[i],
              as.numeric(res_df$AUC[i]),
              as.numeric(res_df$mid.OR[i])))
}
cat("\n")
cat(sprintf("  Mean   AUC: %.4f  OR: %.4f\n",
            mean(as.numeric(res_df$AUC),    na.rm = TRUE),
            mean(as.numeric(res_df$mid.OR), na.rm = TRUE)))
cat(sprintf("  Median AUC: %.4f  OR: %.4f\n",
            median(as.numeric(res_df$AUC),    na.rm = TRUE),
            median(as.numeric(res_df$mid.OR), na.rm = TRUE)))
cat("\n")

# Add summary rows
aucs_stat <- res_df %>%
  mutate(AUC = as.numeric(AUC), mid.OR = as.numeric(mid.OR)) %>%
  add_row(cohort = "Mean",
          AUC    = mean(as.numeric(res_df$AUC),    na.rm = TRUE),
          mid.OR = mean(as.numeric(res_df$mid.OR), na.rm = TRUE)) %>%
  add_row(cohort = "Median",
          AUC    = median(as.numeric(res_df$AUC),    na.rm = TRUE),
          mid.OR = median(as.numeric(res_df$mid.OR), na.rm = TRUE))

# -------------------------------
# Save output
# -------------------------------
dir.create("expresso_test_prospec", showWarnings = FALSE)

mod_base  <- tools::file_path_sans_ext(basename(model_rds_))
mod_base  <- sub("_expresso_pooled_model$", "", mod_base)
dir_label <- basename(normalizePath(data_dir_))
out_file  <- paste0("expresso_test_prospec/", mod_base, "_", dir_label, "_AUC_summary.tsv")

write_tsv(aucs_stat, out_file)

cat("==============================================\n")
cat("Output written to:", out_file, "\n")
cat("==============================================\n")


