## EXPRESSO Biomarker Search — CLI version
##
## Nested LOCO-CV biomarker discovery:
##   Outer loop : leave-one-cohort-out test
##   Inner loop : nested LOCO-CV DE analysis → Brown's meta p-value → deltaAUC filter
##

suppressPackageStartupMessages({
  library(tidyverse)
  library(metap)
  library(parallel)
})

# -----------------------------------------------------------------------
# Parse CLI arguments
# -----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("
Usage:
  Rscript expresso_biomarker_search.R <intervention> <cohort> <target> [options]

Required arguments:
  intervention       Drug/intervention name (e.g. ICB)
  cohort             Cohort identifier (e.g. pd1mel)
  target             Target gene(s), comma-separated (e.g. CD274)

Optional arguments:
  --normalization    Normalization method            [default: ranked]
  --response_weights TRUE/FALSE                      [default: TRUE]
  --gene_cutoff      Min cohorts a gene must appear in [default: 3]
  --ncores           Number of parallel cores        [default: auto-detect, max 48]
  --data_dir         Root data directory             [default: data]
  --result_dir       Output directory                [default: <cohort>_cv_fold_results]
  --source_file      Path to EXPRESSO source R file  [default: source_EXPRESSO_func.R]
  --de_fdr           FDR cutoff for DE gene filter   [default: 0.05]
  --de_logfc         Mean |logFC| cutoff for DE gene filter [default: 0.4]
  --delta_auc        Min deltaAUC to select biomarker [default: 0.02]
  --delta_pval       Max p-value for deltaAUC wilcox test [default: 0.05]
  --max_biom         Max number of top biomarker genes to add to target [default: 3]

Examples:
  Rscript expresso_biomarker_search.R ICB pd1mel CD274
  Rscript expresso_biomarker_search.R ICB pd1mel CD274 --normalization ranked --ncores 8
  Rscript expresso_biomarker_search.R trastuzumab tras ERBB2 --result_dir tras_results
")
}

# --- Required ---
intervention_ <- args[1]
coh_          <- args[2]
target_       <- unlist(strsplit(args[3], ","))

# --- Optional (parse --key value pairs) ---
parse_opt <- function(args, flag, default) {
  idx <- which(args == flag)
  if (length(idx) > 0 && idx + 1 <= length(args)) args[idx + 1] else default
}

normalization_    <- parse_opt(args, "--normalization",    "ranked")
response_weights_ <- as.logical(parse_opt(args, "--response_weights", "TRUE"))
gene_cohort_cutoff_ <- as.integer(parse_opt(args, "--gene_cutoff",  "3"))
ncores_arg        <- parse_opt(args, "--ncores", NA)
data_dir_         <- parse_opt(args, "--data_dir",         "data")
result_dir        <- parse_opt(args, "--result_dir",       paste0(coh_, "_cv_fold_results"))
source_file_      <- parse_opt(args, "--source_file",      "source_EXPRESSO_func_merged.R")
de_fdr_           <- as.numeric(parse_opt(args, "--de_fdr",     "0.05"))
de_logfc_         <- as.numeric(parse_opt(args, "--de_logfc",   "0.4"))
delta_auc_cut_    <- as.numeric(parse_opt(args, "--delta_auc",  "0.02"))
delta_pval_cut_   <- as.numeric(parse_opt(args, "--delta_pval", "0.05"))
max_biom_         <- as.integer(parse_opt(args, "--max_biom",   "3"))

ncores <- if (!is.na(ncores_arg)) as.integer(ncores_arg) else min(parallel::detectCores(), 48)

cohort_ <- file.path(data_dir_, coh_)

# -----------------------------------------------------------------------
# Print run configuration
# -----------------------------------------------------------------------
cat("==============================================\n")
cat("EXPRESSO Biomarker Search\n")
cat("==============================================\n")
cat("Intervention      :", intervention_,      "\n")
cat("Cohort            :", coh_,               "\n")
cat("Target gene(s)    :", paste(target_, collapse = ", "), "\n")
cat("Normalization     :", normalization_,     "\n")
cat("Response weights  :", response_weights_,  "\n")
cat("Gene cohort cutoff:", gene_cohort_cutoff_,"\n")
cat("Parallel cores    :", ncores,             "\n")
cat("Data directory    :", cohort_,            "\n")
cat("Result directory  :", result_dir,         "\n")
cat("Source file       :", source_file_,       "\n")
cat("DE FDR cutoff     :", de_fdr_,            "\n")
cat("DE logFC cutoff   :", de_logfc_,          "\n")
cat("DeltaAUC cutoff   :", delta_auc_cut_,     "\n")
cat("DeltaAUC p-value  :", delta_pval_cut_,    "\n")
cat("Max biomarker genes:", max_biom_,         "\n")
cat("==============================================\n\n")

# -----------------------------------------------------------------------
# Setup
# -----------------------------------------------------------------------
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

source(source_file_)

# -----------------------------------------------------------------------
# Helper: inner-loop AUC for deltaAUC computation
# -----------------------------------------------------------------------
get_auc <- function(targett, tr) {
  aucs.inn <- c()

  for (test.in in tr$cohort_metadata$cohort) {
    train.in <- tr$cohort_metadata$cohort[!tr$cohort_metadata$cohort == test.in]

    aucs.all.in <- do_cohort_OR_withT_for_biomarker(
      targett, cohort_, train.in, test.in, normalization_
    )
    aucs.median.in <- aucs.all.in$aucs.median
    aucs.inn <- rbind(aucs.inn, aucs.median.in)
  }

  aucs.inn <- as.data.frame(aucs.inn)
  aucs.stat <- aucs.inn %>%
    dplyr::add_row(
      cohort = "mean",
      AUC    = mean(aucs.inn$AUC,    na.rm = TRUE),
      mid.OR = median(aucs.inn$mid.OR, na.rm = TRUE)
    )

  list(
    mean.auc = aucs.stat$AUC[aucs.stat$cohort == "mean"],
    auc.val  = aucs.inn$AUC
  )
}

# -----------------------------------------------------------------------
# Load dataset
# -----------------------------------------------------------------------
dt <- read_dataset(cohort_)
dt <- extract_cohorts(dt, dt$cohort_metadata)

results <- c()

# -----------------------------------------------------------------------
# Outer LOCO-CV loop
# -----------------------------------------------------------------------
for (test_id in dt$cohort_metadata$cohort) {

  cat(">> Outer fold: test cohort =", test_id, "\n")

  train_ <- dt$cohort_metadata$cohort[!dt$cohort_metadata$cohort == test_id]

  # --- Outer-fold AUC with target gene only ---
  aucs.all    <- do_cohort_OR_withT_for_biomarker(target_, cohort_, train_, test_id, normalization_)
  aucs.median <- aucs.all$aucs.median

  # --- Training subset for inner loop ---
  trn <- extract_cohorts(dt, dt$cohort_metadata %>% filter(cohort %in% train_))
  bg.gns <- common_genes(trn$target_expr, gene_cohort_cutoff_)

  # -----------------------------------------------------------------------
  # Inner LOCO-CV: differential expression across folds
  #
  # gene_names captured from first inner fold and verified in all others
  # to prevent silent gene-to-p-value misalignment.
  # -----------------------------------------------------------------------
  pval_matrix  <- list()
  logfc_matrix <- list()
  gene_names   <- NULL

  for (tst in trn$cohort_metadata$cohort) {
    tr_ <- trn$cohort_metadata$cohort[!trn$cohort_metadata$cohort == tst]

    tr.aucs.all <- do_cohort_DE_withT(target_, cohort_, tr_, tst, bg.gns, normalization_)
    tb <- tr.aucs.all$de.table

    if (is.null(gene_names)) {
      gene_names <- rownames(tb)
    } else {
      if (!identical(rownames(tb), gene_names)) {
        stop(
          "Gene order in DE table differs between inner folds for outer test cohort: ",
          test_id,
          ". Check that get_DE_table() uses sort.by='none' consistently."
        )
      }
    }

    pval_matrix[[tst]]  <- tb$P.Value
    logfc_matrix[[tst]] <- tb$logFC
  }

  # --- logFC summary ---
  logfc_df <- do.call(cbind, logfc_matrix)
  rownames(logfc_df) <- gene_names
  logfc_df <- as.data.frame(logfc_df)

  mean_logfc <- rowMeans(abs(logfc_df), na.rm = TRUE)
  logfc.mean <- enframe(mean_logfc, name = "gene", value = "mean.logFC")
  lfc <- setNames(logfc.mean$mean.logFC, logfc.mean$gene)

  # --- p-value matrix ---
  pval_df <- do.call(cbind, pval_matrix)
  rownames(pval_df) <- gene_names
  pval_df <- as.data.frame(pval_df)

  # -----------------------------------------------------------------------
  # Combine p-values with Brown's method (accounts for inter-fold dependence)
  # -----------------------------------------------------------------------
  brown_meta  <- combine_pvals_brown(pval_df, logfc_df)
  brown_meta  <- sort(brown_meta)
  adj_brown_p <- p.adjust(brown_meta, method = "fdr")
  brown.pval  <- enframe(adj_brown_p, name = "gene", value = "adj.pval")
  brown.pval$mean.logFC <- lfc[brown.pval$gene]

  gene_summary <- brown.pval %>% arrange(adj.pval, desc(mean.logFC))

  deg.sel <- gene_summary %>% filter(adj.pval <= de_fdr_ & mean.logFC >= de_logfc_)

  # -----------------------------------------------------------------------
  # deltaAUC: parallelised per DE gene
  # -----------------------------------------------------------------------
  baseline.res <- get_auc(target_, trn)

  de.list <- mclapply(deg.sel$gene, function(trg) {
    tryCatch({
      tg <- c(target_, trg)
      degenes.res <- get_auc(tg, trn)
      delta.auc   <- degenes.res$mean.auc - baseline.res$mean.auc
      pval        <- wilcox.test(baseline.res$auc.val, degenes.res$auc.val, paired = TRUE)$p.value
      data.frame(gene = trg, delta.auc = delta.auc, p.value = pval)
    }, error = function(e) {
      message("  Error processing gene ", trg, ": ", e$message)
      NULL
    })
  }, mc.cores = ncores)

  de.list <- do.call(rbind, de.list)

  de.list.sel <- NULL
  if (!is.null(de.list) && nrow(de.list) > 0) {
    de.list.sel <- de.list %>% filter(delta.auc >= delta_auc_cut_ & p.value <= delta_pval_cut_)
  }

  # --- Select final biomarker gene set ---
  nsig <- 0
  if (!is.null(de.list.sel) && nrow(de.list.sel) > 0) {
    n_take  <- min(max_biom_, nrow(de.list.sel))
    biomtrg <- c(target_, de.list.sel$gene[seq_len(n_take)])
    nsig    <- nrow(de.list.sel)
  } else {
    biomtrg <- target_
  }

  # --- Outer-fold AUC with biomarker gene set ---
  aucs.biom        <- do_cohort_OR_withT_for_biomarker(biomtrg, cohort_, train_, test_id, normalization_)
  biom.aucs.median <- aucs.biom$aucs.median

  cat("   Target AUC:", round(aucs.median$AUC, 3),
      "| Biomarker AUC:", round(biom.aucs.median$AUC, 3),
      "| Sig. DE genes:", nsig, "\n")

  # --- Save per-fold RDS ---
  fold_result <- list(
    test_id          = test_id,
    auc_target       = aucs.median,
    auc_biomarker    = biom.aucs.median,
    de_summary       = gene_summary,
    delta_auc_genes  = de.list,
    selected_genes   = de.list.sel,
    biomarker_genes  = biomtrg
  )
  saveRDS(
    fold_result,
    file = file.path(result_dir, paste0(intervention_, "_", coh_, "_cv_result_", test_id, ".rds"))
  )

  # --- Accumulate top-level summary row ---
  tt <- data.frame(
    test_id             = test_id,
    auc_target          = aucs.median,
    auc_biomarker       = biom.aucs.median,
    n_significant_genes = nsig,
    biomarker_genes     = paste(biomtrg, collapse = ",")
  )
  results <- rbind(results, tt)
}

results <- as.data.frame(results)

# -----------------------------------------------------------------------
# Save final summary TSV
# -----------------------------------------------------------------------
summary_file <- file.path(result_dir, paste0(intervention_, "_", coh_, "_summary_auc_results.tsv"))
write_tsv(results, summary_file)

cat("\n==============================================\n")
cat("Done. Results written to:\n")
cat(" ", result_dir, "/\n")
cat("  Summary TSV:", summary_file, "\n")
cat("==============================================\n")


