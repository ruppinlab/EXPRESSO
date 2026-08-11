### EXPRESSO-T and EXPRESSO-B  source file 

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(glmnet)
  library(caret)
  library(limma)
  library(rsample)
  library(pROC)
  library(epiR)                  
  library(metap)                 
  library(readr)                 
})

########## Normalizations functions #################

#' Bin matrix to values 0, 1 and 2
#'
#' @param x A numeric \code{matrix}
#' @return A binned \code{matrix}
bin_matrix <- function(x,
                       direction = "row",
                       bin = TRUE,
                       split = 3) {
  if (direction == "column") {
    rank_norm <- apply(x, 2, rank_normalization)
    if (split == 2) {
      q2 <- 1 * (rank_norm >= 1 / 2)
    }
    if (split == 3) {
      q2 <- 1 * (rank_norm > 1 / 3) + 1 * (rank_norm > 2 / 3)
    }
  }
  if (direction == "row") {
    rank_norm <- t(apply(x, 1, rank_normalization))
    if (split == 2) {
      q2 <- 1 * (rank_norm >= 1 / 2)
    }
    if (split == 3) {
      q2 <- 1 * (rank_norm > 1 / 2) + 1 * (rank_norm > 2 / 3)
    }
  }
  if (bin == TRUE) {
    return(q2)
  }
  if (bin == FALSE) {
    return(rank_norm)
  }
}

# Functions
#' Rank normalization
#'
#' @param x A numeric \code{vector}
#' @return A normalized \code{vector}
rank_normalization <- function(x) {
  x_back <- x # This just makes sure the NAs are kept in place
  x <- x[!is.na(x)]
  x <- rank(x, ties.method = "average") / length(x)
  x_back[!is.na(x_back)] <- x
  return(x_back)
}

column_normalize <- function(x) {
  if (ncol(x) != 0) {
    rn <- rownames(x)
    cn <- colnames(x)
    x <- bin_matrix(x, direction = "column", bin = FALSE)
    rownames(x) <- rn
    colnames(x) <- cn
    x
  } else {
    x
  }
}

row_normalize <- function(x) {
  bin_matrix(x, direction = "row", bin = FALSE)
}

########### Read datasets ###################

# Read the listed cohorts
read_cohort_rnas <- function(cohort_dir, cohorts) {
  expr <- list()
  for (cohort in cohorts) {
    expr[[cohort]] <- readRDS(
      file.path(cohort_dir, "mrna", paste0(cohort, ".rds"))
    )
    if (!(is.matrix(expr[[cohort]]) && typeof(expr[[cohort]]) == "double")) {
      stop(
        file.path(cohort_dir, "mrna", paste0(cohort, ".rds")),
        "is in the wrong format"
      )
    }
  }
  expr
}

read_metadata <- function(filename) {
  read_tsv(
    filename,
    col_types = cols(
      cohort = col_character(),
      cancer = col_character(),
      type = col_character(),
      drug = col_character(),
      targets = col_character()
    )
  )
}

read_response <- function(filename) {
  read_tsv(
    filename,
    col_types = cols(
      cohort = col_character(),
      sample = col_character(),
      response = col_character()
    )
  )
}

read_dataset <- function(cohort_dir) {
  metadata <- read_metadata(file.path(cohort_dir, "metadata.tsv"))
  expr <- read_cohort_rnas(cohort_dir, metadata$cohort)
  list(
    cohort_dir = cohort_dir,
    cohort_metadata = metadata,
    response = read_response(file.path(cohort_dir, "response.tsv")),
    target_expr = expr,
    partner_expr = expr
  )
}

# Extract the cohorts mentioned in `cohort_metadata`
extract_cohorts <- function(dataset, cohort_metadata) {
  cohorts <- unique(cohort_metadata$cohort)
  list(
    cohort_metadata = cohort_metadata,
    response = dataset$response %>% filter(cohort %in% cohorts),
    target_expr = dataset$target_expr[cohorts],
    partner_expr = dataset$partner_expr[cohorts]
  )
}
  


########### Build Expression matrix functions #################

build_expression_matrix <- function(dataset, requested_genes, normalization = "ranked") {
  raw_expr <- dataset$target_expr
  genes <- unique(requested_genes)
  gene_frame <- enframe(genes, value = "gene")
  expr <- list()
  y <- double()
  origin <- character()
  for (cohort in names(raw_expr)) {
    res <- dataset$response %>%
      filter(cohort == !!cohort) %>%
      select(sample, response)
    this_expr <- as_tibble(raw_expr[[cohort]][, res$sample], rownames = "gene")
    this_expr <- this_expr %>%
      distinct(gene, .keep_all = TRUE)
    this_expr <- left_join(gene_frame, this_expr, by = "gene")
    expr[[cohort]] <- as.matrix(this_expr[, -c(1, 2)])

    yy <- ifelse(res$response == "Non-responder", 0, 1)
    y <- c(y, yy)
    origin <- c(origin, rep(cohort, length(yy)))
  }
  if (length(expr) != 0) {
    expr <- do.call(cbind, expr) # bind cols doesn't work for empty
    if (normalization == "ranked") {
      expr <- t(column_normalize(expr))
    } else if (normalization == "NPN") {
      expr <- column_normalize(expr) * (length(y) / (length(y) + 1))
      expr <- t(apply(expr, 2, qnorm))
    } else if (normalization == "raw") {
      expr <- t(expr)
    } else {
      stop("Unknown normalization")
    }
  } else {
    expr <- matrix(nrow = 0, ncol = length(genes))
  }
  colnames(expr) <- genes
  ret <- list(y = y, X = scale(expr), cohort = origin)
  ret$X[is.na(ret$X)] <- 0
  ret
}


common_genes <- function(expr, cutoff) {
  genes <- character()
  for (k in seq_along(expr)) {
    if (k == 1) {
      genes <- rownames(expr[[k]])
    } else {
      genes <- c(genes, rownames(expr[[k]]))
    }
  }
  tgenes <- table(genes)
  names(tgenes[tgenes >= cutoff])
}


build_weights <- function(response) {
  proportion <- enframe(response) %>%
    group_by(value) %>%
    tally() %>%
    mutate(n = n / length(response)) %>%
    deframe()
  ifelse(
    response == 0,
    proportion[[2]],
    proportion[[1]]
  )
}


build_glmnet_model <- function(
    mat, target = NULL, normalization = "ranked",
    response_weights = FALSE, foldid = NULL, nfolds = 10,
    upper.limits = Inf, lower.limits = -Inf) {
  if (response_weights) {
    weights <- build_weights(mat$y)
  } else {
    weights <- NULL
  }
  penalty.factor <- rep(1, ncol(mat$X))
  if (!is.null(target)) {
    penalty.factor[colnames(mat$X) %in% target] <- 0
  }
  cv.glmnet(
    mat$X,
    mat$y,
    family = "binomial",
    weights = weights,
    nfolds = nfolds,
    foldid = foldid,
    penalty.factor = penalty.factor,
    upper.limits = upper.limits,
    lower.limits = lower.limits
  )
}

############## LOCOCV functions ##############

glmnet_predict <- function(mod, X) {
  predictions <- list(
    .pred_class = predict(
      mod, X,
      s = "lambda.min", type = "response"
    )[, 1, drop = TRUE]
  )
}

calc_odds_ratio <- function(threshold, prediction_scores, mat) {
  pred_labels <- ifelse(prediction_scores >= threshold, 1, 0)
  conf.mat <- confusionMatrix(
    factor(pred_labels, levels = c(0, 1)),
    factor(mat$y, levels = c(0, 1)),
    positive = "1"
  )
  data <- matrix(
    c(
      conf.mat$table[1, 1],
      conf.mat$table[2, 1],
      conf.mat$table[1, 2],
      conf.mat$table[2, 2]
    ),
    nrow = 2
  )
  res <- fisher.test(data)
  return(res$estimate)
}

summarize_ORs <- function(model, pooled, genes) {
  aucs <- double()
  ors.mid <- double()
  mid.thr <- 0.5
  for (individual_id in pooled$cohort_metadata$cohort) {
    individual <- pooled$cohort_metadata %>% filter(cohort == !!individual_id)
    individual_cohort <- extract_cohorts(pooled, individual)
    individual_mat <- build_expression_matrix(individual_cohort, genes)
    if (length(unique(individual_mat$y)) == 2) {
      individual_predictions <- predict(
        model, individual_mat$X,
        s = "lambda.min", type = "response"
      )[, 1, drop = TRUE]

      individual_roc_obj <- pROC::roc(
        individual_mat$y,
        individual_predictions,
        levels = c(0, 1),
        direction = "<"
      )
      aucs[[individual_id]] <- pROC::auc(individual_roc_obj)

      ors.mid[[individual_id]] <- calc_odds_ratio(
        mid.thr, individual_predictions, individual_mat
      )[[1]]

    } else {
      aucs[[individual_id]] <- NA
      ors.mid[[individual_id]] <- NA
    }
  }


  df <- enframe(aucs, name = "cohort", value = "AUC")
  df$mid.OR <- ors.mid[df$cohort]

  return(df)
}

do_cohort_OR_withT <- function(target, cohort, train, normalization) {
  dataset <- read_dataset(cohort)
  dataset <- extract_cohorts(dataset, dataset$cohort_metadata)
               # %>% filter(drug == intervention))

  training <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% train)
  )
  unseen <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(!(cohort %in% train))
  )

  bg_genes <- common_genes(training$target_expr, gene_cohort_cutoff_)
  bg_genes <- bg_genes[!bg_genes %in% target] # remove target

  tgs <- data.frame(
    gene = target,
    upper.limit = Inf,
    lower.limit = -Inf
  )

  aucs.median <- c()

  partners <- data.frame(
    gene = bg_genes,
    upper.limit = Inf,
    lower.limit = -Inf
  )

  train_mat <- build_expression_matrix(
    training, c(tgs$gene, partners$gene),
    normalization = normalization
  )

  unseen_mat <- build_expression_matrix(
    unseen, c(tgs$gene, partners$gene),
    normalization = normalization
  )

  set.seed(31052024)
  mod <- build_glmnet_model(train_mat,
    target = target,
    normalization = normalization,
    response_weights = response_weights_,
    upper.limits = c(tgs$upper.limit, partners$upper.limit),
    lower.limits = c(tgs$lower.limit, partners$lower.limit)
  )

  cc <- coef(mod, s = "lambda.min")
  chosen <- cc[cc[, 1] != 0, 1]
  chosen <- chosen[-1]

  predictions.train <- predict(
    mod, train_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]


  predictions.unseen <- predict(
    mod, unseen_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]


  ## Mean median data for each cohort
  gns <- c(tgs$gene, partners$gene)
  res.train <- summarize_ORs(mod, training, gns)

  res.unseen <- summarize_ORs(mod, unseen, gns)
  aucs.median <- rbind(aucs.median, res.unseen)

  as.data.frame(aucs.median)
  all.aucs <- list(aucs.median= aucs.median, features = chosen)
  return(all.aucs)
}

#### For no Target Expresso version #######

do_cohort_OR_noT <- function(cohort, train, normalization) {
  dataset <- read_dataset(cohort)
  dataset <- extract_cohorts(dataset, dataset$cohort_metadata)
  
  training <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% train)
  )
  unseen <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(!(cohort %in% train))
  )
  
  bg_genes <- common_genes(training$target_expr, gene_cohort_cutoff_)
  
  aucs.median <- c()
  
  partners <- data.frame(
    gene = bg_genes,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  train_mat <- build_expression_matrix(
    training, partners$gene,
    normalization = normalization
  )
  
  unseen_mat <- build_expression_matrix(
    unseen, partners$gene,
    normalization = normalization
  )
  
  set.seed(31052024)
  mod <- build_glmnet_model(train_mat,
                            target = NULL,
                            normalization = normalization,
                            response_weights = response_weights_,
                            upper.limits = partners$upper.limit,
                            lower.limits = partners$lower.limit
  )
  
  cc <- coef(mod, s = "lambda.min")
  chosen <- cc[cc[, 1] != 0, 1]
  chosen <- chosen[-1]
  
  predictions.train <- predict(
    mod, train_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  predictions.unseen <- predict(
    mod, unseen_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  ## Mean median data for each cohort
  gns <- partners$gene
  res.train <- summarize_ORs(mod, training, gns)
  
  res.unseen <- summarize_ORs(mod, unseen, gns)
  aucs.median <- rbind(aucs.median, res.unseen)
  
  as.data.frame(aucs.median)
  all.aucs <- list(aucs.median= aucs.median, features = chosen)
  return(all.aucs)
}


##### Search biomarkers #########

summarize_aucs <- function(model, pooled, genes) {
  aucs <- double()
  ors.mid <- double()
  mid.thr <- 0.5
  
  for (individual_id in pooled$cohort_metadata$cohort) {
    individual <- pooled$cohort_metadata %>% filter(cohort == !!individual_id)
    individual_cohort <- extract_cohorts(pooled, individual)
    individual_mat <- build_expression_matrix(individual_cohort, genes)
    if (length(unique(individual_mat$y)) == 2) {
      individual_predictions <- predict(
        model, individual_mat$X,
        s = "lambda.min", type = "response"
      )[, 1, drop = TRUE]
      
      individual_roc_obj <- pROC::roc(
        individual_mat$y,
        individual_predictions,
        levels = c(0, 1),
        direction = "<"
      )
      # individual_roc_obj <- pROC::roc(individual_mat$y,individual_predictions)
      aucs[[individual_id]] <- pROC::auc(individual_roc_obj)
      ors.mid[[individual_id]] <- calc_odds_ratio(
        mid.thr, individual_predictions, individual_mat
      )[[1]]
      
    } else {
      aucs[[individual_id]] <- NA
      ors.mid[[individual_id]] <- NA
      
    }
  }
  df <- enframe(aucs, name = "cohort", value = "AUC")
  df$mid.OR <- ors.mid[df$cohort]
  
  res <- list(df = df)
  return(res)
}

get_DE_genes <- function(mat, pval_cutoff = 0.05, logfc_cutoff = 0.5) {
  # Create design matrix
  # group <- factor(train_mat$y)
  # Convert numeric 0/1 to factor with meaningful labels
  group <- factor(mat$y, levels = c(0, 1), labels = c("NonResponder", "Responder"))
  
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  
  # Fit linear model
  fit <- lmFit(t(mat$X), design)
  contrast_matrix <- makeContrasts(Responder - NonResponder, levels = design)
  fit2 <- contrasts.fit(fit, contrast_matrix)
  fit2 <- eBayes(fit2)
  
  # Get DE results
  de_table <- topTable(fit2, adjust = "fdr", number = Inf)
  
  # Filter based on significance and logFC
  de_filtered <- subset(de_table, adj.P.Val < pval_cutoff & abs(logFC) > logfc_cutoff)
  de_filtered$gene <- rownames(de_filtered)
  
  return(de_filtered)
}

get_DE_table <- function(mat) {
  # Create design matrix
  # group <- factor(train_mat$y)
  # Convert numeric 0/1 to factor with meaningful labels
  group <- factor(mat$y, levels = c(0, 1), labels = c("NonResponder", "Responder"))
  
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  
  # Fit linear model
  fit <- lmFit(t(mat$X), design)
  contrast_matrix <- makeContrasts(Responder - NonResponder, levels = design)
  fit2 <- contrasts.fit(fit, contrast_matrix)
  fit2 <- eBayes(fit2)
  
  # Get DE results
  full.de_table <- topTable(fit2, number = Inf, sort.by = "none")
  
  return(full.de_table)
}

## ---------------------------------------------------------------------------
## Self-contained reimplementation of the empirical Brown's method internals
## (Poole W, Gibbs DL, Shmulevich I, Bernard B, Knijnenburg TA. "Combining
## dependent P-values with an empirical adaptation of Brown's method."
## Bioinformatics 2016;32:i430-6.)
##
## Inlined rather than calling EmpiricalBrownsMethod:::calculateCovariances /
## :::combinePValues, since those aren't exported by the package and relying
## on ::: access to internals is fragile across package versions.
## ---------------------------------------------------------------------------

.pop_sd <- function(x) sqrt(sum((x - mean(x))^2) / length(x))

.transform_data <- function(data_vector) {
  dvm  <- mean(data_vector)
  dvsd <- .pop_sd(data_vector)
  s    <- (data_vector - dvm) / dvsd
  distr <- ecdf(s)


  # Clamp the ECDF output to avoid log(0) resulting in Inf
  probs <- distr(s)
  probs <- pmax(pmin(probs, 1 - 1e-15), 1e-15)

  -2 * log(probs)
}

# .transform_data <- function(data_vector) {
#   dvm  <- mean(data_vector)
#   dvsd <- .pop_sd(data_vector)
#   s    <- (data_vector - dvm) / dvsd
#   distr <- ecdf(s)
#   -2 * log(distr(s))
# }

## data_matrix: m rows (the "tests" being combined; here: folds) x
##              n columns (samples used to estimate correlation; here: genes)
.calculate_fold_covariance <- function(data_matrix) {
  transformed <- apply(data_matrix, MARGIN = 1, FUN = .transform_data) # n x m
  cov(transformed)   # m x m covariance among folds, estimated across genes
}

.combine_pvalues_brown <- function(covar_matrix, p_values) {
  N <- ncol(covar_matrix)
  df_fisher <- 2.0 * N
  Expected  <- 2.0 * N
  cov_sum   <- 2 * sum(covar_matrix[lower.tri(covar_matrix, diag = FALSE)])
  Var       <- 4.0 * N + cov_sum
  c_scale   <- Var / (2.0 * Expected)
  df_brown  <- (2.0 * Expected^2) / Var
  if (df_brown > df_fisher) { df_brown <- df_fisher; c_scale <- 1.0 }
  x <- 2.0 * sum(-log(p_values))
  pchisq(q = x / c_scale, df = df_brown, lower.tail = FALSE)
}

## ---------------------------------------------------------------------------
## combine_pvals_brown(): estimate the fold x fold covariance ONCE, genome-wide
## (from the full genes x folds logFC matrix), then reuse it for every gene's
## own p-value combination. This is the fix for the previous per-gene 1xK
## call, which could never estimate a real covariance matrix.
## ---------------------------------------------------------------------------

combine_pvals_brown <- function(pval_df, logfc_df) {
  gene_names <- rownames(pval_df)
  fold_names <- colnames(pval_df)

  lfc_mat  <- as.matrix(logfc_df)
  complete <- stats::complete.cases(lfc_mat)
  fold_covar <- .calculate_fold_covariance(t(lfc_mat[complete, , drop = FALSE]))
  rownames(fold_covar) <- colnames(fold_covar) <- fold_names

  brown_p <- vapply(seq_len(nrow(pval_df)), function(i) {
    pvals <- as.numeric(pval_df[i, ])
    keep  <- !is.na(pvals) & !is.na(lfc_mat[i, ])
    pvals <- pmax(pmin(pvals[keep], 1 - 1e-15), 1e-15)
    if (length(pvals) < 2) return(NA_real_)

    covar_sub <- fold_covar[keep, keep, drop = FALSE]
    tryCatch(
      .combine_pvalues_brown(covar_sub, pvals),
      error = function(e) {
        warning("Brown's method failed for gene ", gene_names[i],
                "; falling back to Fisher. Error: ", e$message)
        pchisq(q = 2 * sum(-log(pvals)), df = 2 * length(pvals), lower.tail = FALSE)
      }
    )
  }, FUN.VALUE = numeric(1))

  names(brown_p) <- gene_names
  brown_p
}


do_cohort_DE_withT <- function(target, cohort, train, test, bg_genes, normalization) {
  dataset <- read_dataset(cohort)
  dataset <- extract_cohorts(
    dataset,
    dataset$cohort_metadata 
  )
  
  training <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% train)
  )
  unseen <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% test)
  )
  
  # bg_genes <- common_genes(training$target_expr, gene_cohort_cutoff_)
  bg_genes <- bg_genes[!bg_genes %in% target] # remove target
  
  tgs <- data.frame(
    gene = target,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  partners <- data.frame(
    gene = bg_genes,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  train_mat <- build_expression_matrix(
    training, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  
  unseen_mat <- build_expression_matrix(
    unseen, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  
  ## Call the function to get DE genes between responders and non-responders
  de_table.full <- get_DE_table(train_mat)
  filt.de <- get_DE_genes(train_mat)
  target <- append(target,filt.de$gene)
  
  all.aucs <- list(de.gns = filt.de, de.table = de_table.full )
  return(all.aucs)
}

do_cohort_search_biom_withT <- function(target, cohort, train, testid, normalization) {
  dataset <- read_dataset(cohort)
  dataset <- extract_cohorts(dataset,dataset$cohort_metadata)
  
  training <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% train)
  )
  unseen <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% testid)
  )
  
  bg_genes <- common_genes(training$target_expr, gene_cohort_cutoff_)
  bg_genes <- bg_genes[!bg_genes %in% target] # remove target
  
  tgs <- data.frame(
    gene = target,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  aucs.train <- c()
  aucs.unseen <- c()
  aucs.median <- c()
  
  partners <- data.frame(
    gene = bg_genes,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  train_mat <- build_expression_matrix(
    training, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  
  unseen_mat <- build_expression_matrix(
    unseen, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  

  ## Model building by training set
  set.seed(31052024)
  
  safe_mod <- tryCatch({ build_glmnet_model(train_mat,
                                            target = target,
                                            normalization = normalization,
                                            response_weights = response_weights_,
                                            upper.limits = c(tgs$upper.limit, partners$upper.limit),
                                            lower.limits = c(tgs$lower.limit, partners$lower.limit)
  )
  }, error = function(e) {
    message("Model failed for combi ", paste(train, collapse="-"), " for test set ", paste(testid, collapse="-"), " | Error: ", e$message)
    return(NULL)
  })
  
  if(is.null(safe_mod)) {
    return(NULL)
  }
  
  mod <- safe_mod
  
  cc <- coef(mod, s = "lambda.min")
  chosen <- cc[cc[, 1] != 0, 1]
  chosen <- chosen[-1]
  
  predictions.train <- predict(
    mod, train_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  predictions.unseen <- predict(
    mod, unseen_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  ## optimal threshold by YJ index, sensitivity and specificity
  roc_obj <- pROC::roc(
    train_mat$y, predictions.train,
    levels = c(0, 1), direction = "<"
  )
  auc.tt <- pROC::auc(roc_obj)
  
  roc_obj.unseen <- pROC::roc(
    unseen_mat$y, predictions.unseen,
    levels = c(0, 1), direction = "<"
  )
  auc.uu <- pROC::auc(roc_obj.unseen)
  
  ## Mean median data for each cohort
  gns <- c(tgs$gene, partners$gene)
  res.unseen <- summarize_aucs(mod, unseen, gns)
  
  aucs.median <- rbind(aucs.median, res.unseen$df)
  
  aucs.median <- as.data.frame(aucs.median)
  
  all.aucs <- list(aucs.median= aucs.median)
  return(all.aucs)
}


## ---------------------------------------------------------------------------
## do_cohort_OR_withT_for_biomarker()      
## ---------------------------------------------------------------------------

do_cohort_OR_withT_for_biomarker <- function(target, cohort, train, testid, normalization) {
  dataset <- read_dataset(cohort)
  dataset <- extract_cohorts(dataset, dataset$cohort_metadata)
  # %>% filter(drug == intervention))
  
  training <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% train)
  )
  unseen <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% testid)
  )
  
  bg_genes <- common_genes(training$target_expr, gene_cohort_cutoff_)
  bg_genes <- bg_genes[!bg_genes %in% target] # remove target
  
  tgs <- data.frame(
    gene = target,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  aucs.median <- c()
  
  partners <- data.frame(
    gene = bg_genes,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  train_mat <- build_expression_matrix(
    training, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  
  unseen_mat <- build_expression_matrix(
    unseen, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  
  set.seed(31052024)
  mod <- build_glmnet_model(train_mat,
                            target = target,
                            normalization = normalization,
                            response_weights = response_weights_,
                            upper.limits = c(tgs$upper.limit, partners$upper.limit),
                            lower.limits = c(tgs$lower.limit, partners$lower.limit)
  )
  
  cc <- coef(mod, s = "lambda.min")
  chosen <- cc[cc[, 1] != 0, 1]
  chosen <- chosen[-1]
  
  predictions.train <- predict(
    mod, train_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  predictions.unseen <- predict(
    mod, unseen_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  ## Mean median data for each cohort
  gns <- c(tgs$gene, partners$gene)
  res.train <- summarize_ORs(mod, training, gns)
  
  res.unseen <- summarize_ORs(mod, unseen, gns)
  aucs.median <- rbind(aucs.median, res.unseen)
  
  as.data.frame(aucs.median)
  all.aucs <- list(aucs.median= aucs.median, features = chosen)
  return(all.aucs)
}


###### For with Target Expresso PROSPECTIVE tests version #######

do_cohort_OR_withT_prosp <- function(target, cohort, train, normalization) {
  dataset <- read_dataset(cohort)
  dataset <- extract_cohorts(dataset, dataset$cohort_metadata)
  # %>% filter(drug == intervention))
  
  training <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% train)
  )
  unseen <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(!(cohort %in% train))
  )
  
  bg_genes <- common_genes(training$target_expr, gene_cohort_cutoff_)
  bg_genes <- bg_genes[!bg_genes %in% target] # remove target
  
  tgs <- data.frame(
    gene = target,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  aucs.median <- c()
  
  partners <- data.frame(
    gene = bg_genes,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  train_mat <- build_expression_matrix(
    training, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  
  unseen_mat <- build_expression_matrix(
    unseen, c(tgs$gene, partners$gene),
    normalization = normalization
  )
  
  set.seed(31052024)
  mod <- build_glmnet_model(train_mat,
                            target = target,
                            normalization = normalization,
                            response_weights = response_weights_,
                            upper.limits = c(tgs$upper.limit, partners$upper.limit),
                            lower.limits = c(tgs$lower.limit, partners$lower.limit)
  )
  
  cc <- coef(mod, s = "lambda.min")
  chosen <- cc[cc[, 1] != 0, 1]
  chosen <- chosen[-1]
  
  predictions.train <- predict(
    mod, train_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  predictions.unseen <- predict(
    mod, unseen_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  ## Mean median data for each cohort
  gns <- c(tgs$gene, partners$gene)
  res.train <- summarize_ORs(mod, training, gns)
  
  res.unseen <- summarize_ORs(mod, unseen, gns)
  aucs.median <- rbind(aucs.median, res.train, res.unseen)
  
  as.data.frame(aucs.median)
  all.aucs <- list(aucs.median= aucs.median, features = chosen)
  return(all.aucs)
}

#### For no Target Expresso PROSPECTIVE tests version #######

do_cohort_OR_noT_prosp <- function(cohort, train, normalization) {
  dataset <- read_dataset(cohort)
  dataset <- extract_cohorts(dataset, dataset$cohort_metadata)
  
  training <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(cohort %in% train)
  )
  unseen <- extract_cohorts(
    dataset,
    dataset$cohort_metadata %>% filter(!(cohort %in% train))
  )
  
  bg_genes <- common_genes(training$target_expr, gene_cohort_cutoff_)
  
  aucs.median <- c()
  
  partners <- data.frame(
    gene = bg_genes,
    upper.limit = Inf,
    lower.limit = -Inf
  )
  
  train_mat <- build_expression_matrix(
    training, partners$gene,
    normalization = normalization
  )
  
  unseen_mat <- build_expression_matrix(
    unseen, partners$gene,
    normalization = normalization
  )
  
  set.seed(31052024)
  mod <- build_glmnet_model(train_mat,
                            target = NULL,
                            normalization = normalization,
                            response_weights = response_weights_,
                            upper.limits = partners$upper.limit,
                            lower.limits = partners$lower.limit
  )
  
  cc <- coef(mod, s = "lambda.min")
  chosen <- cc[cc[, 1] != 0, 1]
  chosen <- chosen[-1]
  
  predictions.train <- predict(
    mod, train_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  predictions.unseen <- predict(
    mod, unseen_mat$X,
    s = "lambda.min", type = "response"
  )[, 1, drop = TRUE]
  
  
  ## Mean median data for each cohort
  gns <- partners$gene
  res.train <- summarize_ORs(mod, training, gns)
  
  res.unseen <- summarize_ORs(mod, unseen, gns)
  aucs.median <- rbind(aucs.median, res.train, res.unseen)
  
  as.data.frame(aucs.median)
  all.aucs <- list(aucs.median= aucs.median, features = chosen)
  return(all.aucs)
}


