# ==============================================================================
# Script: CIBERSORT Immune Cell Infiltration & Deconvolution Pipeline
# Description: Performs nu-Support Vector Regression (nu-SVR) based deconvolution
#              to quantify relative abundance of 22 immune cell fractions from 
#              bulk transcriptomic profiles with Monte Carlo permutation testing.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Parameters & Dependencies
# ------------------------------------------------------------------------------
# Set working directory (uncomment and modify if needed)
# setwd("path/to/immune_infiltration")

# Input files & output directory definitions
file_reference   <- "refer.txt"                 # Signature matrix (e.g., LM22)
file_mixture     <- "Sample Type Matrix.csv"    # Bulk expression matrix
num_permutations <- 1000                        # Permutations for empirical p-value calculation
perform_qn       <- TRUE                        # Quantile normalization flag

dir_out_tables <- file.path("Immune_Infiltration_Results", "Tables")
if (!dir.exists(dir_out_tables)) dir.create(dir_out_tables, recursive = TRUE)

# Load required packages
required_packages <- c("e1071", "parallel", "preprocessCore")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "preprocessCore") {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install("preprocessCore")
    } else {
      install.packages(pkg)
    }
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ------------------------------------------------------------------------------
# 1. Core Nu-SVR Algorithm & Permutation Functions
# ------------------------------------------------------------------------------

# Core SVR Optimization Function
core_svr_algorithm <- function(refer_matrix, target_vector) {
  nu_candidates <- c(0.25, 0.5, 0.75)
  num_steps     <- length(nu_candidates)
  
  run_svm <- function(step_idx) {
    nu_param <- nu_candidates[step_idx]
    svm(refer_matrix, target_vector, type = "nu-regression", 
        kernel = "linear", nu = nu_param, scale = FALSE)
  }
  
  # Parallel execution where supported
  if (Sys.info()["sysname"] == "Windows") {
    models_list <- mclapply(seq_len(num_steps), run_svm, mc.cores = 1)
  } else {
    models_list <- mclapply(seq_len(num_steps), run_svm, mc.cores = num_steps)
  }
  
  rmse_vec <- numeric(num_steps)
  corr_vec <- numeric(num_steps)
  
  for (i in seq_len(num_steps)) {
    curr_mod <- models_list[[i]]
    w <- t(curr_mod$coefs) %*% curr_mod$SV
    w[w < 0] <- 0
    w_norm <- w / sum(w)
    
    weighted_ref <- sweep(refer_matrix, MARGIN = 2, w_norm, "*")
    est_target   <- apply(weighted_ref, 1, sum)
    
    rmse_vec[i] <- sqrt(mean((est_target - target_vector)^2))
    corr_vec[i] <- cor(est_target, target_vector)
  }
  
  best_idx   <- which.min(rmse_vec)
  best_model <- models_list[[best_idx]]
  
  best_w <- t(best_model$coefs) %*% best_model$SV
  best_w[best_w < 0] <- 0
  final_weights <- best_w / sum(best_w)
  
  list(
    final_weights = final_weights, 
    best_rmse     = rmse_vec[best_idx], 
    best_corr     = corr_vec[best_idx]
  )
}

# Permutation Test for Empirical P-value Generation
do_permutation_test <- function(n_perm, refer_mat, mix_mat) {
  target_pool   <- as.list(data.matrix(mix_mat))
  corr_null_dist <- numeric(n_perm)
  
  perm_pb <- txtProgressBar(min = 0, max = n_perm, style = 3)
  
  for (p in seq_len(n_perm)) {
    sampled_target <- as.numeric(target_pool[sample(length(target_pool), nrow(refer_mat), replace = TRUE)])
    
    if (sd(sampled_target) == 0) {
      std_target <- sampled_target
    } else {
      std_target <- (sampled_target - mean(sampled_target)) / sd(sampled_target)
    }
    
    res <- core_svr_algorithm(refer_mat, std_target)
    corr_null_dist[p] <- res$best_corr
    setTxtProgressBar(perm_pb, p)
  }
  close(perm_pb)
  
  list(null_distribution = sort(corr_null_dist))
}


# ------------------------------------------------------------------------------
# 2. Main CIBERSORT Analysis Pipeline Function
# ------------------------------------------------------------------------------
run_cibersort_deconvolution <- function(sig_matrix_file, mixture_file, 
                                       permutations = 1000, quantile_norm = TRUE) {
  
  if (!file.exists(sig_matrix_file)) stop(paste("Error: Signature matrix not found at", sig_matrix_file))
  if (!file.exists(mixture_file))    stop(paste("Error: Mixture file not found at", mixture_file))
  
  # Load signature and mixture matrices
  ref_data <- read.table(sig_matrix_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  mix_data <- read.table(mixture_file, header = TRUE, sep = ",", row.names = 1, check.names = FALSE)
  
  ref_mat <- data.matrix(ref_data)
  mix_mat <- data.matrix(mix_data)
  
  # Re-order by gene names
  ref_mat <- ref_mat[order(rownames(ref_mat)), ]
  mix_mat <- mix_mat[order(rownames(mix_mat)), ]
  
  # Anti-log if data is log-transformed
  if (max(mix_mat) < 50) {
    mix_mat <- 2^mix_mat
  }
  
  # Quantile Normalization
  if (quantile_norm) {
    orig_cols <- colnames(mix_mat)
    orig_rows <- rownames(mix_mat)
    mix_mat <- normalize.quantiles(mix_mat)
    colnames(mix_mat) <- orig_cols
    rownames(mix_mat) <- orig_rows
  }
  
  # Intersect shared genes
  common_genes <- intersect(rownames(ref_mat), rownames(mix_mat))
  if (length(common_genes) == 0) {
    stop("Error: No overlapping genes found between signature matrix and mixture dataset.")
  }
  
  ref_mat <- ref_mat[common_genes, , drop = FALSE]
  mix_mat <- mix_mat[common_genes, , drop = FALSE]
  
  # Z-score standardization of signature matrix
  ref_mat <- (ref_mat - mean(ref_mat)) / sd(as.vector(ref_mat))
  
  # Execute permutation testing if specified
  null_distribution <- NULL
  if (permutations > 0) {
    cat(sprintf("\nRunning %d permutations for empirical p-value evaluation...\n", permutations))
    perm_res <- do_permutation_test(permutations, ref_mat, mix_mat)
    null_distribution <- perm_res$null_distribution
  }
  
  # Deconvolution per sample
  total_samples <- ncol(mix_mat)
  cat(sprintf("\nDeconvoluting cell fractions for %d mixture samples...\n", total_samples))
  sample_pb <- txtProgressBar(min = 0, max = total_samples, style = 3)
  
  result_matrix <- matrix(0, nrow = total_samples, ncol = ncol(ref_mat) + 3)
  rownames(result_matrix) <- colnames(mix_mat)
  colnames(result_matrix) <- c(colnames(ref_mat), "P-value", "Correlation", "RMSE")
  
  for (s in seq_len(total_samples)) {
    curr_vec <- mix_mat[, s]
    if (sd(curr_vec) == 0) {
      std_vec <- curr_vec
    } else {
      std_vec <- (curr_vec - mean(curr_vec)) / sd(curr_vec)
    }
    
    decomp_res <- core_svr_algorithm(ref_mat, std_vec)
    
    emp_pval <- NA
    if (!is.null(null_distribution)) {
      emp_pval <- 1 - (which.min(abs(null_distribution - decomp_res$best_corr)) / length(null_distribution))
    }
    
    result_matrix[s, ] <- c(decomp_res$final_weights, emp_pval, decomp_res$best_corr, decomp_res$best_rmse)
    setTxtProgressBar(sample_pb, s)
  }
  close(sample_pb)
  
  return(as.data.frame(result_matrix))
}


# ------------------------------------------------------------------------------
# 3. Execution & Export Results
# ------------------------------------------------------------------------------
cat("[Step 1] Starting CIBERSORT deconvolution analysis...\n")

cibersort_results <- run_cibersort_deconvolution(
  sig_matrix_file = file_reference,
  mixture_file    = file_mixture,
  permutations    = num_permutations,
  quantile_norm   = perform_qn
)

# Export complete results (All samples)
file_all_results <- file.path(dir_out_tables, "CIBERSORT_Full_Results.csv")
write.csv(cibersort_results, file = file_all_results, quote = FALSE)
cat(sprintf("\nFull deconvolution results exported to: %s\n", file_all_results))

# Filter significant samples (P-value < 0.05)
filtered_results <- subset(cibersort_results, `P-value` < 0.05)
cat(sprintf("Samples meeting statistical significance (P-value < 0.05): %d / %d\n", 
            nrow(filtered_results), nrow(cibersort_results)))

# Export cell fraction matrix only (excluding P-value, Correlation, RMSE)
cell_fractions_only <- filtered_results[, 1:(ncol(filtered_results) - 3), drop = FALSE]
file_filtered_fractions <- file.path(dir_out_tables, "CIBERSORT_Filtered_Cell_Fractions.csv")
write.csv(cell_fractions_only, file = file_filtered_fractions, quote = FALSE)
cat(sprintf("Filtered cell fractions exported to: %s\n", file_filtered_fractions))

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nImmune Infiltration Deconvolution Pipeline finished successfully!\n")