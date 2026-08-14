# ==============================================================================
# Script: LASSO Logistic Regression for Biomarker/Feature Selection
# Description: Fits binomial LASSO regression model with 10-fold cross-validation
#              (cv.glmnet) to extract key diagnostic/prognostic feature genes.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Parameters & Dependencies
# ------------------------------------------------------------------------------
set.seed(12345)

# Input file & output directory definitions
input_file     <- "geneexp.csv"
dir_out_tables <- file.path("LASSO_Results", "Tables")
dir_out_plots  <- file.path("LASSO_Results", "Plots")

if (!dir.exists(dir_out_tables)) dir.create(dir_out_tables, recursive = TRUE)
if (!dir.exists(dir_out_plots))  dir.create(dir_out_plots, recursive = TRUE)

# Load required packages
required_packages <- c("glmnet")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ------------------------------------------------------------------------------
# 1. Ingest Data & Format Transformation
# ------------------------------------------------------------------------------
cat("[Step 1] Loading and preprocessing expression dataset...\n")

if (!file.exists(input_file)) {
  stop(paste("Error: Input file", input_file, "does not exist."))
}

# Ingest matrix (genes as rows, samples as columns)
data_raw <- read.table(input_file, header = TRUE, sep = ",", 
                       check.names = FALSE, row.names = 1, stringsAsFactors = FALSE)

# Transpose matrix for modeling (Rows: Samples, Columns: Genes)
data_transposed <- t(data_raw)
x_matrix        <- as.matrix(data_transposed)

# Extract binary outcome labels from sample names (e.g., SampleID_Group)
y_labels <- gsub("(.*)\\_(.*)", "\\2", rownames(data_transposed))
y_factor <- as.factor(y_labels)

cat(sprintf("Ingested %d samples and %d candidate genes.\n", nrow(x_matrix), ncol(x_matrix)))
cat("Class label distribution:\n")
print(table(y_factor))


# ------------------------------------------------------------------------------
# 2. Fit LASSO & 10-Fold Cross-Validation Model
# ------------------------------------------------------------------------------
cat("\n[Step 2] Fitting binomial LASSO and running 10-fold cross-validation...\n")

# Alpha = 1 specifies LASSO penalty
lasso_fit <- glmnet(x_matrix, y_factor, family = "binomial", alpha = 1)
dimnames(lasso_fit$beta)[[1]] <- colnames(x_matrix)

# 10-fold Cross-validation
cv_fit <- cv.glmnet(x_matrix, y_factor, family = "binomial", alpha = 1, 
                    type.measure = "deviance", nfolds = 10)

optimal_lambda_min <- cv_fit$lambda.min
optimal_lambda_1se <- cv_fit$lambda.1se

cat(sprintf("Optimal Lambda.min: %.5f\n", optimal_lambda_min))
cat(sprintf("Optimal Lambda.1se: %.5f\n", optimal_lambda_1se))


# ------------------------------------------------------------------------------
# 3. Model Visualizations
# ------------------------------------------------------------------------------
cat("\n[Step 3] Generating diagnostic plots...\n")

# --- 3.1 LASSO Coefficient Profile Plot ---
pdf_path_lasso <- file.path(dir_out_plots, "01_LASSO_Coefficient_Profile.pdf")
pdf(file = pdf_path_lasso, width = 6.5, height = 5.5)

plot(lasso_fit, xvar = "lambda", label = TRUE)

coef_mat <- as.matrix(lasso_fit$beta)
log_lambda_last <- log(tail(lasso_fit$lambda, 1))

# Label non-zero features at the lowest lambda endpoint
for (i in seq_len(nrow(coef_mat))) {
  last_coef_val <- coef_mat[i, length(lasso_fit$lambda)]
  if (last_coef_val != 0) {
    text(x = log_lambda_last, y = last_coef_val, 
         labels = rownames(coef_mat)[i], pos = 4, cex = 0.65, col = "#D95F02")
  }
}
dev.off()
cat(sprintf("LASSO coefficient path plot saved to: %s\n", pdf_path_lasso))

# --- 3.2 Cross-Validation Deviance Curve ---
pdf_path_cv <- file.path(dir_out_plots, "02_LASSO_CrossValidation_Curve.pdf")
pdf(file = pdf_path_cv, width = 6.5, height = 5.5)
plot(cv_fit)
dev.off()
cat(sprintf("Cross-validation plot saved to: %s\n", pdf_path_cv))


# ------------------------------------------------------------------------------
# 4. Extract Key Selected Biomarkers & Export Tables
# ------------------------------------------------------------------------------
cat("\n[Step 4] Extracting optimal feature coefficients and exporting tables...\n")

# Coefficients at lambda.min
optimal_coefs <- coef(lasso_fit, s = optimal_lambda_min)
coef_df       <- data.frame(
  Gene = rownames(optimal_coefs),
  Coefficient = as.numeric(optimal_coefs),
  stringsAsFactors = FALSE
)

# Extract non-zero genes (excluding Intercept)
nonzero_genes_df <- subset(coef_df, Coefficient != 0 & Gene != "(Intercept)")

cat(sprintf("Selected %d non-zero feature genes at lambda.min.\n", nrow(nonzero_genes_df)))

# Export gene list
write.table(nonzero_genes_df$Gene, 
            file = file.path(dir_out_tables, "LASSO_Selected_Genes.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# Export all coefficients at lambda.min
write.table(coef_df, 
            file = file.path(dir_out_tables, "LASSO_All_Coefficients.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

# Export cross-validation metric table
cv_metrics <- data.frame(
  Lambda   = cv_fit$lambda,
  Deviance = cv_fit$cvm,
  CV_Upper = cv_fit$cvup,
  CV_Lower = cv_fit$cvlo,
  N_Zero   = cv_fit$nzero
)

write.table(cv_metrics, 
            file = file.path(dir_out_tables, "LASSO_CV_Metrics_Summary.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nLASSO Feature Selection Pipeline finished successfully!\n")
cat(sprintf("  - Output Tables: %s\n", dir_out_tables))
cat(sprintf("  - Output Plots:  %s\n", dir_out_plots))