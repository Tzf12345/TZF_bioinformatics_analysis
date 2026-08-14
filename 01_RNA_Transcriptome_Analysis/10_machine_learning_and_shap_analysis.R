# ==============================================================================
# Script: Multi-Machine Learning Comparison & SHAP Interpretability Pipeline
# Description: Trains 5 ML classifiers (RF, SVM, XGBoost, GBM, KNN) via 5-fold 
#              repeated cross-validation, evaluates ROC/AUC performance, and 
#              computes KernelSHAP & DALEX feature attributions for top biomarkers.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Parameters & Dependencies
# ------------------------------------------------------------------------------
set.seed(12345)

# Input files & output directory definitions
data_file   <- "geneexp.csv"
train_ratio <- 0.7
cv_folds    <- 5
cv_repeats  <- 3

dir_out_tables <- file.path("SHAP_Results", "Tables")
dir_out_plots  <- file.path("SHAP_Results", "Plots")

if (!dir.exists(dir_out_tables)) dir.create(dir_out_tables, recursive = TRUE)
if (!dir.exists(dir_out_plots))  dir.create(dir_out_plots, recursive = TRUE)

# Load required packages
required_packages <- c("caret", "DALEX", "ggplot2", "randomForest", "kernlab", 
                       "kernelshap", "pROC", "shapviz", "xgboost", "gbm", 
                       "klaR", "RColorBrewer", "pheatmap", "reshape2")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# Machine learning model definition table
ml_methods <- data.frame(
  ModelName = c("Random Forest", "Support Vector Machine", "XGBoost", "Gradient Boosting", "K-Nearest Neighbors"),
  MethodID  = c("rf", "svmRadial", "xgbTree", "gbm", "knn"),
  stringsAsFactors = FALSE
)


# ------------------------------------------------------------------------------
# 1. Ingest Data & Train/Test Partition
# ------------------------------------------------------------------------------
cat("[Step 1] Loading dataset and partitioning train/test cohorts...\n")

if (!file.exists(data_file)) stop(paste("Error: Input expression file not found at", data_file))

raw_data <- read.csv(data_file, header = TRUE, check.names = FALSE, row.names = 1)
if (nrow(raw_data) == 0) stop("Error: Input dataset is empty.")

# Transpose data: Samples in rows, Genes in columns
transposed_data <- as.data.frame(t(raw_data))
sample_ids      <- rownames(transposed_data)

# Extract group factor from sample suffixes
group_labels <- ifelse(grepl("_con$", sample_ids, ignore.case = TRUE), "Control",
                ifelse(grepl("_tra$", sample_ids, ignore.case = TRUE), "Treatment", NA))

if (any(is.na(group_labels))) stop("Error: Sample names must end with '_con' or '_tra'.")

transposed_data$Group <- factor(group_labels, levels = c("Control", "Treatment"))

# Train/Test Split (Stratified Partition)
split_idx <- createDataPartition(y = transposed_data$Group, p = train_ratio, list = FALSE)
train_set <- transposed_data[split_idx, ]
test_set  <- transposed_data[-split_idx, ]

train_x <- train_set[, -ncol(train_set)]
train_y <- train_set$Group

test_x  <- test_set[, -ncol(test_set)]
test_y  <- test_set$Group

cat(sprintf("Cohort split: %d Training samples, %d Testing samples across %d features.\n", 
            nrow(train_set), nrow(test_set), ncol(train_x)))


# ------------------------------------------------------------------------------
# 2. Multi-Model Training & Cross-Validation ROC Evaluation
# ------------------------------------------------------------------------------
cat("\n[Step 2] Training 5 ML classifiers and computing test ROC metrics...\n")

ctrl <- trainControl(
  method = "repeatedcv",
  number = cv_folds,
  repeats = cv_repeats,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = TRUE
)

models_list   <- list()
auc_records   <- list()
roc_obj_list  <- list()
model_palette <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00")

pdf_roc <- file.path(dir_out_plots, "01_Multi_Model_ROC_Comparison.pdf")
pdf(pdf_roc, width = 6.5, height = 6.5)
par(mar = c(5, 5, 4, 2))

plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "1 - Specificity (False Positive Rate)", 
     ylab = "Sensitivity (True Positive Rate)",
     main = "Multi-Model ROC Performance (Test Set)",
     font.lab = 2)
abline(0, 1, lty = 2, col = "grey60", lwd = 1.5)

legend_entries <- character()

for (i in seq_len(nrow(ml_methods))) {
  m_name <- ml_methods$ModelName[i]
  m_id   <- ml_methods$MethodID[i]
  
  # Train model
  fitted_model <- suppressWarnings(
    train(Group ~ ., data = train_set, method = m_id, metric = "ROC", trControl = ctrl)
  )
  models_list[[m_id]] <- fitted_model
  
  # Predict test probabilities
  pred_prob <- predict(fitted_model, newdata = test_x, type = "prob")
  roc_test  <- roc(test_y, pred_prob[, "Treatment"], levels = c("Control", "Treatment"), direction = "<", quiet = TRUE)
  
  auc_val <- as.numeric(auc(roc_test))
  ci_val  <- as.numeric(ci.auc(roc_test))
  
  roc_obj_list[[m_id]] <- roc_test
  auc_records[[m_id]]  <- data.frame(Model = m_name, MethodID = m_id, AUC = round(auc_val, 4),
                                     CI_95_Lo = round(ci_val[1], 4), CI_95_Up = round(ci_val[3], 4))
  
  # Plot ROC line
  lines(1 - roc_test$specificities, roc_test$sensitivities, col = model_palette[i], lwd = 2.5)
  legend_entries <- c(legend_entries, sprintf("%s: AUC = %.3f (%.3f-%.3f)", m_name, auc_val, ci_val[1], ci_val[3]))
}

legend("bottomright", legend = legend_entries, col = model_palette, lwd = 2.5, bty = "n", cex = 0.8)
dev.off()
cat(sprintf("Multi-model ROC plot saved to: %s\n", pdf_roc))

# Export multi-model performance table
model_perf_df <- do.call(rbind, auc_records)
write.csv(model_perf_df, file = file.path(dir_out_tables, "Machine_Learning_Model_AUC_Summary.csv"), row.names = FALSE)


# ------------------------------------------------------------------------------
# 3. KernelSHAP Explanations on Best Classifier
# ------------------------------------------------------------------------------
cat("\n[Step 3] Identifying best classifier and computing KernelSHAP values...\n")

best_method_id <- model_perf_df$MethodID[which.max(model_perf_df$AUC)]
best_model     <- models_list[[best_method_id]]
cat(sprintf("Selected top-performing classifier: %s (Method: %s)\n", 
            model_perf_df$Model[which.max(model_perf_df$AUC)], best_method_id))

# Compute SHAP values
shap_kernel <- kernelshap(
  object = best_model,
  X = train_x,
  pred_fun = function(mod, data_matrix) {
    p <- predict(mod, newdata = data_matrix, type = "prob")
    p[, "Treatment"]
  }
)

shap_obj <- shapviz(shap_kernel, X_pred = train_x, X = train_x, interactions = FALSE)
shap_importance <- sort(colMeans(abs(shap_obj$S)), decreasing = TRUE)
top_features    <- names(shap_importance)

# Global plot styling
theme_custom <- theme_bw(base_size = 12) +
  theme(
    plot.title   = element_text(face = "bold", hjust = 0.5, size = 13),
    axis.title   = element_text(face = "bold"),
    panel.grid   = element_line(color = "#EEEEEE", linetype = "dotted")
  )


# ------------------------------------------------------------------------------
# 4. Global SHAP Visualizations (Bar, Beeswarm, Heatmap, Cumulative)
# ------------------------------------------------------------------------------
cat("\n[Step 4] Generating global SHAP diagnostic plots...\n")

# --- 4.1 SHAP Importance Barplot ---
pdf_bar <- file.path(dir_out_plots, "02_SHAP_Feature_Importance_Barplot.pdf")
pdf(pdf_bar, width = 6.5, height = 5.5)
print(sv_importance(shap_obj, kind = "bar", show_numbers = TRUE, fill = "#3182BD") + theme_custom)
dev.off()

# --- 4.2 SHAP Summary Beeswarm Plot ---
pdf_bee <- file.path(dir_out_plots, "03_SHAP_Feature_Importance_Beeswarm.pdf")
pdf(pdf_bee, width = 7, height = 5.5)
print(sv_importance(shap_obj, kind = "bee", show_numbers = TRUE) + theme_custom)
dev.off()

# --- 4.3 SHAP Values Clustered Heatmap ---
pdf_heat <- file.path(dir_out_plots, "04_SHAP_Values_Heatmap.pdf")
pdf(pdf_heat, width = 7, height = 6)
pheatmap(
  shap_obj$S,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  show_colnames = TRUE,
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main = "SHAP Attributions Heatmap across Samples"
)
dev.off()

# --- 4.4 Cumulative SHAP Contribution Curve ---
cum_contrib <- cumsum(shap_importance) / sum(shap_importance)
pdf_cum <- file.path(dir_out_plots, "05_SHAP_Cumulative_Contribution_Curve.pdf")
pdf(pdf_cum, width = 6, height = 5.5)
plot(seq_along(cum_contrib), cum_contrib, type = "s", lwd = 2.5, col = "#2B8CBE",
     xlab = "Number of Top Feature Genes", ylab = "Cumulative SHAP Contribution",
     main = "Cumulative Feature Attribution Curve", font.lab = 2)
abline(h = 0.80, col = "red", lty = 2, lwd = 1.5)
points(seq_along(cum_contrib), cum_contrib, pch = 16, col = "#2B8CBE", cex = 0.8)
dev.off()


# ------------------------------------------------------------------------------
# 5. Feature Dependence, Density & Interaction Visualizations
# ------------------------------------------------------------------------------
cat("\n[Step 5] Generating feature dependence, density, and local waterfall plots...\n")

# All Top Features Combined Dependence
pdf_dep <- file.path(dir_out_plots, "06_SHAP_Dependence_All_Top_Features.pdf")
pdf(pdf_dep, width = min(12, max(6, length(top_features) * 2.5)), height = 6)
print(sv_dependence(shap_obj, v = top_features) + theme_custom)
dev.off()

# Individual Feature Profiles
for (gene in top_features) {
  safe_gene <- tolower(gsub("[^A-Za-z0-9_]", "_", gene))
  
  df_gene_shap <- data.frame(
    Expr  = train_x[, gene],
    SHAP  = shap_obj$S[, gene],
    Group = train_y
  )
  
  # Density Plot
  p_density <- ggplot(df_gene_shap, aes(x = SHAP, fill = Group)) +
    geom_density(alpha = 0.55) +
    scale_fill_manual(values = c("Control" = "#4A7BB7", "Treatment" = "#E64B35")) +
    labs(title = paste("SHAP Density Distribution:", gene), x = "SHAP Value", y = "Density") +
    theme_custom
  
  ggsave(file.path(dir_out_plots, paste0("07_SHAP_Density_", safe_gene, ".pdf")), 
         plot = p_density, width = 6, height = 5, dpi = 300)
}

# Local Single-Sample Explanation (Waterfall & Force Plots)
target_row <- min(1, nrow(train_x))

pdf_waterfall <- file.path(dir_out_plots, "08_SHAP_Local_Waterfall_Sample1.pdf")
pdf(pdf_waterfall, width = 6.5, height = 5.5)
print(sv_waterfall(shap_obj, row_id = target_row) + theme_custom)
dev.off()

pdf_force <- file.path(dir_out_plots, "09_SHAP_Local_Force_Sample1.pdf")
pdf(pdf_force, width = 7.5, height = 4.5)
print(sv_force(shap_obj, row_id = target_row) + theme_custom)
dev.off()


# ------------------------------------------------------------------------------
# 6. DALEX Permutation Feature Importance & Table Exports
# ------------------------------------------------------------------------------
cat("\n[Step 6] Computing DALEX permutation importance and exporting tables...\n")

# Feature Importance Summary Table
feature_importance_df <- data.frame(
  Rank          = seq_along(shap_importance),
  Gene          = names(shap_importance),
  MeanAbsSHAP   = round(as.numeric(shap_importance), 5)
)
write.csv(feature_importance_df, 
          file = file.path(dir_out_tables, "SHAP_Feature_Importance_Rankings.csv"), 
          row.names = FALSE)

# Group-wise Mean(|SHAP|) Table
shap_group_summary <- sapply(levels(train_y), function(grp) {
  colMeans(abs(shap_obj$S[train_y == grp, , drop = FALSE]))
})
shap_group_df <- data.frame(Gene = rownames(shap_group_summary), round(shap_group_summary, 5))
write.csv(shap_group_df, 
          file = file.path(dir_out_tables, "SHAP_Groupwise_Importance.csv"), 
          row.names = FALSE)

# DALEX Explainer for Permutation Drop-out Loss
y_numeric <- ifelse(train_y == "Treatment", 1, 0)
explainer <- explain(
  best_model,
  data  = train_x,
  y     = y_numeric,
  label = paste0("BestModel_", best_method_id),
  verbose = FALSE
)

dalex_vi <- model_parts(explainer, loss_function = loss_one_minus_auc)
dalex_df <- as.data.frame(dalex_vi)

pdf_dalex <- file.path(dir_out_plots, "10_DALEX_Permutation_Feature_Importance.pdf")
pdf(pdf_dalex, width = 7, height = 5.5)
p_dalex <- ggplot(dalex_df[!dalex_df$variable %in% c("_full_model_", "_baseline_"), ], 
                  aes(x = reorder(variable, dropout_loss), y = dropout_loss)) +
  geom_bar(stat = "identity", fill = "#FC4E2A", width = 0.7) +
  coord_flip() +
  labs(title = "DALEX Permutation Feature Importance (AUC Loss)", 
       x = "Feature Gene", y = "Dropout Loss (1 - AUC)") +
  theme_custom
print(p_dalex)
dev.off()

write.csv(dalex_df, file = file.path(dir_out_tables, "DALEX_Permutation_Importance.csv"), row.names = FALSE)

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nMulti-ML and SHAP Interpretability Pipeline executed successfully!\n")
cat(sprintf("  - Output Tables: %s\n", dir_out_tables))
cat(sprintf("  - Output Plots:  %s\n", dir_out_plots))