# ==============================================================================
# Script: Diagnostic Prediction Model Construction & Clinical Utility Pipeline
# Description: Constructs multivariable logistic regression models based on key
#              biomarkers. Evaluates discrimination (ROC/AUC), calibration 
#              (Calibration Curve), clinical net benefit (DCA), and visualization 
#              (Nomograms and Clinical Impact / Cost-Benefit curves).
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Parameters & Dependencies
# ------------------------------------------------------------------------------
set.seed(123)

# Input files & output directory definitions
file_expr  <- "geneexp.csv"
file_genes <- "gene.csv"

dir_out_tables <- file.path("Diagnostic_Model_Results", "Tables")
dir_out_plots  <- file.path("Diagnostic_Model_Results", "Plots")

if (!dir.exists(dir_out_tables)) dir.create(dir_out_tables, recursive = TRUE)
if (!dir.exists(dir_out_plots))  dir.create(dir_out_plots, recursive = TRUE)

# Load required packages
required_packages <- c("rms", "regplot", "rmda", "pROC", "ggplot2", "scales")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ------------------------------------------------------------------------------
# 1. Ingest Data & Extract Diagnostic Feature Matrix
# ------------------------------------------------------------------------------
cat("[Step 1] Ingesting expression data and target gene list...\n")

if (!file.exists(file_expr))  stop(paste("Error: Expression file not found at", file_expr))
if (!file.exists(file_genes)) stop(paste("Error: Gene list file not found at", file_genes))

dat_expr <- read.table(file_expr, sep = ",", header = TRUE, row.names = 1, check.names = FALSE)
gene_tbl <- read.table(file_genes, sep = ",", header = TRUE, check.names = FALSE)

if (ncol(gene_tbl) < 1) stop("Error: Gene list file contains no valid columns.")
feature_genes <- as.character(gene_tbl[, 1])

# Format gene names and match with matrix
rownames(dat_expr) <- gsub("-", "_", rownames(dat_expr))
feature_genes      <- gsub("-", "_", feature_genes)

valid_genes <- intersect(feature_genes, rownames(dat_expr))
if (length(valid_genes) < 2) {
  stop("Error: Fewer than 2 matching feature genes found in the expression dataset.")
}

dat_expr_filt <- dat_expr[valid_genes, , drop = FALSE]

# Transpose data and assign binary outcome
df_expr <- as.data.frame(t(dat_expr_filt))
sample_ids   <- rownames(df_expr)
group_suffix <- gsub("(.*)_([A-Za-z0-9]+)$", "\\2", sample_ids)

# Encode binary GroupType: Control = 0, Treatment/Disease = 1
df_expr$GroupType <- ifelse(grepl("con", group_suffix, ignore.case = TRUE), 0, 1)

cat(sprintf("Model dataset structured: %d samples, %d candidate biomarker genes.\n", 
            nrow(df_expr), length(valid_genes)))
print(table(Group = df_expr$GroupType))


# ------------------------------------------------------------------------------
# 2. Multivariable Logistic Regression & Nomogram
# ------------------------------------------------------------------------------
cat("\n[Step 2] Fitting multivariable logistic regression and generating Nomogram...\n")

# Configure rms environment
ddinfo <- datadist(df_expr)
options(datadist = "ddinfo")

model_vars  <- valid_genes
reg_formula <- as.formula(paste("GroupType ~", paste(model_vars, collapse = " + ")))

# Fit logistic regression model
lrm_fit <- lrm(reg_formula, data = df_expr, x = TRUE, y = TRUE)

# Generate and plot standard Nomogram
nomo_obj <- nomogram(
  lrm_fit, 
  fun = plogis,
  fun.at = c(0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99), 
  lp = FALSE, 
  funlabel = "Disease Probability"
)

pdf_nomo <- file.path(dir_out_plots, "01_Model_Nomogram.pdf")
pdf(pdf_nomo, width = 10, height = 6.5)
plot(nomo_obj)
dev.off()
cat(sprintf("Standard Nomogram saved to: %s\n", pdf_nomo))

# Generate dynamic/annotated regplot Nomogram
median_point <- sapply(df_expr[, model_vars, drop = FALSE], median)
median_df    <- as.data.frame(t(median_point))
median_df$GroupType <- 1
rownames(median_df) <- "MedianProfile"

pdf_regplot <- file.path(dir_out_plots, "02_Annotated_Regression_Nomogram.pdf")
pdf(pdf_regplot, width = 11, height = 7)
regplot(
  lrm_fit, 
  showP = TRUE, 
  rank = "sd", 
  distribution = TRUE,
  observation = median_df, 
  title = "Biomarker Risk Prediction Nomogram"
)
dev.off()
cat(sprintf("Annotated Nomogram saved to: %s\n", pdf_regplot))


# ------------------------------------------------------------------------------
# 3. Model Calibration Curve (1000 Bootstrap Resamples)
# ------------------------------------------------------------------------------
cat("\n[Step 3] Estimating calibration curves via bootstrapping...\n")

calibrate_obj <- calibrate(lrm_fit, method = "boot", B = 1000)

pdf_cal <- file.path(dir_out_plots, "03_Model_Calibration_Curve.pdf")
pdf(pdf_cal, width = 6, height = 6)
plot(calibrate_obj, 
     xlab = "Nomogram Predicted Probability", 
     ylab = "Observed Disease Proportion", 
     sub = FALSE,
     main = "Calibration Curve (1000 Bootstrap Resamples)",
     cex.lab = 1.1, cex.axis = 1.0)
abline(0, 1, lty = 2, col = "grey50", lwd = 1.5)
dev.off()
cat(sprintf("Calibration curve saved to: %s\n", pdf_cal))


# ------------------------------------------------------------------------------
# 4. Multivariable Model & Single-Gene ROC Evaluation
# ------------------------------------------------------------------------------
cat("\n[Step 4] Evaluating model discrimination (Combined & Individual ROC/AUC)...\n")

pred_probs <- predict(lrm_fit, newdata = df_expr, type = "fitted")
roc_y      <- as.numeric(df_expr$GroupType)

# Combined Model ROC
roc_comb <- roc(roc_y, pred_probs, levels = c(0, 1), direction = "<", quiet = TRUE)
auc_comb <- as.numeric(auc(roc_comb))
ci_comb  <- as.numeric(ci.auc(roc_comb))

palette_curves <- c("#DE3E54", "#1F78B4", "#33A02C", "#FF7F00", "#6A3D9A", 
                    "#B15928", "#A6CEE3", "#B2DF8A", "#FDBF6F", "#CAB2D6")
while (length(palette_curves) < length(model_vars) + 1) {
  palette_curves <- c(palette_curves, rainbow(length(model_vars) + 1 - length(palette_curves)))
}

# --- Plot 4.1: Combined Model ROC ---
pdf_roc_comb <- file.path(dir_out_plots, "04_Combined_Model_ROC.pdf")
pdf(pdf_roc_comb, width = 6.5, height = 6.5)
par(mar = c(5, 5, 4, 2))
plot(1 - roc_comb$specificities, roc_comb$sensitivities, type = "l",
     col = palette_curves[1], lwd = 3.5,
     xlab = "1 - Specificity (False Positive Rate)", 
     ylab = "Sensitivity (True Positive Rate)",
     main = "Multivariable Model ROC Curve",
     xlim = c(0, 1), ylim = c(0, 1), font.lab = 2)
abline(0, 1, lty = 2, col = "grey60", lwd = 1.5)
legend("bottomright", 
       legend = sprintf("Combined Model: AUC = %.3f (95%% CI: %.3f - %.3f)", auc_comb, ci_comb[1], ci_comb[3]),
       col = palette_curves[1], lwd = 3.5, bty = "n", cex = 0.95)
dev.off()
cat(sprintf("Combined model ROC saved to: %s\n", pdf_roc_comb))

# --- Plot 4.2: Individual Genes Comparative ROC ---
pdf_roc_indiv <- file.path(dir_out_plots, "05_Individual_Genes_ROC.pdf")
pdf(pdf_roc_indiv, width = 7, height = 7)
par(mar = c(5, 5, 4, 2))
plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "1 - Specificity", ylab = "Sensitivity",
     main = "Individual Biomarker ROC Curves", font.lab = 2)
abline(0, 1, lty = 2, col = "grey60", lwd = 1.5)

indiv_legend <- character()
indiv_auc_df <- data.frame(Gene = character(), AUC = numeric(), stringsAsFactors = FALSE)

for (i in seq_along(model_vars)) {
  g <- model_vars[i]
  gene_vals <- df_expr[[g]]
  
  cur_roc <- roc(roc_y, gene_vals, levels = c(0, 1), direction = "auto", quiet = TRUE)
  cur_auc <- as.numeric(auc(cur_roc))
  
  lines(1 - cur_roc$specificities, cur_roc$sensitivities, col = palette_curves[i + 1], lwd = 2.2)
  indiv_legend <- c(indiv_legend, sprintf("%s (AUC = %.3f)", g, cur_auc))
  indiv_auc_df <- rbind(indiv_auc_df, data.frame(Gene = g, AUC = round(cur_auc, 4)))
}

legend("bottomright", legend = indiv_legend, col = palette_curves[2:(length(model_vars) + 1)],
       lwd = 2.2, bty = "n", cex = 0.85, y.intersp = 1.1)
dev.off()
cat(sprintf("Individual ROC curves saved to: %s\n", pdf_roc_indiv))


# ------------------------------------------------------------------------------
# 5. Decision Curve Analysis (DCA)
# ------------------------------------------------------------------------------
cat("\n[Step 5] Performing Decision Curve Analysis (DCA)...\n")

dca_combined <- decision_curve(
  formula = reg_formula,
  data = df_expr,
  family = binomial(link = "logit"),
  thresholds = seq(0, 1, by = 0.01),
  confidence.intervals = FALSE,
  bootstraps = 100
)

# DCA for each individual feature gene
dca_all_list <- list(Combined_Model = dca_combined)
for (g in model_vars) {
  g_formula <- as.formula(paste("GroupType ~", g))
  dca_all_list[[g]] <- decision_curve(
    formula = g_formula,
    data = df_expr,
    family = binomial(link = "logit"),
    thresholds = seq(0, 1, by = 0.01),
    confidence.intervals = FALSE,
    bootstraps = 100
  )
}

# Plot multi-model DCA comparison
pdf_dca <- file.path(dir_out_plots, "06_Decision_Curve_Analysis_All_Models.pdf")
pdf(pdf_dca, width = 6.5, height = 6.5)
plot_decision_curve(
  x = dca_all_list,
  curve.names = names(dca_all_list),
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = c("#DE3E54", palette_curves[2:(length(model_vars) + 1)]),
  cost.benefit.axis = TRUE,
  confidence.intervals = FALSE,
  standardize = FALSE,
  legend.position = "bottomright"
)
dev.off()
cat(sprintf("DCA curve comparison saved to: %s\n", pdf_dca))


# ------------------------------------------------------------------------------
# 6. Clinical Impact & Cost-Benefit Ratio Visualization
# ------------------------------------------------------------------------------
cat("\n[Step 6] Generating Clinical Impact / Cost-Benefit curve...\n")

dca_derived <- dca_combined$derived.data
num_cohort  <- 1000

cost_benefit_ratio <- 1 / (dca_derived$threshold + 0.01)
plot_impact_df <- data.frame(
  Threshold         = dca_derived$threshold,
  HighRiskCases     = round(dca_derived$prob.high.risk * num_cohort),
  TruePositives     = round(dca_derived$TPR * num_cohort),
  CostBenefitRatio  = cost_benefit_ratio
)

p_impact <- ggplot(plot_impact_df, aes(x = Threshold)) +
  geom_line(aes(y = HighRiskCases, color = "Number High Risk (per 1000)"), linewidth = 1.2) +
  geom_line(aes(y = TruePositives, color = "Number True Positives (per 1000)"), linewidth = 1.2, linetype = "dashed") +
  scale_color_manual(values = c("Number High Risk (per 1000)" = "#E41A1C", 
                                "Number True Positives (per 1000)" = "#377EB8")) +
  labs(
    title = "Clinical Impact Curve of Diagnostic Model",
    x = "High Risk Threshold Probability",
    y = "Number of Cases (out of 1000)",
    color = "Evaluation Metric"
  ) +
  scale_x_continuous(
    sec.axis = sec_axis(
      ~ . * (max(plot_impact_df$CostBenefitRatio) / max(plot_impact_df$Threshold)),
      name = "Cost-Benefit Ratio",
      breaks = c(0.01, 10, 20, 50, 100),
      labels = c("1:100", "10:1", "20:1", "50:1", "100:1")
    ),
    breaks = seq(0, 1, by = 0.2)
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 14),
    axis.title      = element_text(face = "bold"),
    legend.position = "top",
    panel.grid.major = element_line(color = "#EEEEEE", linetype = "dotted")
  )

pdf_impact <- file.path(dir_out_plots, "07_Clinical_Impact_Curve.pdf")
ggsave(pdf_impact, plot = p_impact, width = 7.5, height = 6, dpi = 300)
cat(sprintf("Clinical impact curve saved to: %s\n", pdf_impact))


# ------------------------------------------------------------------------------
# 7. Model Summary & Metric Table Exports
# ------------------------------------------------------------------------------
cat("\n[Step 7] Exporting statistical tables and model metrics...\n")

# Model predicted probabilities per sample
sample_prob_df <- data.frame(
  SampleID             = rownames(df_expr),
  True_Group           = df_expr$GroupType,
  Predicted_Risk_Prob  = round(pred_probs, 5)
)
write.csv(sample_prob_df, file = file.path(dir_out_tables, "Sample_Predicted_Probabilities.csv"), row.names = FALSE)

# Individual gene AUC metrics
write.csv(indiv_auc_df, file = file.path(dir_out_tables, "Individual_Genes_AUC_Summary.csv"), row.names = FALSE)

# Combined DCA derived data table
dca_export_df <- do.call(rbind, lapply(names(dca_all_list), function(name) {
  df <- as.data.frame(dca_all_list[[name]]$derived.data)
  df$Model <- name
  df
}))
write.csv(dca_export_df, file = file.path(dir_out_tables, "DCA_Derived_Data_All_Models.csv"), row.names = FALSE)

# Logistic regression coefficients and Odds Ratios (OR)
model_summary <- summary(lrm_fit)
coef_raw <- as.data.frame(model_summary)

if ("Effect" %in% names(coef_raw) && "S.E." %in% names(coef_raw)) {
  coef_raw$Effect <- as.numeric(as.character(coef_raw$Effect))
  coef_raw$`S.E.` <- as.numeric(as.character(coef_raw$`S.E.`))
  coef_raw$OR     <- exp(coef_raw$Effect)
  coef_raw$OR_95_Lo <- exp(coef_raw$Effect - 1.96 * coef_raw$`S.E.`)
  coef_raw$OR_95_Up <- exp(coef_raw$Effect + 1.96 * coef_raw$`S.E.`)
  
  write.csv(coef_raw, file = file.path(dir_out_tables, "Model_Odds_Ratios_Summary.csv"), row.names = FALSE)
}

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nDiagnostic Model & Clinical Utility Pipeline finished successfully!\n")
cat(sprintf("  - Output Tables: %s\n", dir_out_tables))
cat(sprintf("  - Output Plots:  %s\n", dir_out_plots))