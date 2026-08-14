# ==============================================================================
# Script: Diagnostic Biomarker Expression Validation & ROC Curve Analysis
# Description: Evaluates expression levels of candidate diagnostic genes across 
#              Control vs Treatment cohorts using grouped boxplots and computes 
#              Receiver Operating Characteristic (ROC/AUC) metrics.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Parameters & Dependencies
# ------------------------------------------------------------------------------
# Set working directory (uncomment and modify if needed)
# setwd("path/to/roc_analysis")

# Input files & output directory definitions
file_expr  <- "geneexp.csv"
file_genes <- "IntersectionGenes.csv"

dir_out_tables <- file.path("ROC_Results", "Tables")
dir_out_plots  <- file.path("ROC_Results", "Plots")

if (!dir.exists(dir_out_tables)) dir.create(dir_out_tables, recursive = TRUE)
if (!dir.exists(dir_out_plots))  dir.create(dir_out_plots, recursive = TRUE)

# Load required packages
required_packages <- c("pROC", "ggplot2", "ggpubr", "tidyr", "dplyr", "RColorBrewer")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ------------------------------------------------------------------------------
# 1. Ingest Data & Extract Phenotype Labels
# ------------------------------------------------------------------------------
cat("[Step 1] Loading expression dataset and extracting phenotypes...\n")

if (!file.exists(file_expr)) {
  stop(paste("Error: Expression file", file_expr, "not found."))
}

# Read expression matrix (Genes in rows, Samples in columns)
expr_data <- read.csv(file_expr, header = TRUE, sep = ",", check.names = FALSE, row.names = 1)

# Extract group labels from sample suffixes (e.g., _con for Control, _tra for Treatment)
sample_suffixes <- gsub("(.*)\\_(.*)", "\\2", colnames(expr_data))
group_type      <- ifelse(sample_suffixes == "con", "Control", "Treatment")
group_type      <- factor(group_type, levels = c("Control", "Treatment"))

# Binary outcome variable for ROC (Control = 0, Treatment = 1)
binary_y <- ifelse(group_type == "Control", 0, 1)

cat("Sample Grouping Summary:\n")
print(table(group_type))


# ------------------------------------------------------------------------------
# 2. Match Target Biomarker Genes
# ------------------------------------------------------------------------------
cat("\n[Step 2] Matching candidate biomarker gene set...\n")

if (file.exists(file_genes)) {
  gene_table <- read.csv(file_genes, header = FALSE, sep = ",", check.names = FALSE, stringsAsFactors = FALSE)
  candidate_genes <- unique(na.omit(as.character(gene_table[, 1])))
} else {
  # Default backup candidate gene set
  candidate_genes <- c("FAP", "IGF1R", "IGF1", "MMP9", "CRABP2", "ITGA4")
  cat("Note: Gene list file not found. Defaulting to pre-defined 6 candidate genes.\n")
}

# Intersect candidate genes with available genes in matrix
valid_genes <- intersect(candidate_genes, rownames(expr_data))

if (length(valid_genes) == 0) {
  stop("Error: None of the candidate genes were found in the expression matrix.")
}

expr_filtered <- expr_data[valid_genes, , drop = FALSE]
cat(sprintf("Retained %d diagnostic feature genes for downstream validation: %s\n", 
            length(valid_genes), paste(valid_genes, collapse = ", ")))


# ------------------------------------------------------------------------------
# 3. Combined Expression Boxplot with Significance
# ------------------------------------------------------------------------------
cat("\n[Step 3] Generating multi-gene comparative boxplot...\n")

# Transform data into long format
plot_df <- as.data.frame(t(expr_filtered))
plot_df$Group <- group_type
plot_df$SampleID <- rownames(plot_df)

plot_long <- plot_df %>%
  pivot_longer(cols = all_of(valid_genes), names_to = "Gene", values_to = "Expression")

plot_long$Gene  <- factor(plot_long$Gene, levels = valid_genes)
group_colors    <- c("Control" = "#4A7BB7", "Treatment" = "#E64B35")

p_boxplot <- ggplot(plot_long, aes(x = Gene, y = Expression, fill = Group)) +
  geom_boxplot(outlier.colour = "grey40", outlier.size = 1.2, width = 0.55, alpha = 0.85) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "Expression Comparison of Diagnostic Biomarkers",
    y = "Normalized Expression",
    x = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, face = "bold", color = "#222222"),
    axis.title.y    = element_text(face = "bold", size = 13),
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 15, color = "#333333"),
    legend.position = "top",
    legend.title    = element_blank(),
    panel.grid.major = element_line(color = "#E5E5E5", linetype = "dotted"),
    panel.grid.minor = element_blank()
  ) +
  stat_compare_means(
    aes(group = Group),
    method = "t.test",
    label = "p.signif",
    symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "ns"))
  )

pdf_path_box <- file.path(dir_out_plots, "01_Diagnostic_Biomarkers_Boxplot.pdf")
ggsave(pdf_path_box, plot = p_boxplot, width = max(8, length(valid_genes) * 1.2), height = 6, dpi = 300)
cat(sprintf("Combined boxplot saved to: %s\n", pdf_path_box))


# ------------------------------------------------------------------------------
# 4. ROC Curve Construction & Metric Summary
# ------------------------------------------------------------------------------
cat("\n[Step 4] Computing ROC curves and AUC metrics...\n")

# Color palette for curves
palette_base <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#999999")
if (length(valid_genes) > length(palette_base)) {
  roc_palette <- colorRampPalette(palette_base)(length(valid_genes))
} else {
  roc_palette <- palette_base[seq_along(valid_genes)]
}

roc_summary_list <- list()
legend_labels    <- character()

pdf_path_roc <- file.path(dir_out_plots, "02_All_Biomarkers_Combined_ROC.pdf")
pdf(pdf_path_roc, width = 6.5, height = 6.5)
par(mar = c(5, 5, 4, 2))

# Initialize canvas
plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "1 - Specificity (False Positive Rate)", 
     ylab = "Sensitivity (True Positive Rate)",
     main = "ROC Curves of Candidate Diagnostic Biomarkers",
     cex.lab = 1.2, cex.axis = 1.1, font.lab = 2)
abline(0, 1, lty = 2, col = "grey60", lwd = 1.8)

for (i in seq_along(valid_genes)) {
  target_gene <- valid_genes[i]
  gene_values <- as.numeric(expr_filtered[target_gene, ])
  
  # Calculate ROC and AUC
  roc_obj <- roc(binary_y, gene_values, levels = c(0, 1), direction = "auto", quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  ci_val  <- as.numeric(ci.auc(roc_obj))
  
  # Draw curve
  lines(1 - roc_obj$specificities, roc_obj$sensitivities, col = roc_palette[i], lwd = 2.5)
  
  legend_labels <- c(legend_labels, sprintf("%s (AUC = %.3f)", target_gene, auc_val))
  
  # Record metrics for table export
  roc_summary_list[[i]] <- data.frame(
    Gene     = target_gene,
    AUC      = round(auc_val, 4),
    CI_95_Lo = round(ci_val[1], 4),
    CI_95_Up = round(ci_val[3], 4),
    stringsAsFactors = FALSE
  )
}

# Add legend
legend("bottomright", legend = legend_labels, col = roc_palette, 
       lwd = 2.5, bty = "n", cex = 0.85)

dev.off()
cat(sprintf("Multi-gene ROC plot saved to: %s\n", pdf_path_roc))

# Export summary table
roc_summary_table <- do.call(rbind, roc_summary_list)
write.csv(
  roc_summary_table,
  file = file.path(dir_out_tables, "Diagnostic_Biomarkers_ROC_AUC_Summary.csv"),
  row.names = FALSE,
  quote = FALSE
)

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nBiomarker ROC & Validation Pipeline executed successfully!\n")
cat(sprintf("  - Output Tables: %s\n", dir_out_tables))
cat(sprintf("  - Output Plots:  %s\n", dir_out_plots))