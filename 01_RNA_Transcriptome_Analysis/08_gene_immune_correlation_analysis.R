# ==============================================================================
# Script: Gene Expression and Immune Cell Infiltration Correlation Analysis
# Description: Evaluates Spearman and Pearson correlation between key diagnostic
#              genes and CIBERSORT-derived immune cell fractions. Outputs linkET
#              correlation network plots, gene-cell heatmaps, and cell-cell heatmaps.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Parameters & Dependencies
# ------------------------------------------------------------------------------
# Set working directory (uncomment and modify if needed)
# setwd("path/to/immune_correlation")

# Input file paths
file_expr   <- "Sample Type Matrix.csv"
file_genes  <- "IntersectionGenes.csv"
file_immune <- "CIBERSORT-Results.csv"

# Output directories
dir_out_tables <- file.path("Immune_Correlation_Results", "Tables")
dir_out_plots  <- file.path("Immune_Correlation_Results", "Plots")

if (!dir.exists(dir_out_tables)) dir.create(dir_out_tables, recursive = TRUE)
if (!dir.exists(dir_out_plots))  dir.create(dir_out_plots, recursive = TRUE)

# Load required libraries
required_packages <- c("limma", "dplyr", "tidyverse", "ggplot2", "linkET", "pheatmap", "RColorBrewer")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ------------------------------------------------------------------------------
# 1. Ingest & Preprocess Expression and Target Gene Data
# ------------------------------------------------------------------------------
cat("[Step 1] Loading and preprocessing gene expression matrix...\n")

if (!file.exists(file_expr))  stop(paste("Error: Expression file not found at", file_expr))
if (!file.exists(file_genes)) stop(paste("Error: Target gene file not found at", file_genes))
if (!file.exists(file_immune)) stop(paste("Error: Immune infiltration file not found at", file_immune))

# Read expression matrix
expr_raw <- read.table(file_expr, header = TRUE, sep = ",", check.names = FALSE)
expr_mat <- as.matrix(expr_raw[, -1, drop = FALSE])
rownames(expr_mat) <- expr_raw[, 1]
mode(expr_mat) <- "numeric"

# Average duplicate probes if present
expr_mat <- avereps(expr_mat)

# Read candidate biomarker gene list
gene_table   <- read.table(file_genes, header = FALSE, sep = ",", check.names = FALSE, stringsAsFactors = FALSE)
target_genes <- unique(na.omit(as.character(gene_table[, 1])))

valid_genes <- intersect(target_genes, rownames(expr_mat))
if (length(valid_genes) == 0) {
  stop("Error: None of the target genes were found in the expression matrix.")
}

expr_sub <- t(expr_mat[valid_genes, , drop = FALSE])
cat(sprintf("Retained %d target genes across %d samples.\n", length(valid_genes), nrow(expr_sub)))


# ------------------------------------------------------------------------------
# 2. Ingest Immune Cell Data & Match Overlapping Samples
# ------------------------------------------------------------------------------
cat("\n[Step 2] Ingesting immune cell matrix and matching samples...\n")

immune_data <- read.table(file_immune, header = TRUE, sep = ",", check.names = FALSE, row.names = 1)

# Remove trailing metadata columns if present (P-value, Correlation, RMSE)
metadata_cols <- c("P-value", "Correlation", "RMSE")
immune_cells  <- immune_data[, !colnames(immune_data) %in% metadata_cols, drop = FALSE]

# Intersect shared samples
common_samples <- intersect(rownames(expr_sub), rownames(immune_cells))
if (length(common_samples) == 0) {
  stop("Error: No overlapping samples found between expression and immune matrices.")
}

expr_matched   <- expr_sub[common_samples, , drop = FALSE]
immune_matched <- immune_cells[common_samples, , drop = FALSE]

# Filter out zero-variance immune cell types
immune_matched <- immune_matched[, apply(immune_matched, 2, sd, na.rm = TRUE) > 0, drop = FALSE]
cat(sprintf("Matched %d samples and %d dynamic immune cell populations.\n", 
            length(common_samples), ncol(immune_matched)))


# ------------------------------------------------------------------------------
# 3. Compute Spearman Correlation (Target Genes vs Immune Cells)
# ------------------------------------------------------------------------------
cat("\n[Step 3] Computing Spearman correlation between genes and immune cells...\n")

corr_list <- list()
idx <- 1

for (g in valid_genes) {
  for (cell in colnames(immune_matched)) {
    test_res <- cor.test(as.numeric(immune_matched[, cell]), 
                         as.numeric(expr_matched[, g]), 
                         method = "spearman", 
                         exact = FALSE)
    
    corr_list[[idx]] <- data.frame(
      spec = g,
      env  = cell,
      r_val = as.numeric(test_res$estimate),
      p_val = as.numeric(test_res$p.value),
      stringsAsFactors = FALSE
    )
    idx <- idx + 1
  }
}

corr_df <- do.call(rbind, corr_list)

# Categorize correlation direction and significance
corr_df$pd <- ifelse(corr_df$p_val < 0.05,
                     ifelse(corr_df$r_val > 0, "Positive correlation", "Negative correlation"),
                     "Not significant")

# Absolute correlation value for line size mapping
corr_df$r <- abs(corr_df$r_val)
corr_df <- corr_df %>%
  mutate(rd = cut(r,
                  breaks = c(-Inf, 0.2, 0.4, 0.6, Inf),
                  labels = c("< 0.2", "0.2 - 0.4", "0.4 - 0.6", ">= 0.6")))

# Export correlation summary table
write.csv(corr_df, file = file.path(dir_out_tables, "Gene_Immune_Correlation_Summary.csv"), row.names = FALSE)


# ------------------------------------------------------------------------------
# 4. linkET Correlation Network Visualizations
# ------------------------------------------------------------------------------
cat("\n[Step 4] Plotting linkET correlation networks...\n")

# --- Plot A: Spectral Color Palette ---
plot_linket_a <- qcorrplot(correlate(immune_matched, method = "spearman"), type = "lower", diag = FALSE) +
  geom_square(size = 0.8, colour = "#222222") +
  geom_couple(aes(colour = pd, size = rd), data = corr_df, curvature = nice_curvature()) +
  scale_fill_gradientn(colours = rev(brewer.pal(11, "Spectral")), name = "Cell-Cell Cor") +
  scale_size_manual(values = c("< 0.2" = 0.5, "0.2 - 0.4" = 1.0, "0.4 - 0.6" = 1.8, ">= 0.6" = 2.8), name = "abs(Cor)") +
  scale_colour_manual(values = c("Positive correlation" = "#E41A1C", 
                                 "Negative correlation" = "#377EB8", 
                                 "Not significant"      = "#B0B0B0"), name = "Significance") +
  guides(
    size   = guide_legend(title = "abs(Cor)", override.aes = list(colour = "grey35"), order = 2),
    colour = guide_legend(title = "Significance", override.aes = list(size = 3), order = 1),
    fill   = guide_colorbar(title = "Cell-Cell Cor", order = 3)
  ) +
  labs(title = "Gene-Immune Infiltration Correlation Network") +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x     = element_text(size = 10, face = "bold", angle = 45, hjust = 1),
    axis.text.y     = element_text(size = 10, face = "bold"),
    plot.title      = element_text(size = 15, face = "bold", hjust = 0.5),
    panel.grid      = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  )

pdf_linket_a <- file.path(dir_out_plots, "01_Gene_Immune_linkET_Network.pdf")
pdf(file = pdf_linket_a, width = 11, height = 7.5)
print(plot_linket_a)
dev.off()


# ------------------------------------------------------------------------------
# 5. Gene-Immune Correlation Heatmap with P-values
# ------------------------------------------------------------------------------
cat("\n[Step 5] Generating Gene-Immune Correlation Heatmap...\n")

gene_names_vec  <- colnames(expr_matched)
cell_names_vec  <- colnames(immune_matched)

cor_mat <- matrix(NA, nrow = length(gene_names_vec), ncol = length(cell_names_vec),
                  dimnames = list(gene_names_vec, cell_names_vec))
pval_mat <- cor_mat

for (i in seq_along(gene_names_vec)) {
  for (j in seq_along(cell_names_vec)) {
    test_ij <- cor.test(expr_matched[, i], immune_matched[, j], method = "spearman", exact = FALSE)
    cor_mat[i, j]  <- test_ij$estimate
    pval_mat[i, j] <- test_ij$p.value
  }
}

# Construct label matrix with correlation and asterisk significance
label_mat <- matrix("", nrow = nrow(cor_mat), ncol = ncol(cor_mat))
for (i in seq_len(nrow(cor_mat))) {
  for (j in seq_len(ncol(cor_mat))) {
    signif_stars <- ifelse(pval_mat[i, j] < 0.001, "***",
                    ifelse(pval_mat[i, j] < 0.01, "**",
                    ifelse(pval_mat[i, j] < 0.05, "*", "")))
    label_mat[i, j] <- paste0(sprintf("%.2f", cor_mat[i, j]), "\n", signif_stars)
  }
}

heat_palette <- colorRampPalette(c("#313695", "#FFFFBF", "#A50026"))(100)

pdf_heat_gene_immune <- file.path(dir_out_plots, "02_Gene_Immune_Correlation_Heatmap.pdf")
pdf(pdf_heat_gene_immune, width = max(8, 3 + 0.45 * ncol(cor_mat)), height = max(6, 2 + 0.45 * nrow(cor_mat)))
pheatmap(
  cor_mat,
  color           = heat_palette,
  display_numbers = label_mat,
  number_color    = "black",
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  fontsize_number = 8.5,
  fontsize_row    = 11,
  fontsize_col    = 10,
  border_color    = "white",
  main            = "Spearman Correlation: Candidate Biomarkers vs Immune Cells"
)
dev.off()


# ------------------------------------------------------------------------------
# 6. Immune Cell-to-Cell Correlation Heatmap
# ------------------------------------------------------------------------------
cat("\n[Step 6] Generating Immune Cell-to-Cell Interaction Heatmap...\n")

cell_cor_mat  <- cor(immune_matched, method = "pearson")
cell_pval_mat <- matrix(NA, nrow = ncol(immune_matched), ncol = ncol(immune_matched))

for (i in seq_len(ncol(immune_matched))) {
  for (j in seq_len(ncol(immune_matched))) {
    test_res <- cor.test(immune_matched[, i], immune_matched[, j], method = "pearson")
    cell_pval_mat[i, j] <- test_res$p.value
  }
}

cell_label_mat <- matrix("", nrow = nrow(cell_cor_mat), ncol = ncol(cell_cor_mat))
for (i in seq_len(nrow(cell_cor_mat))) {
  for (j in seq_len(ncol(cell_cor_mat))) {
    stars <- ifelse(cell_pval_mat[i, j] < 0.001, "***",
             ifelse(cell_pval_mat[i, j] < 0.01, "**",
             ifelse(cell_pval_mat[i, j] < 0.05, "*", "")))
    cell_label_mat[i, j] <- paste0(sprintf("%.2f", cell_cor_mat[i, j]), "\n", stars)
  }
}

pdf_heat_cell_cell <- file.path(dir_out_plots, "03_Immune_Cells_Correlation_Heatmap.pdf")
pdf(pdf_heat_cell_cell, width = 11, height = 11)
pheatmap(
  cell_cor_mat,
  color           = colorRampPalette(c("#4575B4", "#FFFFBF", "#D73027"))(100),
  display_numbers = cell_label_mat,
  number_color    = "black",
  fontsize_number = 7.5,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  fontsize        = 10,
  main            = "Immune Cell-to-Cell Pearson Correlation Heatmap"
)
dev.off()

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nGene-Immune Correlation Pipeline completed successfully!\n")
cat(sprintf("  - Output Tables: %s\n", dir_out_tables))
cat(sprintf("  - Output Plots:  %s\n", dir_out_plots))