# ==============================================================================
# Script: Differential Expression Analysis & Visualization Pipeline
# Workflow: LIMMA-based DEG Screening, PCA, Volcano Plots, Dotplot, and Heatmaps
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Settings & Directories
# ------------------------------------------------------------------------------
# Set working directory (uncomment and modify if needed)
# setwd("G:/li/02/06.sva/15.control_vs_treatment_DE")

# Cutoff thresholds
threshold_logFC   <- 0.585   # log2 fold-change threshold (~1.5-fold change)
threshold_adjP    <- 0.05    # Adjusted p-value (FDR) threshold
max_display_genes <- 100     # Maximum genes displayed per side in global heatmap
top_n_genes       <- 30      # Top N genes for selective heatmap
top_label_genes   <- 25      # Top up/down regulated genes labeled in volcano plot

# Input file
file_expr <- "batch_corrected_data.csv"

# Output directories
dir_results <- "result_csv"
dir_plots   <- "result_plots"

if (!dir.exists(dir_results)) dir.create(dir_results, recursive = TRUE)
if (!dir.exists(dir_plots)) dir.create(dir_plots, recursive = TRUE)


# ------------------------------------------------------------------------------
# 1. Package Dependencies
# ------------------------------------------------------------------------------
cat("[Step 1] Loading required packages...\n")
step1_start <- Sys.time()

required_packages <- c("limma", "ggplot2", "ggrepel", "ggpubr", 
                       "pheatmap", "RColorBrewer", "grid", "dplyr", "tibble", "scales")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

step1_end <- Sys.time()
cat(sprintf("[Step 1] Completed in %.2f seconds.\n\n", 
            as.numeric(difftime(step1_end, step1_start, units = "secs"))))


# ------------------------------------------------------------------------------
# 2. Data Loading & Preprocessing
# ------------------------------------------------------------------------------
cat("[Step 2] Reading and validating expression matrix...\n")
step2_start <- Sys.time()

if (!file.exists(file_expr)) {
  stop(paste("Error: Input expression file not found at", file_expr))
}

# Automatically detect delimiter (comma or tab)
first_line <- readLines(file_expr, n = 1)
delim <- ifelse(grepl(",", first_line), ",", "\t")

# Read raw matrix
expr_raw <- read.table(file_expr, header = TRUE, sep = delim, 
                       check.names = FALSE, stringsAsFactors = FALSE)
rownames(expr_raw) <- expr_raw[, 1]
expr_mat <- expr_raw[, -1, drop = FALSE]

# Convert matrix and ensure strictly numeric values
expr_mat <- as.matrix(expr_mat)
expr_mat <- apply(expr_mat, 2, as.numeric)
rownames(expr_mat) <- rownames(expr_raw)
colnames(expr_mat) <- colnames(expr_raw)[-1]

if (!is.numeric(expr_mat)) {
  stop("Error: Non-numeric columns detected in expression matrix.")
}

cat(sprintf("Expression Matrix Dimensions: %d Genes x %d Samples\n", 
            nrow(expr_mat), ncol(expr_mat)))

# Determine experimental groups based on sample name suffixes
sample_names <- colnames(expr_mat)
group_info <- ifelse(grepl("_con$", sample_names, ignore.case = TRUE), "Control",
              ifelse(grepl("_tra$", sample_names, ignore.case = TRUE), "Treatment", "Unknown"))

if (any(group_info == "Unknown")) {
  stop("Error: Unidentified group detected. Please check sample name suffixes (_con / _tra).")
}

num_ctrl  <- sum(group_info == "Control")
num_treat <- sum(group_info == "Treatment")
cat(sprintf("Group Distribution: Control = %d, Treatment = %d\n", num_ctrl, num_treat))

step2_end <- Sys.time()
cat(sprintf("[Step 2] Completed in %.2f seconds.\n\n", 
            as.numeric(difftime(step2_end, step2_start, units = "secs"))))


# ------------------------------------------------------------------------------
# 3. Differential Expression Analysis (LIMMA)
# ------------------------------------------------------------------------------
cat("[Step 3] Running LIMMA differential expression analysis...\n")
step3_start <- Sys.time()

group_factor <- factor(group_info, levels = c("Control", "Treatment"))
design_mat   <- model.matrix(~0 + group_factor)
colnames(design_mat) <- c("Control", "Treatment")

fit <- lmFit(expr_mat, design_mat)
contrast_mat <- makeContrasts(Treatment - Control, levels = design_mat)
fit2 <- contrasts.fit(fit, contrast_mat)
fit2 <- eBayes(fit2)

# Full DE result table
all_diff_results <- topTable(fit2, adjust.method = "fdr", number = Inf)
cat(sprintf("DE Analysis finished. Genes with FDR < 0.05: %d\n", 
            sum(all_diff_results$adj.P.Val < threshold_adjP, na.rm = TRUE)))

# Export all genes
write.csv(cbind(Gene = rownames(all_diff_results), all_diff_results),
          file = file.path(dir_results, "DE_results_all.csv"), 
          row.names = FALSE, quote = FALSE)

# Filter significant DEGs
significant_DEGs <- all_diff_results[with(all_diff_results, 
                                          abs(logFC) > threshold_logFC & adj.P.Val < threshold_adjP), ]

# Compute Standard Error (SE) from t-statistic: t = logFC / SE => SE = |logFC / t|
output_DEGs <- cbind(Gene = rownames(significant_DEGs), significant_DEGs)
se_values   <- ifelse(as.numeric(output_DEGs[, "t"]) != 0,
                      abs(as.numeric(output_DEGs[, "logFC"]) / as.numeric(output_DEGs[, "t"])),
                      NA)
output_DEGs$SE <- se_values

# Reorder columns
desired_cols  <- c("Gene", "logFC", "SE", "AveExpr", "t", "P.Value", "adj.P.Val", "B")
existing_cols <- intersect(desired_cols, colnames(output_DEGs))
output_DEGs   <- output_DEGs[, c(existing_cols, setdiff(colnames(output_DEGs), existing_cols))]

write.csv(output_DEGs, file = file.path(dir_results, "DE_significant_genes.csv"), 
          row.names = FALSE, quote = FALSE)

step3_end <- Sys.time()
cat(sprintf("[Step 3] Completed in %.2f seconds.\n\n", 
            as.numeric(difftime(step3_end, step3_start, units = "secs"))))


# ------------------------------------------------------------------------------
# 4. PCA Analysis
# ------------------------------------------------------------------------------
cat("[Step 4] Performing Principal Component Analysis (PCA)...\n")
step4_start <- Sys.time()

pca_res <- prcomp(t(expr_mat), scale. = TRUE)
pca_var <- pca_res$sdev^2
pca_var_perc <- round(100 * pca_var / sum(pca_var), 1)

pca_df <- data.frame(
  Sample = colnames(expr_mat),
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  Group = group_factor
)

pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  stat_ellipse(level = 0.95, linetype = "dashed", size = 0.8) +
  geom_point(size = 4, alpha = 0.85, shape = 16) +
  geom_text_repel(aes(label = Sample), size = 3.5, fontface = "bold", max.overlaps = 15) +
  scale_color_manual(values = c("Control" = "#0072B2", "Treatment" = "#E69F00")) +
  labs(
    title = "Principal Component Analysis (PCA)",
    x = paste0("PC1 (", pca_var_perc[1], "%)"),
    y = paste0("PC2 (", pca_var_perc[2], "%)"),
    color = ""
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16, color = "#333333"),
    axis.title = element_text(face = "bold", size = 14, color = "#333333"),
    legend.position = "top",
    legend.text = element_text(size = 12, face = "bold"),
    panel.grid.major = element_line(color = "#EEEEEE", linetype = "dotted")
  )

ggsave(file.path(dir_plots, "DE_PCA.pdf"), pca_plot, width = 7, height = 7, dpi = 300)

step4_end <- Sys.time()
cat(sprintf("[Step 4] Completed in %.2f seconds.\n\n", 
            as.numeric(difftime(step4_end, step4_start, units = "secs"))))


# ------------------------------------------------------------------------------
# 5. Volcano Plots
# ------------------------------------------------------------------------------
cat("[Step 5] Generating Volcano plots...\n")
step5_start <- Sys.time()

de_volcano_data <- all_diff_results
de_volcano_data$Gene <- rownames(de_volcano_data)

# Assign regulation status
de_volcano_data$Significance <- "Not Significant"
de_volcano_data$Significance[de_volcano_data$logFC > threshold_logFC & 
                             de_volcano_data$adj.P.Val < threshold_adjP] <- "Up-regulated"
de_volcano_data$Significance[de_volcano_data$logFC < -threshold_logFC & 
                             de_volcano_data$adj.P.Val < threshold_adjP] <- "Down-regulated"

de_volcano_data$Significance <- factor(de_volcano_data$Significance, 
                                      levels = c("Down-regulated", "Not Significant", "Up-regulated"))

# Identify Top N up/down regulated genes for labeling
sig_subset <- subset(de_volcano_data, Significance != "Not Significant")
top_up_genes <- sig_subset[order(-sig_subset$logFC), "Gene"][1:min(top_label_genes, sum(sig_subset$Significance == "Up-regulated"))]
top_down_genes <- sig_subset[order(sig_subset$logFC), "Gene"][1:min(top_label_genes, sum(sig_subset$Significance == "Down-regulated"))]
label_targets <- na.omit(unique(c(top_up_genes, top_down_genes)))

de_volcano_data$Label <- ifelse(de_volcano_data$Gene %in% label_targets, de_volcano_data$Gene, "")

# Volcano plot with labels
volcano_labeled <- ggplot(de_volcano_data, aes(x = logFC, y = -log10(adj.P.Val), color = Significance)) +
  geom_point(alpha = 0.75, size = 2) +
  geom_text_repel(aes(label = Label), size = 3, max.overlaps = 50,
                  box.padding = 0.3, point.padding = 0.2,
                  segment.color = "grey50", show.legend = FALSE) +
  scale_color_manual(values = c("Down-regulated" = "#1E90FF", 
                                "Not Significant" = "#808080", 
                                "Up-regulated"    = "#FF4500")) +
  geom_vline(xintercept = c(-threshold_logFC, threshold_logFC), linetype = "dashed", color = "black", linewidth = 0.4) +
  geom_hline(yintercept = -log10(threshold_adjP), linetype = "dashed", color = "black", linewidth = 0.4) +
  labs(
    title = paste0("Volcano Plot with Top ", top_label_genes, " Genes Labeled"),
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, color = "#2F4F4F"),
    axis.title = element_text(face = "bold", color = "#2F4F4F"),
    panel.grid.major = element_line(color = "#D3D3D3", linetype = "dotted"),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(dir_plots, "DE_volcano_with_labels.pdf"), volcano_labeled, width = 8, height = 8, dpi = 300)

step5_end <- Sys.time()
cat(sprintf("[Step 5] Completed in %.2f seconds.\n\n", 
            as.numeric(difftime(step5_end, step5_start, units = "secs"))))


# ------------------------------------------------------------------------------
# 6. Gene Ranking Dotplot
# ------------------------------------------------------------------------------
cat("[Step 6] Generating Gene Ranking Dotplot...\n")
step6_start <- Sys.time()

ranking_data <- all_diff_results[order(all_diff_results$logFC, decreasing = TRUE), ]

dotplot <- ggplot(ranking_data, aes(x = seq_along(logFC), y = logFC)) +
  geom_point(aes(color = adj.P.Val, size = abs(logFC)), alpha = 0.8) +
  scale_color_gradientn(
    colors = rev(brewer.pal(9, "RdYlBu")),
    values = scales::rescale(c(0, 0.25, 0.5, 0.75, 1))
  ) +
  scale_size_continuous(range = c(2, 6)) +
  labs(
    title = "Gene Ranking Dotplot",
    x = "Ranking of Differentially Expressed Genes",
    y = "Log2 Fold Change",
    color = "Adjusted P-value",
    size = "|Log2 FC|"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", color = "#2F4F4F", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold", color = "#2F4F4F"),
    legend.position = "right",
    panel.grid.major = element_line(color = "#D3D3D3", linetype = "dotted"),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(dir_plots, "DE_gene_ranking_dotplot.pdf"), dotplot, width = 9, height = 7, dpi = 300)

step6_end <- Sys.time()
cat(sprintf("[Step 6] Completed in %.2f seconds.\n\n", 
            as.numeric(difftime(step6_end, step6_start, units = "secs"))))


# ------------------------------------------------------------------------------
# 7. Heatmaps (Global & Top 30)
# ------------------------------------------------------------------------------
cat("[Step 7] Generating Heatmaps...\n")
step7_start <- Sys.time()

# Sample annotations and group colors
sample_annotation <- data.frame(Group = group_factor)
rownames(sample_annotation) <- colnames(expr_mat)

annotation_colors <- list(
  Group = c("Control" = "#66C2A5", "Treatment" = "#FC8D62")
)

sample_summary_text <- paste("Control:", num_ctrl, "| Treatment:", num_treat)
heat_palette <- colorRampPalette(rev(brewer.pal(11, "RdYlBu")))(255)

# --- 7.1 Global Selected DEG Heatmap ---
ordered_sig_genes <- rownames(significant_DEGs[order(significant_DEGs$logFC), ])
total_sig_count   <- length(ordered_sig_genes)

if (total_sig_count > (max_display_genes * 2)) {
  selected_genes <- ordered_sig_genes[c(1:max_display_genes, 
                                        (total_sig_count - max_display_genes + 1):total_sig_count)]
} else {
  selected_genes <- ordered_sig_genes
}

heatmap_global_expr <- expr_mat[selected_genes, , drop = FALSE]

global_heatmap <- pheatmap(
  mat               = heatmap_global_expr,
  annotation_col    = sample_annotation,
  annotation_colors = annotation_colors,
  color             = heat_palette,
  cluster_cols      = FALSE,
  show_colnames     = FALSE,
  scale             = "row",
  fontsize          = 12,
  fontsize_row      = 6,
  border_color      = NA,
  main              = "Differential Expression Heatmap (Global)",
  silent            = TRUE
)

pdf(file = file.path(dir_plots, "DE_heatmap_global.pdf"), height = 8, width = 10)
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 2, heights = unit(c(0.93, 0.07), "npc"))))
pushViewport(viewport(layout.pos.row = 1))
grid.draw(global_heatmap$gtable)
popViewport()
pushViewport(viewport(layout.pos.row = 2))
grid.text(label = sample_summary_text, x = 0.5, y = 0.5,
          gp = gpar(fontsize = 12, fontface = "bold", col = "#333333"))
popViewport()
popViewport()
dev.off()


# --- 7.2 Top 30 DEGs Heatmap ---
top30_genes <- all_diff_results %>%
  rownames_to_column("Gene") %>%
  filter(!is.na(adj.P.Val), !is.na(logFC)) %>%
  arrange(adj.P.Val, desc(abs(logFC))) %>%
  distinct(Gene, .keep_all = TRUE) %>%
  slice_head(n = top_n_genes) %>%
  pull(Gene)

mat_top30 <- expr_mat[intersect(rownames(expr_mat), top30_genes), , drop = FALSE]

# Impute missing values with row means if necessary
if (anyNA(mat_top30)) {
  row_means <- rowMeans(mat_top30, na.rm = TRUE)
  na_idx <- which(is.na(mat_top30), arr.ind = TRUE)
  mat_top30[na_idx] <- row_means[na_idx[, 1]]
}

top30_heatmap <- pheatmap(
  mat               = mat_top30,
  annotation_col    = sample_annotation,
  annotation_colors = annotation_colors,
  color             = heat_palette,
  cluster_cols      = FALSE,
  show_colnames     = FALSE,
  scale             = "row",
  fontsize          = 12,
  fontsize_row      = 8,
  border_color      = NA,
  main              = paste0("Top ", top_n_genes, " DEGs (by FDR & |logFC|)"),
  silent            = TRUE
)

pdf(file = file.path(dir_plots, "DE_heatmap_top30.pdf"), height = 8, width = 10)
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 2, heights = unit(c(0.93, 0.07), "npc"))))
pushViewport(viewport(layout.pos.row = 1))
grid.draw(top30_heatmap$gtable)
popViewport()
pushViewport(viewport(layout.pos.row = 2))
grid.text(label = sample_summary_text, x = 0.5, y = 0.5,
          gp = gpar(fontsize = 12, fontface = "bold", col = "#333333"))
popViewport()
popViewport()
dev.off()

step7_end <- Sys.time()
cat(sprintf("[Step 7] Completed in %.2f seconds.\n\n", 
            as.numeric(difftime(step7_end, step7_start, units = "secs"))))

# ==============================================================================
# Pipeline Finished Successfully
# ==============================================================================
cat("All steps executed successfully!\n")
cat("Results saved in: '", dir_results, "' and '", dir_plots, "'\n", sep = "")