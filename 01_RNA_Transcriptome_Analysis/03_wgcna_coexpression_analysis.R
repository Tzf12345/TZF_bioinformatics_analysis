# ==============================================================================
# Script: Weighted Gene Co-expression Network Analysis (WGCNA) Pipeline
# Description: Step-by-step pipeline for soft-thresholding, module detection, 
#              trait correlation, intramodular hub analysis, and visualization.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Parameters & Dependencies
# ------------------------------------------------------------------------------
set.seed(1234)

# Threshold settings
sd_filter_cutoff   <- 0.5     # Standard deviation threshold for gene pre-filtering
min_module_size    <- 50      # Minimum gene count per dynamic module
merge_cut_height   <- 0.25    # Tree cut height for merging similar modules (correlation >= 0.75)
sample_cut_height  <- 20000   # Cutoff height for outlier sample removal (adjust if needed)
target_trait       <- "Disease"

# Input file & directories
exp_file_path <- "batch_corrected_data.csv"
dir_out_tables <- file.path("WGCNA_Results", "Tables")
dir_out_plots  <- file.path("WGCNA_Results", "Plots")

if (!dir.exists(dir_out_tables)) dir.create(dir_out_tables, recursive = TRUE)
if (!dir.exists(dir_out_plots)) dir.create(dir_out_plots, recursive = TRUE)

# Load required packages
required_packages <- c("WGCNA", "limma", "reshape2", "pheatmap", 
                       "ggplot2", "grid", "RColorBrewer")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# Allow multi-threading in WGCNA
enableWGCNAThreads()


# ------------------------------------------------------------------------------
# 1. Data Ingestion & Preprocessing
# ------------------------------------------------------------------------------
cat("[Step 1] Loading and preprocessing expression matrix...\n")

if (!file.exists(exp_file_path)) {
  stop(paste("Error: Input expression file not found at", exp_file_path))
}

# Automatically detect delimiter
first_line <- readLines(exp_file_path, n = 1)
delim <- ifelse(grepl(",", first_line), ",", "\t")

raw_data <- read.table(exp_file_path, sep = delim, header = TRUE, 
                       check.names = FALSE, stringsAsFactors = FALSE)
rownames(raw_data) <- raw_data[, 1]
expr_data <- raw_data[, -1]

# Convert to numeric matrix
numeric_matrix <- as.matrix(expr_data)
mode(numeric_matrix) <- "numeric"
dimnames(numeric_matrix) <- list(rownames(expr_data), colnames(expr_data))

# Between-array normalization
normalized_matrix <- normalizeBetweenArrays(numeric_matrix)

# Low-variance gene filtration
gene_sds <- apply(normalized_matrix, 1, sd, na.rm = TRUE)
filtered_matrix <- normalized_matrix[gene_sds > sd_filter_cutoff, ]
cat(sprintf("Retained %d genes after standard deviation filtering (SD > %.2f).\n", 
            nrow(filtered_matrix), sd_filter_cutoff))

# Identify sample groups by suffix
sample_ids <- colnames(filtered_matrix)
group_tags <- ifelse(grepl("_con$", sample_ids, ignore.case = TRUE), "Control",
              ifelse(grepl("_tra$", sample_ids, ignore.case = TRUE), "Treatment", "Unknown"))

if (any(group_tags == "Unknown")) {
  stop("Error: Unidentified sample groups detected. Please verify '_con' and '_tra' suffixes.")
}

num_control   <- sum(group_tags == "Control")
num_treatment <- sum(group_tags == "Treatment")

data_control   <- filtered_matrix[, group_tags == "Control", drop = FALSE]
data_treatment <- filtered_matrix[, group_tags == "Treatment", drop = FALSE]
combined_expr  <- cbind(data_control, data_treatment)

# Transpose matrix for WGCNA (Rows: Samples, Columns: Genes)
expr_matrix <- t(combined_expr)


# ------------------------------------------------------------------------------
# 2. Quality Control & Outlier Detection
# ------------------------------------------------------------------------------
cat("[Step 2] Checking data quality and clustering samples...\n")

qc_check <- goodSamplesGenes(expr_matrix, verbose = 3)
if (!qc_check$allOK) {
  if (sum(!qc_check$goodGenes) > 0) {
    cat("Removed low-quality genes:", paste(colnames(expr_matrix)[!qc_check$goodGenes], collapse = ", "), "\n")
  }
  if (sum(!qc_check$goodSamples) > 0) {
    cat("Removed low-quality samples:", paste(rownames(expr_matrix)[!qc_check$goodSamples], collapse = ", "), "\n")
  }
  expr_matrix <- expr_matrix[qc_check$goodSamples, qc_check$goodGenes]
}

# Hierarchical clustering for outlier detection
sample_tree <- hclust(dist(expr_matrix), method = "average")
pdf(file.path(dir_out_plots, "01_Sample_Clustering_Outlier_Detection.pdf"), width = 12, height = 8)
par(cex = 0.8, mar = c(0, 4, 2, 0))
plot(sample_tree, main = "Sample Clustering for Outlier Detection", sub = "", xlab = "", 
     cex.lab = 1.5, cex.axis = 1.2, cex.main = 1.8)
abline(h = sample_cut_height, col = "red", lwd = 2, lty = 2)
dev.off()

# Static cut for outlier filtering
sample_clusters <- cutreeStatic(sample_tree, cutHeight = sample_cut_height, minSize = 10)
if (length(unique(sample_clusters)) > 1) {
  expr_matrix <- expr_matrix[sample_clusters == 1, ]
  cat("Outlier samples filtered based on static cut.\n")
} else {
  cat("No significant outliers detected. Retaining all samples.\n")
}

# Construct clinical trait matrix
clinical_traits <- data.frame(
  Normal  = ifelse(grepl("_con$", rownames(expr_matrix), ignore.case = TRUE), 1, 0),
  Disease = ifelse(grepl("_tra$", rownames(expr_matrix), ignore.case = TRUE), 1, 0),
  row.names = rownames(expr_matrix)
)

trait_colors <- numbers2colors(clinical_traits, signed = FALSE)
sample_tree_clean <- hclust(dist(expr_matrix), method = "average")

pdf(file.path(dir_out_plots, "02_Sample_Dendrogram_Trait_Heatmap.pdf"), width = 12, height = 10)
plotDendroAndColors(sample_tree_clean, trait_colors,
                    groupLabels = names(clinical_traits),
                    main = "Sample Dendrogram and Trait Heatmap", dendroLabels = FALSE)
dev.off()


# ------------------------------------------------------------------------------
# 3. Soft-Thresholding & Network Construction
# ------------------------------------------------------------------------------
cat("[Step 3] Evaluating soft-threshold power and calculating TOM...\n")
closeAllConnections()

powers <- 1:20
sft <- pickSoftThreshold(expr_matrix, powerVector = powers, verbose = 5)

if (is.null(sft$powerEstimate) || is.na(sft$powerEstimate)) {
  warning("Automatic power estimate not reached R^2 threshold. Defaulting power to 6.")
  optimal_power <- 6
} else {
  optimal_power <- sft$powerEstimate
}
cat(sprintf("Selected optimal soft-thresholding power: %d\n", optimal_power))

# Plot scale-free topology fit and mean connectivity
pdf(file.path(dir_out_plots, "03_Scale_Independence_and_Mean_Connectivity.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit (signed R^2)",
     type = "n", main = "Scale Independence Analysis")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = 0.9, col = "blue")
abline(h = 0.85, col = "red", lwd = 1.5, lty = 2)

plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity", type = "n",
     main = "Mean Connectivity Analysis")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, cex = 0.9, col = "blue")
dev.off()

# Calculate adjacency and Topological Overlap Matrix (TOM)
adjacency_mat <- adjacency(expr_matrix, power = optimal_power)
tom_matrix    <- TOMsimilarity(adjacency_mat)
diss_tom      <- 1 - tom_matrix


# ------------------------------------------------------------------------------
# 4. Module Identification & Merging
# ------------------------------------------------------------------------------
cat("[Step 4] Detecting co-expression modules and merging close clusters...\n")

gene_tree <- hclust(as.dist(diss_tom), method = "average")

pdf(file.path(dir_out_plots, "04_Gene_Clustering_TOM.pdf"), width = 12, height = 8)
plot(gene_tree, xlab = "", sub = "", main = "Gene Clustering Based on TOM Dissimilarity", 
     labels = FALSE, hang = 0.04)
dev.off()

# Dynamic tree cut
dynamic_mods <- cutreeDynamic(dendro = gene_tree, distM = diss_tom,
                              deepSplit = 2, pamRespectsDendro = FALSE,
                              minClusterSize = min_module_size)
initial_colors <- labels2colors(dynamic_mods)

# Module Eigengenes & Merging
me_list   <- moduleEigengenes(expr_matrix, colors = initial_colors)
me_mat    <- me_list$eigengenes
me_diss   <- 1 - cor(me_mat, use = "p")
me_tree   <- hclust(as.dist(me_diss), method = "average")

pdf(file.path(dir_out_plots, "05_Clustering_of_Module_Eigengenes.pdf"), width = 8, height = 6)
plot(me_tree, main = "Clustering of Module Eigengenes", xlab = "", sub = "")
abline(h = merge_cut_height, col = "red", lwd = 2, lty = 2)
dev.off()

merge_res <- mergeCloseModules(expr_matrix, initial_colors, cutHeight = merge_cut_height, verbose = 3)
merged_colors     <- merge_res$colors
merged_eigengenes <- merge_res$newMEs

# Compare modules pre- and post-merging
pdf(file.path(dir_out_plots, "06_Module_Pre_Post_Merge_Comparison.pdf"), width = 10, height = 6)
plotDendroAndColors(gene_tree, cbind(initial_colors, merged_colors),
                    c("Dynamic Tree Cut", "Merged Dynamics"), dendroLabels = FALSE, 
                    hang = 0.03, addGuide = TRUE, guideHang = 0.05, 
                    main = "Gene Dendrogram and Module Colors")
dev.off()

# Final module definitions
final_colors     <- merged_colors
final_eigengenes <- merged_eigengenes
gene_names       <- colnames(expr_matrix)


# ------------------------------------------------------------------------------
# 5. Module-Trait Relationship Analysis
# ------------------------------------------------------------------------------
cat("[Step 5] Analyzing module-trait relationships...\n")

module_trait_cor  <- cor(final_eigengenes, clinical_traits, use = "p")
module_trait_pval <- corPvalueStudent(module_trait_cor, nrow(expr_matrix))

# Heatmap Visualization using ggplot2
df_cor  <- melt(module_trait_cor)
df_pval <- melt(module_trait_pval)
df_module_trait <- merge(df_cor, df_pval, by = c("Var1", "Var2"))
colnames(df_module_trait) <- c("Module", "Trait", "Correlation", "Pvalue")

p_module_trait <- ggplot(df_module_trait, aes(x = Trait, y = Module, fill = Correlation)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#313695", mid = "#FFFFBF", high = "#A50026", 
                       midpoint = 0, limit = c(-1, 1), name = "Pearson\nCorrelation") +
  geom_text(aes(label = sprintf("%.2f\n(%.1e)", Correlation, Pvalue)), size = 3.5) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    plot.title  = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  ggtitle("Module-Trait Correlation Heatmap")

ggsave(file.path(dir_out_plots, "07_Module_Trait_Correlation_Heatmap.pdf"), 
       p_module_trait, width = 7, height = 6, dpi = 300)


# ------------------------------------------------------------------------------
# 6. Intramodular Analysis (MM & GS)
# ------------------------------------------------------------------------------
cat("[Step 6] Calculating Module Membership (MM) and Gene Significance (GS)...\n")

# Module Membership (MM)
gene_mm      <- as.data.frame(cor(expr_matrix, final_eigengenes, use = "p"))
gene_mm_pval <- as.data.frame(corPvalueStudent(as.matrix(gene_mm), nrow(expr_matrix)))

# Gene Significance (GS)
gene_gs      <- as.data.frame(cor(expr_matrix, clinical_traits, use = "p"))
gene_gs_pval <- as.data.frame(corPvalueStudent(as.matrix(gene_gs), nrow(expr_matrix)))

# Comprehensive Annotation Table
gene_info <- data.frame(Gene = gene_names, Module = final_colors, stringsAsFactors = FALSE)

for (mod in colnames(final_eigengenes)) {
  gene_info[, paste0("MM_", mod)]   <- gene_mm[, mod]
  gene_info[, paste0("p.MM_", mod)] <- gene_mm_pval[, mod]
}
for (trait in colnames(clinical_traits)) {
  gene_info[, paste0("GS_", trait)]   <- gene_gs[, trait]
  gene_info[, paste0("p.GS_", trait)] <- gene_gs_pval[, trait]
}

gene_info <- gene_info[order(gene_info$Module), ]
write.table(gene_info, file = file.path(dir_out_tables, "WGCNA_Gene_Info_All_Modules.txt"), 
            sep = "\t", row.names = FALSE, quote = FALSE)

# Export individual gene lists per module
unique_modules <- unique(final_colors)
for (mod in unique_modules) {
  mod_genes <- gene_names[final_colors == mod]
  write.table(mod_genes, file = file.path(dir_out_tables, paste0("ModuleGenes_", mod, ".txt")), 
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}

# Module size summary
module_counts <- as.data.frame(table(final_colors))
colnames(module_counts) <- c("Module", "GeneCount")

p_mod_size <- ggplot(module_counts, aes(x = Module, y = GeneCount, fill = Module)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
  theme_minimal(base_size = 12) +
  ggtitle("Gene Counts per Co-expression Module") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")

ggsave(file.path(dir_out_plots, "08_Module_Gene_Counts.pdf"), p_mod_size, width = 8, height = 5, dpi = 300)


# ------------------------------------------------------------------------------
# 7. Scatter Plots: MM vs. GS per Module
# ------------------------------------------------------------------------------
cat("[Step 7] Generating MM vs GS correlation scatter plots...\n")

for (mod in unique_modules) {
  mod_mask  <- (final_colors == mod)
  mm_column <- paste0("ME", mod)
  
  if (!(mm_column %in% colnames(gene_mm))) next
  
  mm_vals <- as.numeric(gene_mm[mod_mask, mm_column])
  gs_vals <- as.numeric(gene_gs[mod_mask, target_trait])
  
  valid_idx <- which(!is.na(mm_vals) & !is.na(gs_vals))
  if (length(valid_idx) >= 3) {
    cor_test <- cor.test(mm_vals[valid_idx], gs_vals[valid_idx])
    
    pdf(file.path(dir_out_plots, paste0("09_MM_vs_GS_", mod, ".pdf")), width = 6, height = 6)
    plot(mm_vals, gs_vals,
         xlab = paste("Module Membership in", mod, "module"),
         ylab = paste("Gene Significance for", target_trait),
         main = paste0("Module: ", mod, "\ncor = ", signif(cor_test$estimate, 3),
                       ", p = ", format(cor_test$p.value, scientific = TRUE, digits = 2)),
         pch = 21, bg = adjustcolor(mod, alpha.f = 0.6), col = "black", cex = 1.3)
    abline(lm(gs_vals ~ mm_vals), col = "red", lwd = 2, lty = 2)
    abline(v = 0.8, h = 0.2, col = "grey40", lty = 3)
    dev.off()
  }
}


# ------------------------------------------------------------------------------
# 8. Module Eigengene & Expression Profiling
# ------------------------------------------------------------------------------
cat("[Step 8] Generating module heatmap and eigengene expression profiles...\n")

palette_mapping <- c(
  "brown" = "#A0522D", "blue" = "#1E90FF", "yellow" = "#FFD700", "turquoise" = "#20B2AA",
  "grey" = "#BEBEBE", "black" = "#000000", "magenta" = "#FF00FF", "green" = "#228B22",
  "red" = "#E64B35", "pink" = "#FFB6C1", "purple" = "#6A5ACD", "salmon" = "#FA8072",
  "orange" = "#FFA500", "cyan" = "#00CED1"
)

for (target_mod in unique_modules) {
  mod_genes <- colnames(expr_matrix)[final_colors == target_mod]
  me_col_name <- paste0("ME", target_mod)
  
  if (length(mod_genes) < 3 || !(me_col_name %in% colnames(final_eigengenes))) next
  
  mod_col_hex <- ifelse(target_mod %in% names(palette_mapping), palette_mapping[target_mod], "#555555")
  sample_seq  <- rownames(expr_matrix)
  
  mod_expr_sub <- expr_matrix[sample_seq, mod_genes, drop = FALSE]
  eigengene_vec <- final_eigengenes[sample_seq, me_col_name, drop = TRUE]
  
  bar_df <- data.frame(
    Sample = factor(sample_seq, levels = sample_seq),
    Eigengene = eigengene_vec
  )
  
  # Expression Heatmap Grob
  heatmap_grob <- grid.grabExpr({
    pheatmap(
      t(mod_expr_sub),
      cluster_cols = FALSE,
      cluster_rows = TRUE,
      show_rownames = FALSE,
      show_colnames = FALSE,
      scale = "row",
      color = colorRampPalette(c("#313695", "#FFFFBF", "#A50026"))(100),
      border_color = NA,
      legend = FALSE
    )
  })
  
  # Eigengene Barplot
  p_bar <- ggplot(bar_df, aes(x = Sample, y = Eigengene)) +
    geom_bar(stat = "identity", width = 0.85, fill = mod_col_hex) +
    labs(y = "Eigengene Expression", x = "Samples") +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      axis.title = element_text(face = "bold")
    )
  
  # Export composite PDF
  out_pdf_name <- file.path(dir_out_plots, paste0("10_Module_", target_mod, "_Profile.pdf"))
  pdf(out_pdf_name, width = 9, height = 7)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(0.60, 0.40), "npc"))))
  
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.draw(heatmap_grob)
  grid.text(paste("Module:", target_mod), x = 0.5, y = unit(0.97, "npc"), 
            gp = gpar(fontface = "bold", fontsize = 16, col = mod_col_hex))
  popViewport()
  
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(p_bar, newpage = FALSE)
  popViewport()
  
  dev.off()
}

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nWGCNA Pipeline finished successfully!\n")
cat("Results saved in:\n")
cat(sprintf("  - Output Tables: %s\n", dir_out_tables))
cat(sprintf("  - Output Plots:  %s\n", dir_out_plots))