# ==============================================================================
# Script: Gene Set Intersection Analysis (Venn & UpSet Plot Pipeline)
# Description: Automated extraction of shared/overlapping genes across DEG, 
#              WGCNA modules, and custom target gene sets, followed by 
#              Venn diagrams, ComplexUpset visualizations, and export tables.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Settings & Dependencies
# ------------------------------------------------------------------------------
# Set working directory (uncomment and modify if needed)
# setwd("path/to/intersection_analysis")

# Output directory structure
dir_output_tables <- file.path("Intersection_Results", "Tables")
dir_output_plots  <- file.path("Intersection_Results", "Plots")

if (!dir.exists(dir_output_tables)) dir.create(dir_output_tables, recursive = TRUE)
if (!dir.exists(dir_output_plots))  dir.create(dir_output_plots, recursive = TRUE)

# Required libraries
required_packages <- c("ggvenn", "RColorBrewer", "viridis", "ComplexUpset", "ggplot2")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}


# ------------------------------------------------------------------------------
# 1. Ingest Gene Lists from TXT Files
# ------------------------------------------------------------------------------
cat("[Step 1] Loading gene list files...\n")

# Retrieve all .txt files in the working directory
txt_files <- list.files(pattern = "\\.txt$", full.names = TRUE)

if (length(txt_files) == 0) {
  stop("Error: No .txt files found in the specified directory.")
}

gene_list <- list()

for (file in txt_files) {
  file_name <- tools::file_path_sans_ext(basename(file))
  
  # Read gene symbols (first column)
  raw_genes <- read.table(file, header = FALSE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  unique_genes <- unique(na.omit(as.character(raw_genes[, 1])))
  
  gene_list[[file_name]] <- unique_genes
  cat(sprintf("  - %s: %d unique genes loaded.\n", file_name, length(unique_genes)))
}


# ------------------------------------------------------------------------------
# 2. Venn Diagram Visualization (for <= 4-5 Sets)
# ------------------------------------------------------------------------------
cat("[Step 2] Generating Venn diagram...\n")

num_sets <- length(gene_list)
palette_colors <- viridis(num_sets)

if (num_sets <= 4) {
  venn_plot <- ggvenn(
    gene_list,
    show_percentage = TRUE,
    stroke_color = "white",
    stroke_size = 1.2,
    fill_color = palette_colors,
    set_name_color = "#333333",
    set_name_size = 5.5,
    text_size = 4.5,
    text_color = "black"
  )
  
  venn_pdf_path <- file.path(dir_output_plots, "01_Gene_Intersection_Venn.pdf")
  pdf(file = venn_pdf_path, width = 8, height = 8)
  print(venn_plot)
  dev.off()
  cat(sprintf("Venn diagram saved to: %s\n", venn_pdf_path))
} else {
  cat("Note: More than 4 sets detected. Skipping 2D Venn diagram (recommended to use UpSet plot below).\n")
}


# ------------------------------------------------------------------------------
# 3. Global & Pairwise Intersection Identification
# ------------------------------------------------------------------------------
cat("[Step 3] Calculating global and pairwise overlapping genes...\n")

# Global intersection across ALL sets
global_intersect_genes <- Reduce(intersect, gene_list)
cat(sprintf("Global intersection count across all sets: %d genes.\n", length(global_intersect_genes)))

global_intersect_df <- data.frame(
  Gene = global_intersect_genes, 
  stringsAsFactors = FALSE
)

write.csv(
  global_intersect_df,
  file = file.path(dir_output_tables, "Global_Intersection_Genes.csv"),
  row.names = FALSE,
  quote = FALSE
)

# Pairwise intersections
pairwise_df <- data.frame(
  Set1 = character(),
  Set2 = character(),
  Overlap_Count = integer(),
  Shared_Genes = character(),
  stringsAsFactors = FALSE
)

set_names <- names(gene_list)
if (length(set_names) >= 2) {
  for (i in 1:(length(set_names) - 1)) {
    for (j in (i + 1):length(set_names)) {
      set1 <- set_names[i]
      set2 <- set_names[j]
      
      common_genes <- intersect(gene_list[[set1]], gene_list[[set2]])
      
      pairwise_df <- rbind(
        pairwise_df,
        data.frame(
          Set1 = set1,
          Set2 = set2,
          Overlap_Count = length(common_genes),
          Shared_Genes = paste(common_genes, collapse = "; "),
          stringsAsFactors = FALSE
        )
      )
    }
  }
}

write.csv(
  pairwise_df,
  file = file.path(dir_output_tables, "Pairwise_Intersection_Summary.csv"),
  row.names = FALSE,
  quote = FALSE
)


# ------------------------------------------------------------------------------
# 4. ComplexUpset Visualization
# ------------------------------------------------------------------------------
cat("[Step 4] Generating ComplexUpset plot...\n")

all_unique_genes <- unique(unlist(gene_list))
membership_df    <- data.frame(Gene = all_unique_genes, stringsAsFactors = FALSE)

# Build binary 0/1 incidence matrix
for (set_name in set_names) {
  membership_df[[set_name]] <- as.integer(membership_df$Gene %in% gene_list[[set_name]])
}

# Construct ComplexUpset plot
upset_fig <- ComplexUpset::upset(
  membership_df,
  intersect = set_names,
  name = "Gene",
  sort_intersections_by = "degree",
  min_size = 1,
  width_ratio = 0.25,
  base_annotations = list(
    "Intersection Size" = ComplexUpset::intersection_size(
      text = element_text(size = 10, face = "bold")
    )
  ),
  themes = list(
    default = theme_minimal(base_size = 12) +
      theme(
        axis.title = element_text(face = "bold"),
        panel.grid.major = element_line(color = "#EEEEEE", linetype = "dotted")
      )
  )
)

upset_pdf_path <- file.path(dir_output_plots, "02_Gene_Intersection_ComplexUpset.pdf")
ggsave(
  filename = upset_pdf_path,
  plot = upset_fig,
  width = 9,
  height = 6,
  dpi = 300
)

cat(sprintf("ComplexUpset plot saved to: %s\n", upset_pdf_path))

# ==============================================================================
# Pipeline Completed Successfully
# ==============================================================================
cat("\nIntersection Pipeline executed successfully!\n")
cat(sprintf("  - Tables saved in: %s\n", dir_output_tables))
cat(sprintf("  - Plots saved in:  %s\n", dir_output_plots))