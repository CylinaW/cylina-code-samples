library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(ggpubr)
library(tidyr)

# ----------------------------
# 1. Load and Process AD Data
# ----------------------------

# Load AD dataset
ad_data <- Read10X(data.dir = "/Users/cylina/Desktop/GSM4775561_AD1_scRNA-seq(GSE157827)")
ad_seurat <- CreateSeuratObject(
  counts = ad_data,
  project = "AD",
  min.cells = 3,
  min.features = 200
)

# Add AD condition metadata
ad_seurat$condition <- "AD"

# ------------------------------
# 2. Load and Process Control Data
# ------------------------------

# Load Control dataset
control_data <- Read10X(data.dir = "/Users/cylina/Desktop/AD_Control(GSE157827)_NC3")
control_seurat <- CreateSeuratObject(
  counts = control_data,
  project = "Control",
  min.cells = 3,
  min.features = 200
)

# Add Control condition metadata
control_seurat$condition <- "Control"

# ------------------------------
# 3. Merge and Preprocess Data
# ------------------------------

# Merge datasets first
combined_seurat <- merge(ad_seurat, control_seurat) |>
  NormalizeData() |>
  FindVariableFeatures() |> 
  ScaleData() |>
  RunPCA(npcs = 30) |>
  IntegrateLayers(
    method = HarmonyIntegration,
    orig.reduction = "pca",
    group.by = "origin"
  ) |>
  JoinLayers()  # Critical addition to merge layers

# Add combined metadata
combined_seurat$origin <- ifelse(grepl("^AD_", colnames(combined_seurat)), "AD", "Control")

# ------------------------------
# 4. Memory-efficient Cell Type Filtering
# ------------------------------

cell_type_markers <- list(
  Astrocytes = c("AQP4", "GFAP", "SLC1A3"),
  OPCs = c("PDGFRA", "VCAN", "CSPG4"),
  Microglia = c("P2RY12", "TREM2", "CX3CR1"),
  Serotonergic_Neurons = c("SLC6A4", "TPH2", "FEV"),
  Glutamatergic = c("SLC17A6", "SLC17A7"),
  Excitatory_Neurons = c("SLC17A7", "CAMK2A"),
  Inhibitory_Neurons = c("GAD1", "GAD2", "SLC32A1")
)

identify_cells_by_markers <- function(seurat_obj, markers, expr_threshold = 0.3) {
  valid_markers <- intersect(markers, rownames(seurat_obj))
  if(length(valid_markers) == 0) return(character(0))
  
  # Access integrated data PROPERLY
  expr_data <- LayerData(seurat_obj, assay = "RNA", layer = "data")[valid_markers, ]
  
  # Return cells meeting threshold
  colnames(expr_data)[Matrix::colSums(expr_data > expr_threshold) >= 1]
}

# Find cells to remove using normalized data
cells_to_remove <- unlist(lapply(c("Astrocytes", "OPCs", "Microglia"), function(ct) {
  identify_cells_by_markers(combined_seurat, cell_type_markers[[ct]])
}))
filtered_seurat <- subset(combined_seurat, cells = setdiff(colnames(combined_seurat), cells_to_remove))

# Create filtered dataset
filtered_seurat <- subset(combined_seurat, cells = setdiff(colnames(combined_seurat), cells_to_remove))

# ------------------------------
# 5. Visualization System
# ------------------------------
generate_comparative_violins <- function(seurat_obj, genes, cell_type = NULL, 
                                         point.size = 0.8) {
  # Subset by cell type if specified
  if(!is.null(cell_type)) {
    ct_cells <- identify_cells_by_markers(seurat_obj, cell_type_markers[[cell_type]])
    seurat_obj <- subset(seurat_obj, cells = ct_cells)
  }
  
  # Create plot data with gene-condition grouping
  plot_data <- FetchData(seurat_obj, vars = c(genes, "condition"), layer = "data") |>
    pivot_longer(cols = -condition, names_to = "gene", values_to = "expression") |>
    mutate(
      gene = factor(gene, levels = genes),
      group = interaction(gene, condition, sep = "|")
    )
  
  # Create x-axis positions
  x_pos <- setNames(seq_along(genes), genes)
  
  # Generate plot
  ggplot(plot_data, aes(x = gene, y = expression)) +
    geom_violin(
      aes(fill = condition, group = group),
      position = position_dodge(0.9),
      width = 0.8,
      color = "black",
      trim = TRUE
    ) +
    geom_jitter(
      aes(color = condition),
      position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9),
      size = point.size,
      alpha = 0.7
    ) +
    scale_fill_manual(values = c("AD" = "#00b0be", "Control" = "#eddca5")) +
    scale_color_manual(values = c("AD" = "#00b0be", "Control" = "#eddca5")) +
    labs(x = "", y = "Expression Level") +
    theme_classic(base_size = 15) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = "right",
      panel.grid.major.y = element_line(color = "grey90"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    geom_text(
      data = distinct(plot_data, gene),
      aes(x = gene, y = -Inf, label = gene),
      inherit.aes = FALSE,
      vjust = -0.5,
      size = 7,
      fontface = "bold"
    ) +
    coord_cartesian(clip = "off")
}

generate_gene_violins <- function(seurat_obj, genes) {
  # Get data for all neuronal subtypes
  plot_data <- purrr::map_dfr(names(cell_type_markers[neuronal_subtypes]), function(ct) {
    target_cells <- identify_cells_by_markers(seurat_obj, cell_type_markers[[ct]])
    if(length(target_cells) == 0) return(data.frame())
    
    FetchData(subset(seurat_obj, cells = target_cells),
              vars = c(genes, "condition")) |>
      mutate(cell_type = ct) |> 
      pivot_longer(cols = all_of(genes), 
                   names_to = "gene", 
                   values_to = "expression")
  }) |> 
    mutate(
      gene = factor(gene, levels = genes),
      cell_type = factor(cell_type, levels = neuronal_subtypes),
      condition = factor(condition, levels = c("AD", "Control"))
      )
      
      # Create unified plot
      ggplot(plot_data, aes(x = cell_type, y = expression)) +
        geom_violin(
          aes(fill = condition),
          position = position_dodge(0.8),
          width = 0.7,
          color = "black",
          trim = TRUE
        ) +
        geom_jitter(
          aes(color = condition),
          position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
          size = 0.05,
          alpha = 1
        ) +
        scale_fill_manual(values = c("AD" = "#00b0be", "Control" = "#eddca5")) +
        scale_color_manual(values = c("AD" = "black", "Control" = "black")) +
        labs(x = "", y = "Expression Level") +
        theme_minimal(base_size = 14) +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 13.5),
          legend.position = "top",
          strip.text = element_text(face = "bold", size = 16),
          panel.spacing = unit(1, "lines")
        ) +
        facet_wrap(~gene, ncol = 2, scales = "free_y") +
        coord_cartesian(clip = "off")
}


generate_dot_plot_with_stats <- function(seurat_obj, genes, cell_type = NULL) {
  # Subset by cell type if specified
  if(!is.null(cell_type)) {
    ct_cells <- identify_cells_by_markers(seurat_obj, cell_type_markers[[cell_type]])
    seurat_obj <- subset(seurat_obj, cells = ct_cells)
  }
  
  # Fetch normalized expression data
  plot_data <- FetchData(seurat_obj, vars = c(genes, "condition"), layer = "data") %>%
    pivot_longer(cols = -condition, names_to = "gene", values_to = "expression") %>%
    mutate(
      gene = factor(gene, levels = genes),
      condition = factor(condition, levels = c("AD", "Control"))
    )
  
  # Calculate Wilcoxon p-values
  p_vals <- plot_data %>%
    group_by(gene) %>%
    summarise(
      p_value = wilcox.test(expression ~ condition, exact = FALSE)$p.value
    ) %>%
    mutate(
      p_adj = p.adjust(p_value, method = "BH"),
      sig_label = case_when(
        p_adj < 0.001 ~ "***",
        p_adj < 0.01 ~ "**",
        p_adj < 0.05 ~ "*",
        TRUE ~ "")
    )
  
  # Calculate mean ± SEM
  summary_data <- plot_data %>%
    group_by(gene, condition) %>%
    summarise(
      mean_expr = mean(expression),
      sem = sd(expression)/sqrt(n()),
      .groups = "drop"
    ) %>%
    left_join(p_vals, by = "gene")
  
  ylabel_df <- data.frame(
    gene = factor(genes, levels = genes),
    x = -Inf, 
    y = Inf,
    label = "Mean Expression ± SEM"
  )
  
  # Generate plot
  ggplot(summary_data, aes(x = condition, y = mean_expr)) +
    geom_point(
      aes(fill = condition),
      size = 6,
      shape = 21,
      color = "black"
    ) +
    geom_errorbar(
      aes(ymin = mean_expr - sem, ymax = mean_expr + sem),
      width = 0.15,
      color = "black"
    ) +
    geom_text(
      aes(label = sig_label, y = mean_expr + sem + 0.1),
      size = 10,
      vjust = -0.5
    ) +
    scale_fill_manual(
      values = c("AD" = "#00b0be", "Control" = "#eddca5"),
      name = "Condition"
    ) +
    labs(
      x = "",
      y = "Mean Expression ± SEM",  # Main y-axis label
      title = "HTT and Histone Gene Expression: AD vs Control"
    ) +
    facet_wrap(~gene, ncol = 3, scales = "free_y") +
    theme_classic(base_size = 17) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 17),
      strip.text = element_text(face = "bold", size = 17),
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      # Force y-axis labels on ALL facets
      axis.title.y = element_text(margin = margin(r = 15)),
      strip.placement = "outside"
    ) +
    # Add y-axis label to every subgraph
    coord_cartesian(clip = "off") + 
    # Key addition: Force y-axis labels on all facets
    theme(strip.placement = "outside", 
          strip.switch.pad.grid = unit(1, "cm"))
}

# Function to perform Wilcoxon test and add p-values to the ViolinPlot
generate_violin_plot_with_stats <- function(seurat_obj, genes, cell_type = NULL) {
  # Subset by cell type if specified
  if(!is.null(cell_type)) {
    ct_cells <- identify_cells_by_markers(seurat_obj, cell_type_markers[[cell_type]])
    seurat_obj <- subset(seurat_obj, cells = ct_cells)
  }
  
  # Fetch normalized expression data
  plot_data <- FetchData(seurat_obj, vars = c(genes, "condition"), layer = "data") %>%
    pivot_longer(cols = -condition, names_to = "gene", values_to = "expression") %>%
    mutate(
      gene = factor(gene, levels = genes),
      condition = factor(condition, levels = c("AD", "Control")))
      
      # Calculate Wilcoxon p-values
      p_vals <- plot_data %>%
        group_by(gene) %>%
        summarise(p_value = wilcox.test(expression ~ condition, exact = FALSE)$p.value) %>%
        mutate(
          p_adj = p.adjust(p_value, method = "BH"),
          sig_label = case_when(
            p_adj < 0.001 ~ "***",
            p_adj < 0.01 ~ "**",
            p_adj < 0.05 ~ "*",
            TRUE ~ ""))
      
      # Calculate mean ± SEM
      summary_data <- plot_data %>%
        group_by(gene, condition) %>%
        summarise(
          mean_expr = mean(expression),
          sem = sd(expression)/sqrt(n()),
          .groups = "drop") %>%
        left_join(p_vals, by = "gene")
      
      # Generate plot
      ggplot(summary_data, aes(x = condition, y = mean_expr)) +
        geom_violin(
          data = plot_data,
          aes(x = condition, y = expression, fill = condition),
          scale = "width",
          width = 0.7,
          trim = TRUE,
          inherit.aes = FALSE) +
        geom_point(
          aes(fill = condition),
          size = 4,
          shape = 21,
          color = "black",
          position = position_dodge(0.7)) +
        geom_errorbar(
          aes(ymin = mean_expr - sem, ymax = mean_expr + sem),
          width = 0.2,
          color = "black",
          position = position_dodge(0.7)) +
        geom_text(
          aes(label = sig_label, y = mean_expr + sem + 0.1),
          size = 6,
          vjust = -0.5,
          position = position_dodge(0.7)) +
        scale_fill_manual(values = c("AD" = "#00b0be", "Control" = "#eddca5")) +
        labs(x = "", y = "Expression Level") +
        facet_wrap(~gene, ncol = 3) +
        theme_classic(base_size = 14) +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          strip.text = element_text(face = "bold", size = 14),
          legend.position = "right",
          panel.spacing = unit(1, "lines"))
}

generate_classical_dotplot <- function(seurat_obj, genes, cell_type = NULL) {
  # Subset by cell type if specified
  if(!is.null(cell_type)) {
    ct_cells <- identify_cells_by_markers(seurat_obj, cell_type_markers[[cell_type]])
    seurat_obj <- subset(seurat_obj, cells = ct_cells)
  }
  
  # Fetch normalized expression data
  plot_data <- FetchData(seurat_obj, vars = c(genes, "condition"), layer = "data") |> 
    pivot_longer(cols = -condition, names_to = "gene", values_to = "expression")
  
  # Calculate Wilcoxon p-values with FDR adjustment
  stats_df <- plot_data |> 
    group_by(gene) |> 
    summarise(
      p_value = wilcox.test(expression ~ condition, exact = FALSE)$p.value,
      .groups = "drop"
    ) |> 
    mutate(
      p_adj = p.adjust(p_value, method = "BH"),
      sig_label = ifelse(p_adj < 0.001, "***",
                         ifelse(p_adj < 0.01, "**",
                                ifelse(p_adj < 0.05, "*", ""))))
      
      # Calculate mean ± SEM
      mean_df <- plot_data |> 
        group_by(gene, condition) |> 
        summarise(
          mean = mean(expression),
          sem = sd(expression)/sqrt(n()),
          .groups = "drop"
        ) |> 
        pivot_wider(
          names_from = condition,
          values_from = c(mean, sem)
        ) |> 
        left_join(stats_df, by = "gene") |> 
        # Order genes by significance
        arrange(p_adj)
      
      # Generate plot
      ggplot(mean_df, aes(x = reorder(gene, -p_adj))) +
        geom_segment(
          aes(y = mean_Control, yend = mean_AD, xend = gene),
          color = "grey40",
          linewidth = 0.8
        ) +
        geom_point(
          aes(y = mean_AD, fill = "AD"),
          size = 10, shape = 21, color = "black"
        ) +
        geom_point(
          aes(y = mean_Control, fill = "Control"),
          size = 10, shape = 21, color = "black"
        ) +
        geom_errorbar(
          aes(ymin = mean_AD - sem_AD, ymax = mean_AD + sem_AD),
          width = 0.2, color = "black"
        ) +
        geom_errorbar(
          aes(ymin = mean_Control - sem_Control, ymax = mean_Control + sem_Control),
          width = 0.2, color = "black"
        ) +
        geom_text(
          aes(y = pmax(mean_AD, mean_Control) + 0.3, 
              label = paste0("p=", signif(p_adj, 2))),
          size = 4
        ) +
        scale_fill_manual(
          values = c("AD" = "#00b0be", "Control" = "#eddca5"),
          name = "Condition"
        ) +
        labs(
          x = "", 
          y = "Mean Expression ± SEM",
          title = "AD vs Control: HTT and Histone Gene Expression"
        ) +
        coord_flip() +
        theme_classic(base_size = 14) +
        theme(
          axis.text.y = element_text(face = "bold", size = 12),
          legend.position = "top",
          plot.title = element_text(hjust = 0.5, face = "bold")
        )
}

# ------------------------------
# 6. Example Usage
# ------------------------------

# Example 1: Markers from Volcano Plots of MDD Datasets
neuronal_genes <- c("HTT", "CACNA2D1", "H1F0", "H1FX", "H3F3B", "HIST1H2AC")
generate_comparative_violins(filtered_seurat, neuronal_genes) +
  ggtitle("HTT and Identified Histone Genes Expression Comparison (All Cells)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 25))

neuronal_genes <- c("HTT", "CACNA2D1", "H1F0", "H1FX", "H3F3B", "HIST1H2AC")
generate_classical_dotplot(filtered_seurat, neuronal_genes)

# Example usage for inhibitory neurons
generate_violin_plot_with_stats(
  filtered_seurat, 
  genes = c("HTT", "CACNA2D1", "H1F0", "H1FX", "H3F3B", "HIST1H2AC"),
  cell_type = "Inhibitory_Neurons") +
  ggtitle("Inhibitory Neurons: Gene Expression Comparison") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

generate_violin_plot_with_stats(
  filtered_seurat, 
  genes = c("HTT", "CACNA2D1", "H1F0", "H1FX", "H3F3B", "HIST1H2AC"),
  cell_type = "Excitatory_Neurons") +
  ggtitle("Excitatory Neurons: Gene Expression Comparison") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

generate_violin_plot_with_stats(
  filtered_seurat, 
  genes = c("HTT", "CACNA2D1", "H1F0", "H1FX", "H3F3B", "HIST1H2AC"),
  cell_type = "Glutamatergic") +
  ggtitle("Glutamatergic Neurons: Gene Expression Comparison") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

generate_violin_plot_with_stats(
  filtered_seurat, 
  genes = c("HTT", "CACNA2D1", "H1F0", "H1FX", "H3F3B", "HIST1H2AC"),
  cell_type = "Serotonergic_Neurons") +
  ggtitle("Serotonergic Neurons: Gene Expression Comparison") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))



# Htt & Downstream Genes & Upstream Genes
neuronal_genes <- c("HTT", "ELAVL3", "APBB2", "CACNA2D1", "H2BC15", "H2AC13")
generate_dot_plot_with_stats(filtered_seurat, neuronal_genes)
generate_comparative_violins(filtered_seurat, neuronal_genes) +
  ggtitle("HTT and Identified Histone Genes Expression Comparison (All Cells)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 25))


# Example 2: Neuronal Subtype Expression
gene_set <- c("HTT", "NNAT", "H1F0", "H1FX", "H3F3B", "HIST1H2AC")
generate_gene_violins(filtered_seurat, gene_set) +
  ggtitle("Gene Expression Across Neuronal Subtypes") +
  theme(plot.title = element_text(hjust = 0.5, size = 20))


cell_type_counts <- lapply(neuronal_subtypes, function(ct) {
  target_cells <- identify_cells_by_markers(filtered_seurat, cell_type_markers[[ct]])
  subset <- subset(filtered_seurat, cells = target_cells)
  table(subset$condition)
}) |> setNames(neuronal_subtypes)

# Print results
cell_type_counts







# 1. Create Function to Generate Dot Plot Data
generate_dotplot_data <- function(seurat_obj, genes) {
  # Extract expression data and metadata
  expr_matrix <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")
  meta_data <- seurat_obj@meta.data
  
  # Initialize results dataframe
  results <- expand.grid(gene = genes, 
                         group = unique(meta_data$condition)) %>%
    mutate(
      pct_expressed = NA_real_,
      avg_logFC = NA_real_,
      p_val = NA_real_
    )
  
  # Calculate statistics for each gene
  for(g in genes) {
    # Subset expression values
    expr <- expr_matrix[g, ]
    
    # Calculate group-wise metrics
    for(grp in unique(meta_data$condition)) {
      # Percentage expressed
      cells_in_group <- meta_data$condition == grp
      results[results$gene == g & results$group == grp, "pct_expressed"] <-
        mean(expr[cells_in_group] > 0) * 100
    }
    
    # Differential expression between groups
    ad_cells <- meta_data$condition == "AD"
    control_cells <- meta_data$condition == "Control"
    
    if(sum(ad_cells) > 3 && sum(control_cells) > 3) {
      # Wilcoxon rank sum test
      test_res <- wilcox.test(
        x = as.numeric(expr[ad_cells]),
        y = as.numeric(expr[control_cells])
      )
      
      # Calculate fold change
      avg_ad <- mean(expr[ad_cells])
      avg_control <- mean(expr[control_cells])
      
      # Store results
      results[results$gene == g, "avg_logFC"] <- log2(avg_ad/avg_control)
      results[results$gene == g, "p_val"] <- test_res$p.value
    }
  }
  
  # Adjust p-values
  results <- results %>%
    group_by(gene) %>%
    mutate(p_val_adj = p.adjust(p_val, method = "fdr")) %>%
    ungroup()
  
  return(results)
}

# 2. Create Visualization Function
create_dotplot <- function(plotdf) {
  ggplot(plotdf, aes(x = group, y = gene)) +
    geom_point(aes(
      size = pct_expressed,
      color = p_val_adj
    )) +
    scale_size_continuous(
      name = "% Expressed",
      range = c(2, 8),
      breaks = c(20, 40, 60, 80)
    ) +
    scale_color_gradientn(
      name = "Adj. p-value",
      colours = rev(RColorBrewer::brewer.pal(9, "Reds")),
      limits = c(0, 1),
      na.value = "grey80"
    ) +
    theme_minimal(base_size = 16) +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major = element_line(color = "grey90"),
      legend.position = "right"
    ) +
    guides(
      size = guide_legend(order = 1),
      color = guide_colorbar(order = 2)
    )
}

# 3. Implementation with Your Data
# Define genes of interest
neuronal_genes <- c("HTT", "CACNA2D1", "H1F0", "H1FX", "H3F3B", "HIST1H2AC")

# Generate plot data
plotdf <- generate_dotplot_data(filtered_seurat, neuronal_genes)

# Create and save plot
dot_plot <- create_dotplot(plotdf)

dot_plot

