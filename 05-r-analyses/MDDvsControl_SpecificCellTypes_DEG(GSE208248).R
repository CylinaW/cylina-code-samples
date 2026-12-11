library(dplyr)
library(Seurat)
library(patchwork)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

# Load and merge datasets
control.data <- Read10X(data.dir = "/Users/cylina/Desktop/CODING/R_Analyzed(MDD)2.2.filtered_feature_bc_matrix")
mdd.data <- Read10X(data.dir = "/Users/cylina/Desktop/MDD_Diseased(GSE208438)/2.2.filtered_feature_bc_matrix")

# Create Seurat objects
ctrl <- CreateSeuratObject(control.data, project = "CTRL", min.cells = 3, min.features = 200)
mdd <- CreateSeuratObject(mdd.data, project = "MDD", min.cells = 3, min.features = 200)

# Merge datasets
merged_seurat <- merge(ctrl, y = mdd, add.cell.ids = c("CTRL", "MDD"))

# Add metadata
merged_seurat$condition <- ifelse(grepl("^CTRL_", colnames(merged_seurat)), "Control", "MDD")

# QC and processing
merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^MT-")
merged_seurat <- subset(merged_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)
merged_seurat <- JoinLayers(merged_seurat)

# Standard workflow
merged_seurat <- NormalizeData(merged_seurat) %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA() %>%
  FindNeighbors(dims = 1:30) %>%
  FindClusters(resolution = 1.2) %>%
  RunUMAP(dims = 1:30)

# Visualization - UMAP with clusters and condition
p1 <- DimPlot(merged_seurat, group.by = "seurat_clusters", label = TRUE) + ggtitle("Clusters")
p2 <- DimPlot(merged_seurat, group.by = "condition") + ggtitle("Condition")
p1 + p2

### Cell-type specific DE analysis ###
# Cell type annotation
cell_type_markers <- list(
  Serotonergic_Neurons = c("SLC6A4", "TPH2", "FEV"),
  Astrocytes = c("AQP4", "GLUL"),
  Glutamatergic = c("SLC17A6", "SLC17A7"),
  OPCs = c("PDGFRA", "VCAN"),
  Excitatory_Neurons = c("SLC17A7", "CAMK2A"), 
  Inhibitory_Neurons = c("GAD1", "GAD2", "SLC32A1")
)

# Initialize cell types
merged_seurat$cell_type <- "Unassigned"

# Sequential labeling with priority
for(ct in names(cell_type_markers)) {
  markers <- cell_type_markers[[ct]][cell_type_markers[[ct]] %in% rownames(merged_seurat)]
  if(length(markers) == 0) next
  
  expr_data <- LayerData(merged_seurat, layer = "data")[markers, ]
  positive_cells <- colnames(merged_seurat)[colSums(expr_data > 0.5) >= 1]
  positive_cells <- positive_cells[merged_seurat$cell_type[positive_cells] == "Unassigned"]
  merged_seurat$cell_type[positive_cells] <- ct
}

merged_seurat$cell_type[merged_seurat$cell_type == "Unassigned"] <- "Other"

# UMAP with cell types
library(ggplot2)
DimPlot(merged_seurat, 
        group.by = "cell_type", 
        label = TRUE,
        label.size = 4,
        repel = TRUE) + 
  ggtitle("Cell Type Composition") +
  theme(legend.position = "right")

# Volcano Plot for all cells MDD vs Control
Idents(merged_seurat) <- "condition"
de_results_all <- FindMarkers(
  merged_seurat,
  ident.1 = "MDD",
  ident.2 = "Control",
  min.pct = 0.05,
  logfc.threshold = 0.2,
  test.use = "MAST"  # Sensitive for sparse data
)

# Generate volcano plot for the whole dataset (MDD vs Control)
generate_volcano <- function(de_df, title) {
  EnhancedVolcano::EnhancedVolcano(
    de_df,
    lab = rownames(de_df),
    x = 'avg_log2FC',
    y = 'p_val_adj',
    title = title,
    subtitle = 'Differential Expression',
    pCutoff = 0.05,
    FCcutoff = 0.5,
    pointSize = 2.0,
    labSize = 3.0,
    drawConnectors = TRUE, # Draw lines connecting labels for readability
  )
}

# Create output directory for volcano plots
volcano_dir <- "/Users/cylina/Desktop/Volcano_Plots"
if(!dir.exists(volcano_dir)) dir.create(volcano_dir)

# Generate and save volcano plot for MDD vs Control
tryCatch({
  vplot_all <- generate_volcano(de_results_all, "MDD vs Control")
  ggsave(
    file.path(volcano_dir, "MDD_vs_Control_volcano.png"),
    vplot_all,
    width = 10,
    height = 8
  )
  message("Saved volcano plot for MDD vs Control")
}, error = function(e) {
  message("Failed to generate volcano plot for MDD vs Control: ", e$message)
})





# Cell-type specific DE function
cell_type_de <- function(seurat_obj, ct) {
  cells_use <- colnames(seurat_obj)[seurat_obj$cell_type == ct]
  if(length(cells_use) < 10) return(NULL)
  
  subset_cells <- subset(seurat_obj, cells = cells_use)
  Idents(subset_cells) <- "condition"
  
  if(length(unique(subset_cells$condition)) < 2) return(NULL)
  
  FindMarkers(
    subset_cells,
    ident.1 = "MDD",
    ident.2 = "Control",
    min.pct = 0.05,
    logfc.threshold = 0.1,
    test.use = "MAST"  # Sensitive for sparse data
  )
}

# Run DE for all cell types
de_results <- list()
for(ct in unique(merged_seurat$cell_type)) {
  if(ct != "Other") {
    res <- tryCatch(cell_type_de(merged_seurat, ct),
                    error = function(e) NULL)
    if(!is.null(res)) de_results[[ct]] <- res
  }
}

# Save results
# Create output directory if needed
output_dir <- "/Users/cylina/Desktop/DE_Results"
if(!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = TRUE)
  message("Created output directory: ", output_dir)
} else {
  message("Using existing directory: ", output_dir)
}


# Save results with verification
lapply(names(de_results), function(ct) {
  if(!is.null(de_results[[ct]])) {
    file_name <- paste0(ct, "_DE_results.csv")
    file_path <- file.path(output_dir, file_name)
    
    tryCatch({
      write.csv(de_results[[ct]], file = file_path, row.names = TRUE)
      message("Successfully saved: ", file_name)
    }, error = function(e) {
      message("Failed to save ", file_name, ": ", e$message)
    })
  }
})

celltype_umap <- DimPlot(merged_seurat, group.by = "cell_type", label = TRUE, repel = TRUE) +
  ggtitle("Cell Type Composition") +
  theme(legend.position = "right")
ggsave("/Users/cylina/Desktop/celltype_umap.png", celltype_umap, width = 10, height = 8)

# 2. Enhanced Volcano plots for each cell type
generate_volcano <- function(de_df, cell_type) {
  axis_limits <- list(
    "Excitatory_Neurons" = list(xlim = c(-7, 7), ylim = c(0, 3)),
    "Glutamatergic" = list(xlim = c(-7, 5), ylim = c(0, 15)),
    "Inhibitory_Neurons" = list(xlim = c(-8, 5), ylim = c(0, 40)),
    "Serotonergic_Neurons" = list(xlim = c(-8, 5), ylim = c(0, 5)),
    "OPCs" = list(xlim = c(-8, 6.8), ylim = c(0, 230)),
    "Astrocytes" = list(xlim = c(-15, 10), ylim = c(0, 300))
  )
  
  # Get limits for the given cell type or use default
  limits <- axis_limits[[cell_type]]
  if (is.null(limits)) {
    limits <- list(xlim = NULL, ylim = NULL) # Default to automatic scaling
  }
  
  p <- EnhancedVolcano::EnhancedVolcano(
    de_df,
    lab = rownames(de_df),
    x = 'avg_log2FC',
    y = 'p_val_adj',
    title = paste('MDD vs Control in', cell_type),
    subtitle = 'Differential Expression',
    pCutoff = 0.05,
    FCcutoff = 0.5,
    pointSize = 1.5,   # Reduce size to pack points closer
    labSize = 6.0,
    xlim = limits$xlim,
    ylim = limits$ylim
  )+
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 22, face = "bold"),  # Enlarged title
      plot.subtitle = ggplot2::element_text(size = 18, face = "italic")  # Enlarged subtitle
    )
  return(p)
}

# Create output directory
volcano_dir <- "/Users/cylina/Desktop/Volcano_Plots"
if(!dir.exists(volcano_dir)) dir.create(volcano_dir)

# Generate and save volcano plots
lapply(names(de_results), function(ct) {
  tryCatch({
    vplot <- generate_volcano(de_results[[ct]], ct)
    ggsave(
      file.path(volcano_dir, paste0(ct, "_volcano.png")),
      vplot,
      width = 10,
      height = 8
    )
    message("Saved volcano plot for: ", ct)
  }, error = function(e) {
    message("Failed to generate volcano for ", ct, ": ", e$message)
  })
})


genes_of_interest <- c("HTT", "APBB2", "PNISR", "ELAVL3", "SEPHS1", "HIP1")
violin_plot <- VlnPlot(
  merged_seurat,
  features = genes_of_interest,
  group.by = "cell_type",
  pt.size = 0.1, # Adjust point size for visibility
  combine = TRUE
)

# Save the violin plot
ggsave("/Users/cylina/Desktop/Violin_Plot.png", violin_plot, width = 12, height = 8)

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(DOSE)

# Load the differential expression results for all cell types
de_results_all <- read.csv("/Users/cylina/Desktop/ProcessedData_0307/R/MDDvscontrol_all_cells_de_results.csv", row.names = 1)

# Prepare gene list for GSEA - ranked by log fold change (avg_log2FC)
gene_list <- de_results_all$avg_log2FC
names(gene_list) <- rownames(de_results_all)
gene_list <- sort(gene_list, decreasing = TRUE) # Required for GSEA ranking

# Convert gene names to Entrez IDs
gene_list_entrez <- bitr(names(gene_list), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
gene_list <- gene_list[gene_list_entrez$SYMBOL]
names(gene_list) <- gene_list_entrez$ENTREZID

# KEGG Pathway Analysis
gsea_kegg <- gseKEGG(
  geneList = gene_list,
  organism = "hsa",  # Human
  minGSSize = 10,
  pvalueCutoff = 0.05,
  verbose = FALSE
)

# GO Biological Process Analysis
gsea_go <- gseGO(
  geneList = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "BP",  # Biological Process
  minGSSize = 10,
  pvalueCutoff = 0.05,
  verbose = FALSE
)

# Plot results
ridgeplot(gsea_kegg, showCategory = 15) + ggtitle("KEGG Pathway Enrichment (GSEA)")
ridgeplot(gsea_go, showCategory = 15) + ggtitle("GO Biological Process Enrichment (GSEA)")
