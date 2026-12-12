# Computational Biology Code Samples

Two R code samples from my research project: "HTT-HDAC Axis links Major Depressive Disorder and Alzheimer’s Disease: A Transformer-Based Multi-Omics Dissection." The samples illustrate my experience with transcriptomic data processing, statistical analysis, dimensionality reduction, data visualization, and functional enrichment analysis.

## 1. MDD: Single-Cell Transcriptomic Analysis and Pathway Enrichment

**Methods:** R, Seurat, MAST, clusterProfiler, Gene Ontology (GO), KEGG, UMAP

Key computational components include:

- **Data processing and quality control**
- **Dimensionality reduction and clustering:** Principal component analysis (PCA), nearest-neighbor graph construction, graph-based clustering, and Uniform Manifold Approximation and Projection (UMAP).
- **Cell-type annotation**
- **Differential expression analysis:** MAST statistical framework.
- **Data visualization:** UMAP embeddings, volcano plots, and violin plots.
- **Functional enrichment analysis:** Gene Set Enrichment Analysis (GSEA).

## 2. AD: Cell-Type-Specific Gene Expression

**Methods:** R, Seurat, Harmony, ggplot2, Wilcoxon rank-sum test, Benjamini-Hochberg correction

Key computational components include:

- **Data integration and preprocessing**
- **Cell-type identification and filtering**
- **Custom visualization functions**
- **Statistical testing:** Wilcoxon rank-sum tests with Benjamini-Hochberg false discovery rate (FDR) for multiple comparisons.
- **Expression quantification:** Mean expression, standard error of the mean (SEM), and the percentage of cells expressing each gene.

## Software and Libraries
- Seurat, ggplot2, dplyr / tidyr, clusterProfiler / enrichplot, org.Hs.eg.db, Harmony, MAST.
