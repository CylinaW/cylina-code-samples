# Donor-Resolved Single-Cell Analysis of TDP-43 Dysfunction and Iron Dysregulation in ALS

## Overview

This project uses single-cell transcriptomic data to investigate gene-expression patterns associated with TDP-43 dysfunction, iron metabolism, ferroptosis, and cellular stress in amyotrophic lateral sclerosis (ALS).

Rather than treating individual cells as independent observations, the analysis emphasizes donor-resolved comparisons across neuronal populations to examine variation in gene expression between individuals and disease groups.

## Gene Panels

The analysis examines genes associated with:

- Iron metabolism
- Ferroptosis
- TDP-43 loss-of-function targets
- C/EBPγ stress-response signaling
- General cellular injury

## Methods

- Memory-efficient processing of large sparse expression matrices
- Custom HDF5 and AnnData data-reading workflows
- Gene-panel extraction
- CP10K normalization followed by log1p transformation
- Cell-type and neuronal-population stratification
- Donor-resolved gene-expression analysis
- Expression quantiles and median comparisons
- Fraction of cells expressing individual genes
- Statistical visualization

## Research Questions

1. How do genes associated with iron metabolism and ferroptosis vary across ALS and control samples?
2. What expression patterns are observed among genes associated with TDP-43 dysfunction?
3. Do these patterns differ across neuronal populations?
4. How much donor-level heterogeneity exists in the expression of genes associated with cellular stress and injury?

## Implementation

The notebook processes a large sparse single-cell expression matrix containing approximately 185,741 cells and 36,503 genes.

After normalization and gene-panel extraction, cells are stratified by donor and neuronal population, including corticospinal motor neurons (CSMN) and non-CSMN excitatory neurons. Donor-resolved visualizations and summary statistics are used to examine expression distributions and the fraction of cells expressing each gene.

## Technologies

Python · AnnData · HDF5 · SciPy · NumPy · Pandas · Sparse Matrix Processing · Single-Cell RNA Sequencing
