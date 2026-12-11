# Continuous Spatial Gene Expression Prediction in Parkinson's Disease Using Deep Learning

This project investigates whether spatial gene-expression patterns in Parkinson's disease (PD) can be predicted directly from histological images using deep learning.

I adapted a pretrained Nested U-Net++ architecture within the GigaTIME framework to predict continuous spatial maps of biologically defined gene-expression programs from histology image patches. The project examines whether morphological information captured in tissue images can provide insight into underlying molecular organization.

## Dataset

This project utilizes 10x Visium spatial transcriptomics data from ASAP-PMDBS, Scherzer Lab. Analysis includes tissue samples representing three pathological groups:

- Healthy controls (HC)
- Incidental Lewy body disease (ILBD)
- Parkinson's disease (PD)

Seven biologically defined gene-expression programs were examined:

- Neuron
- Oligodendrocyte (Oligo)
- Inflammation
- Astrocyte
- Dopaminergic Neuron
- Disease-Associated Microglia (DAM)
- Lewy-associated molecular dysfunction from aggregates (LAMDA)

Middle temporal gyrus (MTG), 34 samples.

## Methods

- Histology image and spatial transcriptomic data integration
- Spatial alignment of molecular measurements with histology
- Construction of continuous gene-expression targets
- Adaptation and fine-tuning of a pretrained Nested U-Net++ architecture
- Weighted Smooth L1 loss
- Continuous spatial prediction
- Pearson and Spearman correlation analysis
- Threshold-based Dice evaluation

## Implementation

The notebook covers data preparation, image and transcriptomic target alignment, model adaptation, training, and evaluation. Predicted spatial maps are evaluated using correlation-based and threshold-based metrics.
