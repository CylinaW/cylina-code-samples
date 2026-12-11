# Deep Learning-Based Prediction of Spatial Pathology in Alzheimer's Disease

This project develops a computational pathology pipeline to investigate whether pathological marker distributions in Alzheimer's disease (AD) can be predicted from histological tissue images.

Using Luxol fast blue (LFB)-stained whole-slide images as model inputs and immunohistochemistry (IHC) images as prediction targets, I implemented an image-processing and deep-learning workflow to predict the spatial distributions of multiple pathological markers.

## Dataset

The project utilizes the SEA-AD dataset with 84 samples and integrates LFB-stained tissue images with IHC measurements for five pathological markers:

- AT8: Phosphorylated tau
- 6E10: Amyloid-beta
- GFAP: Astrocytic marker
- NeuN: Neuronal marker
- Alpha-synuclein: Synuclein pathology marker

## Methods

- Whole-slide image processing
- Affine image registration
- Image alignment and quality control
- Automated 256 × 256 patch extraction
- Multi-output convolutional neural network
- Nested U-Net++ architecture
- Data augmentation
- Combined binary cross-entropy and Dice loss
- Adam optimization
- Cosine annealing learning-rate scheduling

## Research Questions

1. Can spatial distributions of pathological markers be predicted from LFB-stained tissue images?
2. How accurately can a model recover different pathological and cellular markers?
3. Do predicted spatial maps preserve meaningful patterns of tissue pathology?

## Implementation

The notebook implements the image-processing pipeline, including spatial registration between LFB and IHC images, quality control, and automated patch extraction.

A custom multi-output Nested U-Net++ model is then trained to predict the spatial distributions of the five IHC markers. Model performance is evaluated using Dice scores, Pearson and Spearman correlations, and qualitative comparisons between predicted and reference maps.

## Technologies

Python · PyTorch · Nested U-Net++ · SimpleITK · tifffile · Image Registration · Computational Pathology · Deep Learning
