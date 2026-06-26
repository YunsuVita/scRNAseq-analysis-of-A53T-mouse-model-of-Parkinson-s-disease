# Code for Single-cell profiling of peripheral and central immune compartments reveals enhanced interferon response in Parkinson's disease

This repository contains the code used for bioinformatics analyses in the manuscript: Single-cell profiling of peripheral and central immune compartments reveals enhanced interferon response in Parkinson's disease.

## Overview

The scripts include preprocessing, quality control, clustering, cell type annotation, differential abundance analysis, differential gene expression analysis, pathway enrichment analysis, and figure generation.

## Software requirements

The analysis was performed using R version 4.5.1.

Main R packages include:

- Seurat (v5.3.0)
- SeuratObject (v5.2.0)
- Harmony (v1.2.4)
- clusterProfiler (v4.16.0)
- AUCell (v1.30.1)
- ComplexHeatmap (v2.24.1)
- ggplot2 (v4.0.0)
- dplyr (v1.1.4)

Detailed package versions are provided in `sessionInfo.txt`.

## File structure

```text
.
├── README.md
├── LICENSE
├── CITATION.cff
├── sessionInfo.txt
├── scripts/
│   └── Scripts_for_A53T_mice_and_PD_patients.R
├── data/
│   └── README.md
├── results/
│   └── README.md
└── figures/
    └── README.md

## Data availability

The sequencing data generated in this study have been deposited in the Gene Expression Omnibus (GEO) database. The single-cell B-cell receptor sequencing data are available under accession number GSE335325, the single-cell T-cell receptor sequencing data under accession number GSE335326, and the single-cell RNA-seq data under accession number GSE335327.

## How to run

The main analysis script is located in the `scripts/` folder.

```r
source("scripts/Scripts_for_A53T_mice_and_PD_patients.R")
```

Before running the script, users should download the required input data from GEO and update the input paths in the script or place the files under the `data/processed/` directory.