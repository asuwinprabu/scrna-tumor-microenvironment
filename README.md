# Single-Cell RNA-seq Tumor Microenvironment Analysis

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A521.04.0-brightgreen.svg)](https://www.nextflow.io/)
[![Docker](https://img.shields.io/badge/docker-available-blue.svg)](https://hub.docker.com/)
[![Python](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A comprehensive single-cell RNA-seq analysis pipeline for characterizing the breast cancer tumor microenvironment.

## 🎯 Project Overview

**Objective:** Characterize cell populations in breast cancer tumor microenvironment and identify cell type-specific gene signatures.

**Dataset:** Wu et al. 2021 Breast Cancer Single-Cell Atlas
- **Publication:** [Nature Genetics](https://www.nature.com/articles/s41588-021-00911-1)
- **GEO:** GSE176078

## 📊 Key Results

### Dataset Summary

| Metric | Value |
|--------|-------|
| Total cells analyzed | **93,369** |
| Genes | 2,000 (highly variable) |
| Patients | 26 |
| Clusters | 29 |
| Cell types | 9 |
| Cancer subtypes | 3 |

### Cell Type Composition

| Cell Type | Count | Percentage |
|-----------|-------|------------|
| T-cells | 32,194 | 34.5% |
| Cancer Epithelial | 24,163 | 25.9% |
| Myeloid | 8,993 | 9.6% |
| Endothelial | 6,945 | 7.4% |
| CAFs (Fibroblasts) | 5,919 | 6.3% |
| PVL | 4,712 | 5.0% |
| Normal Epithelial | 4,258 | 4.6% |
| Plasmablasts | 3,322 | 3.6% |
| B-cells | 2,863 | 3.1% |

### Cancer Subtypes

| Subtype | Count | Percentage |
|---------|-------|------------|
| TNBC (Triple Negative) | 39,595 | 42.4% |
| ER+ | 35,265 | 37.8% |
| HER2+ | 18,509 | 19.8% |

## 🛠️ Pipeline Overview
```
Raw Data → QC → Normalization → HVG Selection → PCA → UMAP → Clustering → Markers → Annotation
    │       │        │              │            │       │        │          │          │
  h5ad   Filter   10K/cell      2000 genes    50 PCs  2D embed  Leiden   Wilcoxon   Cell types
```

## 🚀 Quick Start

### Option 1: Run with Nextflow + Docker
```bash
git clone https://github.com/asuwinprabu/scrna-tumor-microenvironment.git
cd scrna-tumor-microenvironment

# Download data
python bin/download_data.py

# Run pipeline
nextflow run main.nf --input data/brca_raw.h5ad -profile docker
```

### Option 2: Run Scripts Manually
```bash
# Create conda environment
conda create -n scrna python=3.10 -y
conda activate scrna
pip install scanpy anndata pandas numpy matplotlib seaborn leidenalg

# Download data
python bin/download_data.py
python bin/prepare_data.py

# Run analysis
python scripts/01_qc_preprocessing.py
python scripts/02_clustering.py
python scripts/03_marker_genes.py
python scripts/04_cell_annotation.py
```

### Option 3: Run on HPC (SLURM)
```bash
nextflow run main.nf --input data/brca_raw.h5ad -profile slurm
```

## 📁 Project Structure
```
scrna-tumor-microenvironment/
├── main.nf                    # Nextflow pipeline
├── nextflow.config            # Pipeline configuration
├── Dockerfile                 # Container definition
├── bin/                       # Data download scripts
│   ├── download_data.py
│   └── prepare_data.py
├── scripts/                   # Analysis scripts
│   ├── 01_qc_preprocessing.py
│   ├── 02_clustering.py
│   ├── 03_marker_genes.py
│   └── 04_cell_annotation.py
└── results/
    ├── qc/                    # QC metrics and plots
    ├── clustering/            # UMAP, cluster analysis
    ├── markers/               # Marker genes per cluster
    └── annotation/            # Cell type annotations
```

## 🔧 Technologies

| Category | Tools |
|----------|-------|
| **Workflow** | Nextflow |
| **Container** | Docker, Singularity |
| **Language** | Python 3.10 |
| **scRNA-seq** | Scanpy, AnnData |
| **Clustering** | Leiden algorithm |
| **Visualization** | UMAP, Matplotlib |
| **HPC** | SLURM (Northeastern Discovery) |

## 📈 Methods

### Quality Control
- Filter cells: min 200 genes, min 1000 counts
- Filter cells: max 20% mitochondrial genes
- Filter genes: expressed in min 3 cells

### Preprocessing
- Normalize to 10,000 counts per cell
- Log1p transformation
- Select 2,000 highly variable genes
- Scale to unit variance

### Dimensionality Reduction
- PCA: 50 components
- Neighbor graph: k=15, 30 PCs
- UMAP: 2D embedding

### Clustering
- Leiden algorithm
- Resolution: 0.5
- 29 clusters identified

### Cell Type Annotation
- Reference: Wu et al. 2021 annotations
- Marker gene validation
- Differential expression between cell types

## 📚 References

1. Wu SZ, et al. (2021). A single-cell and spatially resolved atlas of human breast cancers. *Nature Genetics*, 53:1334-1347.

2. Wolf FA, et al. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*, 19:15.

## 👤 Author

**Asuwin Prabu Raja Ganesh**  
MS Bioinformatics | Northeastern University

- 📧 rajaganesh.a@northeastern.edu
- 💼 [LinkedIn]([https://linkedin.com/in/YOUR_LINKEDIN](https://www.linkedin.com/in/asuwin-prabu-raja-ganesh-78b2381b1))
- 🐙 [GitHub](https://github.com/asuwinprabu)

---

*Developed as part of bioinformatics portfolio demonstrating single-cell RNA-seq analysis skills.*
