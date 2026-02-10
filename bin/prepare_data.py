#!/usr/bin/env python

import scanpy as sc
import pandas as pd
import numpy as np
from scipy.io import mmread
from scipy.sparse import csr_matrix
import os

print("=== Loading Breast Cancer scRNA-seq Data ===\n")
print("Dataset: Wu et al. 2021 - Breast Cancer Single-Cell Atlas")
print("Paper: https://www.nature.com/articles/s41588-021-00911-1\n")

data_dir = "data/raw/Wu_etal_2021_BRCA_scRNASeq"

# Load the sparse matrix
print("1. Loading count matrix (this may take a few minutes)...")
matrix = mmread(os.path.join(data_dir, "count_matrix_sparse.mtx"))
matrix = csr_matrix(matrix.T)  # Transpose: cells x genes
print(f"   Matrix shape: {matrix.shape}")

# Load barcodes (cell IDs)
print("\n2. Loading cell barcodes...")
barcodes = pd.read_csv(os.path.join(data_dir, "count_matrix_barcodes.tsv"), 
                       header=None, sep='\t')[0].values
print(f"   Cells: {len(barcodes)}")

# Load genes
print("\n3. Loading gene names...")
genes = pd.read_csv(os.path.join(data_dir, "count_matrix_genes.tsv"), 
                    header=None, sep='\t')[0].values
print(f"   Genes: {len(genes)}")

# Load metadata
print("\n4. Loading cell metadata...")
metadata = pd.read_csv(os.path.join(data_dir, "metadata.csv"), index_col=0)
print(f"   Metadata shape: {metadata.shape}")
print(f"   Columns: {list(metadata.columns)}")

# Create AnnData object
print("\n5. Creating AnnData object...")
adata = sc.AnnData(X=matrix)
adata.obs_names = barcodes
adata.var_names = genes

# Add metadata
adata.obs = metadata.loc[adata.obs_names]

print(f"\n   Final dataset: {adata.n_obs} cells x {adata.n_vars} genes")

# Show dataset summary
print("\n6. Dataset Summary:")
print(f"   Cell types available: {adata.obs['celltype_major'].nunique() if 'celltype_major' in adata.obs.columns else 'checking...'}")

if 'celltype_major' in adata.obs.columns:
    print(f"\n   Cell type distribution:")
    print(adata.obs['celltype_major'].value_counts().head(10))

if 'subtype' in adata.obs.columns:
    print(f"\n   Cancer subtypes:")
    print(adata.obs['subtype'].value_counts())

# Save processed data
print("\n7. Saving AnnData object...")
os.makedirs("data", exist_ok=True)
adata.write("data/brca_raw.h5ad")
print("   Saved: data/brca_raw.h5ad")

print("\n=== Data Preparation Complete ===")
print(f"\nYou now have {adata.n_obs:,} breast cancer cells ready for analysis!")
