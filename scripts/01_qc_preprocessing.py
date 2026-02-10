#!/usr/bin/env python
"""
Single-Cell RNA-seq Quality Control & Preprocessing
Dataset: Wu et al. 2021 Breast Cancer Atlas (100,064 cells)
"""

import scanpy as sc
import numpy as np
import matplotlib
matplotlib.use('Agg')  # No display on HPC
import matplotlib.pyplot as plt
import os

print("=== scRNA-seq QC & Preprocessing ===\n")

# Create output directories
os.makedirs("results/qc", exist_ok=True)

# Load data
print("1. Loading data...")
adata = sc.read_h5ad("data/brca_raw.h5ad")
print(f"   Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes\n")

# Check available metadata
print("2. Available metadata:")
print(f"   Columns: {list(adata.obs.columns)}\n")

# Basic QC metrics
print("3. Calculating QC metrics...")
adata.var['mt'] = adata.var_names.str.startswith('MT-')
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

print(f"   Total counts range: {adata.obs['total_counts'].min():.0f} - {adata.obs['total_counts'].max():.0f}")
print(f"   Genes per cell range: {adata.obs['n_genes_by_counts'].min():.0f} - {adata.obs['n_genes_by_counts'].max():.0f}")
print(f"   MT % range: {adata.obs['pct_counts_mt'].min():.1f}% - {adata.obs['pct_counts_mt'].max():.1f}%\n")

# QC plots
print("4. Generating QC plots...")

fig, axes = plt.subplots(1, 3, figsize=(15, 4))

axes[0].hist(adata.obs['total_counts'], bins=100, color='steelblue', edgecolor='none')
axes[0].set_xlabel('Total counts')
axes[0].set_ylabel('Number of cells')
axes[0].set_title('Distribution of Total Counts')
axes[0].axvline(x=1000, color='red', linestyle='--', label='Min threshold')

axes[1].hist(adata.obs['n_genes_by_counts'], bins=100, color='forestgreen', edgecolor='none')
axes[1].set_xlabel('Number of genes')
axes[1].set_ylabel('Number of cells')
axes[1].set_title('Genes Detected per Cell')
axes[1].axvline(x=200, color='red', linestyle='--', label='Min threshold')

axes[2].hist(adata.obs['pct_counts_mt'], bins=100, color='coral', edgecolor='none')
axes[2].set_xlabel('Mitochondrial %')
axes[2].set_ylabel('Number of cells')
axes[2].set_title('Mitochondrial Gene %')
axes[2].axvline(x=20, color='red', linestyle='--', label='Max threshold')

plt.tight_layout()
plt.savefig('results/qc/qc_metrics.pdf', dpi=150, bbox_inches='tight')
plt.close()
print("   Saved: results/qc/qc_metrics.pdf")

# Filter cells (this data is likely pre-filtered, but let's be safe)
print("\n5. Filtering cells...")
n_before = adata.n_obs

# Standard filters
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_cells(adata, min_counts=1000)
adata = adata[adata.obs['pct_counts_mt'] < 20, :]

# Filter genes
sc.pp.filter_genes(adata, min_cells=3)

print(f"   Before: {n_before:,} cells")
print(f"   After: {adata.n_obs:,} cells")
print(f"   Removed: {n_before - adata.n_obs:,} cells\n")

# Normalization
print("6. Normalizing data...")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
print("   Normalized to 10,000 counts per cell + log1p")

# Find highly variable genes
print("\n7. Finding highly variable genes...")
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
print(f"   Selected {sum(adata.var['highly_variable']):,} highly variable genes")

# Plot highly variable genes
plt.figure(figsize=(10, 6))
sc.pl.highly_variable_genes(adata, show=False)
plt.savefig('results/qc/highly_variable_genes.pdf', dpi=150, bbox_inches='tight')
plt.close()
print("   Saved: results/qc/highly_variable_genes.pdf")

# Save raw counts in .raw
adata.raw = adata

# Keep only highly variable genes for downstream analysis
adata = adata[:, adata.var['highly_variable']]
print(f"\n   Working dataset: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

# Scale data
print("\n8. Scaling data...")
sc.pp.scale(adata, max_value=10)
print("   Scaled to unit variance")

# Save preprocessed data
print("\n9. Saving preprocessed data...")
adata.write("data/brca_preprocessed.h5ad")
print("   Saved: data/brca_preprocessed.h5ad")

# Write QC summary
print("\n10. Writing QC summary...")
with open("results/qc/qc_summary.txt", "w") as f:
    f.write("=== scRNA-seq QC Summary ===\n\n")
    f.write(f"Dataset: Wu et al. 2021 Breast Cancer Atlas\n")
    f.write(f"Initial cells: {n_before:,}\n")
    f.write(f"Final cells: {adata.n_obs:,}\n")
    f.write(f"Genes analyzed: {adata.n_vars:,} (highly variable)\n")
    f.write(f"\nFilters applied:\n")
    f.write(f"  - Min genes per cell: 200\n")
    f.write(f"  - Min counts per cell: 1000\n")
    f.write(f"  - Max MT%: 20%\n")
    f.write(f"  - Min cells per gene: 3\n")
    
    if 'celltype_major' in adata.obs.columns:
        f.write(f"\nCell types in dataset:\n")
        for ct, count in adata.obs['celltype_major'].value_counts().items():
            f.write(f"  - {ct}: {count:,}\n")

print("    Saved: results/qc/qc_summary.txt")

print("\n=== QC & Preprocessing Complete ===")
