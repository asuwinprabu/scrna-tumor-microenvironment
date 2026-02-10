#!/usr/bin/env python
"""
Single-Cell RNA-seq Clustering & UMAP
"""

import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

print("=== scRNA-seq Clustering ===\n")

os.makedirs("results/clustering", exist_ok=True)

# Load preprocessed data
print("1. Loading preprocessed data...")
adata = sc.read_h5ad("data/brca_preprocessed.h5ad")
print(f"   Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes\n")

# PCA
print("2. Running PCA...")
sc.tl.pca(adata, svd_solver='arpack', n_comps=50)
print("   Computed 50 PCs")

# Plot variance explained
plt.figure(figsize=(8, 5))
sc.pl.pca_variance_ratio(adata, n_pcs=50, show=False)
plt.savefig('results/clustering/pca_variance.pdf', dpi=150, bbox_inches='tight')
plt.close()
print("   Saved: results/clustering/pca_variance.pdf")

# Compute neighbors
print("\n3. Computing neighborhood graph...")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
print("   Built k=15 neighbor graph using 30 PCs")

# UMAP
print("\n4. Computing UMAP embedding...")
sc.tl.umap(adata)
print("   UMAP complete")

# Clustering with Leiden algorithm
print("\n5. Clustering cells (Leiden algorithm)...")
sc.tl.leiden(adata, resolution=0.5)
n_clusters = adata.obs['leiden'].nunique()
print(f"   Found {n_clusters} clusters")

# Plot UMAP with clusters
print("\n6. Generating UMAP plots...")

# UMAP colored by cluster
plt.figure(figsize=(10, 8))
sc.pl.umap(adata, color='leiden', legend_loc='on data', 
           title='UMAP - Leiden Clusters', show=False)
plt.savefig('results/clustering/umap_clusters.pdf', dpi=150, bbox_inches='tight')
plt.close()
print("   Saved: results/clustering/umap_clusters.pdf")

# UMAP colored by cell type (if available)
if 'celltype_major' in adata.obs.columns:
    plt.figure(figsize=(12, 8))
    sc.pl.umap(adata, color='celltype_major', legend_loc='right margin',
               title='UMAP - Cell Types (Wu et al. annotations)', show=False)
    plt.savefig('results/clustering/umap_celltype.pdf', dpi=150, bbox_inches='tight')
    plt.close()
    print("   Saved: results/clustering/umap_celltype.pdf")

# UMAP colored by sample/patient (if available)
if 'patient' in adata.obs.columns or 'sample' in adata.obs.columns:
    sample_col = 'patient' if 'patient' in adata.obs.columns else 'sample'
    plt.figure(figsize=(12, 8))
    sc.pl.umap(adata, color=sample_col, legend_loc='right margin',
               title=f'UMAP - {sample_col}', show=False)
    plt.savefig(f'results/clustering/umap_{sample_col}.pdf', dpi=150, bbox_inches='tight')
    plt.close()
    print(f"   Saved: results/clustering/umap_{sample_col}.pdf")

# UMAP colored by cancer subtype (if available)
if 'subtype' in adata.obs.columns:
    plt.figure(figsize=(10, 8))
    sc.pl.umap(adata, color='subtype', legend_loc='right margin',
               title='UMAP - Cancer Subtype', show=False)
    plt.savefig('results/clustering/umap_subtype.pdf', dpi=150, bbox_inches='tight')
    plt.close()
    print("   Saved: results/clustering/umap_subtype.pdf")

# Cluster distribution
print("\n7. Cluster statistics:")
cluster_counts = adata.obs['leiden'].value_counts().sort_index()
for cluster, count in cluster_counts.items():
    pct = 100 * count / adata.n_obs
    print(f"   Cluster {cluster}: {count:,} cells ({pct:.1f}%)")

# Save clustered data
print("\n8. Saving clustered data...")
adata.write("data/brca_clustered.h5ad")
print("   Saved: data/brca_clustered.h5ad")

# Write summary
with open("results/clustering/clustering_summary.txt", "w") as f:
    f.write("=== Clustering Summary ===\n\n")
    f.write(f"Cells: {adata.n_obs:,}\n")
    f.write(f"Genes: {adata.n_vars:,}\n")
    f.write(f"PCs used: 30\n")
    f.write(f"Neighbors: 15\n")
    f.write(f"Resolution: 0.5\n")
    f.write(f"Clusters found: {n_clusters}\n\n")
    f.write("Cluster distribution:\n")
    for cluster, count in cluster_counts.items():
        pct = 100 * count / adata.n_obs
        f.write(f"  Cluster {cluster}: {count:,} ({pct:.1f}%)\n")
    
    if 'celltype_major' in adata.obs.columns:
        f.write("\nCell types in dataset:\n")
        for ct, count in adata.obs['celltype_major'].value_counts().items():
            pct = 100 * count / adata.n_obs
            f.write(f"  {ct}: {count:,} ({pct:.1f}%)\n")

print("   Saved: results/clustering/clustering_summary.txt")

print("\n=== Clustering Complete ===")
