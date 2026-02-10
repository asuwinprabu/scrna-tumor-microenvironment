#!/usr/bin/env python
"""
Find Marker Genes for Each Cluster
"""

import scanpy as sc
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

print("=== Finding Marker Genes ===\n")

os.makedirs("results/markers", exist_ok=True)

# Load clustered data
print("1. Loading clustered data...")
adata = sc.read_h5ad("data/brca_clustered.h5ad")
print(f"   Loaded: {adata.n_obs:,} cells, {adata.obs['leiden'].nunique()} clusters\n")

# Find marker genes for each cluster
print("2. Finding marker genes (this may take a few minutes)...")
sc.tl.rank_genes_groups(adata, groupby='leiden', method='wilcoxon')
print("   Marker gene analysis complete\n")

# Get top markers per cluster
print("3. Extracting top markers...")
markers = sc.get.rank_genes_groups_df(adata, group=None)
markers.to_csv("results/markers/all_markers.csv", index=False)
print(f"   Saved: results/markers/all_markers.csv ({len(markers):,} gene-cluster pairs)")

# Top 10 markers per cluster
print("\n4. Top 5 markers per cluster:")
for cluster in sorted(adata.obs['leiden'].unique(), key=int):
    cluster_markers = markers[markers['group'] == cluster].head(5)
    genes = ', '.join(cluster_markers['names'].tolist())
    print(f"   Cluster {cluster}: {genes}")

# Save top markers table
top_markers = markers.groupby('group').head(10)
top_markers.to_csv("results/markers/top10_markers_per_cluster.csv", index=False)
print(f"\n   Saved: results/markers/top10_markers_per_cluster.csv")

# Dotplot of top markers
print("\n5. Creating marker gene plots...")

# Get top 3 markers per cluster for visualization
top3_per_cluster = markers.groupby('group').head(3)['names'].tolist()
# Remove duplicates while preserving order
seen = set()
top_markers_unique = [x for x in top3_per_cluster if not (x in seen or seen.add(x))]

plt.figure(figsize=(16, 10))
sc.pl.dotplot(adata, var_names=top_markers_unique[:30], groupby='leiden',
              dendrogram=False, show=False, standard_scale='var')
plt.savefig('results/markers/dotplot_markers.pdf', dpi=150, bbox_inches='tight')
plt.close()
print("   Saved: results/markers/dotplot_markers.pdf")

# Heatmap of marker genes
plt.figure(figsize=(14, 10))
sc.pl.rank_genes_groups_heatmap(adata, n_genes=5, groupby='leiden',
                                 show_gene_labels=True, show=False)
plt.savefig('results/markers/heatmap_markers.pdf', dpi=150, bbox_inches='tight')
plt.close()
print("   Saved: results/markers/heatmap_markers.pdf")

# UMAP showing expression of key marker genes
print("\n6. Plotting known cell type markers...")

# Common cell type markers
cell_markers = {
    'T cells': ['CD3D', 'CD3E', 'CD4', 'CD8A'],
    'B cells': ['CD79A', 'MS4A1', 'CD19'],
    'Myeloid': ['CD14', 'LYZ', 'CD68'],
    'NK cells': ['NKG7', 'GNLY'],
    'Epithelial': ['EPCAM', 'KRT8', 'KRT18', 'KRT19'],
    'Fibroblasts': ['COL1A1', 'DCN', 'FAP'],
    'Endothelial': ['PECAM1', 'VWF', 'CDH5']
}

# Find which markers are in our data
available_markers = []
for cell_type, genes in cell_markers.items():
    for gene in genes:
        if gene in adata.raw.var_names:
            available_markers.append(gene)

print(f"   Found {len(available_markers)} known markers in dataset")

if len(available_markers) > 0:
    # Plot up to 12 markers
    markers_to_plot = available_markers[:12]
    
    fig, axes = plt.subplots(3, 4, figsize=(20, 15))
    axes = axes.flatten()
    
    for idx, gene in enumerate(markers_to_plot):
        sc.pl.umap(adata, color=gene, ax=axes[idx], show=False,
                   use_raw=True, title=gene, color_map='viridis')
    
    # Hide empty subplots
    for idx in range(len(markers_to_plot), 12):
        axes[idx].axis('off')
    
    plt.tight_layout()
    plt.savefig('results/markers/umap_known_markers.pdf', dpi=150, bbox_inches='tight')
    plt.close()
    print("   Saved: results/markers/umap_known_markers.pdf")

# Save data with markers
print("\n7. Saving data...")
adata.write("data/brca_markers.h5ad")
print("   Saved: data/brca_markers.h5ad")

# Write summary
with open("results/markers/markers_summary.txt", "w") as f:
    f.write("=== Marker Gene Analysis Summary ===\n\n")
    f.write(f"Total marker genes identified: {len(markers):,}\n\n")
    f.write("Top 10 markers per cluster:\n\n")
    
    for cluster in sorted(adata.obs['leiden'].unique(), key=int):
        cluster_markers = markers[markers['group'] == cluster].head(10)
        f.write(f"Cluster {cluster}:\n")
        for _, row in cluster_markers.iterrows():
            f.write(f"  {row['names']}: score={row['scores']:.2f}, pval={row['pvals_adj']:.2e}\n")
        f.write("\n")

print("   Saved: results/markers/markers_summary.txt")

print("\n=== Marker Gene Analysis Complete ===")
