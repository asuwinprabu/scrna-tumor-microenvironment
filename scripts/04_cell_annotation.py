#!/usr/bin/env python
"""
Cell Type Annotation & Final Analysis
"""

import scanpy as sc
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import os

print("=== Cell Type Annotation & Final Analysis ===\n")

os.makedirs("results/annotation", exist_ok=True)

# Load data with markers
print("1. Loading data...")
adata = sc.read_h5ad("data/brca_markers.h5ad")
print(f"   Loaded: {adata.n_obs:,} cells\n")

# Check if we have existing annotations
if 'celltype_major' in adata.obs.columns:
    print("2. Using existing cell type annotations from Wu et al.\n")
    
    # Cell type composition
    print("   Cell type composition:")
    ct_counts = adata.obs['celltype_major'].value_counts()
    for ct, count in ct_counts.items():
        pct = 100 * count / adata.n_obs
        print(f"   - {ct}: {count:,} ({pct:.1f}%)")
    
    # Plot cell type UMAP
    plt.figure(figsize=(12, 10))
    sc.pl.umap(adata, color='celltype_major', legend_loc='right margin',
               title='Cell Types in Breast Cancer Microenvironment', 
               palette='tab20', show=False)
    plt.savefig('results/annotation/umap_celltype_final.pdf', dpi=150, bbox_inches='tight')
    plt.close()
    print("\n   Saved: results/annotation/umap_celltype_final.pdf")
    
    # Cell type by cluster
    print("\n3. Cell type distribution per cluster:")
    ct_by_cluster = pd.crosstab(adata.obs['leiden'], adata.obs['celltype_major'], normalize='index') * 100
    ct_by_cluster.to_csv("results/annotation/celltype_by_cluster.csv")
    print("   Saved: results/annotation/celltype_by_cluster.csv")
    
    # Plot composition
    plt.figure(figsize=(14, 8))
    ct_by_cluster.plot(kind='bar', stacked=True, colormap='tab20', width=0.8)
    plt.xlabel('Cluster')
    plt.ylabel('Percentage')
    plt.title('Cell Type Composition per Cluster')
    plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left')
    plt.tight_layout()
    plt.savefig('results/annotation/celltype_composition.pdf', dpi=150, bbox_inches='tight')
    plt.close()
    print("   Saved: results/annotation/celltype_composition.pdf")

# Differential expression between cell types
print("\n4. Differential expression between major cell types...")

if 'celltype_major' in adata.obs.columns:
    # Compare tumor cells vs immune cells
    major_types = adata.obs['celltype_major'].unique()
    
    if len(major_types) > 1:
        sc.tl.rank_genes_groups(adata, groupby='celltype_major', method='wilcoxon')
        
        # Save DE results
        de_results = sc.get.rank_genes_groups_df(adata, group=None)
        de_results.to_csv("results/annotation/de_by_celltype.csv", index=False)
        print("   Saved: results/annotation/de_by_celltype.csv")
        
        # Plot top DE genes
        plt.figure(figsize=(16, 12))
        sc.pl.rank_genes_groups_dotplot(adata, n_genes=5, show=False)
        plt.savefig('results/annotation/dotplot_celltype_de.pdf', dpi=150, bbox_inches='tight')
        plt.close()
        print("   Saved: results/annotation/dotplot_celltype_de.pdf")

# Cancer subtype analysis (if available)
if 'subtype' in adata.obs.columns:
    print("\n5. Cancer subtype analysis...")
    
    subtype_counts = adata.obs['subtype'].value_counts()
    print("   Subtypes in dataset:")
    for st, count in subtype_counts.items():
        pct = 100 * count / adata.n_obs
        print(f"   - {st}: {count:,} ({pct:.1f}%)")
    
    plt.figure(figsize=(12, 10))
    sc.pl.umap(adata, color='subtype', legend_loc='right margin',
               title='Breast Cancer Subtypes', show=False)
    plt.savefig('results/annotation/umap_subtype.pdf', dpi=150, bbox_inches='tight')
    plt.close()
    print("   Saved: results/annotation/umap_subtype.pdf")

# Generate final summary statistics
print("\n6. Generating final summary...")

# Count cells per patient/sample if available
sample_col = None
for col in ['patient', 'orig.ident', 'sample']:
    if col in adata.obs.columns:
        sample_col = col
        break

summary_stats = {
    'Total cells': adata.n_obs,
    'Total genes': adata.n_vars,
    'Number of clusters': adata.obs['leiden'].nunique(),
}

if 'celltype_major' in adata.obs.columns:
    summary_stats['Cell types'] = adata.obs['celltype_major'].nunique()

if sample_col:
    summary_stats['Patients/Samples'] = adata.obs[sample_col].nunique()

if 'subtype' in adata.obs.columns:
    summary_stats['Cancer subtypes'] = adata.obs['subtype'].nunique()

# Write final summary
with open("results/annotation/final_summary.txt", "w") as f:
    f.write("=" * 50 + "\n")
    f.write("BREAST CANCER scRNA-seq ANALYSIS SUMMARY\n")
    f.write("Dataset: Wu et al. 2021 Nature Genetics\n")
    f.write("=" * 50 + "\n\n")
    
    f.write("DATASET OVERVIEW\n")
    f.write("-" * 30 + "\n")
    for key, val in summary_stats.items():
        f.write(f"{key}: {val:,}\n")
    
    if 'celltype_major' in adata.obs.columns:
        f.write("\nCELL TYPE COMPOSITION\n")
        f.write("-" * 30 + "\n")
        for ct, count in adata.obs['celltype_major'].value_counts().items():
            pct = 100 * count / adata.n_obs
            f.write(f"{ct}: {count:,} ({pct:.1f}%)\n")
    
    if 'subtype' in adata.obs.columns:
        f.write("\nCANCER SUBTYPES\n")
        f.write("-" * 30 + "\n")
        for st, count in adata.obs['subtype'].value_counts().items():
            pct = 100 * count / adata.n_obs
            f.write(f"{st}: {count:,} ({pct:.1f}%)\n")
    
    f.write("\nCLUSTER DISTRIBUTION\n")
    f.write("-" * 30 + "\n")
    for cluster, count in adata.obs['leiden'].value_counts().sort_index().items():
        pct = 100 * count / adata.n_obs
        f.write(f"Cluster {cluster}: {count:,} ({pct:.1f}%)\n")
    
    f.write("\n" + "=" * 50 + "\n")
    f.write("OUTPUT FILES\n")
    f.write("=" * 50 + "\n")
    f.write("results/qc/ - Quality control plots\n")
    f.write("results/clustering/ - UMAP and cluster analysis\n")
    f.write("results/markers/ - Marker genes per cluster\n")
    f.write("results/annotation/ - Cell type annotations\n")

print("   Saved: results/annotation/final_summary.txt")

# Save final annotated data
print("\n7. Saving final dataset...")
adata.write("data/brca_final.h5ad")
print("   Saved: data/brca_final.h5ad")

print("\n" + "=" * 50)
print("=== Analysis Complete! ===")
print("=" * 50)
