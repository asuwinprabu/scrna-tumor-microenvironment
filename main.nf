#!/usr/bin/env nextflow

/*
 * scRNA-seq Tumor Microenvironment Analysis Pipeline
 * 
 * Author: Asuwin Rajaganesh
 * Dataset: Wu et al. 2021 Breast Cancer Atlas
 */

nextflow.enable.dsl = 2

params.input = null
params.outdir = "results"

log.info """
    ╔══════════════════════════════════════════════════════════╗
    ║   scRNA-seq Tumor Microenvironment Pipeline              ║
    ╠══════════════════════════════════════════════════════════╣
    ║   Input    : ${params.input}
    ║   Output   : ${params.outdir}
    ╚══════════════════════════════════════════════════════════╝
    """.stripIndent()

process QC_PREPROCESSING {
    publishDir "${params.outdir}/qc", mode: 'copy'
    
    input:
    path raw_data
    
    output:
    path "brca_preprocessed.h5ad", emit: preprocessed
    path "*.pdf"
    path "qc_summary.txt"
    
    script:
    """
    python ${projectDir}/scripts/01_qc_preprocessing.py
    """
}

process CLUSTERING {
    publishDir "${params.outdir}/clustering", mode: 'copy'
    
    input:
    path preprocessed
    
    output:
    path "brca_clustered.h5ad", emit: clustered
    path "*.pdf"
    path "clustering_summary.txt"
    
    script:
    """
    python ${projectDir}/scripts/02_clustering.py
    """
}

process MARKER_GENES {
    publishDir "${params.outdir}/markers", mode: 'copy'
    
    input:
    path clustered
    
    output:
    path "brca_markers.h5ad", emit: markers
    path "*.pdf"
    path "*.csv"
    path "markers_summary.txt"
    
    script:
    """
    python ${projectDir}/scripts/03_marker_genes.py
    """
}

process CELL_ANNOTATION {
    publishDir "${params.outdir}/annotation", mode: 'copy'
    
    input:
    path markers
    
    output:
    path "brca_final.h5ad"
    path "*.pdf"
    path "*.csv"
    path "final_summary.txt"
    
    script:
    """
    python ${projectDir}/scripts/04_cell_annotation.py
    """
}

workflow {
    raw_data = Channel.fromPath(params.input)
    
    QC_PREPROCESSING(raw_data)
    CLUSTERING(QC_PREPROCESSING.out.preprocessed)
    MARKER_GENES(CLUSTERING.out.clustered)
    CELL_ANNOTATION(MARKER_GENES.out.markers)
}
