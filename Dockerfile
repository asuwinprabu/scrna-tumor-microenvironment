# Single-Cell RNA-seq Analysis Pipeline
FROM python:3.10-slim

LABEL maintainer="Asuwin Rajaganesh <rajaganesh.a@northeastern.edu>"
LABEL description="scRNA-seq analysis pipeline for tumor microenvironment"

# Install system dependencies
RUN apt-get update && apt-get install -y \
    gcc \
    g++ \
    && rm -rf /var/lib/apt/lists/*

# Install Python packages
RUN pip install --no-cache-dir \
    scanpy \
    anndata \
    pandas \
    numpy \
    matplotlib \
    seaborn \
    leidenalg \
    python-igraph

WORKDIR /pipeline

COPY scripts/ /pipeline/scripts/
COPY bin/ /pipeline/bin/

CMD ["python"]
