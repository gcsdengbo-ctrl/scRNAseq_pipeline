# Single-Cell RNA-seq Analysis Pipeline

## Overview
This repository provides an automated R script for analyzing single-cell RNA sequencing (scRNA-seq) data from 10X Genomics. It covers the complete workflow from raw count processing to trajectory inference.

## Key Features
* **Quality Control (QC):** Filters cells based on feature counts, UMIs, and mitochondrial percentage.
* **Integration:** Removes batch effects across different groups using `Harmony`.
* **Clustering & Visualization:** Performs PCA, clustering, and UMAP projection.
* **Differential Expression Analysis:** Identifies marker genes between conditions (e.g., AraC vs. AraC_AMGZ).
* **Pathway Enrichment:** Executes KEGG Over-Representation Analysis (ORA) and GSEA.
* **Trajectory Inference:** Models cell lineage progression using `Monocle3`.

## Dependencies
Ensure you have R installed along with the following packages:
* `Seurat`
* `harmony`
* `clusterProfiler`
* `org.Hs.eg.db`
* `monocle3`

## Quick Start
The main pipeline is encapsulated in the `.scp()` function. Simply provide the directory paths to your standard 10X output files (which should contain `matrix.mtx`, `genes.tsv`, and `barcodes.tsv`).

```R
# 1. Define your input data directories
sample_paths <- list(
  Vehicle = "path_to_vehicle_data",
  AraC = "path_to_arac_data",
  AraC_AMGZ = "path_to_arac_amgz_data"
)

# 2. Run the analysis pipeline
results <- .scp(x = sample_paths)
