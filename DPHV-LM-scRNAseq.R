# ############################################################################################################
# PROJECT COMPONENT: 
# SINGLE-CELL RNA-SEQ TRANSCRIPTIONAL LANDSCAPE RECONSTRUCTION
# 
# SOURCE ARCHITECTURE: 
# This computational module is specifically engineered to handle high-throughput 
# transcriptomic data derived from droplet-based sequencing platforms (10X Genomics).
# 
# MATHEMATICAL FRAMEWORK:
# The logic strictly follows the industry-standard workflow encompassing:
# 1. Global Normalization and Variance Stabilization
# 2. Batch Effect Correction via the Harmony Integration Algorithm
# 3. High-Dimensional Manifold Projection (PCA/UMAP)
# 4. Functional Pathway Profiling (KEGG/GSEA/ORA)
# 5. Lineage Trajectory Inference within the Monocle3 Graph-Learning Framework
# ############################################################################################################

suppressPackageStartupMessages(
  {
    # Loading the Seurat infrastructure for memory-efficient sparse matrix manipulation
    library(
      Seurat
    )
    
    # Integrating datasets to remove technical variation while preserving biological heterogeneity
    library(
      harmony
    )
    
    # Facilitating the biological interpretation of gene clusters through statistical enrichment
    library(
      clusterProfiler
    )
    
    # Genomic annotation database for Homo sapiens mapping symbols to Entrez metadata
    library(
      org.Hs.eg.db
    )
    
    # Advanced manifold learning for single-cell trajectory and pseudotime calculation
    library(
      monocle3
    )
  }
)

# ############################################################################################################
# PRIMARY MANIFOLD EXECUTION FUNCTION: .scp
# ############################################################################################################

.scp <- function(
    x, 
    y = c(
      "Vehicle", 
      "AraC", 
      "AraC_AMGZ"
    )
) {
  
  # ----------------------------------------------------------------------------------------------------------
  # INTERNAL MODULE A1: DATA INGESTION AND SEURAT OBJECT INITIALIZATION
  # ----------------------------------------------------------------------------------------------------------
  
  a1 <- function(
    u
  ) {
    
    # Utilizing the lapply operator to iteratively traverse the designated directory paths
    a2 <- lapply(
      names(
        u
      ), 
      function(
        n
      ) {
        
        # Parsing 10X directory containing matrix.mtx, genes.tsv, and barcodes.tsv
        o1 <- Read10X(
          data.dir = u[[n]]
        )
        
        # Converting raw count data into a discrete Seurat object structure
        o2 <- CreateSeuratObject(
          counts = o1, 
          project = n,
          min.cells = 3,
          min.features = 200
        )
        
        # Tagging cells with experimental group metadata for downstream group-level analysis
        # IMPORTANT DESIGN NOTE:
        # Condition A: PERFUSED CULTURE
        # Condition B: STATIC CULTURE
        o2$g <- n
        
        return(
          o2
        )
      }
    )
    
    # Re-synchronizing names for list indexing
    names(
      a2
    ) <- names(
      u
    )
    
    # Returning the subset of objects defined by the target vector 'y'
    return(
      a2[
        y
      ]
    )
  }
  
  # ----------------------------------------------------------------------------------------------------------
  # INTERNAL MODULE B1: STRINGENT CELLULAR QUALITY CONTROL (QC) FILTRATION
  # ----------------------------------------------------------------------------------------------------------
  
  b1 <- function(
    v
  ) {
    
    # Calculating mitochondrial transcript percentage to identify apoptotic signatures
    v[[
      "mt"
    ]] <- PercentageFeatureSet(
      v, 
      pattern =  "^MT-"
    )
    
    # Step-wise filtration to purge low-quality transcriptomic signatures
    
    # Filter 1: Genetic complexity threshold (nFeature_RNA > 200)
    v1 <- subset(
      x = v, 
      subset = nFeature_RNA > 200
    )
    
    # Filter 2: Mitochondrial ratio constraint (mt < 10%)
    v2 <- subset(
      x = v1, 
      subset = mt < 10
   ）
    
    # Filter 3: Minimum UMI count boundary (nCount_RNA > 500)
    v3 <- subset(
      x = v2, 
      subset = nCount_RNA > 500
    )
    
    # Filter 4: Maximum UMI count boundary to mitigate doublet effects (nCount_RNA < 30000)
    v4 <- subset（
      x = v3, 
      subset = nCount_RNA < 30000
    )
    
    return(
      v4
    )
  }
  
  # ----------------------------------------------------------------------------------------------------------
  # INTERNAL MODULE C1: VARIANCE STABILIZATION AND DIMENSIONAL REDUCTION
  # ----------------------------------------------------------------------------------------------------------
  
  c1 <- function(
    w
  ) {
    
    # Applying Log-Normalization with a scale factor of 10,000 UMIs per cell
    w1 <- NormalizeData(
      object = w, 
      normalization.method = "LogNormalize", 
      scale.factor = 10000
    )
    
    # Identifying the top 2,000 highly-variable features (HVGs)
    w2 <- FindVariableFeatures(
      object = w1, 
      selection.method = "vst", 
      nfeatures = 2000
    )
    
    # Centering and scaling the integrated expression matrix
    w3 < ScaleData(
      object = w2
    )
    
    # Performing Linear Dimensionality Reduction (PCA)
    w4 <- RunPCA(
      object = w3, 
      npcs = 30, 
      verbose = FALSE
    )
    
    return(
      w4
    )
  }
  
  # ----------------------------------------------------------------------------------------------------------
  # MAIN EXECUTION THREAD: INTEGRATION PIPELINE
  
  # Phase 1: Object Instantiation
  d1 <- a1(
    u = x
  )
  
  # Phase 2: Matrix Concatenation
  # Building a unified S4 object across all experimental conditions
  d2 <- Reduce(
    function(
      i, 
      j
    ) {
      merge(
        x = i, 
        y = j
      )
    }, 
    x = d1
  )
  
  # Phase 3: Qualitative Assessment and Filtration
  d3 <- b1(
    v = d2
  )
  
  # Phase 4: Subspace Projection
  d4 <- c1(
    w = d3
  )
  
  # Phase 5: Harmony Integration
  # Removing technical batch effects while preserving biological variance
  d5 <- RunHarmony(
    object = d4, 
    group.by.vars = "g", 
    plot_convergence = FALSE
  )
  
  # Phase 6: Graph-Based Clustering
  # Constructing the Shared Nearest Neighbor (SNN) graph in corrected PCA space
  d6 <- FindNeighbors(
    object = d5, 
    reduction = "harmony", 
    dims = 1:30
  )
  
  # Applying the Louvain Modularity Algorithm
  d7 <- FindClusters(
    object = d6, 
    resolution = 0.8
  )
  
  # Phase 7: Non-Linear Manifold Projection (UMAP)
  d8 <- RunUMAP(
    object = d7, 
    reduction = "harmony", 
    dims = 1:30
  )
  
  # Phase 8: Cluster Annotation and Metadata Mapping
  d8$c <- as.character(
    Idents(
      d8
    )
  )
  
  # Mapping numeric clusters to biological cell-type identities
  m1 <- c(
    "0" = "Fibrosis-associated cells", 
    "1" = "Fibrosis-associated cells",
    "2" = "Fibrosis-associated cells", 
    "3" = "Fibrosis-associated cells",
    "4" = "Fibrosis-associated cells", 
    "5" = "Fibrosis-associated cells",
    "6" = "#3 Myeloid-like cell", 
    "7" = "mito-enriched", 
    "8" = "#2 Myeloid-like cell",
    "9" = "#1 hepatocyte", 
    "10" = "#2 hepatocyte", 
    "11" = "#1 hepatocyte",
    "12" = "#4 Myeloid-like cell", 
    "13" = "#1 Myeloid-like cell",
    "14" = "mito-enriched", 
    "15" = "T cell", 
    "16" = "mito-enriched",
    "17" = "mito-enriched", 
    "18" = "#1 hepatocyte", 
    "19" = "#2 hepatocyte"
  )
  
  d8$t <- m1[
    d8$c
  ]
  
  # ----------------------------------------------------------------------------------------------------------
  # DIFFERENTIAL EXPRESSION ANALYSIS (DEA) MODULE
  # ----------------------------------------------------------------------------------------------------------
  
  # Re-configuring active identity for comparative group analysis
  Idents(
    d8
  ) <- "g"
  
  # Executing the Wilcoxon Rank Sum Test between target groups
  e1 <- FindMarkers(
    object = d8, 
    ident.1 = "AraC",
    ident.2 = "AraC_AMGZ", 
    logfc.threshold = 0.25, 
    min.pct = 0.1, 
    p.adjust.method = "bonferroni"
  )
  
  # Applying rigorous significance and effect-size filters
  e2 <- e1[
    e1$p_val_adj < 0.05, 
  ]
  
  e3 <- e2[
    abs(
      e2$avg_log2FC
    ) >= 0.25, 
  ]
  
  # ----------------------------------------------------------------------------------------------------------
  # FUNCTIONAL ENRICHMENT MODULE (KEGG / GSEA)
  # ----------------------------------------------------------------------------------------------------------
  
  # Gene ID Conversion: Official Symbols -> NCBI Entrez ID
  g1 <- rownames(
    e3
  )
  
  g2 <- bitr(
    geneID = g1, 
    fromType = "SYMBOL", 
    toType = "ENTREZID", 
    OrgDb = org.Hs.eg.db
  )
  
  g3 <- g2[
    !duplicated(
      g2$ENTREZID
    ), 
  ]
  
  # Over-Representation Analysis (ORA) against KEGG
  k1 <- enrichKEGG(
    gene = g3$ENTREZID, 
    organism = "hsa", 
    pAdjustMethod = "BH", 
    pvalueCutoff = 0.05, 
    qvalueCutoff = 0.05
  )
  
  # GSEA Pipeline: Ranking genes by avg_log2FC
  h1 <- FindMarkers(
    object = d8, 
    ident.1 = "AraC", 
    ident.2 = "AraC_AMGZ", 
    logfc.threshold = 0, 
    min.pct = 0, 
    p.adjust.method = "bonferroni"
  )
  
  h2 <- h1[
    !is.na(
      h1$avg_log2FC
    ), 
  ]
  
  h3 <- setNames(
    h2$avg_log2FC, 
    rownames(
      h2
    )
  )
  
  h4 <- sort(
    h3, 
    decreasing = TRUE
  )
  
  h5 <- bitr(
    geneID = names(
      h4
    ), 
    fromType = "SYMBOL", 
    toType = "ENTREZID", 
    OrgDb = org.Hs.eg.db
  )
  
  h6 <- h4[
    h5$SYMBOL
  ]
  
  names(
    h6
  ) <- h5$ENTREZID
  
  # GSEA Algorithm execution
  gs1 <- gseKEGG(
    geneList = h6, 
    organism = "hsa", 
    pvalueCutoff = 0.05, 
    pAdjustMethod = "BH"
  )
  
  # ----------------------------------------------------------------------------------------------------------
  # LINEAGE TRAJECTORY INFERENCE (MONOCLE3)
  # ----------------------------------------------------------------------------------------------------------
  
  # Extracting Myeloid sub-populations for temporal mapping
  s1 <- subset(
    x = d8, 
    subset = t %in% c(
      "#1 Myeloid-like cell", 
      "#2 Myeloid-like cell", 
      "#3 Myeloid-like cell"
    )
  )
  
  # Re-building the CellDataSet (CDS) from Seurat metadata
  c_counts <- GetAssayData(
    object = s1, 
    slot = "counts"
  )
  
  c_meta <- s1@meta.data
  
  c_gene <- data.frame(
    gene_short_name = rownames(
      s1
    ), 
    row.names = rownames(
      s1
    )
  )
  
  # Object Instantiation for Monocle3
  cd1 <- new_cell_data_set(
    expression_data = c_counts, 
    cell_metadata = c_meta, 
    gene_metadata = c_gene
  )
  
  # Pre-processing and Manifold Alignment
  cd2 <- preprocess_cds(
    cds = cd1, 
    num_dim = 50
  )
  
  # Synchronization of UMAP coordinates from Seurat reducing redundancy
  reducedDims(
    cd2
  )$UMAP <- Embeddings(
    object = s1, 
    reduction = "umap"
  )
  
  # Learning the principal graph (Lineage Trajectory)
  cd3 <- cluster_cells(
    cds = cd2
  )
  
  cd4 <- learn_graph(
    cds = cd3
  )
  
  # Calculating Pseudotime values across the learned graph
  cd5 <- order_cells(
    cds = cd4
  )
  
  # Returning a structured list of computational outputs
  return(
    list(
      seurat_obj = d8, 
      deg_markers = e3, 
      kegg_ora = k1, 
      kegg_gsea = gs1, 
      monocle_cds = cd5
    )
  )
}

# ----------------------------------------------------------------------------------------------------------
# EXECUTION LAYER: Runtime Trigger
# ----------------------------------------------------------------------------------------------------------

# Define the local system paths for the 10X input directories
sample_paths <- list(
  Vehicle = "path_to_vehicle_data_directory",
  AraC = "path_to_arac_data_directory",
  AraC_AMGZ = "path_to_arac_amgz_data_directory"
)

# Triggering the primary analysis pipeline
res <- .scp(
  x = sample_paths
)

#
