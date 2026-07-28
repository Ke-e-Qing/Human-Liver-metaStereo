# Transformed metabolomic matrices were converted into BPCells-based Seurat v5 objects for memory-efficient batch effect correction (via RPCA) and spatial clustering.

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(future)
library(BPCells)
library(vroom)

# Set max size for large dataset analysis (e.g., 500GB)
options(future.globals.maxSize = 500000000000) 

# Fix PrepDR5 function for BPCells compatibility in Seurat v5
fixed_PrepDR5 <- function(object, features = NULL, layer = 'scale.data', verbose = TRUE) {
  layer <- layer[1L]
  olayer <- layer
  layer <- SeuratObject::Layers(object = object, search = layer)
  if (is.null(layer)) {
    abort(paste0("No layer matching pattern '", olayer, "' not found. Please run ScaleData and retry"))
  }
  data.use <- SeuratObject::LayerData(object = object, layer = layer)
  features <- features %||% VariableFeatures(object = object)
  if (!length(x = features)) {
    stop("No variable features, run FindVariableFeatures() or provide a vector of features", call. = FALSE)
  }
  if (is(data.use, "IterableMatrix")) {
    features.var <- BPCells::matrix_stats(matrix=data.use, row_stats="variance")$row_stats["variance",]
  } else {
    features.var <- apply(X = data.use, MARGIN = 1L, FUN = var)
  }
  features.keep <- features[features.var > 0]
  if (!length(x = features.keep)) {
    stop("None of the requested features have any variance", call. = FALSE)
  } else if (length(x = features.keep) < length(x = features)) {
    exclude <- setdiff(x = features, y = features.keep)
    if (isTRUE(x = verbose)) {
      warning(
        "The following ", length(x = exclude),
        " features requested have zero variance; running reduction without them: ",
        paste(exclude, collapse = ', '),
        call. = FALSE, immediate. = TRUE
      )
    }
  }
  features <- features.keep
  features <- features[!is.na(x = features)]
  features.use <- features[features %in% rownames(data.use)]
  if(!isTRUE(all.equal(features, features.use))) {
    missing_features <- setdiff(features, features.use)
    if(length(missing_features) > 0) {
      warning_message <- paste("The following features were not available: ",
                               paste(missing_features, collapse = ", "), ".", sep = "")
      warning(warning_message, immediate. = TRUE)
    }
  }
  data.use <- data.use[features.use, ]
  return(data.use)
}

assignInNamespace('PrepDR5', fixed_PrepDR5, 'Seurat')

# Load individual samples
# Group A (e.g., Healthy)
data_a1 <- readRDS("a1.rds")
data_a2 <- readRDS("a2.rds")
data_a3 <- readRDS("a3.rds")
data_a4 <- readRDS("a4.rds")
data_a5 <- readRDS("a5.rds")

# Group B (e.g., NAFL) 
data_b1 <- readRDS("b1.rds")
data_b2 <- readRDS("b2.rds")
data_b3 <- readRDS("b3.rds")
data_b4 <- readRDS("b4.rds")
data_b5 <- readRDS("b5.rds")

# Group C (e.g., Borderline NASH)
data_c1 <- readRDS("c1.rds")
data_c2 <- readRDS("c2.rds")
data_c3 <- readRDS("c3.rds")
data_c4 <- readRDS("c4.rds")
data_c5 <- readRDS("c5.rds")

# Group D (e.g., NASH)
data_d1 <- readRDS("d1.rds")
data_d2 <- readRDS("d2.rds")
data_d3 <- readRDS("d3.rds")
data_d4 <- readRDS("d4.rds")

# Rename cells with sample IDs to prevent barcode collisions
data_a1 <- RenameCells(object = data_a1, add.cell.id = "a1")
data_a2 <- RenameCells(object = data_a2, add.cell.id = "a2")
data_a3 <- RenameCells(object = data_a3, add.cell.id = "a3")
data_a4 <- RenameCells(object = data_a4, add.cell.id = "a4")
data_a5 <- RenameCells(object = data_a5, add.cell.id = "a5")

data_b1 <- RenameCells(object = data_b1, add.cell.id = "b1")
data_b2 <- RenameCells(object = data_b2, add.cell.id = "b2")
data_b3 <- RenameCells(object = data_b3, add.cell.id = "b3")
data_b4 <- RenameCells(object = data_b4, add.cell.id = "b4")
data_b5 <- RenameCells(object = data_b5, add.cell.id = "b5")

data_c1 <- RenameCells(object = data_c1, add.cell.id = "c1")
data_c2 <- RenameCells(object = data_c2, add.cell.id = "c2")
data_c3 <- RenameCells(object = data_c3, add.cell.id = "c3")
data_c4 <- RenameCells(object = data_c4, add.cell.id = "c4")
data_c5 <- RenameCells(object = data_c5, add.cell.id = "c5")

data_d1 <- RenameCells(object = data_d1, add.cell.id = "d1")
data_d2 <- RenameCells(object = data_d2, add.cell.id = "d2")
data_d3 <- RenameCells(object = data_d3, add.cell.id = "d3")
data_d4 <- RenameCells(object = data_d4, add.cell.id = "d4")

# Write the counts layers to BPCells on-disk matrices
counts.mat_a1 = write_matrix_dir(mat = data_a1[["metabolite_lipid"]]$counts, dir = './data_a1_counts_BP', overwrite = FALSE)
counts.mat_a2 = write_matrix_dir(mat = data_a2[["metabolite_lipid"]]$counts, dir = './data_a2_counts_BP', overwrite = FALSE)
counts.mat_a3 = write_matrix_dir(mat = data_a3[["metabolite_lipid"]]$counts, dir = './data_a3_counts_BP', overwrite = FALSE)
counts.mat_a4 = write_matrix_dir(mat = data_a4[["metabolite_lipid"]]$counts, dir = './data_a4_counts_BP', overwrite = FALSE)
counts.mat_a5 = write_matrix_dir(mat = data_a5[["metabolite_lipid"]]$counts, dir = './data_a5_counts_BP', overwrite = FALSE)

counts.mat_b1 = write_matrix_dir(mat = data_b1[["metabolite_lipid"]]$counts, dir = './data_b1_counts_BP', overwrite = FALSE)
counts.mat_b2 = write_matrix_dir(mat = data_b2[["metabolite_lipid"]]$counts, dir = './data_b2_counts_BP', overwrite = FALSE)
counts.mat_b3 = write_matrix_dir(mat = data_b3[["metabolite_lipid"]]$counts, dir = './data_b3_counts_BP', overwrite = FALSE)
counts.mat_b4 = write_matrix_dir(mat = data_b4[["metabolite_lipid"]]$counts, dir = './data_b4_counts_BP', overwrite = FALSE)
counts.mat_b5 = write_matrix_dir(mat = data_b5[["metabolite_lipid"]]$counts, dir = './data_b5_counts_BP', overwrite = FALSE)

counts.mat_c1 = write_matrix_dir(mat = data_c1[["metabolite_lipid"]]$counts, dir = './data_c1_counts_BP', overwrite = FALSE)
counts.mat_c2 = write_matrix_dir(mat = data_c2[["metabolite_lipid"]]$counts, dir = './data_c2_counts_BP', overwrite = FALSE)
counts.mat_c3 = write_matrix_dir(mat = data_c3[["metabolite_lipid"]]$counts, dir = './data_c3_counts_BP', overwrite = FALSE)
counts.mat_c4 = write_matrix_dir(mat = data_c4[["metabolite_lipid"]]$counts, dir = './data_c4_counts_BP', overwrite = FALSE)
counts.mat_c5 = write_matrix_dir(mat = data_c5[["metabolite_lipid"]]$counts, dir = './data_c5_counts_BP', overwrite = FALSE)

counts.mat_d1 = write_matrix_dir(mat = data_d1[["metabolite_lipid"]]$counts, dir = './data_d1_counts_BP', overwrite = FALSE)
counts.mat_d2 = write_matrix_dir(mat = data_d2[["metabolite_lipid"]]$counts, dir = './data_d2_counts_BP', overwrite = FALSE)
counts.mat_d3 = write_matrix_dir(mat = data_d3[["metabolite_lipid"]]$counts, dir = './data_d3_counts_BP', overwrite = FALSE)
counts.mat_d4 = write_matrix_dir(mat = data_d4[["metabolite_lipid"]]$counts, dir = './data_d4_counts_BP', overwrite = FALSE)

# Combine Metadata
metadata = bind_rows(
  data_a1@meta.data, data_a2@meta.data, data_a3@meta.data, data_a4@meta.data, data_a5@meta.data,
  data_b1@meta.data, data_b2@meta.data, data_b3@meta.data, data_b4@meta.data, data_b5@meta.data,
  data_c1@meta.data, data_c2@meta.data, data_c3@meta.data, data_c4@meta.data, data_c5@meta.data,
  data_d1@meta.data, data_d2@meta.data, data_d3@meta.data, data_d4@meta.data
) 

# Combine Matrices
data.list = c(
  counts.mat_a1, counts.mat_a2, counts.mat_a3, counts.mat_a4, counts.mat_a5,
  counts.mat_b1, counts.mat_b2, counts.mat_b3, counts.mat_b4, counts.mat_b5,
  counts.mat_c1, counts.mat_c2, counts.mat_c3, counts.mat_c4, counts.mat_c5,
  counts.mat_d1, counts.mat_d2, counts.mat_d3, counts.mat_d4
)

# Initialize Merged Seurat Object
data <- CreateSeuratObject(counts = data.list, meta.data = metadata, assay = "metabolite_lipid")

saveRDS(object = data, file = "MSIdata_merged_BPcell_raw.Rds")

# Set Identifiers
table(data$slide)
Idents(data) = "slide"

# Standard Seurat Processing
data <- NormalizeData(data)
data <- FindVariableFeatures(data)
data <- ScaleData(data)
data <- RunPCA(data)

# RPCA Integration
data <- IntegrateLayers(
  object = data, method = RPCAIntegration,
  orig.reduction = "pca", new.reduction = "integrated.rpca", dims = 1:15
)

# Clustering & Dimension Reduction
data <- FindNeighbors(data, reduction = "integrated.rpca", dims = 1:15)
data <- RunUMAP(data, reduction = "integrated.rpca", dims = 1:15, reduction.name = "umap.rpca")
data <- FindClusters(data, resolution = 0.5, cluster.name = "rpca_clusters_res0.5")
data <- FindClusters(data, resolution = 0.4, cluster.name = "rpca_clusters_res0.4")
data <- FindClusters(data, resolution = 0.3, cluster.name = "rpca_clusters_res0.3")
data <- FindClusters(data, resolution = 0.2, cluster.name = "rpca_clusters_res0.2")

# Finalize Object Integration
data_join <- JoinLayers(data)

saveRDS(object = data_join, file = "MSIdata_V5rpcaintegrated_dim15.BPcell.Rds")

# Following analysis should adjust xy coordinate and metadata labels first
# In parallel, the internal standard (IS)-normalized matrices from all samples were merged and added to the Seurat object as a new 'ISnormalized' assay for downstream quantitative evaluation.
# Notably, all subsequent analyses were performed directly on the normalized counts slot (rather than the data slot) in Seurat, as the imported values had already been quantitative adjusted.