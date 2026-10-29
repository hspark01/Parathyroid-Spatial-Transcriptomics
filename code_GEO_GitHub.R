################################################################################
# Spatial transcriptomics analysis of parathyroid tissues
# Author: Yeonju Seo
# Date: 2026-10-27
#
# Workflow:
#   1. Data loading
#   2. Quality control 
#   3. metadata annotation
#   4. First-stage: Global SCTransform normalization and CCA integration
#   5. Global clustering and marker identification
#   6. Second-stage: integration strategy into endocrine and non-endocrine compartments
#   7. Compartment-specific SCTransform normalization, Harmony integration,
#      clustering, and marker identification
################################################################################


# ==============================================================================
# 0. Load required packages
# ==============================================================================

library(Seurat)
library(SeuratData)
library(dplyr)
library(patchwork)
library(SingleR)
library(celldex)


# ==============================================================================
# 1. Load Visium spatial transcriptomics data
# ==============================================================================

# Download all 30 processed files (5 per sample) from the GEO accession and
# place them together in a directory named "processed" next to this script.
# Run this script with the GitHub repository as the working directory.
# GEO processed files use flat sample-prefixed filenames (ST01_*, ..., ST06_*).
# Seurat::Load10X_Spatial expects a separate 10x directory per sample, with
# the H5 file at its root and image/position files inside "spatial/".
# The following helper reconstructs that directory layout without modifying
# the downloaded files. The reconstructed directories are stored under
# "visium_input/" and can be excluded from Git via .gitignore.

processed_dir <- "processed"
visium_dir <- "visium_input"

samples_batch1 <- c("ST01", "ST02", "ST03", "ST04")
samples_batch2 <- c("ST06", "ST05")  # Preserve original sample order
sample_names <- c(samples_batch1, samples_batch2)

prepare_visium_sample <- function(sample_id) {
  dest <- file.path(visium_dir, sample_id)
  spatial_dest <- file.path(dest, "spatial")
  dir.create(spatial_dest, recursive = TRUE, showWarnings = FALSE)

  file_map <- c(
    "filtered_feature_bc_matrix.h5" = "filtered_feature_bc_matrix.h5",
    "scalefactors_json.json" = "spatial/scalefactors_json.json",
    "tissue_hires_image.png" = "spatial/tissue_hires_image.png",
    "tissue_lowres_image.png" = "spatial/tissue_lowres_image.png",
    "tissue_positions.csv" = "spatial/tissue_positions.csv"
  )

  for (suffix in names(file_map)) {
    source_file <- file.path(processed_dir, paste0(sample_id, "_", suffix))
    target_file <- file.path(dest, unname(file_map[[suffix]]))
    if (!file.exists(source_file)) {
      stop("Missing GEO processed file: ", source_file)
    }
    if (!file.exists(target_file)) {
      if (!file.copy(source_file, target_file)) {
        stop("Could not copy ", source_file, " to ", target_file)
      }
    }
  }
  dest
}

sample_dirs <- setNames(
  vapply(sample_names, prepare_visium_sample, character(1)),
  sample_names
)

seurat_list <- lapply(sample_names, function(sample_id) {
  Load10X_Spatial(
    data.dir = sample_dirs[[sample_id]],
    filename = "filtered_feature_bc_matrix.h5",
    slice = sample_id
  )
})

for (i in seq_along(seurat_list)) {
  seurat_list[[i]]$sample <- sample_names[i]
}

seurat_obj <- merge(
  x = seurat_list[[1]],
  y = seurat_list[2:6],
  add.cell.ids = sample_names
)

seurat_obj

# ==============================================================================
# 2. Quality control and preprocessing
# ==============================================================================

# ------------------------------------------------------------------------------
# 2.1 Pre-QC distributions
# ------------------------------------------------------------------------------

hist(
  seurat_obj$nCount_Spatial,
  breaks = 200,
  col = "lightgray",
  border = "black",
  main = "Expression sum per spot (nCount_Spatial)",
  xlab = "Total expression",
  ylab = "Frequency",
  xlim = c(0, 80000)
)


hist(
  seurat_obj$nFeature_Spatial,
  breaks = 100,
  col = "lightgray",
  border = "black",
  main = "Distribution of detected genes per spatial spot",
  xlab = "Number of detected genes",
  ylab = "Frequency",
  xlim = c(0, 10000)
)


# ------------------------------------------------------------------------------
# 2.2 Calculate mitochondrial transcript percentage
# ------------------------------------------------------------------------------

seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
  seurat_obj,
  pattern = "^MT-",
  assay = "Spatial"
)


# ------------------------------------------------------------------------------
# 2.3 Filter low-quality spatial spots
# ------------------------------------------------------------------------------

seurat_list_afterQC2 <- lapply(
  seurat_list,
  function(x) {
    
    subset(
      x,
      subset = nFeature_Spatial > 500
    )
  }
)


seurat_obj_afterQC2 <- merge(
  x = seurat_list_afterQC2[[1]],
  y = seurat_list_afterQC2[2:6],
  add.cell.ids = sample_names
)

# ==============================================================================
# 3. Add sample-level metadata
# ==============================================================================

# ------------------------------------------------------------------------------
# 3.1 Batch information
# ------------------------------------------------------------------------------

seurat_obj_afterQC2$batch <- ifelse(
  seurat_obj_afterQC2$sample %in% c(
    "ST01",
    "ST02",
    "ST03",
    "ST04"
  ),
  "batch1",
  "batch2"
)


# ------------------------------------------------------------------------------
# 3.2 Clinical group information
# ------------------------------------------------------------------------------

seurat_obj_afterQC2$Group <- case_when(
  seurat_obj_afterQC2$sample %in%
    c("ST01", "ST02") ~ "APT",
  
  seurat_obj_afterQC2$sample %in%
    c("ST03", "ST04") ~ "CDC73pos_Cancer",
  
  seurat_obj_afterQC2$sample ==
    "ST05" ~ "CDC73neg_Cancer",
  
  seurat_obj_afterQC2$sample ==
    "ST06" ~ "Normal"
)


table(
  seurat_obj_afterQC2$sample,
  seurat_obj_afterQC2$batch
)

table(seurat_obj_afterQC2$sample)
table(seurat_obj_afterQC2$Group)


obj <- seurat_obj_afterQC2

#obj <- readRDS("../data/visium_seurat_obj_afterQC2_500.rds")

# ==============================================================================
# 4. First-stage: Global normalization and CCA integration
# ==============================================================================

# ------------------------------------------------------------------------------
# 4.1 Join and split Spatial assay layers by sample
# ------------------------------------------------------------------------------

obj[["Spatial"]] <- JoinLayers(
  obj[["Spatial"]]
)

obj[["Spatial"]] <- split(
  obj[["Spatial"]],
  f = obj$sample
)


# ------------------------------------------------------------------------------
# 4.2 SCTransform normalization
# ------------------------------------------------------------------------------
library(future)
options(future.globals.maxSize = 30000*1024^2)

obj <- SCTransform(
  obj,
  assay = "Spatial",
  vst.flavor = "v2",
  method = "glmGamPoi"
)


# ------------------------------------------------------------------------------
# 4.3 Principal component analysis
# ------------------------------------------------------------------------------

obj <- RunPCA(
  obj,
  npcs = 20,
  verbose = FALSE
)


# ------------------------------------------------------------------------------
# 4.4 CCA integration
# ------------------------------------------------------------------------------

obj <- IntegrateLayers(
  object = obj,
  method = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  normalization.method = "SCT",
  verbose = FALSE
)


# ------------------------------------------------------------------------------
# 4.5 UMAP and global clustering
# ------------------------------------------------------------------------------

obj <- RunUMAP(
  obj,
  dims = 1:12,
  reduction = "integrated.cca",
  reduction.name = "umap.cca"
)


obj <- FindNeighbors(
  obj,
  dims = 1:12,
  reduction = "integrated.cca"
)


obj <- FindClusters(
  obj,
  resolution = 0.1,
  cluster.name = "cca_clusters"
)


# ==============================================================================
# 5. Marker gene identification for global clusters
# ==============================================================================

prep_FindMarkers <- function(
    object,
    num_slices = length(object@assays$SCT@SCTModel.list)
) {
  
  for (i in seq_len(num_slices)) {
    
    slot(
      object = object@assays$SCT@SCTModel.list[[i]],
      name = "umi.assay"
    ) <- "Spatial"
  }
  
  object <- PrepSCTFindMarkers(
    object
  )
  
  return(object)
}


obj <- prep_FindMarkers(
  obj
)


# ------------------------------------------------------------------------------
# 5.2 Identify positive cluster markers
# ------------------------------------------------------------------------------

Idents(obj) <- "cca_clusters"


markers_total <- FindAllMarkers(
  obj,
  only.pos = TRUE,
  min.pct = 0.1,
  recorrect_umi = FALSE
)


top10_total <- markers_total %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()


DoHeatmap(
  obj,
  features = top10_total$gene
) +
  NoLegend()


# ==============================================================================
# 6. Second-stage: integration strategy
#
# Global clusters were first separated into endocrine and non-endocrine
# compartments. Each compartment was then independently re-normalized,
# re-integrated, and re-clustered.
# ==============================================================================

# ------------------------------------------------------------------------------
# 6.1 Define endocrine and non-endocrine compartments
#
# Global CCA cluster 0 was designated as the endocrine compartment.
# All remaining clusters were grouped as the non-endocrine compartment.
# ------------------------------------------------------------------------------

obj$celltype <- ifelse(
  obj$cca_clusters == "0",
  "endocrine",
  "non_endocrine"
)


endocrine_obj <- subset(
  obj,
  subset = cca_clusters == "0"
)


others_obj <- subset(
  obj,
  subset = cca_clusters != "0"
)


# ==============================================================================
# 7. Endocrine compartment analysis
# ==============================================================================

# ------------------------------------------------------------------------------
# 7.1 Re-normalization
# ------------------------------------------------------------------------------

endocrine_obj[["Spatial"]] <- JoinLayers(
  endocrine_obj[["Spatial"]]
)

endocrine_obj[["Spatial"]] <- split(
  endocrine_obj[["Spatial"]],
  f = endocrine_obj$sample
)


endocrine_obj <- SCTransform(
  endocrine_obj,
  assay = "Spatial",
  vst.flavor = "v2",
  method = "glmGamPoi"
)


# ------------------------------------------------------------------------------
# 7.2 PCA and Harmony integration
# ------------------------------------------------------------------------------

endocrine_obj <- RunPCA(
  endocrine_obj,
  npcs = 20,
  verbose = FALSE
)


endocrine_obj <- IntegrateLayers(
  object = endocrine_obj,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  normalization.method = "SCT",
  verbose = FALSE
)




# ------------------------------------------------------------------------------
# 7.3 UMAP and clustering
# ------------------------------------------------------------------------------

endocrine_obj <- RunUMAP(
  endocrine_obj,
  dims = 1:10,
  reduction = "harmony",
  reduction.name = "umap.harmony"
)


endocrine_obj <- FindNeighbors(
  endocrine_obj,
  dims = 1:10,
  reduction = "harmony"
)


endocrine_obj <- FindClusters(
  endocrine_obj,
  resolution = 0.1,
  cluster.name = "harmony_clusters"
)

DimPlot(
  endocrine_obj,
  label = TRUE,
  label.size = 5,
  #group.by = "sample",
  reduction = "umap.harmony",
  alpha = 0.5
) +
  ggplot2::labs(
    x = "umap_1",
    y = "umap_2"
  ) +
  ggplot2::theme(
    plot.title = ggplot2::element_blank(),
    axis.title = ggplot2::element_text(
      size = 18,
      face = "bold"
    ),
    axis.text = ggplot2::element_text(
      size = 13,
      face = "bold"
    )
  )
# ------------------------------------------------------------------------------
# 7.4 Marker gene identification
# ------------------------------------------------------------------------------

endocrine_obj <- prep_FindMarkers(
  endocrine_obj
)


Idents(endocrine_obj) <- "harmony_clusters"


markers_endo <- FindAllMarkers(
  endocrine_obj,
  only.pos = TRUE,
  min.pct = 0.1,
  recorrect_umi = FALSE
)


top10_endo <- markers_endo %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()


#endocrine_obj <- readRDS("../visium_seurat_obj12_endocrine_obj.rds")

##others2
DoHeatmap(
  endocrine_obj,
  features = top10_endo$gene
) +  scale_fill_gradientn(
  colors = c(
    "#8DD3E7",
    "white",
    "#B23AEE"
  ),
  values = scales::rescale(
    c(-1, 0, 1)
  )
) +
  # ggtitle("CCA clustering (resolution = 0.8)") &
  theme(
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0
    ),
    
    axis.text.y = element_text(
      size = 17,
      face = "bold",
      colour = "black"
    ),
    
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    legend.title = element_text(
      size = 11
    ),
    
    legend.text = element_text(
      size = 9
    )
  ) &
  guides(
    color = "none"
  )


# ==============================================================================
# 8. Non-endocrine compartment analysis
# ==============================================================================

# ------------------------------------------------------------------------------
# 8.1 Re-normalization
# ------------------------------------------------------------------------------

others_obj[["Spatial"]] <- JoinLayers(
  others_obj[["Spatial"]]
)

others_obj[["Spatial"]] <- split(
  others_obj[["Spatial"]],
  f = others_obj$sample
)


others_obj <- SCTransform(
  others_obj,
  assay = "Spatial",
  vst.flavor = "v2",
  method = "glmGamPoi"
)


# ------------------------------------------------------------------------------
# 8.2 PCA and Harmony integration
# ------------------------------------------------------------------------------

others_obj <- RunPCA(
  others_obj,
  npcs = 20,
  verbose = FALSE
)


ElbowPlot(
  others_obj,
  ndims = 30,
  reduction = "pca"
)


others_obj <- IntegrateLayers(
  object = others_obj,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  normalization.method = "SCT",
  verbose = FALSE
)


# ------------------------------------------------------------------------------
# 8.3 UMAP and clustering
# ------------------------------------------------------------------------------

others_obj <- RunUMAP(
  others_obj,
  dims = 1:13,
  reduction = "harmony",
  reduction.name = "umap.harmony"
)


others_obj <- FindNeighbors(
  others_obj,
  dims = 1:13,
  reduction = "harmony"
)


others_obj <- FindClusters(
  others_obj,
  resolution = 0.3,
  cluster.name = "harmony_clusters"
)


DimPlot(
  others_obj,
  label = TRUE,
  label.size = 5,
  # group.by = "sample",
  reduction = "umap.harmony",
  alpha = 0.5
) +
  ggplot2::labs(
    x = "umap_1",
    y = "umap_2"
  ) +
  ggplot2::theme(
    plot.title = ggplot2::element_blank(),
    axis.title = ggplot2::element_text(
      size = 18,
      face = "bold"
    ),
    axis.text = ggplot2::element_text(
      size = 13,
      face = "bold"
    )
  )

# ------------------------------------------------------------------------------
# 8.4 Marker gene identification
# ------------------------------------------------------------------------------

others_obj <- prep_FindMarkers(
  others_obj
)


Idents(others_obj) <- "harmony_clusters"


markers_others <- FindAllMarkers(
  others_obj,
  only.pos = TRUE,
  min.pct = 0.1,
  recorrect_umi = FALSE
)


top10_others <- markers_others %>%
  group_by(cluster) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

#others_obj <- readRDS("../data/visium_seurat_obj12_others_obj2.rds")

DoHeatmap(
  others_obj,
  features = top10_others$gene
) +
  scale_fill_gradientn(
    colors = c(
      "#8DD3E7",
      "white",
      "#B23AEE"
    ),
    values = scales::rescale(
      c(-1, 0, 1)
    )
  ) +
  # ggtitle("CCA clustering (resolution = 0.8)") &
  theme(
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0
    ),
    
    axis.text.y = element_text(
      size = 17,
      face = "bold",
      colour = "black"
    ),
    
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    legend.title = element_text(
      size = 11
    ),
    
    legend.text = element_text(
      size = 9
    )
  ) &
  guides(
    color = "none"
  )


################################################################################
# End of analysis
################################################################################