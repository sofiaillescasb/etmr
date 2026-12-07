library(BPCells)
library(Seurat)
library(dplyr)
library(tibble)
library(qs2)
library (ggplot2)

merged_reference  <- qs_read(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference.qs2", 
  nthreads = 7)

cv_results <- qs_read(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/output/query/cv_results.qs2",
  nthreads = 7
)

cells_to_keep <- unique(unlist(lapply(cv_results, function(n) union(n$ref_cells, n$quer_cells))))

# An object of class Seurat 
# 63381 features across 1815760 samples within 1 assay 
# Active assay: RNA (63381 features, 0 variable features)
# 1 layer present: counts

merged_reference  <- subset(merged_reference, cells = cells_to_keep)
merged_reference$collapsed_birth <- ifelse(merged_reference$dev_stage == "Fetal", "prebirth", "postbirth")
merged_reference$id <- droplevels(merged_reference$id)


# An object of class Seurat 
# 63381 features across 140954 samples within 1 assay 
# Active assay: RNA (63381 features, 0 variable features)
# 1 layer present: counts

holdout <- qs_read("/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference_holdout.qs2", 
                   nthreads = 7)

holdout$collapsed_birth <- ifelse(holdout$dev_stage == "Fetal", "prebirth", "postbirth")
# table(holdout$collapsed_birth)
# postbirth  prebirth 
# 9884     13718 

holdout[["RNA"]] <- split(holdout[["RNA"]], f = holdout$id)
holdout <- NormalizeData(holdout)
holdout <- JoinLayers(holdout)

################################build full reference#########################################

out_dir <- "/media/sofia/TOSHIBA EXT/developing_human_brain"

# normal preprocess
DefaultAssay(merged_reference) <- "RNA"
merged_reference[["RNA"]] <- split(merged_reference[["RNA"]], f = merged_reference$id)
merged_reference <- NormalizeData(merged_reference, verbose = FALSE)
merged_reference <- FindVariableFeatures(merged_reference, nfeatures = 2000, verbose = FALSE)

# integration and dimensionality reduction

merged_reference <- ScaleData(merged_reference, verbose = FALSE)
merged_reference <- RunPCA(merged_reference, npcs = 50, verbose = FALSE)

elbow_plot <- ElbowPlot(merged_reference, ndims = 50) + 
  ggtitle("Elbow plot of PCA from all reference and query folds")
ggsave("/media/sofia/TOSHIBA EXT/developing_human_brain/plots/elbow_plot_combined_ref.jpeg",
       elbow_plot, width = 9, height = 7, units = "in")

merged_reference <- IntegrateLayers(
  object = merged_reference,
  assay = "RNA",
  method = SeuratWrappers::FastMNNIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.mnn",
  verbose = FALSE
)

merged_reference <- RunUMAP(
  merged_reference,
  reduction = "integrated.mnn",
  dims = 1:30,
  return.model = TRUE,
  verbose = FALSE
)

merged_reference$gestational_age <- gsub("ga","",merged_reference$gestational_age)
merged_reference$gestational_age <- gsub("14-15","14.5",merged_reference$gestational_age)
merged_reference$gestational_age <- round(as.numeric(merged_reference$gestational_age))

char_region <- as.character(merged_reference$region)

merged_reference$harmonized_region <- case_when(
  grepl("Cer|Pons|Cerebellum|Medulla|Hindbrain", char_region) ~ "Hindbrain",
  grepl("BA8|BA9|Cort| cort|PFC", char_region) ~ "Cortex",
  grepl("Mid| mid|Mesencephalon", char_region) ~ "Midbrain",
  grepl("Tha|Diencephalon|Hypothalamus|Subcort", char_region) ~ "Diencephalon_Subcortex",
  grepl("Hip", char_region) ~ "Hippocampus",
  grepl("Brain|Head", char_region) ~ "Ambiguous",
  grepl("Striatum|Caudate-Putamen", char_region) ~ "Striatum",
  grepl("Tel|Forebrain", char_region) ~ "Forebrain",
  TRUE ~ char_region
)

merged_reference$postbirth_age <- ifelse(
  merged_reference$postbirth_age %in% c("2yr", "3yr"),
  as.numeric(gsub("yr", "", merged_reference$postbirth_age)) * 365,
  as.numeric(gsub("d", "", merged_reference$postbirth_age)))
  

ummap1 <- DimPlot(merged_reference, 
        reduction = "umap", 
        group.by = c(
          "dataset", 
          "harmonized_region", 
          "harmonized_cell_type", 
          "collapsed_birth", 
          "gestational_age",
          "postbirth_age"
          ),
        raster = FALSE)

ggsave("/media/sofia/TOSHIBA EXT/developing_human_brain/plots/full_umap_1.jpeg",
       ummap1, width = 22, height = 12, units = "in")

merged_reference <- JoinLayers(merged_reference)

anchors <- FindTransferAnchors(
  reference = merged_reference,
  query = holdout,
  reference.assay = "RNA",
  query.assay = "RNA",
  normalization.method = "LogNormalize",
  reduction = "pcaproject",
  dims = 1:30,
  verbose = TRUE,
  reference.reduction = "pca"
)

print("Saving anchors...")

qs_save(anchors, "/media/sofia/TOSHIBA EXT/developing_human_brain/anchors_full.qs2", nthreads = 7)


print("Projecting on reference...")

holdout <- MapQuery(
  anchorset = anchors,
  query = holdout,
  reference = merged_reference,
  refdata = list(DevStage = "collapsed_birth",
                 Celltype = "harmonized_cell_type",
                 Region = "harmonized_region"),
  reference.dims = 1:30,
  reduction.model = "umap",
  verbose = FALSE
)

char_region <- as.character(holdout$region)

holdout$harmonized_region <- case_when(
  grepl("Cer|Pons|Cerebellum|Medulla|Hindbrain", char_region) ~ "Hindbrain",
  grepl("BA8|BA9|Cort| cort|PFC", char_region) ~ "Cortex",
  grepl("Mid| mid|Mesencephalon", char_region) ~ "Midbrain",
  grepl("Tha|Diencephalon|Hypothalamus|Subcort", char_region) ~ "Diencephalon_Subcortex",
  grepl("Hip", char_region) ~ "Hippocampus",
  grepl("Brain|Head", char_region) ~ "Ambiguous",
  grepl("Striatum|Caudate-Putamen", char_region) ~ "Striatum",
  grepl("Tel|Forebrain", char_region) ~ "Forebrain",
  TRUE ~ char_region
)

holdout_umap <- DimPlot(
  holdout, 
  group.by = c(
    "predicted.Region",
    "harmonized_region",
    "predicted.Celltype", 
    "harmonized_cell_type",
    "predicted.DevStage",
    "collapsed_birth"), 
  reduction = "ref.umap",
  ncol = 2
  )

ggsave("/media/sofia/TOSHIBA EXT/developing_human_brain/plots/full_umap_holdout.jpeg",
       holdout_umap, width = 18, height = 21, units = "in")

source("~/Projects/etmr/defaria/scripts/functions.R")  

holdout_hists <- plot_hist(holdout@meta.data, "harmonized_cell_type", "predicted.Celltype") +
plot_hist(holdout@meta.data, "harmonized_region", "predicted.Region") +
  patchwork::plot_layout(widths = c(2.5, 1))

ggsave("/media/sofia/TOSHIBA EXT/developing_human_brain/plots/holdout_hists.jpeg",
       holdout_hists, width = 14, height = 7, units = "in")

qs_save(holdout, "/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference_holdout.qs2", 
        nthreads = 7)

rm(holdout)
gc()

merged_reference <- FindNeighbors(
  merged_reference,
  reduction = "integrated.mnn",
  dims = 1:30,
  k.param = 25,
  verbose = TRUE)

merged_reference <- FindClusters(
  merged_reference,
  resolution = 1.6,
  verbose = FALSE,
  algorithm = 4,
  random.seed = 2026
)

qs_save(merged_reference, "/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference_int.qs2", 
        nthreads = 7)

tumor <- qs_read("/home/sofia/Projects/etmr/defaria/snRNA/data/processed/preprocessed/tumor_normalized.qs2")
DefaultAssay(tumor) <- "RNA"
tumor <- DietSeurat(tumor, assays = "RNA")
tumor <- JoinLayers(tumor)

gc()

tumor_anchors <- FindTransferAnchors(
  reference = merged_reference,
  query = tumor,
  reference.assay = "RNA",
  query.assay = "RNA",
  normalization.method = "LogNormalize",
  reduction = "pcaproject",
  dims = 1:30,
  verbose = TRUE,
  reference.reduction = "pca"
  )


tumor <- MapQuery(
  anchorset = tumor_anchors,
  query = tumor,
  reference = merged_reference,
  refdata = list(DevStage = "collapsed_birth",
                 Celltype = "harmonized_cell_type",
                 Region = "harmonized_region",
                 Cluster = "RNA_snn_res.1.6"),
  reference.dims = 1:30,
  reduction.model = "umap",
  verbose = TRUE
)

# summary(holdout$predicted.Celltype.score[holdout$collapsed_birth == "postbirth"])
# summary(holdout$predicted.Celltype.score[holdout$collapsed_birth == "prebirth"])
# 
# 
# meta <- holdout@meta.data %>%
#   mutate(cell_barcode = rownames(holdout@meta.data))
# 
# inspect_stage_errors <- function(df, stage_label, top_n_pairs = 15, n_lowest_cells = 20) {
#   sub_df <- df %>%
#     filter(.data$collapsed_birth == stage_label)
#   
#   # 1. Top misclassified (Truth -> Predicted) pairs
#   top_misclassified <- sub_df %>%
#     filter(
#       !is.na(harmonized_cell_type),
#       !is.na(predicted.Celltype),
#       predicted.Celltype != harmonized_cell_type
#     ) %>%
#     count(
#       truth = harmonized_cell_type,
#       predicted = predicted.Celltype,
#       sort = TRUE,
#       name = "n_cells"
#     ) %>%
#     mutate(
#       pct_of_stage_errors = round(100 * n_cells / sum(n_cells), 2)
#     ) %>%
#     slice_head(n = top_n_pairs)
#   
#   # 2. Lowest-scoring cells in this developmental stage
#   cols_to_show <- intersect(
#     c(
#       "cell_barcode",
#       "id",
#       "dataset",
#       "harmonized_region",
#       "harmonized_cell_type",
#       "predicted.Celltype",
#       "predicted.Celltype.score",
#       "predicted.DevStage",
#       "predicted.DevStage.score"
#     ),
#     colnames(sub_df)
#   )
#   
#   lowest_scoring_cells <- sub_df %>%
#     arrange(predicted.Celltype.score, predicted.DevStage.score) %>%
#     select(all_of(cols_to_show)) %>%
#     slice_head(n = n_lowest_cells)
#   
#   cat("\n====================================================\n")
#   cat("Stage:", stage_label, "| Total cells:", nrow(sub_df), "\n")
#   cat("Total misclassified cells:", nrow(sub_df %>% filter(predicted.Celltype != harmonized_cell_type)), "\n")
#   
#   list(
#     top_misclassified = top_misclassified,
#     lowest_scoring_cells = lowest_scoring_cells
#   )
# }
# 
# prebirth_diag <- inspect_stage_errors(meta, "prebirth", top_n_pairs = 15, n_lowest_cells = 20)
# postbirth_diag <- inspect_stage_errors(meta, "postbirth", top_n_pairs = 15, n_lowest_cells = 20)
# 
# # View results
# prebirth_diag$top_misclassified
# prebirth_diag$lowest_scoring_cells
# 
# postbirth_diag$top_misclassified
# postbirth_diag$lowest_scoring_cells
  