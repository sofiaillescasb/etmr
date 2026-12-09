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

merged_reference@meta.data <- merged_reference@meta.data |>
  mutate(
    # Unified Gestational Age (GA) in weeks (Herring convention: GA 38 = birth)
    GA_weeks = case_when(
      dataset != "Herring" ~ gestational_age + 2,
      dataset == "Herring" & collapsed_birth == "prebirth" ~ gestational_age,
      dataset == "Herring" & collapsed_birth == "postbirth"  ~ 38 + (postbirth_age / 7),
      TRUE ~ NA_real_
    ),
    # Log-transformed age for smooth visualization and regression across fetal + 0-3 yrs
    log2_GA_weeks  = log2(GA_weeks + 1)
  )

qs_save(merged_reference, "/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference_int.qs2", 
        nthreads = 7)

tumor <- qs_read("/home/sofia/Projects/etmr/defaria/snRNA/data/processed/preprocessed/tumor_normalized.qs2")
DefaultAssay(tumor) <- "RNA"
tumor <- DietSeurat(tumor, assays = "RNA")
tumor <- JoinLayers(tumor)
age <- c(
  "GSM8058157" = 31.2, 
  "GSM8058158" = 12, 
  "GSM8058159" = 30, 
  "GSM8058160" = 29, 
  "GSM8058161" = 12, 
  "GSM8058162" = 35, 
  "GSM8058163" = 48, 
  "GSM8058164" = 34, 
  "GSM8058165"= 39.6)

Idents(tumor) <- "orig.ident"

tumor@meta.data["Age"]  <- age[Idents(tumor)]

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

tumor$predicted.DevStage <- factor(tumor$predicted.DevStage, levels = c("prebirth", "postbirth"))


tumor <- TransferData(
  anchorset = tumor_anchors,
  reference = merged_reference,
  query = tumor,
  refdata = list(pred_GA = t(as.matrix(merged_reference@meta.data |> select(log2_GA_weeks)))),
  dims = 1:30
)

tumor$pred_GA_weeks <- as.numeric(
  GetAssayData(tumor, assay = "predicted_pred_GA", layer = "data")[1, ]
)

tumor$predicted.Cluster <- as.factor(
  as.numeric(
    tumor$predicted.Cluster
  )
)

library(scales)

brks <- c(3.0, 3.1, 3.2, 3.3, 3.4, 3.5)
pcw_vals <- round((2^brks) - 2, 1)

lbls <- c(
  paste0(pcw_vals[-length(pcw_vals)], " pcw"),
  paste0(">", pcw_vals[length(pcw_vals)], " pcw")
)

predicted_age_umap <- FeaturePlot(
  tumor,
  features = "pred_GA_weeks",
  reduction = "ref.umap"
) &
  scale_color_viridis_c(
    limits = c(3.0, 3.5),
    oob = scales::squish,
    breaks = brks,
    labels = lbls,
    name = "Pred. Age"
  ) & ggtitle("Predicted age (Postconception Week)")

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/predicted_age_umap.jpeg", 
  predicted_age_umap, 
  width = 8, height = 7, units = "in")
##################################tumor region#########################################################3

brain_location <- setNames(c("right fronto-temporal",
                             "cerebello-pontine angle",
                             "posterior fossa",
                             "posterior fossa",
                             "supratentorial",
                             "supratentorial",
                             "frontal",
                             "supratentorial", 
                             "supratentorial"), c("KK22-H-225",
                                                  "KK22-H-226",
                                                  "KK22-H-227",
                                                  "KK23-H-507",
                                                  "KK23-H-508",
                                                  "KK23-H-509",
                                                  "KK23-H-510",
                                                  "KK23-H-511",
                                                  "KK23-H-512"
                             ))


Idents(tumor) <- "Sample_ID"

tumor@meta.data["actual_region"]  <- brain_location[as.factor(Idents(tumor))]

region_tumor_umap <- DimPlot(
  tumor, 
  group.by = c("predicted.Region", "actual_region"), 
  reduction = "ref.umap"
)

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/region_tumor_umap.jpeg", 
  region_tumor_umap, 
  width = 14, height = 7, units = "in")
##################################tumor cell type#########################################################3
ct_tumor_umap <- DimPlot(
  tumor, 
  group.by = c("predicted.Celltype", "by_group_celltypes"), 
  reduction = "ref.umap"
)

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/ct_tumor_umap.jpeg", 
  ct_tumor_umap, 
  width = 14, height = 7, units = "in")
##################################tumor age#########################################################3
age_tumor_umap <- DimPlot(
  tumor, 
  group.by = c("predicted.DevStage", "Age"), 
  reduction = "ref.umap"
) + ggtitle("Actual Age (months)")

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/age_tumor_umap.jpeg", 
  age_tumor_umap, 
  width = 14, height = 7, units = "in")
##################################tumor cluster#########################################################3
cluster_tumor_umap <- DimPlot(
  tumor, 
  group.by = "predicted.Cluster", 
  reduction = "ref.umap",
  label = TRUE
) + NoLegend()
    
ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/cluster_tumor_umap.jpeg", 
  cluster_tumor_umap, 
  width = 8, height = 7, units = "in")

################################## violins #########################################################3
brks <- c(3.0, 3.2, 3.4, 3.6, 4.0, 5.0, 6.0)
# lbls <- paste0(round(2^brks, 1), "w")
# Or for PCW labels on the y-axis:
lbls <- paste0(round((2^brks) - 2, 1), " pcw")


tumor$id_age <- paste0(tumor$orig.ident, "_", tumor$Age, "m")
Idents(tumor) <- "id_age"

tumor_violin_age <- VlnPlot(
  tumor,
  features = "pred_GA_weeks",
  pt.size = 0,
   alpha = 0.6,
) +
  scale_y_continuous(
    breaks = brks,
    labels = lbls
  ) +
  labs(
    x = "ID",
    y = "Predicted Age (PCW)",
    title = "Predicted Developmental Age by ID"
  ) +
  NoLegend()

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/tumor_violin_age.jpeg", 
  tumor_violin_age, 
  width = 10, height = 8, units = "in")


tumor$predicted.Celltype <- droplevels(as.factor(tumor$predicted.Celltype))
Idents(tumor) <- "predicted.Celltype"

tumor_violin_ct <- VlnPlot(
  tumor,
  features = "pred_GA_weeks",
  pt.size = 0.01,
  alpha = 0.6
) +
  scale_y_continuous(
    breaks = brks,
    labels = lbls
  ) +
  labs(
    x = "Predicted Cell Type",
    y =  "Predicted Age (GA weeks)",
    title = "Predicted Cell Type by Cluster"
  ) +
  NoLegend()

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/tumor_violin_ct.jpeg", 
  tumor_violin_ct, 
  width = 14, height = 8, units = "in")

Idents(tumor) <- "by_group_celltypes"

tumor_violin_ct_annotated <- VlnPlot(
  tumor,
  features = "pred_GA_weeks",
  pt.size = 0.01,
  alpha = 0.6
) +
  scale_y_continuous(
    breaks = brks,
    labels = lbls
  ) +
  labs(
    x = "Annotated Cell Type",
    y =  "Predicted Age (GA weeks)",
    title = "Annotated Cell Type by Cluster"
  ) +
  NoLegend()

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/tumor_violin_ct_annotated.jpeg", 
  tumor_violin_ct_annotated, 
  width = 16, height = 8, units = "in")


cluster_pred_celltype <- tumor@meta.data |>
  count(predicted.Cluster, predicted.Celltype) |>
  group_by(predicted.Cluster) |>
  mutate(percentage = n / sum(n) * 100) |>
  ungroup()

majority_celltype <- cluster_pred_celltype |>
  filter(percentage >= 33) |>
  mutate(predicted.Cluster = as.character(predicted.Cluster)) |>
  select(predicted.Cluster, predicted.Celltype) |>
  deframe()

celltype_per_cell <- majority_celltype[
  as.character(tumor$predicted.Cluster)
]

names(celltype_per_cell) <- colnames(tumor)

tumor <- AddMetaData(
  tumor,
  metadata = celltype_per_cell,
  col.name = "majority_pred_celltype"
)


major_celltype_tumor_umap <- DimPlot(
  tumor, 
  group.by = "majority_pred_celltype", 
  reduction = "ref.umap",
  label = TRUE
) + NoLegend()

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/major_celltype_tumor_umap.jpeg", 
  major_celltype_tumor_umap, 
  width = 8, height = 7, units = "in")


cluster_pred_region <- tumor@meta.data |>
  count(predicted.Cluster, predicted.Region) |>
  group_by(predicted.Cluster) |>
  mutate(percentage = n / sum(n) * 100) |>
  ungroup()

cluster_pred_devstage <- tumor@meta.data |>
  count(predicted.Cluster, predicted.DevStage) |>
  group_by(predicted.Cluster) |>
  mutate(percentage = n / sum(n) * 100) |> 
  filter(percentage > 60)|>
  ungroup()

#############################histograms######################################################
tumor$pred_celltype_abbr <- gsub("Other Neurons /", "", tumor$predicted.Celltype)
tumor$by_group_celltypes_abbr <- gsub("Neurons_immature", "IN", tumor$by_group_celltypes)
tumor$by_group_celltypes_abbr <- gsub("Oligodendrocyte", "Oligo", tumor$by_group_celltypes_abbr)
tumor$by_group_celltypes_abbr <- gsub("_RGC", "", tumor$by_group_celltypes_abbr)


pred_celltype_byid <- plot_hist(tumor@meta.data, "id_age", "pred_celltype_abbr", "pred_celltype_abbr") 

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/pred_celltype_byid.jpeg", 
  pred_celltype_byid, 
  width = 12, height = 14, units = "in")

my_celltype_byid <- plot_hist(tumor@meta.data, "id_age", "by_group_celltypes_abbr", "by_group_celltypes_abbr")

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/my_celltype_byid.jpeg", 
  my_celltype_byid, 
  width = 12, height = 14, units = "in")

combined_ct_by_id <- pred_celltype_byid / my_celltype_byid

ggsave(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/combined_ct_by_id.jpeg", 
  combined_ct_by_id, 
  width = 12, height = 18, units = "in")

qs_save(
  tumor, 
  "/home/sofia/Projects/etmr/defaria/snRNA/data/processed/preprocessed/tumor_lbtransfered.qs2",
  nthreads = 7
  )
qs_save(
  tumor, 
  "/media/sofia/TOSHIBA EXT/developing_human_brain/data/tumor_lbtransfered.qs2",
  nthreads = 7
)

  