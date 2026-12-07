library(BPCells)
library(Seurat)
library(qs2)
library(tidyverse)
library(conflicted)

source("~/Projects/etmr/defaria/scripts/functions.R")  

refs <- list.files(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/output/sketch/leiden",
  full.names = TRUE, pattern = "*.qs2")

quers <- list.files(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/query",
  full.names = TRUE) 

output <- "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/output/"

n_folds <- length(quers)
n_res <- c(1.6)
k_vals <- c(25)
cv_results <- list()
umaps <- list()
hists <- list()

for (i in seq_along(1:n_folds)) {
  print("Reading data...")
  read_path <- refs[[i]]
  fold_ref <- qs_read(read_path, nthreads = 7)
  fold_ref$collapsed_birth <- ifelse(fold_ref$dev_stage == "Fetal", "prebirth", "postbirth")
  fold_quer <- qs_read(quers[[i]], nthreads = 7)
  fold_quer$collapsed_birth <- ifelse(fold_quer$dev_stage == "Fetal", "prebirth", "postbirth")
  
  print("Calculating anchors...")
  
  anchors <- FindTransferAnchors(
    reference = fold_ref,
    query = fold_quer,
    reference.assay = "sketch",
    query.assay = "RNA",
    normalization.method = "LogNormalize",
    reduction = "pcaproject",
    dims = 1:30,
    verbose = FALSE,
    reference.reduction = "pca"
  )
  
  print("Saving anchors...")
  
  qs_save(
    anchors,
    paste0(
      "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/output/sketch/leiden/anchors/fold_",
      i, 
      ".qs2"
      )
    )

  print("Projecting on reference...")
  
  fold_quer <- MapQuery(
    anchorset = anchors,
    query = fold_quer,
    reference = fold_ref,
    refdata = list(DevStage = "collapsed_birth",
                   Celltype = "harmonized_cell_type",
                   Cluster = paste0("snn_fold_", i,"_k25_res.1.6")),
    reference.dims = 1:30,
    reduction.model = "umap",
    verbose = FALSE
  )
  
  # 5. Score and store lightweight results
  pred_ids <- fold_quer$predicted.DevStage
  true_ids <- fold_quer$collapsed_birth
  valid_cells <- !is.na(pred_ids)
  iter_acc <- sum(true_ids[valid_cells] == pred_ids[valid_cells]) / sum(valid_cells)
  
  cat("Iteration", i, "Accuracy developmental stage:", round(iter_acc * 100, 2), "%\n") 
  
  pred_cts <- fold_quer$predicted.Celltype
  true_cts <- fold_quer$harmonized_cell_type
  valid_cells_ct <- !is.na(pred_cts)
  iter_acc_ct <- sum(
    true_cts[valid_cells_ct] == pred_cts[valid_cells_ct]
  ) / sum(
    valid_cells_ct
  )
  
  cat("Iteration", i, "Accuracy cell type:", round(iter_acc_ct * 100, 2), "%\n") 
  
  cv_results[[i]] <- list(
    fold = i,
    accuracy_devstage = iter_acc,
    test_samples = unique(fold_quer$id),
    predictions_devstage = data.frame(
      true_stage = true_ids,
      predicted_stage = pred_ids,
      max_score = max(fold_quer$predicted.DevStage.score),
      stringsAsFactors = FALSE),
    predictions_ct = data.frame(
      true_celltype = true_cts,
      predicted_celltype = pred_cts,
      max_score = max(fold_quer$predicted.Celltype.score),
      stringsAsFactors = FALSE
  ))
  
  print("Plotting UMAPs...")
  
  umap1 <- DimPlot(
    fold_quer, 
    reduction = "ref.umap", 
    group.by = c(
      "collapsed_birth",
      "predicted.DevStage",
      "harmonized_cell_type",
      "predicted.Celltype",
      "dataset"),
    raster = FALSE,
    ncol = 2
    )
  
  umap2 <- DimPlot(
    fold_quer, 
    reduction = "ref.umap", 
    group.by = c("predicted.Cluster"), 
    raster = FALSE, 
    label = TRUE) + 
    NoLegend()
  
  umaps[[paste0("fold_", i)]] <- umap1 + umap2
  
  ggsave(
    paste0(output, paste0("umaps/query_umap_fold_", i, "_leiden.png")),
    umaps[[paste0("fold_", i)]],
    width = 16,
    height = 16,
    units = "in"
  )
  
  print("Plotting histograms...")

  fold_quer$predicted.Cluster <- as.factor(as.numeric(fold_quer$predicted.Cluster))
  
  hists[[paste0("fold_", i)]] <- (plot_hist(
    fold_quer@meta.data, 
    "predicted.Cluster", 
    "harmonized_cell_type"
  ) + ggtitle(paste0("Histograms fold ", i, "k25r1.6"))) / plot_hist(
    fold_quer@meta.data, 
    "predicted.Cluster", 
    "dataset"
  ) / plot_hist(
    fold_quer@meta.data, 
    "predicted.Cluster", 
    "collapsed_birth"
  ) 
  
  ggsave(
    paste0(output, paste0("hists/query_hist_fold_", i, "_leiden.png")),
    hists[[paste0("fold_", i)]],
    width = 10,
    height = 14,
    units = "in"
  )
  
  print("Saving data...")
  qs_save(fold_quer, quers[[i]], nthreads = 7)
  qs_save(fold_ref, read_path, nthreads = 7)
  print("Removing this fold...")
  rm(fold_ref, fold_quer, anchors)
  gc(verbose = FALSE)
  
  print("Done.")
  
}


make_cm(cv_results, n_folds, "query")

for (i in seq_along(1:n_folds)) {
  print("Reading data...")
  
  read_path <- refs[[i]]
  fold_ref <- qs_read(read_path, nthreads = 7)
  fold_quer <- qs_read(quers[[i]], nthreads = 7)
 
  print("Saving data...")
  
  cv_results[[i]]$ref_cells <- Cells(fold_ref)
  cv_results[[i]]$query_cells <- Cells(fold_quer)
  
  print("Removing this fold...")
  
  rm(fold_ref, fold_quer)
  gc(verbose = FALSE)
  
}

cv_results <- setNames(cv_results, c("fold1", "fold2", "fold3", "fold4", "fold5"))

qs_save(
  cv_results,
    "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/output/query/cv_results.qs2",
  nthreads = 7
)

 