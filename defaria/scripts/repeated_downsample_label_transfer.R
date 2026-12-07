library(BPCells)
library(Seurat)
library(dplyr)
library(tibble)
library(qs2)
library (ggplot2)

merged_reference  <- qs_read(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference.qs2", 
  nthreads = 7)


#This si the final validation set, which i will not touch from here on out
holdout_id <- c("BRC2021", "RL2108")
holdout <- subset(merged_reference, subset = id %in% holdout_id)
holdout$id <- droplevels(holdout$id)

qs_save(holdout,
  "/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference_holdout.qs2", 
  nthreads = 7)

rm(holdout)
gc()

merged_reference <- subset(merged_reference, subset = !(id %in% holdout_id))
merged_reference$id <- droplevels(merged_reference$id)

gc()

####################################5-fold cross-validation#######################

set.seed(2026)  

n_folds <- 5

all_ids <- unique(merged_reference$id)

# Randomly shuffle IDs
shuffled_ids <- sample(all_ids)

# Divide IDs into 5 folds (we want to use all the samples as testing exactly once)
folds <- split(
  shuffled_ids,
  rep(1:n_folds, length.out = length(shuffled_ids))
)

cv_results <- vector("list", n_folds)

meta_df <- merged_reference@meta.data[, c("id", "dev_stage"), drop = FALSE]
all_cells <- rownames(meta_df)

for (i in seq_along(1:n_folds)) {
  cat("\n--- CV Fold", i, "of", n_folds, "---\n")
  
  test_samples <- droplevels(folds[[i]])
  ref_samples  <- droplevels(setdiff(all_ids, test_samples))
  
  query_cells <- all_cells[meta_df$id %in% test_samples]
  ref_cells   <- all_cells[meta_df$id %in% ref_samples]
  
  # 1. Subset reference and sketch
  fold_ref <- subset(merged_reference, cells = ref_cells)
  DefaultAssay(fold_ref) <- "RNA"
  
  
  fold_ref[["RNA"]] <- split(fold_ref[["RNA"]], f = fold_ref$id)
  fold_ref <- NormalizeData(fold_ref, verbose = FALSE)
  fold_ref <- FindVariableFeatures(fold_ref, nfeatures = 2000, verbose = FALSE) 
  
  
  fold_ref <- SketchData(
    object = fold_ref,
    ncells = 1000,
    method = "LeverageScore",
    sketched.assay = "sketch",
    features = VariableFeatures(fold_ref)
  )
  
  DefaultAssay(fold_ref) <- "sketch"
  
  # 2. Process sketched assay (keep nfeatures reasonable, e.g. 2000, to limit RAM)
  fold_ref <- FindVariableFeatures(fold_ref, nfeatures = 2000, verbose = FALSE)
  fold_ref <- ScaleData(fold_ref, verbose = FALSE)
  fold_ref <- RunPCA(fold_ref, npcs = 30, verbose = FALSE)
  
  # 3. Integrate batch layers inside the training fold
  fold_ref <- IntegrateLayers(
    object = fold_ref,
    method = SeuratWrappers::FastMNNIntegration,
    orig.reduction = "pca",
    new.reduction = "integrated.mnn",
    verbose = FALSE
  )
  
  fold_ref <- RunUMAP(
    fold_ref,
    reduction = "integrated.mnn",
    dims = 1:30,
    return.model = TRUE,
    verbose = FALSE
  )
  
  # 4. Subset query and normalize for transfer
  fold_query <- subset(merged_reference, cells = query_cells)
  DefaultAssay(fold_query) <- "RNA"
  fold_query <- NormalizeData(fold_query, verbose = FALSE)
  
  qs_save(fold_ref, 
          paste0("/media/sofia/TOSHIBA EXT/developing_human_brain/downsample_ref_", 
                 i, 
                 ".qs2"), nthreads = 7)
  qs_save(fold_query, 
          paste0("/media/sofia/TOSHIBA EXT/developing_human_brain/downsample_query_", 
                 i, 
                 ".qs2"), nthreads = 7)
  
  rm(fold_ref, fold_query, anchors, predictions)
  gc(verbose = FALSE)
}

# Save CV results separately to disk so you don't lose progress if a later fold hits a snag
qs_save(
  cv_results, 
  "/media/sofia/TOSHIBA EXT/developing_human_brain/cv_results.qs2", 
  nthreads = 7
  )
  
 #Confucion matrices
 cm_list <- vector("list", n_folds)

 for (i in seq_along(1:n_folds)){ 
   for (j in seq_along(1:2)) {
   df <- cv_results[[i]][[4+j]]
   all_classes <- union(
     as.character(df$true_stage),
     as.character(df$predicted_stage)
   )
   
   cm <- table(
     Predicted = factor(df$predicted_stage, levels = all_classes),
     Actual    = factor(df$true_stage, levels = all_classes)
   )
   
  
   prop_mat <- prop.table(cm, margin = 2)
   prop_mat[is.nan(prop_mat)] <- 0
   
   cm_norm_df <- merge(
     as.data.frame(prop_mat),
     as.data.frame(cm),
     by = c("Predicted", "Actual"),
     suffixes = c(".prop", ".count")
   )
   cm_norm_df$Predicted <- factor(cm_norm_df$Predicted, levels = rownames(cm))
   cm_norm_df$Actual    <- factor(cm_norm_df$Actual,    levels = colnames(cm))
   #separate loop later ig
   cm_list[[i]][[j]] <- ggplot(cm_norm_df, aes(x = Predicted, y = Actual, fill = Freq.prop)) +
     geom_tile(color = "white", linewidth = 0.5) +
     geom_text(
       aes(label = sprintf("%.2f\n(n=%d)", Freq.prop, Freq.count)),
       size = 3
     ) +
     scale_fill_gradient(low = "#ffeef2", high = "#d81159", limits = c(0, 1)) +
     labs(
       title = paste0(
         "Fold ", 
         i, 
         " Confusion Matrix " , 
         names(cv_results[[i]])[[4+j]],
         " (Normalized by Actual Class)"),
       x = "Predicted",
       y = "Actual",
       fill = "Recall"
     ) +
     theme_minimal(base_size = 14) +
     theme(
       panel.grid = element_blank(),
       axis.text.x = element_text(angle = 45, hjust = 1)
     ) + 
     scale_y_discrete(limits = rev)
   
  ggsave(
    paste0(
    "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/confusion_matrix_", 
    i, "_", 
    names(cv_results[[i]])[[4+j]], 
    ".png"),
    width = 16,
  height = 10
  )
   } 
   }
 
 #clustering
 for (i in seq_along(1:n_folds)){ 
   for (j in seq_along(1:2)) {
     df <- cv_results[[i]][[4+j]]
     all_classes <- union(
       as.character(df$true_stage),
       as.character(df$predicted_stage)
     )
     
     cm <- table(
       Predicted = factor(df$predicted_stage, levels = all_classes),
       Actual    = factor(df$true_stage, levels = all_classes)
     )
     
     
     prop_mat <- prop.table(cm, margin = 2)
     prop_mat[is.nan(prop_mat)] <- 0
     
     cm_norm_df <- merge(
       as.data.frame(prop_mat),
       as.data.frame(cm),
       by = c("Predicted", "Actual"),
       suffixes = c(".prop", ".count")
     )
     cm_norm_df$Predicted <- factor(cm_norm_df$Predicted, levels = rownames(cm))
     cm_norm_df$Actual    <- factor(cm_norm_df$Actual,    levels = colnames(cm))
     #separate loop later ig
     cm_list[[i]][[j]] <- ggplot(cm_norm_df, aes(x = Predicted, y = Actual, fill = Freq.prop)) +
       geom_tile(color = "white", linewidth = 0.5) +
       geom_text(
         aes(label = sprintf("%.2f\n(n=%d)", Freq.prop, Freq.count)),
         size = 3
       ) +
       scale_fill_gradient(low = "#ffeef2", high = "#d81159", limits = c(0, 1)) +
       labs(
         title = paste0(
           "Fold ", 
           i, 
           " Confusion Matrix " , 
           names(cv_results[[i]])[[4+j]],
           " (Normalized by Actual Class)"),
         x = "Predicted",
         y = "Actual",
         fill = "Recall"
       ) +
       theme_minimal(base_size = 14) +
       theme(
         panel.grid = element_blank(),
         axis.text.x = element_text(angle = 45, hjust = 1)
       ) + 
       scale_y_discrete(limits = rev)
     
     ggsave(
       paste0(
         "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/confusion_matrix_", 
         i, "_", 
         names(cv_results[[i]])[[4+j]], 
         ".png"),
       width = 16,
       height = 10
     )
   } 
 }

 for (i in seq_along(1:n_folds)){ 
   for (j in seq_along(1:2)) {
     df <- cv_results[[i]][[4+j]]
     all_classes <- union(
       as.character(df$true_stage),
       as.character(df$predicted_stage)
     )
     
     cm <- table(
       Predicted = factor(df$predicted_stage, levels = all_classes),
       Actual    = factor(df$true_stage, levels = all_classes)
     )
     
     
     prop_mat <- prop.table(cm, margin = 2)
     prop_mat[is.nan(prop_mat)] <- 0
     
     cm_norm_df <- merge(
       as.data.frame(prop_mat),
       as.data.frame(cm),
       by = c("Predicted", "Actual"),
       suffixes = c(".prop", ".count")
     )
     cm_norm_df$Predicted <- factor(cm_norm_df$Predicted, levels = rownames(cm))
     cm_norm_df$Actual    <- factor(cm_norm_df$Actual,    levels = colnames(cm))
     #separate loop later ig
     cm_list[[i]][[j]] <- ggplot(cm_norm_df, aes(x = Predicted, y = Actual, fill = Freq.prop)) +
       geom_tile(color = "white", linewidth = 0.5) +
       geom_text(
         aes(label = sprintf("%.2f\n(n=%d)", Freq.prop, Freq.count)),
         size = 3
       ) +
       scale_fill_gradient(low = "#ffeef2", high = "#d81159", limits = c(0, 1)) +
       labs(
         title = paste0(
           "Fold ", 
           i, 
           " Confusion Matrix " , 
           ifelse(j==1, "Developmental Stage", "Cell type")),
         subtitle = 
         "(Normalized by Actual Class)",
         x = "Predicted",
         y = "Actual",
         fill = "Recall"
       ) +
       theme_minimal(base_size = 14) +
       theme(
         panel.grid = element_blank(),
         axis.text.x = element_text(angle = 45, hjust = 1)
       ) + 
       scale_y_discrete(limits = rev)
     
     ggsave(
       paste0(
         "/media/sofia/TOSHIBA EXT/developing_human_brain/plots/confusion_matrix_", 
         i, "_", 
         names(cv_results[[i]])[[4+j]], 
         ".png"),
       width = ifelse(j==1, 8,16),
       height = ifelse(j==1, 6,10)
     )
   } 
 }
 
 
 # Pool harmonized cell-type predictions (use "predictions_devstage" for developmental stage)
 pooled_ct <- bind_rows(
   lapply(seq_along(cv_results), function(i) {
     df <- cv_results[[i]]$predictions_ct
     df$fold <- i
     df
   })
 )
 
 # Overall accuracy across all pooled cells (excluding any NAs)
 valid <- !is.na(pooled_ct$predicted_stage) & !is.na(pooled_ct$true_stage)
 overall_acc <- mean(pooled_ct$true_stage[valid] == pooled_ct$predicted_stage[valid])
 cat("Pooled 5-fold cell-type accuracy:", round(overall_acc * 100, 2), "%\n")
 
 per_class_metrics <- pooled_ct[valid, ] %>%
   mutate(
     true_stage = as.character(true_stage),
     predicted_stage = as.character(predicted_stage)
   ) %>%
   group_by(class = true_stage) %>%
   summarise(
     n_true = n(),
     correct = sum(predicted_stage == true_stage),
     recall = correct / n_true,
     .groups = "drop"
   ) %>%
   left_join(
     pooled_ct[valid, ] %>%
       mutate(
         true_stage = as.character(true_stage),
         predicted_stage = as.character(predicted_stage)
       ) %>%
       group_by(class = predicted_stage) %>%
       summarise(
         n_pred = n(),
         tp_pred = sum(predicted_stage == true_stage),
         precision = tp_pred / n_pred,
         .groups = "drop"
       ),
     by = "class"
   ) %>%
   mutate(
     n_pred = tidyr::replace_na(n_pred, 0L),
     precision = tidyr::replace_na(precision, 0),
     f1 = ifelse(
       (precision + recall) > 0,
       2 * precision * recall / (precision + recall),
       0
     ),
     recall_pct = round(recall * 100, 1),
     precision_pct = round(precision * 100, 1),
     f1_pct = round(f1 * 100, 1)
   ) %>%
   arrange(recall_pct)
 
 print(as.data.frame(per_class_metrics[, c("class", "n_true", "n_pred", "recall_pct", "precision_pct", "f1_pct")]))
 
 ###################################devstage metrics#########################
 
 # Pool harmonized developmental predictions  
 pooled_ds <- bind_rows(
   lapply(seq_along(cv_results), function(i) {
     df <- cv_results[[i]]$predictions_devstage
     df$fold <- i
     df
   })
 )
 
 # Overall accuracy across all pooled cells (excluding any NAs)
 valid <- !is.na(pooled_ds$predicted_stage) & !is.na(pooled_ds$true_stage)
 overall_acc <- mean(pooled_ds$true_stage[valid] == pooled_ds$predicted_stage[valid])
 cat("Pooled 5-fold dev stage accuracy:", round(overall_acc * 100, 2), "%\n")
 
 per_stage_metrics <- pooled_ds[valid, ] %>%
   mutate(
     true_stage = as.character(true_stage),
     predicted_stage = as.character(predicted_stage)
   ) %>%
   group_by(class = true_stage) %>%
   summarise(
     n_true = n(),
     correct = sum(predicted_stage == true_stage),
     recall = correct / n_true,
     .groups = "drop"
   ) %>%
   left_join(
     pooled_ds[valid, ] %>%
       mutate(
         true_stage = as.character(true_stage),
         predicted_stage = as.character(predicted_stage)
       ) %>%
       group_by(class = predicted_stage) %>%
       summarise(
         n_pred = n(),
         tp_pred = sum(predicted_stage == true_stage),
         precision = tp_pred / n_pred,
         .groups = "drop"
       ),
     by = "class"
   ) %>%
   mutate(
     n_pred = tidyr::replace_na(n_pred, 0L),
     precision = tidyr::replace_na(precision, 0),
     f1 = ifelse(
       (precision + recall) > 0,
       2 * precision * recall / (precision + recall),
       0
     ),
     recall_pct = round(recall * 100, 1),
     precision_pct = round(precision * 100, 1),
     f1_pct = round(f1 * 100, 1)
   ) %>%
   arrange(recall_pct)
 
 print(as.data.frame(per_stage_metrics[, c("class", "n_true", "n_pred", "recall_pct", "precision_pct", "f1_pct")]))
 
 #########################################################################################
 

 
 df_valid <- pooled_ct %>%
   filter(!is.na(true_stage), !is.na(predicted_stage)) %>%
   mutate(
     true_stage = as.character(true_stage),
     predicted_stage = as.character(predicted_stage)
   )
 
 # Overall accuracy on true postnatal cells only (excluding true Fetal)
 postnatal_df <- df_valid %>% filter(true_stage != "Fetal")
 postnatal_acc <- mean(postnatal_df$true_stage == postnatal_df$predicted_stage)
 
 cat(
   sprintf(
     "Postnatal-only accuracy: %.2f%% (%d / %d cells)\n",
     postnatal_acc * 100,
     sum(postnatal_df$true_stage == postnatal_df$predicted_stage),
     nrow(postnatal_df)
   )
 )
 
 # Accuracy broken down by each true postnatal stage
 postnatal_df %>%
   group_by(true_stage) %>%
   summarise(
     n_true = n(),
     correct = sum(predicted_stage == true_stage),
     acc_pct = round(correct / n_true * 100, 1),
     .groups = "drop"
   ) %>%
   print()
 
 #############################################################################################

 
 pooled_ds <- bind_rows(
   lapply(seq_along(cv_results), function(i) {
     df <- cv_results[[i]]$predictions_devstage
     df$fold <- i
     df
   })
 ) %>%
   filter(!is.na(true_stage), !is.na(predicted_stage)) %>%
   mutate(
     true_stage = as.character(true_stage),
     predicted_stage = as.character(predicted_stage)
   )
 
 # Overall developmental-stage accuracy across all pooled cells
 overall_ds_acc <- mean(pooled_ds$true_stage == pooled_ds$predicted_stage)
 cat(sprintf("Overall pooled developmental stage accuracy: %.2f%%\n", overall_ds_acc * 100))
 
 # Per-stage recall (true-stage accuracy), precision, and F1
 per_stage_metrics <- pooled_ds %>%
   group_by(stage = true_stage) %>%
   summarise(
     n_true = n(),
     correct = sum(predicted_stage == true_stage),
     recall_pct = round(correct / n_true * 100, 1),
     .groups = "drop"
   ) %>%
   left_join(
     pooled_ds %>%
       group_by(stage = predicted_stage) %>%
       summarise(
         n_pred = n(),
         tp_pred = sum(predicted_stage == true_stage),
         precision_pct = round(tp_pred / n_pred * 100, 1),
         .groups = "drop"
       ),
     by = "stage"
   ) %>%
   mutate(
     n_pred = tidyr::replace_na(n_pred, 0L),
     precision_pct = tidyr::replace_na(precision_pct, 0),
     f1_pct = ifelse(
       (recall_pct + precision_pct) > 0,
       round(2 * (recall_pct / 100) * (precision_pct / 100) / ((recall_pct + precision_pct) / 100) * 100, 1),
       0
     )
   ) %>%
   arrange(match(stage, c("Fetal", "Neonatal", "Infancy", "Childhood")))
 
 print(as.data.frame(per_stage_metrics[, c("stage", "n_true", "n_pred", "recall_pct", "precision_pct", "f1_pct")]))
 
 collapse_birth <- function(x) {
   x_chr <- as.character(x)
   dplyr::case_when(
     is.na(x_chr) ~ NA_character_,
     tolower(x_chr) == "fetal" ~ "Prenatal",
     tolower(x_chr) %in% c("neonatal", "infancy", "childhood") ~ "Postnatal",
     TRUE ~ x_chr
   )
 }
 
 pooled_birth <- pooled_ds %>%
   mutate(
     true_birth = collapse_birth(true_stage),
     pred_birth = collapse_birth(predicted_stage)
   ) %>%
   filter(!is.na(true_birth), !is.na(pred_birth))
 
 # Overall binary accuracy across all pooled cells
 overall_birth_acc <- mean(pooled_birth$true_birth == pooled_birth$pred_birth)
 cat(sprintf("Overall Prenatal vs. Postnatal accuracy: %.2f%%\n", overall_birth_acc * 100))
 
 # Per-group recall, precision, and F1
 birth_metrics <- pooled_birth %>%
   group_by(group = true_birth) %>%
   summarise(
     n_true = n(),
     correct = sum(pred_birth == true_birth),
     recall_pct = round(correct / n_true * 100, 2),
     .groups = "drop"
   ) %>%
   left_join(
     pooled_birth %>%
       group_by(group = pred_birth) %>%
       summarise(
         n_pred = n(),
         tp_pred = sum(pred_birth == true_birth),
         precision_pct = round(tp_pred / n_pred * 100, 2),
         .groups = "drop"
       ),
     by = "group"
   ) %>%
   mutate(
     n_pred = tidyr::replace_na(n_pred, 0L),
     precision_pct = tidyr::replace_na(precision_pct, 0),
     f1_pct = ifelse(
       (recall_pct + precision_pct) > 0,
       round(2 * (recall_pct / 100) * (precision_pct / 100) / ((recall_pct + precision_pct) / 100) * 100, 2),
       0
     )
   ) %>%
   arrange(match(group, c("Prenatal", "Postnatal")))
 
 print(as.data.frame(birth_metrics[, c("group", "n_true", "n_pred", "recall_pct", "precision_pct", "f1_pct")]))
 
 
 birth_levels <- c("Prenatal", "Postnatal")
 
 cm_birth <- table(
   Predicted = factor(pooled_birth$pred_birth, levels = birth_levels),
   Actual    = factor(pooled_birth$true_birth, levels = birth_levels)
 )
 
 cat("\n--- Confusion Counts (Rows = Predicted, Cols = Actual) ---\n")
 print(addmargins(cm_birth))
 
 cat("\n--- Column Proportions (Recall per Actual Group) ---\n")
 cm_birth_prop <- prop.table(cm_birth, margin = 2)
 cm_birth_prop[is.nan(cm_birth_prop)] <- 0
 print(round(cm_birth_prop, 4))
 
 #####################################combined reference##############################
 
 merged_reference$collapsed_birth <- collapse_birth(merged_reference$dev_stage)
 # 
 # table(merged_reference$collapsed_birth)
 # 
 # Postnatal  Prenatal 
 # 49579   1742579 
 
 holdout <- qs_read("/media/sofia/TOSHIBA EXT/developing_human_brain/merged_reference_holdout.qs2", 
                     nthreads = 7)

holdout$collapsed_birth <- collapse_birth(holdout$dev_stage)
# table(holdout$collapsed_birth)
# Postnatal  Prenatal 
# 9884     13718 
 
################################build full reference#########################################

out_dir <- "/media/sofia/TOSHIBA EXT/developing_human_brain"


merged_reference$id <- droplevels(merged_reference$id)

# 2. Split RNA assay by sample/batch and find variable features
DefaultAssay(merged_reference) <- "RNA"
merged_reference[["RNA"]] <- split(merged_reference[["RNA"]], f = merged_reference$id)
merged_reference <- NormalizeData(merged_reference, verbose = FALSE)
merged_reference <- FindVariableFeatures(merged_reference, nfeatures = 2000, verbose = FALSE)

# 3. Sketch reference cells per sample layer
merged_reference <- SketchData(
  object = merged_reference,
  ncells = 1000,
  method = "LeverageScore",
  sketched.assay = "sketch",
  features = VariableFeatures(merged_reference)
)

# 4. Process sketched assay, integrate with FastMNN, and fit UMAP model
DefaultAssay(merged_reference) <- "sketch"
merged_reference <- FindVariableFeatures(merged_reference, nfeatures = 2000, verbose = FALSE)
merged_reference <- ScaleData(merged_reference, verbose = FALSE)
merged_reference <- RunPCA(merged_reference, npcs = 50, verbose = FALSE)

merged_reference <- IntegrateLayers(
  object = merged_reference,
  assay = "sketch",
  method = SeuratWrappers::FastMNNIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.mnn",
  verbose = FALSE
)

merged_reference <- RunUMAP(
  merged_reference,
  assay = "sketch",
  reduction = "integrated.mnn",
  dims = 1:40,
  return.model = TRUE,
  verbose = FALSE
)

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


# Save the final reference object
qs_save(
  merged_reference,
  file.path(out_dir, "final_reference_fastmnn.qs2"),
  nthreads = 7
)



sketch_cells <- colnames(merged_reference[["sketch"]])

DimPlot(
  merged_reference,
  cells = sketch_cells,
  group.by = "harmonized_cell_type",
  reduction = "umap",
  raster = FALSE,
  label = TRUE
)

DimPlot(
  merged_reference,
  cells = sketch_cells,
  group.by = "collapsed_birth",
  reduction = "umap",
  raster = FALSE,
  label = TRUE
) + NoLegend() +
FeaturePlot(merged_reference,
            reduction = "umap",
            features = c("MAP2", "NEFL", "SYT1"),
            order = TRUE)


(DimPlot(
  merged_reference,
  cells = sketch_cells,
  group.by = "harmonized_cell_type",
  reduction = "umap",
  raster = FALSE,
  label = TRUE
) + NoLegend()) |
  FeaturePlot(merged_reference,
              reduction = "umap",
              features = c("MKI67", "TOP2A"),
              order = TRUE)


DimPlot(
  subset(merged_reference, subset = dataset == "Braun"),
  cells = sketch_cells,
  group.by = "harmonized_region",
  reduction = "umap",
  raster = FALSE,
  label = TRUE
)
 


 
#Remove original objects

#Read tumor

#Read Jessa

#Read scrna from de faria

#Normalize each

#I think label transferring each one separately makes more sense?

######loop#########

#Downsample

#save cells used

#Preprocess

#Integrate

#label transfer

