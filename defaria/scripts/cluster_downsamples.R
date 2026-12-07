library(BPCells)
library(Seurat)
library(tidyverse)
library(qs2)
library(clustree)
library(mclust)
library(conflicted)

#################clustering##################################################################
refs <- list.files(
  "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/reference",
  full.names = TRUE)


output <- "/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/output/sketch/"

n_folds <- length(refs)
n_res <- c(0.6, 0.8, 1, 1.2, 1.4, 1.6, 1.8)
k_vals <- c(10, 15, 20, 25, 30)
ari_results <- list() 
clustree_list <- list()

for (i in seq_along(1:n_folds)) {
  fold_plots <- list()
  
  print(paste("Reading fold", i))
    
  fold_ref <- qs_read(refs[[i]], nthreads = 7)
  fold_ref <- DietSeurat(
    fold_ref,
    assays = c("sketch", "mnn.reconstructed"),
    dimreducs = c("pca", "integrated.mnn", "umap")
  )
  gc()

  fold_ref <- JoinLayers(fold_ref)

  
  for (k in k_vals) {
    snn_name <- paste0("snn_fold_", i, "_k", k)

    # Compute once per k (outside n_res)
    fold_ref <- FindNeighbors(
      fold_ref,
      reduction = "integrated.mnn",
      dims = 1:30,
      k.param = k,
      graph.name = c(paste0("nn_fold_", i, "_k", k), snn_name),
      verbose = FALSE
    )

    for (j in n_res) {
      fold_ref <- FindClusters(
        fold_ref,
        graph.name = snn_name,
        resolution = j,
        verbose = FALSE,
        algorithm = 4,
        random.seed = 2026
      )
    } # closes n_res loop
    
    col_prefix <- paste0(snn_name, "_res.")
    
    p <- clustree(fold_ref, prefix = col_prefix) +
      ggtitle(paste0("Fold ", i, " | k = ", k))
    fold_plots[[paste0("k", k)]] <- p
    
    print(paste("Calculating clustree", "fold", i, "k", k))
  # Keep ARI loop INSIDE for (k in k_vals)
    for (idx in seq_len(length(n_res) - 1)) {
      r1 <- n_res[idx]
      r2 <- n_res[idx + 1]
      c1 <- fold_ref[[paste0(col_prefix, r1)]][, 1]
      c2 <- fold_ref[[paste0(col_prefix, r2)]][, 1]

      ari_results[[length(ari_results) + 1]] <- data.frame(
        fold = i,
        k = k,
        res_from = r1,
        res_to = r2,
        ari = adjustedRandIndex(as.character(c1), as.character(c2)),
        stringsAsFactors = FALSE
      )
    }
   } # closes k_vals loop
  
  clustree_list[[paste0("fold_", i)]] <- fold_plots

  qs_save(
    fold_ref,
    file.path(output, paste0("fold_ref_", i, "_leiden.qs2")),
    nthreads = 7
  )
  
  rm(fold_ref)
  gc()
}

ari_df <- bind_rows(ari_results)


qs_save(
  ari_df,
  file.path(output, "ari_leiden.qs2"),
  nthreads = 7
)
qs_save(
  clustree_list,
  file.path(output, "clustree_list_leiden.qs2"),
  nthreads = 7
)

gc()


ari_df <- qs_read(
  paste0("/media/sofia/TOSHIBA EXT/developing_human_brain/data/downsamples/output/ari_leiden.qs2"),
  nthreads = 7
)
ari_df <- ari_df %>%
  mutate(
    res_step = factor(
      paste0(res_from, " -> ", res_to),
      levels = paste0(
        c(0.6, 0.8, 1.0, 1.2, 1.4, 1.6),
        " -> ",
        c(0.8, 1.0, 1.2, 1.4, 1.6, 1.8)
      )
    ),
    k = factor(k)
  )

summary_df <- ari_df %>%
  dplyr::group_by(k, res_step) %>%
  summary(
    mean_ari = mean(ari, na.rm = TRUE),
    sd_ari = sd(ari, na.rm = TRUE),
    .groups = "drop"
  )

summary_df <- ari_df %>%
  dplyr::group_by(k, res_step) %>%
  summarise(
    mean_ari = mean(ari, na.rm = TRUE),
    sd_ari = sd(ari, na.rm = TRUE),
    .groups = "drop"
  )


res_per_fold <- ggplot(summary_df, aes(x = res_step, y = mean_ari, color = k, group = k)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  geom_errorbar(
    aes(ymin = mean_ari - sd_ari, ymax = mean_ari + sd_ari),
    width = 0.2,
    alpha = 0.65
  ) +
  coord_cartesian(ylim = c(0.72, 0.99)) +
  labs(
    title = "Clustering Stability Across Resolution Steps",
    x = "Resolution Transition",
    y = "Mean ARI (± SD across folds)",
    color = "k"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(paste0(output, "/res_per_fold_leiden.png"), res_per_fold, width = 10, height = 7)

res_per_fold <- res_per_fold + facet_wrap(vars(k))

ggsave(paste0(output, "/res_per_fold_per_k_leiden.png"), res_per_fold, width = 10, height = 7)

rel_df <- summary_df %>%
       group_by(res_step) %>%
       mutate(diff_from_step_mean = mean_ari - mean(mean_ari, na.rm = TRUE)) %>%
       ungroup()

ari_diff <- ggplot(rel_df, aes(x = res_step, y = diff_from_step_mean, color = k, group = k)) +
       geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
       geom_line(linewidth = 0.9) +
       geom_point(size = 2.5) +
       labs(
           title = "Relative ARI Difference vs. Step Average",
           x = "Resolution Transition",
           y = "Mean ARI − Step Mean",
           color = "k"
       ) +
     theme_minimal() +
     theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(paste0(output, "/ari_diff_leiden.png"), ari_diff, width = 10, height = 7)

for(p in names(clustree_list)){
  for (pp in names(clustree_list[[p]])) {
    ggsave(
      paste0(
        output, "clustree/", p, "_", pp,"_per_fold_leiden.png"
        ), 
      clustree_list[[p]][[pp]], 
           width = 18, 
           height = 12,
      units = "in")
  }
}




