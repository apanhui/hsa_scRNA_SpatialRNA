### Deal arguements
args <- commandArgs(T)

file <- args[1]
conf_file <- args[2]
outdir <- args[3]
lib <- args[4]

source(paste0(lib,"/Seurat_lib.R"))
source(paste0(lib,"/plotting.R"))

library(Seurat)
library(dplyr)
library(patchwork)
library(harmony)
library(slingshot)
library(tradeSeq)
library(ggplot2)
library(BiocParallel)
library(grDevices)

library(future)
options(future.globals.maxSize = 100 * 1024 * 1024^2)
plan("multicore", workers = 4)

source("Seurat_lib.R")
source("plotting.R")

file <- tools::file_path_as_absolute(file)
obj_file <- tools::file_path_as_absolute(obj_file)

handlers <- list(
  "bool#no" = function(x) {if (x %in% c("false", "FALSE")) FALSE else x}, 
  "bool#yes" = function(x) {if (x %in% c("true", "TRUE")) TRUE else x}
)
parameter <- yaml::yaml.load_file(file, handlers = handlers)
if ("slingshot" %in% names(parameter)) {
  parameter <- parameter$slingshot
}

parameter$cluster_col <- parameter$cluster_col %||% "seurat_clusters"
parameter$reduction <- parameter$reduction %||% "umap"
parameter$use.median <- parameter$use.median %||% FALSE
parameter$rerun.reduction <- parameter$rerun.reduction %||% FALSE

if (!parameter$reduction %in% c("pca", "umap", "tsne") & !parameter$rerun.reduction) {
  warning("Re-running reduction only works for pca, umap and tsne, instead of: ", parameter$reduction)
  parameter$rerun.reduction <- FALSE
}

parameter$integration$run <- parameter$integration$run %||% TRUE
parameter$integration$method <- parameter$integration$method %||% 'harmony'
parameter$integration$batch_var <- parameter$integration$batch_var %||% "orig.ident"

print(parameter)

dir.create(outdir, FALSE, TRUE)
outdir <- tools::file_path_as_absolute(outdir)
setwd(outdir)

message('>>>>> Loading Seurat object: ', obj_file)
obj <- Load(obj_file)
obj

if (!"Groups" %in% colnames(obj@meta.data)) {
  obj$Groups <- obj$orig.ident
  obj@misc$color.group <- obj@misc$color.sample
}

if (parameter$rerun.reduction) {
  message('>>>>> Try re-runing dimension reduction: ', parameter$reduction)
  message('----> Rerun Seurat')
  for (i in obj@misc$vars.regress) {
    if (anyNA(obj@meta.data[, i])) {
      obj@misc$vars.regress <- setdiff(obj@misc$vars.regress, i)
    }
  }
  obj <- DoNormalization(obj, is_SCTransform = FALSE, scale.only.var.genes = TRUE, is.check = FALSE, assay = DefaultAssay(obj), vars.regress = obj@misc$vars.regress)

  if (!is.null(parameter$feature_use)) {
    hvg_features <- readLines(parameter$feature_use)
    VariableFeatures(obj) <- hvg_features
    obj <- ScaleData(obj)
  }

  obj <- RunPCA(obj, verbose = FALSE)
  reduction <- "pca"
  if (parameter$integration$run) {
    message('----> Run integration')
    batch_var <- parameter$integration$batch_var
    if (parameter$integration$method == "harmony") {
      obj <- RunHarmony(obj, group.by.vars = batch_var, project.dim = FALSE, assay.use = DefaultAssay(obj))
      reduction <- "harmony"
    } else if (parameter$integration$method == "CCA") {
      obj <- DoIntegration(obj, split.by = batch_var)
    }
  }
  obj <- DoDimReduc(
    obj, 
    reduction = reduction, 
    is.tsne = 'tsne' %in% parameter$reduction, 
    is.UMAP = "umap" %in% parameter$reduction
  )
}

message('>>>>> Run slingshot')
dimred <- Embeddings(obj, parameter$reduction)
clustering <- obj@meta.data[, parameter$cluster_col]
set.seed(1234)
pto <- slingshot(
  dimred[, 1:2], clustering, stretch = 0,
  start.clus = parameter$start_cluster,
  end.clus = parameter$end_cluster,
  use.median = parameter$use.median
)
gc(reset = TRUE)

saveRDS(pto, file = "slingshot.Rds")
saveRDS(obj[[parameter$reduction]], file = "reduction.Rds")

pseudotime <- slingPseudotime(pto, na = TRUE)
curves <- SlingshotDataSet(pto)

obj@meta.data <- cbind(obj@meta.data, pseudotime[Cells(obj), , drop = FALSE])

message('>>>>> Summary slingshot')
df <- .GetMetaData(obj, cols = c("Samples" = "orig.ident", "Cluster" = parameter$cluster_col, "Groups" = "Groups"))
df <- cbind(df, pseudotime[Cells(obj), , drop = FALSE])
colnames(df)[1] <- "cells.name"
WriteTable(df, "Trajectory.data.xls")

df2 <- df %>% mutate(data_dim_1 = dimred[, 1], data_dim_2 = dimred[, 2], .after = "cells.name")
colnames(df)[2] <- "sample_name"
WriteTable(df2, "Trajectory.cells.data.xls")

message('>>>>> Plot slingshot')
plot.basic.size <- 6.5
w <- plot.basic.size * 1.2
h <- plot.basic.size
scale.size <- 6
facet.scale <- 0.7
findRC <- function(n) {
        row <- ceiling(sqrt(n))
        col <- ceiling(n/row)
        return(c(row, col))
}

curves_df <- slingCurves(curves) %>%
  lapply(`[[`, "s") %>%
  lapply(as.data.frame) %>%
  lapply(`colnames<-`, c("dim1", "dim2"))

pnames <- c("Cluster" = parameter$cluster_col, "Samples" = "orig.ident", "Groups" = "Groups")
for (i in names(pnames)) {
  p <- .PlotCluster(obj, reduction = parameter$reduction, p1.group.by = pnames[i], p2.group.by = NULL)
  for (j in seq_along(curves_df)) {
    p <- p + geom_path(data = curves_df[[j]], aes_string("dim1", "dim2"), col = "black", size = 1)
  }
  ggsave(p, filename = paste0("slingshot.", i, ".pdf"), width = w, height = h, limitsize = FALSE)
  rc <- findRC(length(levels(obj@meta.data[, pnames[i]])))
  p <- p + facet_wrap(paste("~", pnames[i]), nrow = rc[1])
  ggsave(p, filename = paste0("slingshot.", i, ".facet.pdf"), width = scale.size * rc[2] * facet.scale + 1, height = scale.size * rc[1] * facet.scale, limitsize = FALSE)
}

temp <- RColorBrewer::brewer.pal(11, "Spectral")
temp[6] <- "gold"
rbPal <- colorRampPalette(temp)
for (i in colnames(pseudotime)) {
  p <- .PlotFeaturePlot(obj, reduction = parameter$reduction, features = i, is.combine = FALSE)[[1]] +
    scale_color_viridis_c(na.value = "grey75") +
    geom_path(data = curves_df[[i]], aes_string("dim1", "dim2"), col = "black", size = 1)
  ggsave(paste0("slingshot.", i, ".Pseudotime.pdf"), p, limitsize = FALSE)
}

## for online
for (i in names(curves_df)) {
  curves_df[[i]]$Lineage <- i
}
WriteTable(Reduce(rbind, curves_df), "Trajectory.path.data.xls")

