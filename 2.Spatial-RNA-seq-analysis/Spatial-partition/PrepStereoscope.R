file <- args[1]
sc_rds <- args[2]
st_rds <- args[3]
outdir <- args[4]
lib <- args[5]


library(Seurat)
library(dplyr)
library(spacexr)
library(Matrix)
library(patchwork)
library(ggplot2)
library(MuSiC)
library(rlang)

source(paste0(lib,"/MuSiC_lib.R"))
source(paste0(lib,"/Spatial_lib.R"))
source(paste0(lib,"/Seurat_lib.R"))

AsMatrix <- function(object, outfile = "expression.xls", assay = NULL, slot = "counts", max.row = 1000) {
                if ( is.null(assay) ) assay <- DefaultAssay(object)
                DefaultAssay(object) <- assay
                header <- c("GeneID", colnames(object))
                WriteTable(t(header), outfile, col.names = FALSE)
                k <- cut(1:nrow(object), breaks = 0:ceiling(nrow(object) / max.row) * max.row)
                for ( i in levels(k) ) {
                                message("as.matrix : ", paste0(range(which(k == i)), collapse = "-") )
                                dt <- as.matrix(GetAssayData(object, assay = assay, slot = slot)[which(k == i), ])
                                rownames(dt) <- ChangeOUTName(rownames(dt), object@misc$fdata)
                                dt <- cbind(GeneID = rownames(dt), dt)
                                WriteTable(dt, outfile, append = TRUE, col.names = FALSE)
                }
}

file <- tools::file_path_as_absolute(file)

handlers <- list(
  "bool#no" = function(x) {if (x %in% c("false", "FALSE")) FALSE else x}, 
  "bool#yes" = function(x) {if (x %in% c("true", "TRUE")) TRUE else x}
)
parameter <- yaml::yaml.load_file(file, handlers = handlers)

sc_obj_file <- tools::file_path_as_absolute(sc_rds)
st_obj_file <- tools::file_path_as_absolute(st_rds)

parameter$ST[["assay"]] <- parameter$ST[["assay"]] %||% "Spatial"
parameter$ST[["cluster.name"]] <- parameter$ST[["cluster.name"]] %||% "seurat_clusters"
parameter$ST[["sample.name"]] <- parameter$ST[["sample.name"]] %||% "orig.ident"

parameter$SC[["assay"]] <- parameter$SC[["assay"]] %||% "RNA"
parameter$SC[["cluster.name"]] <- parameter$SC[["cluster.name"]] %||% "seurat_clusters"
parameter$SC[["sample.name"]] <- parameter$SC[["sample.name"]] %||% "orig.ident"

parameter$stat.thres <- parameter$stat.thres %||% 0.15

print(parameter)

sc.assay <- parameter$SC[["assay"]]
sc.cluster.name <- parameter$SC[["cluster.name"]]
sc.sample.name <- parameter$SC[["sample.name"]]
sc.sample <- parameter$SC[["samples"]]
sc.cluster <- parameter$SC[["cluster"]]

st.assay <- parameter$ST[["assay"]]
st.cluster.name <- parameter$ST[["cluster.name"]]
st.sample.name <- parameter$ST[["sample.name"]]
st.sample <- parameter$ST[["samples"]]
st.cluster <- parameter$ST[["cluster"]]

stat.thres <- parameter$stat.thres

dir.create(outdir, FALSE, TRUE)
outdir <- tools::file_path_as_absolute(outdir)
setwd(outdir)

message('>>>>> Loading Single-cell object: ', sc_obj_file)
SC <- Load(sc_obj_file)
SC

message('>>>>> Loading Spatial object: ', st_obj_file)
ST <- Load(st_obj_file)
ST

DefaultAssay(ST) <- st.assay
DefaultAssay(SC) <- sc.assay

if (DefaultAssay(ST) == "Spatial") {
  ST <- NormalizeData(ST)
}

message('>>>>> Prepare SC data')
AsMatrix(SC, outfile = "cnt_data.tsv")

cell_types <- SC@meta.data[, sc.cluster.name]
cell_types <- data.frame(cell = Cells(SC), bio_celltype = cell_types)
WriteTable(cell_types, file = "mta_data.tsv")

message('>>>>> Prepare ST data')
for(sample in levels(ST@meta.data[[st.sample.name]])){
  cells <- Cells(ST)[which(ST@meta.data[[st.sample.name]] %in% sample)]
  ST2 <- subset(ST, cells = cells)
  AsMatrix(ST2, outfile = paste0("st-", sample, ".tsv"))
}

message('>>>>> Done')
