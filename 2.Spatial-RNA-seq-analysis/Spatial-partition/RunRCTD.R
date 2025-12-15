
### Deal arguements
args <- commandArgs(T)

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

# Run RCTD
message('>>>>> Run RCTD')
stat <- table(SC@meta.data[[sc.cluster.name]])
min_num <- 25
use.cluster <- names(which(stat >= min_num))
use.cells <- Cells(SC)[which(SC@meta.data[[sc.cluster.name]] %in% use.cluster)]

sc_counts <- GetAssayData(SC, slot = "counts")[, use.cells]
cell_types <- SC@meta.data[[sc.cluster.name]]
names(cell_types) <- rownames(SC@meta.data)
cell_types <- as.factor(cell_types[use.cells])
cell_types <- droplevels(cell_types)
nUMI <- colSums(sc_counts)
reference <- Reference(sc_counts, cell_types, nUMI)

doRCTD <- function(reference, ST, sample = NULL, sample.col = "orig.ident", assay = "Spatial", mode = "doublet") {
	assay <- IfNull(assay, DefaultAssay(ST))
	sample <- IfNull(sample, Images(ST)[1])
	
	cells <- Cells(ST)[which(ST@meta.data[[sample.col]] %in% sample)]
	counts <- GetAssayData(ST, assay = assay, slot = "counts")[, cells]
	coords <- ST@images[[sample]]@coordinates[, c("imagecol", "imagerow")]
	colnames(coords) <- c("xcoord", "ycoord")
	nUMI <- Matrix::colSums(counts)
	puck <- SpatialRNA(coords, counts, nUMI)

	myRCTD <- create.RCTD(puck, reference, max_cores = 4, UMI_min = 0, counts_MIN = 0)
	myRCTD <- run.RCTD(myRCTD, doublet_mode = mode)

	return(myRCTD)
}

images <- Images(ST)
myRCTD <- list()
for (i in images) {
    message("---> Runing image: ", i)
    myRCTD[[i]] <- doRCTD(reference, ST, i, sample.col = st.sample.name)
}
save(myRCTD, file = "RCTD.Rda")

message('>>>>> Tidy results')
results <- list()
for (i in images) {
  res <- myRCTD[[i]]@results
  prob <- normalize_weights(res$weights)
  results[[i]] <- cbind(Spots = rownames(prob), Major_celltype = colnames(prob)[apply(prob, 1, which.max)], as.data.frame(prob))
}
out.mat <- do.call(rbind, results)
rownames(out.mat) <- out.mat$Spots
out.mat <- out.mat[intersect(rownames(out.mat), Cells(ST)), ]
WriteTable(out.mat, file = "Proption.results.xls")

mat <- out.mat %>%
  mutate(!!st.cluster.name := ST@meta.data[rownames(out.mat), st.cluster.name], .after = Spots) %>%
  arrange(across(all_of(st.cluster.name))) %>%
  select(-1:-3) %>%
  as.matrix()
saveRDS(mat, file = "mat.Rds")

