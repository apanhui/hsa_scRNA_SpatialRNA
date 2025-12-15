
### Deal arguements
args <- commandArgs(T)

file <- args[1]
conf_file <- args[2]
outdir <- args[3]
lib <- args[4]

library(monocle)
library(igraph)
library(dplyr)
library(Seurat)
library(dplyr)

source(paste0(lib,"/Monocle_lib.R"))
source(paste0(lib,"/plotting.R"))

handlers <- list(
  "bool#no" = function(x) {if (x %in% c("false", "FALSE")) FALSE else x}, 
  "bool#yes" = function(x) {if (x %in% c("true", "TRUE")) TRUE else x}
)
parameter <- yaml::yaml.load_file(file, handlers = handlers)
if ("monocle2" %in% names(parameter)) {
  parameter <- parameter$monocle2	
}

parameter$analyse <- parameter$analyse %||% c("run_monocle", "diff_state", "diff_pseudotime", "diff_branch")
parameter$root_state <- parameter$root_state %||% "1"
print(parameter)

obj_file <- tools::file_path_as_absolute(obj_file)

### ready obj 
#message(">>>>> Load obj: ", obj_file)
#obj <- Load(obj_file)

message(">>>>> Initial monocle object")
#if (!is.null(parameter$feature_use)) {
#  features <- readLines(parameter$feature_use)
#  features <- intersect(rownames(obj), features)
#  VariableFeatures(obj) <- features
#}
#mnc_obj <- Initial(obj)
#rm(obj); gc(verbose = FALSE)

mnc_obj <- MonocleObject(parameter = parameter, obj_file = obj_file)
gc(verbose = FALSE)

if (!is.null(parameter$feature_use)) {
  features <- readLines(parameter$feature_use)
  features <- intersect(rownames(mnc_obj), features)
  mnc_obj <- setOrderingFilter(mnc_obj, features)
}

dir.create(outdir, FALSE, TRUE)
outdir <- tools::file_path_as_absolute(outdir)
setwd(outdir)

if (is.null(parameter$mnc_obj) || !file.exists(parameter$mnc_obj)) {
  message("==> Run monocle <==")
  mnc_obj <- RunMonocle(mnc_obj, parameter)
}

message("==> Rename States <==") 
mnc_obj <- RenameState(mnc_obj, parameter)

message("==> Add misc data <==")
obj <- Load(obj_file)
misc.names <- names(obj@misc)
experimentData(mnc_obj)@other <- obj@misc[setdiff(misc.names, c("counts", "pdata", "fdata"))]
experimentData(mnc_obj)@other$assay <- DefaultAssay(obj)

message("==> Save mnc_obj: Trajectory.obj.rds")
if (!"Groups" %in% colnames(pData(mnc_obj))) {
  pData(mnc_obj)$Groups <- pData(mnc_obj)$Samples
  experimentData(mnc_obj)@other$color.group <- experimentData(mnc_obj)@other$color.sample
}

StatTrajectory(mnc_obj)

saveRDS(mnc_obj, file = "Trajectory.obj.rds")

traj <- data.table::fread("Trajectory.cell.data.xls", header = TRUE, sep = "\t", stringsAsFactors = FALSE, data.table = FALSE)
rownames(traj) <- traj[, 1]
traj <- traj[Cells(obj), ]

obj$Pseudotime <- traj$Pseudotime
obj$State <- traj$State
obj$State <- factor(as.character(obj$State), levels = stringr::str_sort(unique(as.character(obj$State)), numeric = TRUE))

message("==> Plot")
p <- .PlotFeaturePlot(obj, "Pseudotime", reduction = "umap") +
  scale_color_viridis_c()
ggsave(p, filename = "UMAP.Pseudotime.pdf")

.PlotCluster(obj, reduction = 'umap', p1.group.by = "State", p2.group.by = NULL, outfile = "UMAP.State.pdf")
if (!"Groups" %in% colnames(obj@meta.data)) {
  obj$Groups <- obj$orig.ident
  obj@misc$color.group <- obj@misc$color.sample
}
.PlotCluster(obj, reduction = 'umap', p1.group.by = "orig.ident", p2.group.by = NULL, outfile = "UMAP.Sample.pdf")
.PlotCluster(obj, reduction = 'umap', p1.group.by = "seurat_clusters", p2.group.by = NULL, outfile = "UMAP.Cluster.pdf")
.PlotCluster(obj, reduction = 'umap', p1.group.by = "Groups", p2.group.by = NULL, outfile = "UMAP.Groups.pdf")

### Diff
message( ">>> Differ <<<" )
if ( "diff_state" %in% parameter$analyse && nlevels(pData(mnc_obj)$State) > 1 ) {
  message( "==> state diff <== " )
  setwd(outdir)
  dir.create(path = "Diff_State", recursive = T, showWarnings = F)
  setwd("Diff_State")

  parameter$diff_state$thres <- parameter$diff_state$thres %||% 1e-7
  parameter$diff_state$use.q <- parameter$diff_state$use.q %||% TRUE
  
  diff_state_res <- Diff.State(mnc_obj, cores = cores, thres = parameter$diff_state$thres, use.q = parameter$diff_state$use.q)
  GetGenesInPseudotime(mnc_obj[rownames(diff_state_res)[1], ], cores = cores)
  setwd(outdir)
}

if ( "diff_pseudotime" %in% parameter$analyse ) {
  message( "==> pseudotime diff <== " )
  setwd(outdir)
  dir.create(path = "Diff_Pseudotime", recursive = T, showWarnings = F)
  setwd("Diff_Pseudotime")

  parameter$diff_pseudotime$thres <- parameter$diff_pseudotime$thres %||% 1e-7
  parameter$diff_pseudotime$use.q <- parameter$diff_pseudotime$use.q %||% TRUE

  diff_Pseudotime_sig <- Diff.Pseudotime(
    mnc_obj, 
    cores = cores, 
    thres = parameter$diff_pseudotime$thres, 
    use.q = parameter$diff_pseudotime$use.q
  )
  GetGenesInPseudotime(mnc_obj[rownames(diff_Pseudotime_sig)[1], ], cores = cores)
  setwd(outdir)
}
if ( "diff_branch" %in% parameter$analyse && nlevels(pData(mnc_obj)$State) > 1) {
  message( "==> branch diff <== " )
  setwd(outdir)
  dir.create(path = "Diff_Branch", recursive = T, showWarnings = F)
  setwd("Diff_Branch")

  parameter$diff_branch$thres <- parameter$diff_branch$thres %||% 1e-7
  parameter$diff_branch$use.q <- parameter$diff_branch$use.q %||% TRUE

  total_BEAM_sig <- Diff.Branch(
    mnc_obj, 
    cores = cores, 
    thres = parameter$diff_branch$thres, 
    use.q = parameter$diff_branch$use.q
  )
  if (length(total_BEAM_sig) > 0) {
    branch_name <- strsplit(as.character(total_BEAM_sig$branch[1]), " -vs- ")[[1]]
    GetGenesBranchedPseudotime(mnc_obj[as.character(total_BEAM_sig$GeneID[1]), ], branch_point = total_BEAM_sig$branch_node[1], branch_labels = branch_name, cores = cores)
  }
  setwd(outdir)
}

message( ">>> __ALL DONE__ <<<" )
