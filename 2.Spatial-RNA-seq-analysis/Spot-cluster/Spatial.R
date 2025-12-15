### Deal arguements
args <- commandArgs(T)

file <- args[1]
outdir <- args[2]
lib <- args[3]


library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(yaml)
parameter <- yaml.load_file( file )

source(paste0(lib,"/Spatial_lib.R"))

setwd( outdir )


message( "==>Reading 10x data<==" )
obj <- MakeSpatialObj(parameter)
obj <- OverrideFeatures(obj, parameter)


### Add some check flag
message( "==>Adding MetaData<==" )
obj <- StatFeatures(obj, parameter$marker$mito_list, col.name = "percent.mito", stat_pct = T, add_to_pdata = T)
obj <- StatFeatures(obj, parameter$marker$plastid_list, col.name = "percent.plastid", stat_pct = T, add_to_pdata = T)
obj <- StatFeatures(obj, parameter$marker$expected, col.name = "expected.marker")
obj <- StatFeatures(obj, parameter$marker$excluded, col.name = "exclude.marker")
#if ( ! is.null(parameter$marker$more) ) obj@misc[["more.marker"]] <- FindFeaturesID(obj, parameter$marker$more, unlist = FALSE)
WriteTable(tibble::rownames_to_column(obj@meta.data, var = "Cells"), file = "metadata.xls")


### Data Stat - before filter
PlotBasicStat(obj, "BasicInfo", assay = NULL)

### Filter
message( "==>Filter<==" )
obj <- FilterGenes(obj, parameter)
obj <- FilterCells(obj, parameter, do.stat = FALSE)
StatFilterCells(obj, group.by = "orig.ident", outfile = "Filter.stat.xls")

### Data Stat - after filter
message( "==>Stat after BasicInfo<==" )
PlotBasicStat(obj, "AfterFilter.BasicInfo", nRow = 1)



if ( ! is.na(gst_file) && file.exists(gst_file) || 'gst' %in% names(obj@reductions) ) {
	message( "==>GraphST Cluster<==" )
	
	if ( ! is.na(gst_file) ) {
#		h5 <- rhdf5::H5Fopen(gst_file)
#		gst <- h5$GraphST
#		colnames(gst) <- h5$cell_names
#		rhdf5::H5Fclose(h5)
		h5 <- hdf5r::H5File$new(gst_file, mode = "r")
		gst <- h5[['GraphST']][,]
		colnames(gst) <- h5[['cell_names']][]
		h5$close_all()

		if ( ! all(Cells(obj) %in% colnames(gst)) ) {
			stop("Not all of Cells(obj) are in gst_file[['cell_names']]\n")
		}
		gst <- t(gst[, Cells(obj)])

		obj[['gst']] <- CreateDimReducObject(gst, assay = DefaultAssay(obj), key = 'gst')
	}

	obj <- DoGraphSTCluster(obj, num_cluster = parameter$GraphST$ncluster)

	PlotCluster(obj, reduction = 'umap_GraphST', outpref = "UMAP_GraphST" )
	PlotCluster(obj, reduction = 'tsne_GraphST', outpref = "tSNE_GraphST" )
	PlotSpatial(obj, cols = obj@misc$color.cluster, outfile = "Spatial.cluster.GraphST.pdf", stroke = NA)

	StatCluster(obj, stat.what = 'mclust', outpref = 'Cluster.GraphST.stat', color.st = obj@misc$color.cluster)
	ListCellCluster(obj, cluster = 'mclust', outfile = 'Cells.cluster.GraphST.list.xls')
}

message( "==>Normalization Data<==" )
obj <- DoNormalization(obj, parameter, is_SCTransform = FALSE, assay = "Spatial", scale.only.var.genes = TRUE)

message( "==>Reduce dimension<==" )
obj <- DoDimReduc(obj, check_duplicates = FALSE)

message( "==>Find clusters<==" )
obj <- DoFindClusters(obj, reduction = "pca", dims = NULL, resolution = parameter$cluster_resolution)
obj@misc$color.cluster <- SetColor(Idents(obj), "spot", "set1")

if ( ! is.null(parameter$integration$method) ) {
	if ( length(table(obj[["orig.ident"]])) > 1 ) {
		## check before integration visualization
		obj[["beforeInteg.cluster"]] <- Idents(object = obj)
		PlotCluster(obj, reduction = 'umap', outpref = "UMAP_before" )
		PlotCluster(obj, reduction = 'tsne', outpref = "tSNE_before" )
		PlotSpatial(obj, cols = obj@misc$color.cluster, outfile = "Spatial.cluster.before.pdf", stroke = NA)

		### Integration
		message( "==> Do Integration <==" )
		library(harmony)
		obj <- RunHarmony(obj, group.by.vars = "orig.ident", project.dim = FALSE, assay.use = DefaultAssay(obj))
		obj <- DoDimReduc(obj, reduction = "harmony", reduction.surfix = "harmony")
		obj <- DoFindClusters(obj, reduction = "harmony", resolution = parameter$cluster_resolution)
		obj@misc$color.cluster <- SetColor(Idents(obj), "spot", "set1")
	}
}


message( "==>Output obj.Rda<==" )
save(obj, file = "obj.Rda")

message( "==>Draw plot<==" )
PlotCluster(obj, reduction = 'umap', outpref = "UMAP" )
PlotCluster(obj, reduction = 'tsne', outpref = "tSNE" )
PlotSpatial(obj, cols = obj@misc$color.cluster, stroke = 0)

message( "==>Stat table<==" )
StatCluster(obj, suffix = 'Spot')
CalAvgExp(obj)
CalAvgExp(obj, group.by = "orig.ident", outfile = "AllGene.avg_exp.Samples.xls")
CalPctExp(obj, outfile = "AllGene.avg_pct.xls")
CalPctExp(obj, group.by = "orig.ident", outfile = "AllGene.avg_pct.Samples.xls")
ListCellCluster(obj)

## cluster marker
message( "==>Find maker genes<==" )
obj.markers <- DoFindSpatialMarkers.cluster(obj, parameter)
save(obj.markers, file = "markers.cluster.Rda")

message( "==>stat marker<==" )
ListSpatialMarker.cluster(obj, obj.markers, parameter)
StatSpatialClusterMarker(obj.markers, color = obj@misc$color.cluster)

message( "==>display top markers<==" )
PlotSpatialMarkers.cluster(obj, obj.markers, parameter, outpref = "Top", legend.title.position = "left")

q()
## spatial marker
message( "==>Find maker genes<==" )
spatial.marker <- DoFindSpatialMarkers.spatially(obj, markvariogram.thres = parameter$SpatialMarker$r.metric, ncores = ncores)
diff.spatial.marker<- GetDiffMarker(spatial.marker, parameter$SpatialMarker$pvalue, parameter$SpatialMarker$use.q)
save(spatial.marker, diff.spatial.marker, file = "markers.spatial.Rda")

ListSpatialMarker.spatial(obj, diff.spatial.marker)

message( "==>display top markers<==" )
top.spatial.marker <- lapply(diff.spatial.marker, head, parameter$top$spatial)
PlotSpatialMarkers.spatially(obj, top.spatial.marker, outpref = "Top")

