
### Deal arguements
args <- commandArgs(T)

file <- args[1]
conf_file <- args[2]
outdir <- args[3]
lib <- args[4]

library(Seurat)
library(CellChat)

source(paste0(lib,"/modify_cellchat.R"))
source(paste0(lib,"/cellchat_lib.R"))

dir.create(outdir, F, T)
outdir <- normalizePath(outdir)


parameter <- yaml::yaml.load_file(conf_file)

if ( is.null(parameter$sample$col_name) || is.null(parameter$cluster$col_name) ) {
		stop("\nsample$col_name and cluster$col_name must not be NULL")
		q()
}

#### find database
database <- parameter$database
if ( is.null(database) ){
		if ( ! is.null(parameter$CellChat$database) ) {
			database <- parameter$CellChat$database
		} else {
			stop("\ndatabase must not be NULL")
			q()
		}
}
if ( file.exists(database) ) {
		CellChatDB <- readRDS(database)
} else {
		CellChatDB <- switch(database,
			human = CellChatDB.human,
			mouse = CellChatDB.mouse,
			zebrafish = CellChatDB.zebrafish,
			stop("\ndefault CellChatDB only accept : human | mouse | zebrafish"))
}


#### load Seurat Object
obj <- Load(file)

if ( ! is.null(parameter$cluster$cell.set) ) {
	cellset <- ReadCellSet(parameter$cluster$cell.set)
	if ( ! all(cellset$cells %in% colnames(obj)) ) {
		obj <- RemakeObject(obj)
		obj <- NormalizeData(obj)
	}
}

obj@reductions <- list() ## bug in Seurat 5.1.0 when subset object if object is less than v5
print(head(obj@meta.data))

if ( Version(obj) < 4 ) {
	obj <- UpdateSeuratObject(obj)
}

#### setting
## default assay
if ( ! is.null(parameter$data$assay) ) {
		DefaultAssay(obj) <- parameter$data$assay
}
cells.use <- Cells(obj)

## new sample name
if ( is.null(parameter$sample$col_name) ) {
	parameter$sample$col_name <- 'orig.ident'
}
col_name <- parameter$sample$col_name
if ( ! is.factor(obj@meta.data[[col_name]]) ) 
	obj@meta.data[[col_name]] <- as.factor(obj@meta.data[[col_name]])
if ( ! is.null(parameter$sample$rename) ) {
	parameter$sample$rename <- unlist(parameter$sample$rename)
	name <- intersect(levels(obj@meta.data[[col_name]]), names(parameter$sample$rename))
	index <- levels(obj@meta.data[[col_name]]) %in% name
	levels(obj@meta.data[[col_name]])[index] <- parameter$sample$rename[name]
}
if ( ! is.null(parameter$sample$use)  ) {
	cells.use <- intersect(cells.use, rownames(obj@meta.data)[obj@meta.data[[parameter$sample$col_name]] %in% parameter$sample$use])
}

## new cluster name
if ( is.null(parameter$cluster$col_name) ) {
	parameter$cluster$col_name <- 'seurat_clusters'
}
col_name <- parameter$cluster$col_name
if ( ! is.null(parameter$cluster$cell.set) ) {
	obj <- CellSetFilter(obj, parameter$cluster$cell.set, col.name = col_name)
}
if ( ! is.factor(obj@meta.data[[col_name]]) )
	obj@meta.data[[col_name]] <- as.factor(obj@meta.data[[col_name]])
if ( ! is.null(parameter$cluster$rename) ) {
	file <- parameter$cluster$rename
	if ( class(file) == 'character' && file.exists(file) ) {
		if ( grepl('ya?ml$', file) ) {
			parameter$cluster$rename <- yaml::yaml.load_file(file)
		} else if ( grepl('json$', file ) ) {
			om_json <- rjson::fromJSON(file = file)
			parameter$cluster$rename <- by(sapply(om_json, `[[`, 'new'), sapply(om_json, `[[`, 'old'), c)
		} else {
			stop()
		}
	}
	parameter$cluster$rename <- unlist(parameter$cluster$rename)
	name <- intersect(levels(obj@meta.data[[col_name]]), names(parameter$cluster$rename))
	index <- levels(obj@meta.data[[col_name]]) %in% name
	levels(obj@meta.data[[col_name]])[index] <- parameter$cluster$rename[name]
}
Idents(obj) <- col_name
if ( ! is.null(parameter$cluster$use) ) {
	cells.use <- intersect(cells.use, rownames(obj@meta.data)[obj@meta.data[[parameter$cluster$col_name]] %in% parameter$cluster$use])
}
if ( all(levels(obj@meta.data[[col_name]]) %in% names(obj@misc$color.cluster)) ) {
	color <- obj@misc$color.cluster[levels(obj@meta.data[[col_name]])]
} else {
	color <- SetColor(obj@meta.data[[col_name]])
}
yaml::write_yaml(as.list(color), file = paste0(outdir, '/color.yaml'))



#### filter
## cells
if ( ! is.null(parameter$cell.use) ) {
		cells <- do.call(c, lapply(parameter$cell.use, readLines))
		cells.use <- intersect(cells.use, cells)
}

## features
if ( ! is.null(parameter$features$use) ) {
		features <- readLines(parameter$features$use)
} else {
		features <- NULL
}

obj <- obj[features,]
obj <- SubsetObj(obj, cells.use)
obj@meta.data <- droplevels(obj@meta.data)



#### rename features to fit CellChatDB
features <- rownames(obj)
gene.db <- extractGene(CellChatDB)
if ( ! is.null(parameter$features$rename) ) {
		if ( file.exists(parameter$features$rename) ) {
				new_name <- read.table(parameter$features$rename, row.names = 1, stringsAsFactors = F)
		} else if ( parameter$features$rename %in% colnames(obj@misc$fdata) ) {
				new_name <- obj@misc$fdata[, parameter$features$rename, drop = F]
		} else {
				stop()
				q()
		}
		rownames(new_name) <- gsub('_', '-', rownames(new_name))

		new_name <- new_name[intersect(rownames(new_name), features), 1, drop = F]
		if ( nrow(new_name) > 0 ) {
				index <- features %in% rownames(new_name)
				features[index] <- as.character(new_name[features[index], 1])
		}		
}
names(features) <- toupper(features)
names(gene.db) <- toupper(gene.db)
index <- intersect(names(features), names(gene.db))
features[index] <- gene.db[index]

message('Number of genes in CellChatDB : ', length(gene.db))
message('Number of genes in Seurat object : ', length(features) )
message('Intersect of above : ', length(intersect(gene.db, features)))



#### split Seurat Object
#if ( is.null(parameter$split.by) ) {
#		obj.list <- list(all = obj)
#} else {
#		obj.list <- SplitObject(obj, split.by = parameter$split.by)
#}
if ( is.null(parameter$sample$group) ) {
		obj.list <- SplitObject(obj, split.by = parameter$sample$col_name)
} else if ( is.character(parameter$sample$group) ) {
		obj.list <- list(all = obj)
		names(obj.list) <- parameter$sample$group
} else if ( is.list(parameter$sample$group) ) {
		col_name <- parameter$sample$col_name
		samples <- levels(obj@meta.data[[col_name]])
		if ( '__ALLSAMPLES__' %in% names(parameter$sample$group) ) {
				parameter$sample$group[['__ALLSAMPLES__']] <- NULL
				for ( i in samples ) {
						parameter$sample$group[[i]] <- i
				}
		}
		obj.list <- list()
		for ( i in names(parameter$sample$group) ) {
				if ( is.null(parameter$sample$group[[i]]) ) {
						obj.list[[i]] <- obj
				} else {
						cells <- rownames(obj@meta.data)[obj@meta.data[[col_name]] %in% parameter$sample$group[[i]]]
						cells <- intersect(Cells(obj), cells)
						if ( length(cells) > 0 ) {
								obj.list[[i]] <- SubsetObj(obj, cells)
						} else {
								message("[Warning] group : '", i, "' no cells found") 
						}
				}
		}
} else {
		stop()
		q()
}
if ( any(sapply(obj.list, ncol) <= 1) ) {
	stop("each group's cells must larger than 1")
}


#### create CellChat Object
outfile <- list()
for ( i in names(obj.list) ) {
		message('Split object : ', i)
		outpref <- paste0(outdir, "/", i)
		dir.create(outpref, F, T)

		if ( ( is.null(parameter$datatype) || parameter$datatype == 'spatial' ) && length(obj.list[[i]]@images) > 0 ) {
			spatial.data <- get_spatial_locs(obj.list[[i]], parameter)
			spatial.locs <- spatial.data[['spatial.locs']]
			spatial.factors <- spatial.data[['spatial.factors']]
			cellchat <- createCellChat(object = obj.list[[i]], datatype = 'spatial',
					coordinates = spatial.locs, spatial.factors = spatial.factors,
					group.by = parameter$cluster$col_name)
		} else {
			cellchat <- createCellChat(object = obj.list[[i]], group.by = parameter$cluster$col_name)
		}
		cellchat@DB <- CellChatDB

		if ( length(features) > 0 ) {
				rownames(cellchat@data) <- features
		}
		cellchat <- subsetData(cellchat)
		cellchat@options$select_commun <- if ( 'CellChat' %in% names(parameter) ) parameter$CellChat$select_commun else parameter$select_commun
		if ( inherits(cellchat@options$select_commun$pairs, 'character') ) {
			file <- cellchat@options$select_commun$pairs[[1]]
			if ( file.exists(file) ) {
				pair <- read.table(file, sep = "\t")
				cellchat@options$select_commun$pairs <- lapply(as.data.frame(t(pair[,1:2])), c)
			}
		}

		cellchat@idents <- droplevels(cellchat@idents)
		cellchat@options$color_idents <- color[levels(cellchat@idents)]
		yaml::write_yaml(as.list(cellchat@options$color_idents), file = paste0(outpref, '/color.yaml'))

		saveRDS(cellchat, file = paste0(outpref, "/", "cellchat.init.Rds"))

		outfile[[i]] <- paste0(outpref, "/", "cellchat.init.Rds")

}
write.table(t(as.data.frame(outfile, check.names = F)), file = paste0(outdir, "/sample.list"), quote = F, col.names = F, sep = "\t")

message('ALL DONE!')


