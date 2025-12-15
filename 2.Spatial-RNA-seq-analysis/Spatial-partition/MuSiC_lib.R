.PlotSpatial <- function(object, images = NULL, features = NULL, group.by = NULL, combine = TRUE, legend.title.position = "top", alpha = c(0.1,1), gap.between.images = TRUE, pt.size = 1.6, ... ){
  if ( is.null(images) ) images <- Images(object)

  pt.size.factor <- sapply(images, function(image) {
      cells <- intersect(Cells(object), rownames(object@images[[image]]@coordinates))
      radius.scale <- 0.01053 / object@images[[image]]@spot.radius
      diff.row <- diff(range(object@images[[image]]@coordinates[cells, "row"]))
      diff.col <- diff(range(object@images[[image]]@coordinates[cells, "col"]))
#      pt.size <- (78 * 240 - 100) / (diff.row * 240 + 140) * pt.size * radius.scale

      diff.imagerow <- diff(range(object@images[[image]]@coordinates[cells, "imagerow"]))
      diff.imagecol <- diff(range(object@images[[image]]@coordinates[cells, "imagecol"]))
      mr <- diff.imagerow / diff.row
      mc <- diff.imagecol / diff.col
#      print(c(mr,mc))
      if ( mr < 100 ) { ## is.rotated
        mr <- diff.imagecol / diff.row
        mc <- diff.imagerow / diff.col
      }
      pt.size.r <- (120         * 77)  / (mr * diff.row) * pt.size * radius.scale
      pt.size.c <- (120/sqrt(3) * 127) / (mc * diff.col) * pt.size * radius.scale
#      print(c(pt.size.r, pt.size.c))
      pt.size <- min(pt.size.r, pt.size.c)
      return(pt.size)
  })
  print(pt.size.factor)

  p.cls <- list()
  for ( i in images ) {
      p.cls <- c(p.cls, SpatialPlot(object, images = i, pt.size.factor = pt.size.factor[i],
          features = features, group.by = group.by,
          alpha = alpha, combine = F, ...))
  }

  if ( !is.null(features) ){
      p.cls <- p.cls[unlist(split(seq(p.cls), seq(features)))]
      for ( j in seq(p.cls)) {
          name <- FindFeaturesName(object, features = p.cls[[j]]$labels$fill)
          name <- stringr::str_wrap(name, width = 10)
          p.cls[[j]] <- p.cls[[j]] + guides(fill = guide_colorbar(title = name, title.position = legend.title.position))+
              theme(plot.margin = margin(t = 0.5, b = 0.5, unit = "line"), legend.title.align = 0.5)

          if ( gap.between.images && j %% length(images) == 0 ) {
            ## add margin space between each features
            ## feature1-image1|feature1-image2| [margin] |feature2-image1|feature2-image2
              p.cls[[j]] <- p.cls[[j]] + theme(plot.margin = margin(0.5,1,0.5,0,"line"))
          }
      }
  }

  if ( length(images) > 1 ) {
      for ( j in seq(p.cls)) {
          ## add images name for each plots
          index <- j - floor((j - 0.0001)/length(images)) * length(images)
          p.cls[[j]] <- p.cls[[j]] + ggtitle(label = images[index]) +
              theme(plot.title = element_text(hjust = 0.5, margin = margin(0.5,0,0.5,0, unit = "line")))
      }
  }

  if ( combine ) {
      p <- wrap_plots(p.cls)
      return(p)
  } else {
      return(p.cls)
  }
}

as.ExpressionSet <- function(object, assay = NULL, slot = "counts"){
		if ( class(object) == "ExpressionSet" ) {
				return(object)
		} else if ( class(object) == "SingleCellExperiment" ) {
				## TODO 
		} else if ( class(object) == "Seurat" ) {
				## assay
				if ( is.null(assay) ) assay <- DefaultAssay(object = object)
				assayData <- GetAssayData(object = object, assay = assay, slot = slot)

				MAX <- 2^31 - 1
				if ( 1.0 * nrow(assayData) * ncol(assayData) > MAX ) {
						max.ncol <- floor(MAX/nrow(assayData) / 2)
						chunk <- split(seq(ncol(assayData)), ceiling(seq(ncol(assayData))/max.ncol))
						assayData <- do.call(cbind, lapply(chunk, function(i) as.matrix(assayData[,i])))
				} else {
						assayData <- as.matrix(assayData)
				}

				## pData
				cell.metadata <- object[[]]
				pData <- new(Class = "AnnotatedDataFrame", data = cell.metadata)

				## fData
				if ( exists('fData', object@misc) ) {
						feature.metadata <- object@misc$fData
						if (!"gene_short_name" %in% colnames(x = feature.metadata)) {
								feature.metadata$gene_short_name <- feature.metadata$name
						}
				}else{
						feature.metadata <- object[[assay]][[]]
						if (!"gene_short_name" %in% colnames(x = feature.metadata)) {
								feature.metadata$gene_short_name <- rownames(x = feature.metadata)
						}
				}
				fData <- new(Class = "AnnotatedDataFrame", data = feature.metadata)

				## object
				es <- Biobase::ExpressionSet(assayData = assayData, phenoData = pData, featureData = fData)
				return(es)
		} else {
				stop("Unsupport object class : ", class(object))
		}
}




RunMusic_prop <- function(query, refer, cluster.name = "seurat_clusters", sample.name = "orig.ident", assay = NULL, slot = "counts", ...){
		query <- as.ExpressionSet(query, slot = slot, assay = assay)
		refer <- as.ExpressionSet(refer, slot = slot, assay = assay)

		prop <- MuSiC::music_prop(
				bulk.eset = query,
				sc.eset   = refer,
				clusters  = cluster.name,
				samples   = sample.name,
				...
		)
		return(prop)
}



PlotCorr <- function(object.x, object.y, group.by.x = "orig.ident", group.by.y = "orig.ident", slot = "data", label.x = "exp.x", label.y = "exp.y", plot.size = 7, method = c("pearson", "spearman")) {
		method <- match.arg(method)
		feature <- intersect(rownames(object.x), rownames(object.y))

		x <- CalAvgExp(object.x, features = feature, group.by = group.by.x, slot = slot, is.return = T)
		y <- CalAvgExp(object.y, features = feature, group.by = group.by.y, slot = slot, is.return = T)
		corr <- cor(x,y, method = method)
		corr <- reshape2::melt(corr)
		p <- ggplot(corr, aes(x = Var1, y = Var2)) +
			geom_tile(aes(fill = value)) + 
			scale_fill_viridis_c(paste(method, "correlation"), option = "D") +
			labs(x = label.x, y = label.y) +
			heatmap_theme_default() + 
			theme(legend.position = "top",
					legend.title = element_text(color = "#000000"),
					legend.key.width = unit(plot.size/2, units = 'inches') / 5, ## colorbar default 5 elements
					axis.title = element_text(color = "#000000", size = 20),
					axis.title.y = element_text(angle = 90))
		outfile <- "Sample.cor.heatmap.pdf"
		ggsave(p, file = outfile, width = plot.size, height = plot.size)
}

PlotCorrDensity <- function(object.x, object.y, group.by.x = "orig.ident", group.by.y = "orig.ident", slot = "data", label.x = "exp.x", label.y = "exp.y", plot.size = 7, method = c("pearson", "spearman"), outpref = "Correlation") { 
		method <- match.arg(method)
		feature <- intersect(rownames(object.x), rownames(object.y))

		x <- GetAssayData(object.x, slot = slot)[feature,,drop = FALSE]
		y <- GetAssayData(object.y, slot = slot)[feature,,drop = FALSE]
		if ( slot == "data" ) {
				if ( sum(as.integer(x@x) - x@x != 0) > 0 ) {
						x <- expm1(x)
				}
				if ( sum(as.integer(y@x) - y@x != 0) > 0 ) {
						y <- expm1(y)
				}
		}

		if ( is.null(group.by.x) || is.null(group.by.y) ) {
				x <- Matrix::rowMeans(x)
				y <- Matrix::rowMeans(y)
				p <- PlotExpCorr(x, y, label.x = label.x, label.y = label.y, method = method)
				outfile <- paste0(outpref, ".", label.x, "-", label.y, ".pdf")
				ggsave(p, file = outfile, width = plot.size * 1.2, height = plot.size)
				invisible(paste0(label.x, "-", label.y))
		} else {
				outname <- NULL
				for ( i in unique(object.x@meta.data[[group.by.x]]) ) {
					x.tmp <- x[, object.x@meta.data[[group.by.x]] == i]
					x.tmp <- Matrix::rowMeans(x.tmp)
					for ( j in unique(object.y@meta.data[[group.by.y]]) ) {
							y.tmp <- y[, object.y@meta.data[[group.by.y]] == j]
							y.tmp <- Matrix::rowMeans(y.tmp)
							p <- PlotExpCorr(x.tmp, y.tmp, label.x = label.x, label.y = label.y, method = method)
							outfile <- paste0(outpref, ".", i, '-', j, ".pdf")
							ggsave(p, file = outfile, width = plot.size * 1.2, height = plot.size)
							outname <- c(outname, paste0(i, '-', j))
					}
				}
				invisible(outname)
		}
}

PlotExpCorr <- function(exp.x, exp.y, label.x = "exp.x", label.y = "exp.y", method = c("pearson", "spearman")){
		get_density <- function (x, y, ...) {
				dens <- MASS::kde2d(x, y, ...)
				ix <- findInterval(x, dens$x)
				iy <- findInterval(y, dens$y)
				ii <- cbind(ix, iy)
				return(dens$z[ii])
		}
		method <- match.arg(method)

		common_id <- intersect(names(exp.x), names(exp.y))

		data <- data.frame(exp.x = exp.x[common_id], exp.y = exp.y[common_id])
		data.cor <- cor(data$exp.x, data$exp.y, method = method)
		cor_anno <- paste0("R = ", sprintf("%0.2f", data.cor))

		data$exp.x <- log2(data$exp.x)
		data$exp.y  <- log2(data$exp.y)
		data <- data[is.finite(data$exp.x) & is.finite(data$exp.y),,drop = FALSE]
		data$density <- get_density(data$exp.x, data$exp.y, n = 100)

		p <- ggplot(data) + 
		geom_point(aes(exp.x, exp.y, color = density), alpha = 0.6, size = 0.5) + 
		scale_color_viridis_c(option = "D") +
		labs(x = eval(substitute(expression(log[2] * "(mean " * x * ")"), env = list(x=label.x))),
			 y = eval(substitute(expression(log[2] * "(mean " * x * ")"), env = list(x=label.y))),
			 color = paste0(cor_anno, "\n\n", "Density of dots")) +
		dot_theme_default() +
		theme(legend.title = element_text(size = 14))

		return(p)
}



PlotPropHeatmap <- function(ST.obj, mat = NULL, ST.cluster.name = "seurat_clusters", ST.sample.name = "orig.ident", outpref = "Proption.Heatmap", is.split = TRUE, annot_colors = NULL){
		if ( is.null(mat) ) {
				if ( "Prop" %in% Assays(ST.obj) ) {
						mat <- t(ST.obj[["Prop"]]@data)
				} else {
						stop()
				}
		}
#		annot_row <- meta[rownames(mat), ST.cluster.name, drop = FALSE]
		annot_row <- ST.obj[[ST.cluster.name]]
		colnames(annot_row)[colnames(annot_row) == ST.cluster.name] <- "cluster"
		annot_colors <- annot_colors %||% SetColor(annot_row$cluster)
		pheatmap::pheatmap(mat, cluster_rows = F, cluster_cols = F, scale = "none", show_rownames = F,
				annotation_colors = list(cluster = annot_colors), annotation_row = annot_row,
				filename = paste0(outpref, ".pdf"))
		if ( is.split ) {
		for ( sample in Images(ST.obj) ) {
				cells <- intersect(rownames(mat), Cells(ST.obj)[ST.obj@meta.data[[ST.sample.name]] == sample]) ## keep order
				annot_row_tmp <- droplevels(annot_row[cells, , drop=F])
				sample <- gsub("[ /\\]", "_", sample)
				pheatmap::pheatmap(mat[cells, , drop=F], cluster_rows = F, cluster_cols = F, scale = "none", show_rownames = F,
						annotation_colors = list(cluster = annot_colors[levels(annot_row_tmp$cluster)]), annotation_row = annot_row_tmp,
						filename = paste0(outpref, ".",sample,".pdf"))
		}
		}
}

PlotSCMarkerInST <- function(ST.obj, marker.list = NULL, groups = NULL, outpref = "Markers", 
		assay = DefaultAssay(ST.obj), slot = "data") {
		if ( grepl("rd[as]$", marker.list, ignore.case = T) ) {
				marker.list <- Load(marker.list)
				marker.list <- marker.list[c("cluster", "gene")]
		} else {
				marker.list <- read.table(marker.list, header = T, sep = "\t", stringsAsFactors = FALSE)
				marker.list[[2]] <- FindFeaturesID(ST.obj, marker.list[[2]])
		}
		data <- GetAssayData(ST.obj, slot = slot, assay = assay)
		if ( slot == "data" ) {
				if ( sum(as.integer(data@x) - data@x != 0) > 0 ){
						data <- expm1(data)
				}
		}
		marker.list <- marker.list[marker.list[[2]] %in% rownames(data),drop = FALSE, ]
		marker.mat <- by(marker.list[[2]], marker.list[[1]], function(x) Matrix::colMeans(data[x,,drop = FALSE]))
		marker.mat <- do.call(rbind, marker.mat)
		ST.obj[["marker.mat"]] <- CreateAssayObject(data = marker.mat)
		DefaultAssay(ST.obj) <- "marker.mat"
		PlotSpatialMarkers(ST.obj, features = rownames(ST.obj), images = groups, outpref = outpref)
}


PlotPropCircos <- function(ST.obj, mat = NULL, group.by = "seurat_clusters", outfile = "Proption.Circos.pdf", group.name = switch(group.by, 'seurat_clusters' = 'Cluster', 'orig.ident' = 'Samples', group.by), color.1 = NULL, color.2 = NULL) {
		if ( is.null(mat) ) {
				if ( "Prop" %in% Assays(ST.obj) ) {
						mat <- t(ST.obj[["Prop"]]@data)
				} else {
						stop()
				}
		}
		mat <- cbind(`colnames<-`(data.frame(ST.obj[[group.by]][rownames(mat),]), group.name), mat)
		data.out <- reshape2::melt(mat, id.vars = group.name, variable.name = "Celltype") %>%
				mutate(value = as.numeric(value)) %>% 
				group_by(!! as.name(group.name), Celltype) %>% summarise(value = sum(value)) %>%
				select(Celltype, !! as.name(group.name), value)

		data <- data.out %>% mutate(!! as.name(group.name) := paste(group.name, !! as.name(group.name)), Celltype = Celltype)
		levels <- paste(group.name, levels(data.out[[group.name]]))
		data[[group.name]] <- factor(data[[group.name]], levels = levels)
		color.1 <- color.1 %||% SetColor(data$Celltype)
		color.2 <- color.2 %||% SetColor(data[[group.name]], type = "ggsci", tag = "npg")
		pdf(outfile, width = 10, height = 10)
		replayPlot(circ.plot(data, color.use = c(color.1, color.2)))
		dev.off()

		invisible(data.out)
}


FindSCMarkers <- function(ST.obj, SC.obj, mat = NULL, groups = NULL,
				ST.cluster.name = "seurat_clusters", ST.sample.name = "orig.ident",
				SC.cluster.name = "seurat_clusters", stat.thres = 0.15, ...) {
		if ( is.null(mat) ) {
				if ( "Prop" %in% Assays(ST.obj) ) {
						mat <- t(ST.obj[["Prop"]]@data)
				} else {
						stop()
				}
		}
		Idents(ST.obj) <- ST.cluster.name
		Idents(SC.obj) <- SC.cluster.name
		TMP.markers <- list()
		SC.markers <- list()
		which.celltypes <- by(Cells(ST.obj), ST.obj@meta.data[c(ST.sample.name, ST.cluster.name)], function(x) Matrix::colSums(mat[x,,drop = F] > stat.thres))
		for ( group in names(groups) ) {
				samples <- groups[[group]]
				for ( ST.cluster in dimnames(which.celltypes)[[ST.cluster.name]] ) {
						which.celltypes.dt <- do.call(rbind, which.celltypes[samples, ST.cluster])
						if ( !is.null(which.celltypes.dt) ){
								which.celltypes.dt <- Matrix::colSums(which.celltypes.dt)
								SC.clusters <- names(which.celltypes.dt)[which.celltypes.dt > 0]
								markers <- TMP.markers[[paste(SC.clusters, collapse = '_')]]
								if ( is.null(markers) ) {
										tmp <- subset(SC.obj, idents = SC.clusters)
										markers <- DoFindAllMarkers(tmp, group.by = SC.cluster.name, ...)
										TMP.markers[[paste(SC.clusters, collapse = '_')]] <- markers
								}
								SC.markers[[group]][[ST.cluster]] <- markers
						}
				}
		}
		return(SC.markers)
}


PlotHubgeneFeatures <- function(ST.obj, ST.markers, SC.markers, groups = NULL, top.num = 5, ST.sample.name = "orig.ident") {
		HUB.gene <- list()
		for ( group in names(ST.markers) ) {
				if ( ! group %in% names(groups) ) next
				samples <- groups[[group]]
				for ( ST.cluster in unique(ST.markers[[group]]$cluster) ) {
						ST.gene <- ST.markers[[group]]$gene[ST.markers[[group]]$cluster == ST.cluster]
						for ( SC.cluster in unique(SC.markers[[group]][[ST.cluster]]$cluster) ) {
								markers <- subset(SC.markers[[group]][[ST.cluster]], cluster == SC.cluster)
								SC.gene <- markers$gene
								hub.gene <- intersect(ST.gene, SC.gene)
#								hub.gene <- head(hub.gene, top.num)
								HUB.gene[[group]][[ST.cluster]][[SC.cluster]] <- hub.gene
						}
						tmp <- ST.obj[, ST.obj@meta.data[[ST.sample.name]] %in% samples]
						gene <- head(intersect(unlist(HUB.gene[[group]][[ST.cluster]]), rownames(tmp)), top.num)
						if ( length(gene) > 0 ) {
								PlotAboutFeatures(tmp, unique(gene), outpref = paste(group, ST.cluster, sep = "."))
								PlotSpatialMarkers(tmp, features = unique(gene), images = samples, outpref = paste(group, ST.cluster, "Spatial", sep = "."))
						}
				}
		}
		namelist <- do.call(rbind, lapply(names(HUB.gene), function(x)
					data.frame(Group = x, Cluster = names(HUB.gene[[x]]))
		))
		WriteTable(namelist, file = "namelist")

		return(invisible(HUB.gene))
}

StatSCMarkers <- function(SC.obj, SC.markers, color = SC.obj@misc$color.cluster, outpref = "DeGene") {
		if ( is.null(color) ) {
				color <- SetColor(Idents(SC.obj))
		}
		for ( group in names(SC.markers) ) {
				for ( ST.cluster in names(SC.markers[[group]]) ) {		
						if ( ! is.null(color) && ! all(SC.markers[[group]][[ST.cluster]]$cluster %in% names(color)) ) {								
								color <- SetColor(SC.markers[[group]][[ST.cluster]]$cluster)
						}
						StatMarker(SC.markers[[group]][[ST.cluster]], color = color, outpref = paste0(outpref, ".stat.", group, ".ST_", ST.cluster))
						ListMarker(SC.obj, SC.markers[[group]][[ST.cluster]], outfile = paste0(outpref, ".list.", group, ".ST_", ST.cluster, ".xls"), group.by.name = "Celltype")
				}

				marker_num <- lapply(SC.markers[[group]], function(x) t(table(x$cluster)))
				marker_num <- reshape2::dcast(do.call(rbind, lapply(names(marker_num), function(x) reshape2::melt(`rownames<-`(marker_num[[x]], x), varnames = c("Cluster", "Celltype") ))), Cluster ~ Celltype, fill = "-")
				WriteTable(marker_num, file = paste0(outpref, ".stat.", group, ".xls"))
		}
		namelist <- do.call(rbind, lapply(names(SC.markers), function(x)
#				do.call(rbind, lapply(names(SC.markers[[x]]), function(y)
#						data.frame(Group = x, Cluster = y, CellTypes = unique(SC.markers[[x]][[y]]$cluster) )))
				data.frame(Group = x, Cluster = names(SC.markers[[x]]))
		))
		WriteTable(namelist, file = paste0(outpref, ".namelist"))
}

PlotPropNumber <- function(ST.obj, mat = NULL, images = NULL, stat.thres = 0.15, each.plot.size = 4, outfile = "Proption.num_stat.pdf", ...) {
		if ( is.null(mat) ) {
				if ( "Prop" %in% Assays(ST.obj) ) {
						mat <- t(ST.obj[["Prop"]]@data)
				} else {
						stop()
				}
		}
		if ( is.null(images) ) images <- Images(ST.obj)

		ST.obj[["number"]] <- as.factor(Matrix::rowSums(mat > stat.thres))
		npg_colors <- c("#cc4437", "#61acc9", "#438f78", "#324171", "#e18d73", "#747ea1", "#91c6b6", "#c0271d", "#674f3c", "#93447e")
		numbers <- unlist(ST.obj[["number"]]) %>% unlist() %>% unique() %>% as.character() %>% stringr::str_sort(numeric = TRUE)
		color <- colorRampPalette(npg_colors)(length(numbers)) %>% setNames(numbers)
		#color <- SetColor(unlist(ST.obj[["number"]]), "spot", "set1")
		plist <- .PlotSpatial(ST.obj, images = images, group.by = "number", combine = F, cols = color, ...)
		w <- ceiling(sqrt(length(plist)))
		h <- ceiling(length(plist) / w)
		wh.ratio <- sapply(images, function(x) (diff(range(ST.obj@images[[x]]@coordinates$col)) / 127) / (diff(range(ST.obj@images[[x]]@coordinates$row) / 77)))
		max.w <- max(sapply(split(wh.ratio, rep(1:h, each = w)), sum))
		p <- patchwork::wrap_plots(plist, nrow = h, ncol = w)
		#p <- wrap_plots(lapply(split(plist, rep(1:h, each = w)), wrap_plots, nrow = 1), ncol = 1)
		ggsave(p, file = outfile, width = max.w * each.plot.size, height = h * each.plot.size, limitsize = FALSE)
}

PlotPropSpatialHeatmap <- function(ST.obj, mat = NULL, images = NULL, each.plot.size = 4, outpref = "SpatialPropHeatmap", unify_legend = TRUE, ncol = NULL, method = c("align", "byrow", "bycol"), ...){
		if ( ! "Prop" %in% Assays(ST.obj) ) {
				if ( is.null(mat) ) {
						stop()
				}
				old.rn <- rownames(t(mat))
				ST.obj[["Prop"]] <- CreateAssayObject(data = t(mat))
				rownames(ST.obj[["Prop"]]@data) = old.rn
				rownames(ST.obj[["Prop"]]@meta.features) = old.rn
		}
		if ( is.null(images) ) images <- Images(ST.obj)
		for(i in rownames(ST.obj[["Prop"]])) {
#				p <- .PlotSpatial(ST.obj, features = i, assay = "Prop", ...)
				plist <- .PlotSpatial(ST.obj, features = i, assay = "Prop", combine = FALSE, gap.between.images = FALSE, ...)
				if ( unify_legend ) {
						for ( j in seq(plist)){
								for ( k in seq(plist[[j]]$scales$scales) ) {
										if ( plist[[j]]$scales$scales[[k]]$aesthetics == "fill" ) {
												plist[[j]]$scales$scales[[k]]$limits <- c(0, 1)
										}
								}
						}
				}
				p.data <- WrapPlots(ST.obj, plist, ncol = ncol, images = images, method = method)
				p <- p.data[[1]]
				w <- p.data[[2]]
				h <- p.data[[3]]
				if ( unify_legend ) {
						p <- p & theme(legend.position="right")
						p <- p + plot_layout(guides = "collect")
				}
				i <- gsub("[ /\\]", "_", i)
				ggsave(p, file = paste0(outpref, ".SC_", i, ".pdf"), width = w * each.plot.size, height = h * each.plot.size * 1.2, limitsize = FALSE)
		}
}

PlotPropSpatialPie <- function(ST.obj, mat = NULL, images = NULL, cols = NULL, combine = TRUE, outpref = "SpatialPropPie", each.plot.size = 7, ncol = NULL, nrow = NULL, ... ){
		if ( is.null(images) ) images <- Images(ST.obj)
		if ( is.null(cols) ) cols <- SetColor(colnames(mat))

		library(scatterpie)				
		p.cls <- list()
		for ( i in images ) {
				data <- GetTissueCoordinates(ST.obj, i)
				## SpatialPlot(cord = T) :
				data$imagerow <- sum(range(data$imagerow)) - data$imagerow
				data <- cbind(data, mat[rownames(data),])
				## find radius
				row <- min(unlist(sapply(diff(sort(ST.obj@images[[i]]@coordinates$imagerow)), function(y) if (y > 10) y)))
				col <- min(unlist(sapply(diff(sort(ST.obj@images[[i]]@coordinates$imagecol)), function(y) if (y > 10) y)))
				if ( col < row ) {						
						size <- diff(range(ST.obj@images[[i]]@coordinates$imagecol)) / diff(range(ST.obj@images[[i]]@coordinates$col))
				} else { ## is.rotated
						size <- diff(range(ST.obj@images[[i]]@coordinates$imagerow)) / diff(range(ST.obj@images[[i]]@coordinates$col))
				}
				size <- size * ST.obj[[i]]@scale.factors$lowres
				print(size)

				p.cls[[i]] <- ggplot() +
						geom_scatterpie(aes(x=imagecol, y=imagerow, r = size), data=data, cols=colnames(mat), color = NA) + 
						scale_fill_manual(NULL, values = cols) +
						coord_fixed()
				p.cls[[i]] <- p.cls[[i]] + ggtitle(label = i)
				p.cls[[i]] <- p.cls[[i]] + theme_bw() +
						theme(plot.title = element_text(hjust = 0.5, margin = margin(0.5,0,0.5,0, unit = "line"))) + 
						theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
		}

		if ( is.null(outpref) ) {
				if ( length(p.cls) == 1 ) {
						p.cls <- p.cls[[1]]
				}
				if ( combine ) {
						hw <- FindWHNum(length(p.cls), ncol, nrow)
						h <- hw[1]
						w <- hw[2]
						p.cls <- wrap_plots(p.cls, ncol = w, nrow = h) + plot_layout(guides = "collect")
				}
				return(p.cls)
		} else {
				if ( combine || length(p.cls) == 1) {
						hw <- FindWHNum(length(p.cls), ncol, nrow)
						h <- hw[1]
						w <- hw[2]
						p.cls2 <- wrap_plots(p.cls, ncol = w, nrow = h) + plot_layout(guides = "collect")
#						p.cls <- wrap_plots(lapply(split(p.cls, rep(1:h, each = w)), wrap_plots, nrow = 1), ncol = 1) + plot_layout(guides = "collect")
						ggsave(p.cls2, file = paste0(outpref, ".pdf"), width = w * each.plot.size, height = h * each.plot.size, limitsize = FALSE)
				}
				for ( i in names(p.cls) ) {
						ggsave(p.cls[[i]], file = paste0(outpref, ".", i, ".pdf"), width = each.plot.size, height = each.plot.size, limitsize = FALSE)
				}
		}
}

music_basis <- function (x, non.zero = TRUE, markers = NULL, clusters, samples, 
    select.ct = NULL, cell_size = NULL, ct.cov = FALSE, verbose = TRUE) 
{
    if (!is.null(select.ct)) {
        s.ct = sampleNames(x)[as.character(pData(x)[, clusters]) %in% 
            select.ct]
        x <- x[, s.ct, drop = FALSE]
    }
    if (non.zero) {
        nz.gene = rownames(x)[(rowSums(exprs(x)) != 0)]
        x <- x[nz.gene, , drop = FALSE]
    }
#    clusters <- as.character(pData(x)[, clusters])
#    samples <- as.character(pData(x)[, samples])
	clusters <- as.character(pData(x)[[clusters]])
	samples <- as.character(pData(x)[[samples]])

    M.theta <- sapply(unique(clusters), function(ct) {
        my.rowMeans(sapply(unique(samples), function(sid) {
            y = exprs(x)[, clusters %in% ct & samples %in% sid, 
                drop = FALSE]
            rowSums(y)/sum(y)
        }), na.rm = TRUE)
    })
    if (verbose) {
        message("Creating Relative Abundance Matrix...")
    }
    if (ct.cov) {
        nGenes = nrow(x)
        n.ct = length(unique(clusters))
        nSubs = length(unique(samples))
        Theta <- sapply(unique(clusters), function(ct) {
            sapply(unique(samples), function(sid) {
                y = exprs(x)[, clusters %in% ct & samples %in% 
                  sid, drop = FALSE]
                return(rowSums(y)/sum(y))
            })
        })
        if (!is.null(select.ct)) {
            m.ct = match(select.ct, colnames(Theta))
            Theta = Theta[, m.ct]
        }
        Sigma.ct = sapply(1:nGenes, function(g) {
            sigma.temp = Theta[nGenes * (0:(nSubs - 1)) + g, , drop = FALSE] ## modify here
            Cov.temp = cov(sigma.temp)
            Cov.temp1 = cov(sigma.temp[rowSums(is.na(Theta[nGenes * 
                (0:(nSubs - 1)) + 1,,drop = FALSE ])) == 0, ,drop = FALSE]) ## modify here
            Cov.temp[which(colSums(is.na(sigma.temp)) > 0), ] = Cov.temp1[which(colSums(is.na(sigma.temp)) > 0), ]
            Cov.temp[, which(colSums(is.na(sigma.temp)) > 0)] = Cov.temp1[, which(colSums(is.na(sigma.temp)) > 0)]
            return(Cov.temp)
        })
        colnames(Sigma.ct) = rownames(x)
		if ( all(is.na(Sigma.ct)) ) Sigma.ct[is.na(Sigma.ct)] <- 0 ## add here
        if (!is.null(markers)) {
            ids <- intersect(unlist(markers), rownames(x))
            m.ids = match(ids, rownames(x))
            Sigma.ct <- Sigma.ct[, m.ids]
        }
        if (verbose) {
            message("Creating Covariance Matrix...")
        }
    }
    else {
        Sigma <- sapply(unique(clusters), function(ct) {
            apply(sapply(unique(samples), function(sid) {
                y = exprs(x)[, clusters %in% ct & samples %in% 
                  sid, drop = FALSE]
                rowSums(y)/sum(y)
            }), 1, var, na.rm = TRUE)
        })
		if ( all(is.na(Sigma)) ) Sigma[is.na(Sigma)] <- 0 ## add here
        if (!is.null(select.ct)) {
            m.ct = match(select.ct, colnames(Sigma))
            Sigma = Sigma[, m.ct]
        }
        if (!is.null(markers)) {
            ids <- intersect(unlist(markers), rownames(x))
            m.ids = match(ids, rownames(x))
            Sigma <- Sigma[m.ids, ]
        }
        if (verbose) {
            message("Creating Variance Matrix...")
        }
    }
#    S <- sapply(unique(clusters), function(ct) {
#        my.rowMeans(sapply(unique(samples), function(sid) {
#            y = exprs(x)[, clusters %in% ct & samples %in% sid, 
#                drop = FALSE]
#            sum(y)/ncol(y)
#        }), na.rm = TRUE)
#    })
	S <- by(data = colnames(x), INDICES = list(samples, clusters), FUN = function(i) {
			y <- exprs(x)[, i, drop = FALSE]
			sum(y)/ncol(y)
	})
    if (verbose) {
        message("Creating Library Size Matrix...")
    }
    S[S == 0] = NA
    M.S = colMeans(S, na.rm = TRUE)
    if (!is.null(cell_size)) {
        if (!is.data.frame(cell_size)) {
            stop("cell_size paramter should be a data.frame with 1st column for cell type names and 2nd column for cell sizes")
        }
        else if (sum(names(M.S) %in% cell_size[, 1]) != length(names(M.S))) {
            stop("Cell type names in cell_size must match clusters")
        }
        else if (any(is.na(as.numeric(cell_size[, 2])))) {
            stop("Cell sizes should all be numeric")
        }
        my_ms_names <- names(M.S)
        cell_size <- cell_size[my_ms_names %in% cell_size[, 1], 
            ]
        M.S <- cell_size[match(my_ms_names, cell_size[, 1]), 
            ]
        M.S <- M.S[, 2]
        names(M.S) <- my_ms_names
    }
    D <- t(t(M.theta) * M.S)
    if (!is.null(select.ct)) {
        m.ct = match(select.ct, colnames(D))
        D = D[, m.ct]
        S = S[, m.ct]
        M.S = M.S[m.ct]
        M.theta = M.theta[, m.ct]
    }
    if (!is.null(markers)) {
        ids <- intersect(unlist(markers), rownames(x))
        m.ids = match(ids, rownames(x))
        D <- D[m.ids, ]
        M.theta <- M.theta[m.ids, ]
    }
    if (ct.cov) {
        return(list(Disgn.mtx = D, S = S, M.S = M.S, M.theta = M.theta, 
            Sigma.ct = Sigma.ct))
    }
    else {
        return(list(Disgn.mtx = D, S = S, M.S = M.S, M.theta = M.theta, 
            Sigma = Sigma))
    }
}
environment(music_basis) <- asNamespace("MuSiC")
assignInNamespace("music_basis", music_basis, ns = "MuSiC")

music.basic <- function (Y, X, S, Sigma, iter.max, nu, eps) 
{
    k = ncol(X)
    lm.D = nnls(X, Y)
    r = resid(lm.D)
    weight.gene = 1/(nu + r^2 + colSums((lm.D$x * S)^2 * t(Sigma)))
    Y.weight = Y * sqrt(weight.gene)
    D.weight = sweep(X, 1, sqrt(weight.gene), "*")
    lm.D.weight = nnls(D.weight, Y.weight)
    p.weight = lm.D.weight$x/sum(lm.D.weight$x)
    p.weight.iter = p.weight
    r = resid(lm.D.weight)
    for (iter in 1:iter.max) {
        weight.gene = 1/(nu + r^2 + colSums((lm.D.weight$x * 
            S)^2 * t(Sigma)))
        Y.weight = Y * sqrt(weight.gene)
        D.weight = X * as.matrix(sqrt(weight.gene))[, rep(1, 
            k)]
        lm.D.weight = nnls(D.weight, Y.weight)
        p.weight.new = lm.D.weight$x/sum(lm.D.weight$x)
        r.new = resid(lm.D.weight)
        if (sum(abs(p.weight.new - p.weight)) < eps) {
            p.weight = p.weight.new
            r = r.new
            R.squared = 1 - var(Y - X %*% as.matrix(lm.D.weight$x))/var(Y)
            fitted = X %*% as.matrix(lm.D.weight$x)
            var.p = diag(solve(t(D.weight) %*% D.weight, tol = 0)) * mean(r^2)/sum(lm.D.weight$x)^2 ## solve : system is computationally singular
            return(list(p.nnls = (lm.D$x)/sum(lm.D$x), q.nnls = lm.D$x, 
                fit.nnls = fitted(lm.D), resid.nnls = resid(lm.D), 
                p.weight = p.weight, q.weight = lm.D.weight$x, 
                fit.weight = fitted, resid.weight = Y - X %*% 
                  as.matrix(lm.D.weight$x), weight.gene = weight.gene, 
                converge = paste0("Converge at ", iter), rsd = r, 
                R.squared = R.squared, var.p = var.p))
        }
        p.weight = p.weight.new
        r = r.new
    }
    fitted = X %*% as.matrix(lm.D.weight$x)
    R.squared = 1 - var(Y - X %*% as.matrix(lm.D.weight$x))/var(Y)
    var.p = diag(solve(t(D.weight) %*% D.weight, tol = 0)) * mean(r^2)/sum(lm.D.weight$x)^2 ## solve
    return(list(p.nnls = (lm.D$x)/sum(lm.D$x), q.nnls = lm.D$x, 
        fit.nnls = fitted(lm.D), resid.nnls = resid(lm.D), p.weight = p.weight, 
        q.weight = lm.D.weight$x, fit.weight = fitted, resid.weight = Y - 
            X %*% as.matrix(lm.D.weight$x), weight.gene = weight.gene, 
        converge = "Reach Maxiter", rsd = r, R.squared = R.squared, 
        var.p = var.p))
}
environment(music.basic) <- asNamespace("MuSiC")
assignInNamespace("music.basic", music.basic, ns = "MuSiC")

