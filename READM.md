## Pre-install software and Rpackages

### Software
+ R-4.1.3
+ python-0.2.4
+ Cell2location-0.1.3
+ stereoscope-0.3.1
+ velocyto-0.17.17

### R packages
+ R version4.1.3
+ DoubletFinder_2.0.3
+ Seurat_4.1.0
+ SeuratObject_4.0.4
+ ggplot2_3.3.5
+ Rcpp_1.0.8.3
+ dplyr_1.0.9
+ yaml_2.3.5
+ future_1.30.0
+ patchwork_1.1.1
+ harmony_0.1.0
+ scales_1.3.0
+ ggridges_0.5.3
+ stringr_1.4.0
+ grid_4.1.3
+ cowplot_1.1.1
+ spatstat.core_2.4-2
+ scattermore_0.8
+ RColorBrewer_1.1-3
+ monocle_2.28.0
+ Matrix_1.6-5
+ slingshot_2.2.1
+ CellChat_2.1.2
+ spacexr2.2.1
+ rlang_1.1.1
+ MuSiC_1.0.0
+ limma_3.50.3

## Scripts
### 1. Single-cell RNA-seq analysis

#### Cell-cluster

Seurat.R  --  Cluster analysis with Seurat  

#### Cellchat-analysis

seurat2cellchat.R -- Cell communication analysis with Cellchat  

#### Pseudotime-analysis

monocle.R -- pseudotime analysis with Monocle2  
Slingshot.R -- pseudotime analysis with Slingshot  

#### scVelo-analysis

Run_scvelo.py -- scVelo RNA analysis  

##### shell scripts

Rscript 1.Single-cell-RNA-seq-analysis/Cell-cluster/Seurat.R parameter.yaml outdir 1.Single-cell-RNA-seq-analysis/Cell-cluster/Seurat_lib.R  
Rscript 1.Single-cell-RNA-seq-analysis/Cellchat-analysis/seurat2cellchat.R obj.Rda conf.yaml outdir 1.Single-cell-RNA-seq-analysis/Cellchat-analysis  
Rscript 1.Single-cell-RNA-seq-analysis/Pseudotime-analysis/RunMonocle2.R config.yaml obj.Rda outdir 1.Single-cell-RNA-seq-analysis/Pseudotime-analysis  
Rscript 1.Single-cell-RNA-seq-analysis/Pseudotime-analysis/Slingshot.R config.yaml obj.Rda dir 1.Single-cell-RNA-seq-analysis/Pseudotime-analysis  
python 1.Single-cell-RNA-seq-analysis/scVelo-analysis/Run_scvelo.py parameter.yaml outdir  

### 2.Spatial-RNA-seq-analysis

#### Spot-cluster

Spatial.R -- Spot cluster analysis with Spatial  

#### Spatial-partition

RunRCTD.R -- RCTD analysis  

PrepStereoscope.R -- Stereoscope analysis  

2.run_Cell2location.py -- Cell2location analysis  

##### shell scripts

Rscript 2.Spatial-RNA-seq-analysis/Spot-cluster/Spatial.R parameter.yaml outdir 2.Spatial-RNA-seq-analysis/Spot-cluster/Spatial_lib.R  
Rscript 2.Spatial-RNA-seq-analysis/Spatial-partition/RunRCTD.R conf.yaml rds1 rds2 outdir 2.Spatial-RNA-seq-analysis/Spatial-partition  
Rscript 2.Spatial-RNA-seq-analysis/Spatial-partition/PrepStereoscope.R  conf.yaml rds1 rds2 outdir 2.Spatial-RNA-seq-analysis/Spatial-partition  
python 2.Spatial-RNA-seq-analysis/Spatial-partition/1.build_model.py ST.h5ad SC.h5ad outdir  
python 2.Spatial-RNA-seq-analysis/Spatial-partition/2.run_Cell2location.py ST.h5ad outdir/results outdir  

### 3.LncRNA

cis_tran.R -- cis/trans analysis plot  
density.R -- expression density plot  

#### shell scripts

Rscript cis_tran.R  
Rscript density.R  
