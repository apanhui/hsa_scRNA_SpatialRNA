import sys
import os
if len(sys.argv) != 4:
    print(" ".join(["usage :", sys.executable, sys.argv[0], "<st.h5ad>", "<indir>", "<outdir>"]))
    sys.exit()
else :
    st_h5ad = os.path.abspath(sys.argv[1])
    indir = os.path.abspath(sys.argv[2])
    outdir = os.path.abspath(sys.argv[3])

use_gpu = True

import scanpy as sc
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

import torch
torch.backends.cudnn.enabled = True
torch.backends.cudnn.benchmark = True 

import cell2location

from matplotlib import rcParams
rcParams['pdf.fonttype'] = 42 # enables correct plotting of text for PDFs

results_folder = indir
ref_run_name = f'{results_folder}/reference_signatures'
run_name = f'{results_folder}/cell2location_map'

from cell2location.utils.filtering import filter_genes
from cell2location.models import RegressionModel

adata_vis = sc.read(st_h5ad)

adata_file = f"{ref_run_name}/sc.h5ad"
adata_ref = sc.read_h5ad(adata_file)
mod = cell2location.models.RegressionModel.load(f"{ref_run_name}", adata_ref)

os.chdir(outdir)

# export estimated expression in each cluster
if 'means_per_cluster_mu_fg' in adata_ref.varm.keys():
    inf_aver = adata_ref.varm['means_per_cluster_mu_fg'][[f'means_per_cluster_mu_fg_{i}' for i in adata_ref.uns['mod']['factor_names']]].copy()
else:
    inf_aver = adata_ref.var[[f'means_per_cluster_mu_fg_{i}' for i in adata_ref.uns['mod']['factor_names']]].copy()

inf_aver.columns = adata_ref.uns['mod']['factor_names']

### Cell2location: spatial mapping
# find shared genes and subset both anndata and reference signatures
intersect = np.intersect1d(adata_vis.var_names, inf_aver.index)
adata_vis = adata_vis[:, intersect].copy()
inf_aver = inf_aver.loc[intersect, :].copy()

# prepare anndata for cell2location model
cell2location.models.Cell2location.setup_anndata(adata=adata_vis, batch_key="orig.ident", layer = 'counts')

mod = cell2location.models.Cell2location(
    adata_vis, cell_state_df=inf_aver,
    # the expected average cell abundance: tissue-dependent
    # hyper-prior which can be estimated from paired histology:
    N_cells_per_location=30,
    # hyperparameter controlling normalisation of
    # within-experiment variation in RNA detection:
    detection_alpha=20
    )
mod.view_anndata_setup()

import gc
gc.collect()
torch.cuda.empty_cache()

mod.train(max_epochs=10000,
    # train using full data (batch_size=None)
    batch_size=2500,
    # use all data points in training because
    # we need to estimate cell abundance at all locations
    train_size=1,
    use_gpu=use_gpu,
    )

# In this section, we export the estimated cell abundance (summary of the posterior distribution).
adata_vis = mod.export_posterior(adata_vis, sample_kwargs={'num_samples': 1000, 'batch_size': 2500, 'use_gpu': use_gpu})

# Save model
mod.save(f"{run_name}", overwrite=True)

# plot ELBO loss history during training, removing first 100 epochs from the plot
mod.plot_history(1000)
plt.legend(labels=['full data training']);
plt.savefig(f'{run_name}/_history.pdf')
plt.close()

mod.plot_QC()
plt.savefig(f'{run_name}/_QC.pdf')
plt.close()

# Save anndata object with results
adata_file = f"{run_name}/sp.h5ad"
adata_vis.write(adata_file)

#fig = mod.plot_spatial_QC_across_batches()

### Visualising cell abundance in spatial coordinates
# add 5% quantile, representing confident cell abundance, 'at least this amount is present',
# to adata.obs with nice names for plotting
adata_vis.obs[adata_vis.uns['mod']['factor_names']] = adata_vis.obsm['q05_cell_abundance_w_sf']

for i in adata_vis.obsm.keys() :
    if i.endswith('_cell_abundance_w_sf') :
        data = adata_vis.obsm[i].copy()
        data.columns = adata_vis.uns['mod']['factor_names']
        data.to_csv(i + ".xls", sep = "\t")

# select one slide
from cell2location.utils import select_slide
from cell2location.plt import plot_spatial

for name in adata_vis.obs['orig.ident'].cat.categories : 
    slide = select_slide(adata_vis, name, 'orig.ident') 
    slide.uns['spatial'] = {name : adata_vis.uns["spatial"][name]}
    # plot in spatial coordinates
    with mpl.rc_context({'axes.facecolor': 'black', 'figure.figsize': [4.5, 5]}):
        spot_size = slide.uns['spatial'][name]['scalefactors']['spot_diameter_fullres']
        scale_factor = slide.uns['spatial'][name]['scalefactors'][f"tissue_lowres_scalef"]
        circle_radius = scale_factor * spot_size * 0.5
        size = 2.5 / circle_radius
        #color_by = ['orig.ident', 'seurat_clusters'] + slide.uns['mod']['factor_names']
        color_by = slide.uns['mod']['factor_names']
        sc.pl.spatial(slide, cmap='magma',
            color = color_by,
            ncols = int(np.ceil(np.sqrt(len(color_by)))),
            size=size, img_key='lowres', alpha_img=0,
            # limit color scale at 99.2% quantile of cell abundance
            vmin=0, vmax='p99.2'
        )
        plt.savefig(f'{name}.spatial.pdf')
        plt.close() 
#for name in adata_vis.obs['orig.ident'].cat.categories :
    # Now we use cell2location plotter that allows showing multiple cell types in one panel
    # select up to 6 clusters
    clust_labels = slide.uns['mod']['factor_names'][:7]
    clust_col = ['' + str(i) for i in clust_labels] # in case column names differ from labels
    slide = select_slide(adata_vis, name, 'orig.ident')
    slide.uns['spatial'] = {name : adata_vis.uns["spatial"][name]}
    with mpl.rc_context({'figure.figsize': (15, 15)}):
        fig = plot_spatial(
            adata=slide,
            # labels to show on a plot
            color=clust_col, labels=clust_labels,
            img_key = 'lowres',
            show_img= False,
            # 'fast' (white background) or 'dark_background'
            #style='fast',
            # limit color scale at 99.2% quantile of cell abundance
            max_color_quantile=0.992,
            # size of locations (adjust depending on figure size)
            circle_diameter=6,
            colorbar_position='right'
            )
        fig.savefig(f'{name}.collapse_spatial.pdf')
        plt.close()

### Downstream analysis

## Identifying discrete tissue regions by Leiden clustering

# compute KNN using the cell2location output stored in adata.obsm
sc.pp.neighbors(adata_vis, use_rep='q05_cell_abundance_w_sf', n_neighbors = 15)

# Cluster spots into regions using scanpy
sc.tl.leiden(adata_vis, resolution=1.1)

# add region as categorical variable
adata_vis.obs["region_cluster"] = adata_vis.obs["leiden"].astype("category")

# compute UMAP using KNN graph based on the cell2location output
sc.tl.umap(adata_vis, min_dist = 0.3, spread = 1)

# show regions in UMAP coordinates
with mpl.rc_context({'axes.facecolor': 'white', 'figure.figsize': [16, 8]}):
    fig, axes = plt.subplots(ncols = 2)
    sc.pl.umap(adata_vis, 
               color=['orig.ident'], 
               size=30, 
               color_map = 'RdPu', 
               ncols = 2, 
               legend_fontsize=20, 
               ax = axes[0])
    sc.pl.umap(adata_vis, 
               color=['region_cluster'],
               size=30, 
               color_map = 'RdPu', 
               ncols = 2, 
               legend_loc='on data', 
               legend_fontsize=20,
               ax = axes[1])
    fig.tight_layout()
    fig.savefig('cluster_by_abundance.umap.pdf')
    plt.close()

# plot in spatial coordinates
label = adata_vis.obs['orig.ident'].cat.categories
ncols = min(len(label), 4)
nrows = int(np.ceil(len(label) / ncols))

with mpl.rc_context({'axes.facecolor': 'black','figure.figsize': [4.5 * ncols, 5 * nrows]}):
    fig, axes = plt.subplots(ncols = ncols, nrows = nrows, squeeze=False)
    axes = axes.reshape(nrows, ncols)

    for i in range(nrows) :
        for j in range(ncols) :
            k = i * ncols + j
            if k >= len(label) :
                #axes[i, j].axis('off')
                axes[i, j].set_visible(False)
                continue
            name = label[k]
            slide = select_slide(adata_vis, name, 'orig.ident')
            slide.uns['spatial'] = {name : adata_vis.uns["spatial"][name]}
            spot_size = slide.uns['spatial'][name]['scalefactors']['spot_diameter_fullres']
            scale_factor = slide.uns['spatial'][name]['scalefactors'][f"tissue_lowres_scalef"]
            circle_radius = scale_factor * spot_size * 0.5
            size = 2.5 / circle_radius
            sc.pl.spatial(slide, color=['region_cluster'], size = size, img_key='lowres', alpha=1, ax = axes[i, j], library_id = name)

    fig.tight_layout()
    fig.savefig('cluster_by_abundance.spatial.pdf')
    plt.close()

## Identifying cellular compartments / tissue zones using matrix factorisation (NMF)
from cell2location import run_colocation
res_dict, adata_vis = run_colocation(
    adata_vis,
    model_name='CoLocatedGroupsSklearnNMF',
    train_args={
        'n_fact': np.arange(11, 13), # IMPORTANT: use a wider range of the number of factors (5-30)
        'sample_name_col': 'orig.ident', # columns in adata_vis.obs that identifies sample
        'n_restarts': 3 # number of training restarts
    },
    # the hyperparameters of NMF can be also adjusted:
    model_kwargs={'alpha': 0.01, 'init': 'random', "nmf_kwd_args": {"tol": 0.000001}},
    export_args={'path': f'{run_name}/CoLocatedComb/'}
    )

# Here we plot the NMF weights (Same as saved to `cell_type_fractions_heatmap`)
res_dict['n_fact12']['mod'].plot_cell_type_loadings()
plt.savefig('plot_cell_type_loadings.pdf')
plt.close()

## Estimate cell-type specific expression of every gene in the spatial data (needed for NCEM)

# Compute expected expression per cell type
expected_dict = mod.module.model.compute_expected_per_cell_type(mod.samples["post_sample_q05"], mod.adata_manager)

# Add to anndata layers
for i, n in enumerate(mod.factor_names_):
    adata_vis.layers[n] = expected_dict['mu'][i]

# Save anndata object with results
adata_file = f"{run_name}/sp.h5ad"
adata_vis.write(adata_file)

