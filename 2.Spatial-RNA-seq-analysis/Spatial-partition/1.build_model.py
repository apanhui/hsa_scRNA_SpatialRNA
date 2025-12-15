import sys
import os
if len(sys.argv) != 4:
    print(" ".join(["usage :", sys.executable, sys.argv[0], "<st.h5ad>", "<sc.h5ad>", "<outdir>"]))
    sys.exit()
else :
    st_h5ad = os.path.abspath(sys.argv[1])
    sc_h5ad = os.path.abspath(sys.argv[2])
    outdir  = os.path.abspath(sys.argv[3])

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

adata_vis = sc.read(st_h5ad)
adata_ref = sc.read(sc_h5ad)

os.chdir(outdir)
results_folder = './results'
ref_run_name = f'{results_folder}/reference_signatures'
run_name = f'{results_folder}/cell2location_map'

from cell2location.utils.filtering import filter_genes
selected = filter_genes(adata_ref, cell_count_cutoff=5, cell_percentage_cutoff2=0.03, nonz_mean_cutoff=1.12)

# filter the object
adata_ref = adata_ref[:, selected].copy()

### Estimation of reference cell type signatures (NB regression)

# prepare anndata for the regression model
if not 'counts' in adata_ref.layers.keys():
    adata_ref.layers['counts'] = adata_ref.X

cell2location.models.RegressionModel.setup_anndata(adata=adata_ref,
    layer = 'counts',
    # 10X reaction / sample / batch
    batch_key='orig.ident',
    # cell type, covariate used for constructing signatures
    labels_key='seurat_clusters',
    # multiplicative technical effects (platform, 3' vs 5', donor effect)
#    categorical_covariate_keys=['Method']
    )

# create the regression model
from cell2location.models import RegressionModel
mod = RegressionModel(adata_ref)

# view anndata_setup as a sanity check
mod.view_anndata_setup()

torch.cuda.empty_cache()
mod.train(max_epochs=250, use_gpu=True)

# In this section, we export the estimated cell abundance (summary of the posterior distribution).
adata_ref = mod.export_posterior(adata_ref, sample_kwargs={'num_samples': 1000, 'batch_size': 2500, 'use_gpu': True})

# Save model
mod.save(f"{ref_run_name}", overwrite=True)

mod.plot_history(20)
plt.savefig(f'{ref_run_name}/_history.pdf')
plt.close()

# Save anndata object with results
adata_file = f"{ref_run_name}/sc.h5ad"
adata_ref.write(adata_file)

#adata_ref = mod.export_posterior(adata_ref)

mod.plot_QC()
plt.savefig(f'{ref_run_name}/_QC.pdf')
plt.close()

