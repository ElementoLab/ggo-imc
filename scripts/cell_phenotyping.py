import scanpy as sc
import anndata
from glob import glob
import tifffile
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
import numpy as np
import yaml
import os
from pathlib import Path
from parc import PARC
sc.settings.set_figure_params(dpi=200, dpi_save=300, fontsize=12)

import matplotlib
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["axes.grid"] = False
#matplotlib.use('Agg')

def plot_celltype_heatmap(
    adata: anndata.AnnData,
    var_names: dict,
    umap_adata: anndata.AnnData = None,
    cluster_ids: list = ['cluster_0.5', 'cluster_1.0', 'cluster_1.5', 'cluster_2.5', 'celltype', 'celltype_cid', 'celltype_broad'],
    panel: str = 'panel',
    out_dir: Path = 'figures/celltype'
):
    
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)

    for cluster_id in cluster_ids:
        
        if cluster_id not in adata.obs:
            print(f'{cluster_id} not in "adata.obs" layer. Skipping...')
            continue

        # Plot Raw Matrixplot
        mp = sc.pl.matrixplot(
            adata,
            groupby = cluster_id,
            var_names = var_names,
            log = True,
            cmap = 'Spectral_r',
            vmax = 1.5,
            return_fig = True
        )
        mp.add_totals().style(cmap = 'Spectral_r', edge_color='black')
        mp.savefig(f'{out_dir}/{panel}_matrixplot_raw_{cluster_id}.pdf')
        plt.close()
        # Plot Normalized Matrixplot
        mp = sc.pl.matrixplot(
            adata,
            groupby = cluster_id,
            var_names = var_names,
            log = True,
            cmap = 'Spectral_r',
            standard_scale = 'var',
            return_fig = True
        )
        mp.add_totals().style(cmap = 'Spectral_r', edge_color='black')
        mp.savefig(f'{out_dir}/{panel}_matrixplot_normalized_{cluster_id}.pdf')
        plt.close()
        
    if 'celltype' in adata.obs:
        adata.obs.groupby(['celltype']).count().plot.pie(y = 'sample', autopct = '%1.1f%%', cmap = 'PiYG')
        plt.legend().remove()
        plt.ylabel('')
        plt.savefig(f'{out_dir}/{panel}_celltype_proportion.pdf', bbox_inches = 'tight')
        plt.close()

metadata_filename = 'metadata/project.yml'

with open(metadata_filename, "r") as stream:
    try:
        metadata = yaml.safe_load(stream)
    except yaml.YAMLError as exc:
        print(exc)

adata = sc.read(metadata['PANEL']['AnnData']['phenotyped_file_name'])
panel = ''
c = 'celltype'
cluster_res = 'cluster_1.5'

print(f'Cell type labeling: {panel}...')

#adata = adata_dict[panel]
#adata.obs_names_make_unique()

# Map Cell Dictionary to AnnData
var_names = metadata['PANEL']['var_celltype_groups']
celltype_map = metadata['celltype_label_1_5']
celltype_map2 = {k: f'{k}. {celltype_map[k]}' for k in celltype_map}

l = [set(l) for l in list(var_names.values())]
varlist = list(set.union(*l))

adata.obs[c] = pd.Categorical(adata.obs[cluster_res].astype(int).replace(celltype_map))
adata.obs['celltype_cid'] = pd.Categorical(adata.obs[cluster_res].astype(int).replace(celltype_map2))
adata = adata[adata.obs[c].isin(celltype_map.values()),:]

# Plot Mapped Cell types
plot_celltype_heatmap(
    adata,
    var_names = var_names,
    umap_adata = metadata['PANEL']['AnnData']['celltyped_umap_name'],
    panel = panel)

adata.write(metadata['PANEL']['AnnData']['celltyped_file_name'])