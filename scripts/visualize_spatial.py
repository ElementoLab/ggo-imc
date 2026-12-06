from glob import glob
from tqdm import tqdm
import yaml
import pandas as pd
import anndata
import scanpy as sc
import pandas as pd
from tqdm import tqdm

metadata_filename = 'metadata/project.yml'

with open(metadata_filename, "r") as stream:
    try:
        metadata = yaml.safe_load(stream)
    except yaml.YAMLError as exc:
        print(exc)

adata = sc.read(metadata['PANEL']['AnnData']['labeled_file_name'])

sc.pl.umap(adata, color = 'celltype', save = 'figures/celltype_umap.pdf', show = False)

for roi in adata.obs['roi_id'].unique():
    a = adata[adata.obs['roi_id'] == roi]
    ID = a.obs['ID'].unique()[0]

    sc.pl.spatial(a, color = 'celltype', spot_size = 15, title = f'{ID}', save = f'spatial/{ID}.pdf', show = False)
