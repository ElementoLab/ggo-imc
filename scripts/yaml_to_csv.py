from glob import glob
from tqdm import tqdm
import yaml
import pandas as pd
import anndata
import scanpy as sc
import pandas as pd
from tqdm import tqdm

floats = [
    'has_after_ablation_image',
    'has_before_ablation_image',
    'start_timestamp',
    'end_timestamp',
    'segment_data_format',
    'movement_type',
    'template',
    'is_valid',
    'signal_type',
    'id_y',
    'origin',
    'ablation_distance_between_shots_x',
    'ablation_distance_between_shots_y',
    'roi_end_x_pos_um',
    'roi_start_y_pos_um',
    'roi_start_x_pos_um',
    'ScanFailed',
    'roi_end_y_pos_um',
    'N',
    'max_y',
    'max_x',
    'id_x',
    'roi_y',
    'ablation_power',
    'ablation_frequency',
    'slide_id'
]

# read yaml files
yaml_files = glob('data/*.yaml')
yaml_metadata = []

for f in tqdm(yaml_files):
    with open(f,'r') as file:
        yaml_content = yaml.safe_load(file)
        acq = pd.DataFrame(yaml_content['acquisitions']).T
        yaml_metadata.append(acq)

metadata_filename = 'metadata/project.yml'

with open(metadata_filename, "r") as stream:
    try:
        metadata = yaml.safe_load(stream)
    except yaml.YAMLError as exc:
        print(exc)

# create csv out of yaml metadata
df = pd.concat(yaml_metadata)
df = df.reset_index(names = 'roi')
df['sample'] = df['source_path'].str.replace('data/','').str.replace('.mcd','')
df['roi_id'] = df['sample'] + '-' + df['roi'].astype(str).apply(lambda x: x.zfill(2))
# df['TMA#'] = df['sample'].replace(metadata['panel_map'])
df['ID'] = df['description']

ID_rep_map = [
    'S21_21787_C15_',
    'S21_22407_D2_',
    'S21_24036_A5_',
    'S21_9843_A7_',
    'S21_1305_A1_',
    'S21_10641_A4_',
    'S21_435_A6_',
    'S21_5251_G3_',
]

df['Domain'] = df['ID']
for s in ID_rep_map:
    df['Domain'] = df['Domain'].str.replace(s, '', regex = False)

df.to_csv(metadata['ROI_MAP_ALL'])

adata = sc.read(metadata['PANEL']['AnnData']['celltyped_file_name'])

tmp = adata.obs.copy()
df[~df['roi_id'].isin(tmp['roi'].unique())].to_csv(metadata['ROI_MAP_UNFOUND'])
df = df[['roi_id', 'ID', 'Domain']]
tmp = tmp[tmp['roi'].isin(df['roi_id'])]
tmp2 = tmp.merge(df, how = 'left', left_on = 'roi', right_on = 'roi_id')
tmp2.index = tmp.index
adata = adata[tmp2.index,:]

for s in set(tmp2.columns) - set(adata.obs):
    adata.obs[s] = tmp2[s]

for obj_col in adata.obs.dtypes[adata.obs.dtypes == 'object'].index:
    adata.obs[obj_col] = pd.Categorical(adata.obs[obj_col].astype(str))

# need to ask what the difference between empty and . is
adata.var.index = adata.var.index.str.replace('[0-9]{2,3}[A-Z][a-z]', '', regex = True)
adata.raw.var.index = adata.raw.var.index.str.replace('[0-9]{2,3}[A-Z][a-z]', '', regex = True)

adata.write(metadata['PANEL']['AnnData']['labeled_file_name'])
