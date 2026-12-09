"""Study lesion ID -> anonymous person number, from the identified clinical workbook (git-ignored). Writes NO identifiers: only (GGO id, arbitrary integer)."""
import pandas as pd, anndata as ad
x = pd.read_excel("metadata/J&J Clinical Annotations.xlsx", sheet_name="Sheet1")
gid = x["DNA SEQUENCED CASES"].astype(str).str.extract(r"(?i)gg[o0]\s*(\d+)")[0].fillna(x["TMA: GGO# (T)"].astype(str).str.extract(r"(?i)ggo\s*(\d+)")[0])
x["id"] = "GGO" + gid.astype(str)
ids = list(ad.read_h5ad("results/patient_celltype_broad_density_group_det.h5ad").obs_names)
a = x[x.id.isin(ids)].drop_duplicates("id").set_index("id").loc[sorted(ids)]
key = a["MRN1"].astype(str).str.replace(r"\.0$", "", regex=True).str.replace(r"\D", "", regex=True)
assert (key.str.len() >= 4).all(), "missing patient key"
pd.Series(pd.factorize(key)[0] + 1, index=pd.Index(a.index, name="id"), name="person").to_csv("results/robustness_det/inferred_person.csv")
print(len(ids), "lesions from", key.nunique(), "people")
