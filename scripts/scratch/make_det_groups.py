"""Deterministic patient groups: k-means k=4, n_init=200, random_state=0 on z-scored 16-celltype density matrix.
Writes results/patient_celltype_broad_density_group_det.h5ad (original *_group.h5ad is untouched)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import numpy as np, pandas as pd, anndata as ad
from scipy import stats
from sklearn.cluster import KMeans
R=(_ROOT + "/results/")
g=ad.read_h5ad(R+"patient_celltype_broad_density_group.h5ad"); pub=g.obs.Group.astype(str)
a=ad.read_h5ad(R+"patient_celltype_broad_density.h5ad")
X=pd.DataFrame(a.X.toarray() if hasattr(a.X,"toarray") else a.X,index=a.obs_names,columns=a.var_names).reindex(g.obs_names)
Z=stats.zscore(X.values,axis=0); fib=[list(X.columns).index(c) for c in ("Fib.","Mesen.-like")]
l=KMeans(4,n_init=200,random_state=0).fit(Z).labels_
f=max(range(4),key=lambda c: Z[l==c][:,fib].mean()); lab={f:"Group4"}
rest=[c for c in range(4) if c!=f]
ov=lambda c,G: ((l==c)&(pub=="%s"%G).values).sum()
c1=max(rest,key=lambda c:ov(c,"Group1")); lab[c1]="Group1"; rest.remove(c1)
c3=max(rest,key=lambda c:ov(c,"Group3")); lab[c3]="Group3"; rest.remove(c3); lab[rest[0]]="Group2"
g.obs["Group_published"]=pub.values; g.obs["Group"]=pd.Categorical([lab[x] for x in l],categories=["Group1","Group2","Group3","Group4"])
g.uns["note"]="Group = deterministic k-means (k=4, n_init=200, random_state=0) on z-scored patient_celltype_broad_density (16 cell types); Group_published = original labels"
g.write(R+"patient_celltype_broad_density_group_det.h5ad")
o=g.obs; o["IAC"]=(o.pathology.astype(str)=="IAC")*1
print(pd.crosstab(o.Group,o.Group_published)); print(o.Group.value_counts().sort_index().to_dict())
print(pd.crosstab(o.Group,o.pathology.astype(str))); print(pd.crosstab(o.Group,o.radio.astype(str)))
print("matches published exactly:",(o.Group.astype(str)==o.Group_published).mean())
