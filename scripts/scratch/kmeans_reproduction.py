"""Reproduce published patient Groups: k-means (k=4) on z-scored 16-celltype density matrix (inferred; R script not recovered)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import numpy as np, pandas as pd, anndata as ad
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score as ari
R=(_ROOT + "/results/")
o=ad.read_h5ad(R+"patient_celltype_broad_density_group.h5ad").obs; L=o.Group.astype(str); g4=(L=="Group4").values
a=ad.read_h5ad(R+"patient_celltype_broad_density.h5ad"); X=pd.DataFrame(a.X.toarray() if hasattr(a.X,"toarray") else a.X,index=a.obs_names,columns=a.var_names).reindex(o.index)
Z=stats.zscore(X.values,axis=0); fib=[list(X.columns).index(c) for c in ("Fib.","Mesen.-like")]
km=KMeans(4,n_init=200,random_state=0).fit(Z); print("ARI (200 starts) vs published:",round(ari(L,km.labels_),2)); print(pd.crosstab(km.labels_,L))
def g4_jaccard(lab): f=max(range(4),key=lambda c:Z[lab==c][:,fib].mean()); m=lab==f; return (m&g4).sum()/(m|g4).sum()
print("Group4 Jaccard, 200-start:",round(g4_jaccard(km.labels_),2))
single=[KMeans(4,n_init=1,random_state=s).fit(Z) for s in range(500)]
j=np.array([g4_jaccard(s.labels_) for s in single]); print(f"single start: median Jaccard {np.median(j):.2f}; share >=0.9 {np.mean(j>=.9):.1%}; ARI median {np.median([ari(L,s.labels_) for s in single]):.2f}")
