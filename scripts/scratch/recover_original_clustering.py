"""Search clustering configurations for the one that reproduces the PUBLISHED patient groups (Group_published)."""
import numpy as np, pandas as pd, anndata as ad, itertools, warnings; warnings.filterwarnings("ignore")
from scipy.cluster.hierarchy import linkage, fcluster; from scipy.spatial.distance import pdist; from sklearn.metrics import adjusted_rand_score as ari
R = "results/"
pub = ad.read_h5ad(R + "patient_celltype_broad_density_group_det.h5ad").obs["Group_published"].astype(str)
mats = {}
for n in ("patient_celltype_broad_density_group", "patient_celltype_broad_density", "panel_g.tumor.patient.celltype_broad", "panel_h.tumor.patient.celltype_broad", "panel_g.tumor.patient.celltype", "panel_h.tumor.patient.celltype"):
    a = ad.read_h5ad(R + n + ".h5ad"); X = pd.DataFrame(np.asarray(a.X, float), index=a.obs_names, columns=a.var_names); mats[n] = X
for n in ("celltype_broad", "celltype"):
    g, h = mats[f"panel_g.tumor.patient.{n}"], mats[f"panel_h.tumor.patient.{n}"]
    mats[f"concat_{n}"] = pd.concat([g.add_prefix("G_"), h.add_prefix("H_")], axis=1)
    mats[f"merged_{n}"] = pd.concat([g, h], axis=1).T.groupby(level=0).mean().T
scal = {"raw": lambda X: X, "zcol": lambda X: (X - X.mean()) / X.std(ddof=0).replace(0, 1), "log1p_z": lambda X: (np.log1p(X) - np.log1p(X).mean()) / np.log1p(X).std(ddof=0).replace(0, 1),
        "log1p": np.log1p, "minmax": lambda X: (X - X.min()) / (X.max() - X.min()).replace(0, 1), "zrow": lambda X: X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, 1), axis=0),
        "frac": lambda X: X.div(X.sum(1).replace(0, 1), axis=0), "zclip2": lambda X: ((X - X.mean()) / X.std(ddof=0).replace(0, 1)).clip(-2, 2)}
res = []
for (mn, X), (sn, f) in itertools.product(mats.items(), scal.items()):
    if not set(pub.index) <= set(X.index): continue
    Z = np.nan_to_num(np.asarray(f(X.loc[pub.index].fillna(0)), float))
    for metric in ("euclidean", "correlation", "cosine", "cityblock", "braycurtis"):
        D = np.nan_to_num(pdist(Z, metric))
        for m in ("ward", "complete", "average", "weighted", "single", "centroid", "ward.D"):
            if m == "ward.D": L = linkage(np.sqrt(D), "ward")
            elif m in ("ward", "centroid") and metric != "euclidean": continue
            else: L = linkage(D, m)
            for k in (4, 5, 6):
                lab = fcluster(L, k, criterion="maxclust"); res.append((ari(pub, lab), mn, sn, metric, m, k, sorted(np.bincount(lab)[1:].tolist(), reverse=True)))
res.sort(key=lambda r: -r[0])
print("published group sizes:", pub.value_counts().to_dict(), "| configurations tried:", len(res))
for r in res[:6]: print("ARI %.3f" % r[0], r[1:])
