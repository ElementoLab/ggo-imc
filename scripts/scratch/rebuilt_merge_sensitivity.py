"""Rebuild the 16-type patient matrix from ROI tables by the documented rule (tumor ROIs; per-panel density = counts/area; shared types = mean of panels) and re-cluster."""
import anndata as ad, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore")
from sklearn.cluster import KMeans; from sklearn.metrics import adjusted_rand_score as ari
S = ad.read_h5ad("results/patient_celltype_broad_density_group_det.h5ad"); ref = S.obs.Group.astype(str)
M = ad.read_h5ad("results/patient_celltype_broad_density.h5ad"); cols = list(M.var_names)
D = {}
for P in "gh":
    o = ad.read_h5ad(f"results/panel_{P}.celltyped.h5ad", backed="r").obs[["roi", "description"]].astype(str).drop_duplicates("roi").set_index("roi").description
    r = ad.read_h5ad(f"results/panel_{P}.roi.celltype.h5ad"); X = pd.DataFrame(np.asarray(r.X, float), index=r.obs_names, columns=r.var_names)
    pid = o.reindex(X.index).str.extract(r"(GGO\d+)")[0]; m = (r.obs.pathology.astype(str) != "N") & pid.notna(); a = r.obs.ROI_area.astype(float)
    D[P] = X.mul(a, axis=0)[m].groupby(pid[m]).sum().div(a[m].groupby(pid[m]).sum(), axis=0).reindex(ref.index)
def fam(X, k):
    if k == "Epi.": c = [x for x in X if x.startswith("Epi. (")]
    else: c = [x for x in X if x == k or x.startswith(k + " (") or (k == "B" and x.startswith("B"))]
    return X[c].sum(axis=1) if c else None
R = {}
for k in cols:
    v = [s for s in (fam(D["g"], k), fam(D["h"], k)) if s is not None]
    if k == "B": v = [fam(D["h"], "B")]
    R[k] = sum(v) / len(v)
R = pd.DataFrame(R).fillna(0)
Z = (R - R.mean()) / R.std(ddof=0).replace(0, 1)
lab = pd.Series(KMeans(4, n_init=200, random_state=0).fit_predict(Z), index=Z.index)
print("ARI rebuilt vs reported groups: %.2f" % ari(ref, lab))
fib = lab.groupby(lab).apply(lambda s: Z.loc[s.index, "Fib."].mean()).idxmax()
a, b = set(ref.index[ref == "Group4"]), set(lab.index[lab == fib]); print(f"fibroblast-high group: reported n={len(a)}, rebuilt n={len(b)}, shared {len(a&b)}, Jaccard {len(a&b)/len(a|b):.2f}")
path = S.obs.pathology.astype(str); print("IAC fraction: reported G4 %.2f, rebuilt %.2f, cohort %.2f" % ((path[list(a)] == "IAC").mean(), (path[list(b)] == "IAC").mean(), (path == "IAC").mean()))
