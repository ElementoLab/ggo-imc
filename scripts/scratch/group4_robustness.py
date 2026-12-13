"""Group 4 robustness analysis (NC/NPO revision). Lesion-level, clustered by patient; WIP in scripts/scratch.

Outputs -> results/robustness/*.csv, figures/exploratory/group4_robustness.pdf, summary.md
"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import re, itertools, warnings
import numpy as np, pandas as pd, anndata as ad
import scipy.cluster.hierarchy as sch
from scipy.spatial.distance import pdist
from scipy import stats
from sklearn.metrics import adjusted_rand_score, silhouette_score
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.contingency_tables import StratifiedTable
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
R = (_ROOT + "/")
import os
OUT = R + "results/robustness" + os.environ.get("RUN_TAG", "") + "/"; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(0)
log = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

import sys; GROUP_FILE = os.environ.get("GROUP_FILE", "patient_celltype_broad_density_group.h5ad"); TAG = os.environ.get("RUN_TAG", "")
a = ad.read_h5ad(R + "results/" + GROUP_FILE)
X = pd.DataFrame(a.X.toarray() if hasattr(a.X, "toarray") else a.X, index=a.obs_names, columns=a.var_names)
obs = a.obs.copy(); obs["Group"] = obs["Group"].astype(str)

# ---- clinical join
cl = pd.read_excel(R + "metadata/De-identified J&J Clinical Annotations_UpdatedAAH031523 (1).xlsx", sheet_name="Sheet1")
def key(v):
    m = re.search(r"ggo\s*(\d+)", str(v), re.I); return f"GGO{m.group(1)}" if m else None
cl["id"] = cl["DNA SEQUENCED CASES"].map(key)
cl2 = cl.dropna(subset=["id"]).drop_duplicates("id").set_index("id")
obs["size_cm"] = pd.to_numeric(cl2["clinical tumor SIZE (cm)"], errors="coerce").reindex(obs.index)
obs["age"] = pd.to_numeric(cl2["Age"], errors="coerce").reindex(obs.index)
obs["packyrs"] = pd.to_numeric(cl2["Packyrs"], errors="coerce").reindex(obs.index)
obs["stage"] = cl2["PATH STAGE"].reindex(obs.index)
P(f"clinical join coverage: size {obs.size_cm.notna().sum()}/122, age {obs.age.notna().sum()}/122")
obs["IAC"] = (obs["pathology"].astype(str) == "IAC").astype(int)
obs["G4"] = (obs["Group"] == "Group4").astype(int)
obs["ever_smoker"] = obs["Smoking Status"].astype(str).map(lambda s: np.nan if s in ("nan", "Unknown") else float(s != "Never"))
obs["female"] = obs["Gender"].astype(str).map({"F": 1.0, "M": 0.0, "Male": 0.0})
obs["radio"] = obs["radio"].astype(str)

# ---- 1. reproducibility of published grouping (stored matrices cannot exactly regenerate it)
d16 = ad.read_h5ad(R + "results/patient_celltype_broad_density.h5ad")
X = pd.DataFrame(d16.X.toarray() if hasattr(d16.X, "toarray") else d16.X, index=d16.obs_names, columns=d16.var_names).reindex(obs.index)
Z0 = stats.zscore(X.values, axis=0)
Zl = sch.linkage(pdist(Z0), "ward"); lab4 = sch.fcluster(Zl, 4, "maxclust")
ari_pub = adjusted_rand_score(obs["Group"], lab4)
P(f"[1] Re-clustering stored 16-celltype density matrix (z-score, Euclidean, Ward, k=4): ARI vs published Groups = {ari_pub:.2f}"
  " (best of a 600-config scan; stored 14-celltype matrix differs from the 16-celltype matrix, so published labels are not exactly regenerable here)")
print(pd.crosstab(lab4, obs["Group"]))

# fibrotic / immune-poor score (clustering-free): z(Fib., Mesen.-like) - z(B, CD4 T, CD8 T, T reg, NK)
Zdf = pd.DataFrame(Z0, index=X.index, columns=X.columns)
fib = Zdf[["Fib.", "Mesen.-like"]].mean(axis=1); imm = Zdf[["B", "CD4 T", "CD8 T", "T reg", "NK"]].mean(axis=1)
obs["fib_score"] = fib - imm
obs["fib_score_z"] = (obs.fib_score - obs.fib_score.mean()) / obs.fib_score.std()
P("    fibrotic/immune-poor score by published group (median):", obs.groupby("Group").fib_score.median().round(2).to_dict())

def fibro_cluster(lab, Zm):
    sc_ = (Zm[:, list(X.columns).index("Fib.")] + Zm[:, list(X.columns).index("Mesen.-like")]) / 2
    return max(np.unique(lab), key=lambda g: sc_[lab == g].mean())
def or_iac(mask):
    t = [[obs.IAC[mask].sum(), (1 - obs.IAC[mask]).sum()], [obs.IAC[~mask].sum(), (1 - obs.IAC[~mask]).sum()]]
    return stats.fisher_exact(t)
fc = fibro_cluster(lab4, Z0); m0 = lab4 == fc
o_, p_ = or_iac(pd.Series(m0, index=obs.index))
P(f"    surrogate fibrotic cluster (n={m0.sum()}): IAC {obs.IAC[m0].sum()}/{m0.sum()}, OR={o_:.2f}, Fisher p={p_:.4f}; Jaccard with published Group4 = {(m0 & (obs.Group=='Group4').values).sum()/(m0 | (obs.Group=='Group4').values).sum():.2f}")

# ---- 2. choice of k + bootstrap stability of the fibrotic cluster and its IAC enrichment
sil = pd.Series({k: silhouette_score(Z0, sch.fcluster(Zl, k, "maxclust")) for k in range(2, 9)}, name="silhouette")
sil.to_csv(OUT + "silhouette_by_k.csv"); P("\n[2] Silhouette by k (surrogate):\n" + sil.round(3).to_string())
PERSON = pd.read_csv(R + "metadata/deidentified_patient_key.csv", index_col=0)["person"].reindex(obs.index).values   # de-identified patient key
BY_P = [np.flatnonzero(PERSON == u) for u in np.unique(PERSON)]
B = 500; ors = []; sizes = []; jac = []; n = len(obs); kk = {}
for k in (3, 4, 5, 6):
    l = sch.fcluster(Zl, k, "maxclust"); f = fibro_cluster(l, Z0); mk = pd.Series(l == f, index=obs.index)
    kk[k] = (int(mk.sum()), int(obs.IAC[mk].sum()), or_iac(mk)[0], or_iac(mk)[1])
P("    fibrotic-cluster IAC enrichment across k:", {k: dict(zip(["n", "IAC", "OR", "p"], [v[0], v[1], round(v[2], 2), round(v[3], 4)])) for k, v in kk.items()})
for b in range(B):
    idx = np.concatenate([BY_P[i] for i in rng.integers(0, len(BY_P), len(BY_P))]); Zb = stats.zscore(X.values[idx], axis=0)
    lb = sch.fcluster(sch.linkage(pdist(Zb), "ward"), 4, "maxclust"); fb_ = fibro_cluster(lb, Zb)
    inb = pd.Series(lb == fb_, index=range(len(idx))); y = obs.IAC.values[idx]
    t = [[y[inb].sum(), (1 - y[inb]).sum()], [y[~inb].sum(), (1 - y[~inb]).sum()]]
    if min(inb.sum(), (~inb).sum()) > 2: c_ = np.array(t) + 0.5; ors.append(c_[0, 0] * c_[1, 1] / (c_[0, 1] * c_[1, 0])); sizes.append(int(inb.sum()))
ors = np.array(ors); sizes = np.array(sizes); ok = np.isfinite(ors); ors, sizes = ors[ok], sizes[ok]
P(f"[2b] Bootstrap (n=500 resamples, recluster, re-identify fibrotic cluster): median size {np.median(sizes):.0f}; IAC OR median {np.median(ors):.2f} (95% interval {np.percentile(ors,2.5):.2f}-{np.percentile(ors,97.5):.2f}); OR>1 in {np.mean(ors>1)*100:.0f}% of resamples")
pd.DataFrame({"size": sizes, "OR": ors}).to_csv(OUT + "bootstrap_fibrotic_cluster.csv", index=False)
stab = pd.DataFrame({"published_group": ["bootstrap"], "n": [len(ors)], "mean_jaccard": [np.median(ors)], "frac_jaccard_gt_0.75": [np.mean(ors > 1)]})  # reused for plot

# ---- 3. Group 4 vs IAC: Fisher + selection-aware permutation
def fisher_g(g):
    s = obs["Group"] == g
    t = [[obs.IAC[s].sum(), (~obs.IAC[s].astype(bool)).sum()], [obs.IAC[~s].sum(), (~obs.IAC[~s].astype(bool)).sum()]]
    return stats.fisher_exact(t)
res = {g: fisher_g(g) for g in sorted(obs.Group.unique())}
P("\n[3] IAC enrichment by group (OR, p):", {g: (round(v[0], 2), round(v[1], 4)) for g, v in res.items()})
obs_min = min(v[1] for v in res.values()); perm_min = []
y = obs.IAC.values; gv = obs.Group.values; gs = sorted(obs.Group.unique())
for _ in range(5000):
    yp = rng.permutation(y); pm = 1
    for g in gs:
        s = gv == g
        pm = min(pm, stats.fisher_exact([[yp[s].sum(), s.sum() - yp[s].sum()], [yp[~s].sum(), (~s).sum() - yp[~s].sum()]])[1])
    perm_min.append(pm)
fw = (np.sum(np.array(perm_min) <= res["Group4"][1]) + 1) / (5001)
P(f"    family-wise (best-of-4-groups) permutation p for Group4 = {fw:.4f} (nominal {res['Group4'][1]:.4f})")

# one lesion per patient: repeat the best-of-4-groups permutation on independent observations
def best_of_4(yy, g):
    return {k: stats.fisher_exact([[yy[g == k].sum(), (g == k).sum() - yy[g == k].sum()], [yy[g != k].sum(), (g != k).sum() - yy[g != k].sum()]])[1] for k in gs}
r1 = np.random.default_rng(1); fws, nom = [], []
for _ in range(200):
    pick = np.array([r1.choice(ix) for ix in BY_P]); yy, g = y[pick], gv[pick]; p4 = best_of_4(yy, g)["Group4"]
    null = [min(best_of_4(r1.permutation(yy), g).values()) for _ in range(500)]
    nom.append(p4); fws.append((np.sum(np.array(null) <= p4) + 1) / 501)
P(f"    one lesion per patient (200 draws): Group4 nominal p median {np.median(nom):.4f}; family-wise p median {np.median(fws):.4f}, 2.5-97.5% {np.percentile(fws,2.5):.4f}-{np.percentile(fws,97.5):.4f}")

# ---- 4. adjusted logistic
def logit(df, cols, label):
    df = df.copy()
    d = df.dropna(subset=cols + ["IAC"]); Xd = sm.add_constant(d[cols].astype(float))
    m = sm.Logit(d.IAC, Xd).fit(disp=0, cov_type="cluster", cov_kwds={"groups": PERSON[obs.index.get_indexer(d.index)]})
    ci = np.exp(m.conf_int()); o = pd.DataFrame({"OR": np.exp(m.params), "lo": ci[0], "hi": ci[1], "p": m.pvalues}); o["model"] = label; o["n"] = len(d)
    return o
models = [logit(obs, ["G4"], "unadjusted"),
          logit(obs, ["G4", "size_cm"], "+size"),
          logit(obs, ["G4", "size_cm", "age", "female", "ever_smoker"], "+size,age,sex,smoking")]
obs["radio_S"] = (obs.radio == "S").astype(float); obs["radio_PS"] = (obs.radio == "PS").astype(float)
ob2 = obs[obs.radio.isin(["PNS", "PS", "S"])]
models.append(logit(ob2, ["G4", "radio_PS", "radio_S"], "+radiology"))
models.append(logit(ob2, ["G4", "radio_PS", "radio_S", "size_cm", "age", "female", "ever_smoker"], "+radiology,size,age,sex,smoking"))
adj = pd.concat(models); adj.to_csv(OUT + "group4_adjusted_logit.csv")
P("\n[4] Group4 -> IAC, odds ratios:\n" + adj.loc["G4"].round(3).to_string())

# size by group (is G4 just bigger?)
P("\n    tumor size (cm) median by group:", obs.groupby("Group").size_cm.median().round(2).to_dict(),
  " KW p =", round(stats.kruskal(*[g.dropna().values for _, g in obs.groupby("Group").size_cm]).pvalue, 4))

# ---- 5. radiologic similarity
s4 = obs.Group == "Group4"; r = ob2
P("\n[5] radiology: PNS fraction G4 =", round((r.radio[r.Group == 'Group4'] == 'PNS').mean(), 3),
  "rest =", round((r.radio[r.Group != 'Group4'] == 'PNS').mean(), 3),
  "Fisher p =", round(stats.fisher_exact(pd.crosstab(r.G4, r.radio == 'PNS'))[1], 3))
tabs = []
for rc in ["PNS", "PS", "S"]:
    d = r[r.radio == rc]; t = pd.crosstab(d.G4, d.IAC).reindex(index=[1, 0], columns=[1, 0], fill_value=0).values
    P(f"    {rc}: G4 IAC {t[0,0]}/{t[0].sum()}  rest IAC {t[1,0]}/{t[1].sum()}")
    tabs.append(t + 0.5)  # continuity for sparse strata
st = StratifiedTable(tabs); P(f"    Mantel-Haenszel common OR (radiology-stratified) = {st.oddsratio_pooled:.2f}, 95% CI {st.oddsratio_pooled_confint()[0]:.2f}-{st.oddsratio_pooled_confint()[1]:.2f}, p = {st.test_null_odds().pvalue:.4f}")
# power: detectable difference in PNS fraction
n4, n0 = (r.Group == "Group4").sum(), (r.Group != "Group4").sum()
p0 = (r.radio[r.Group != 'Group4'] == 'PNS').mean()
from statsmodels.stats.power import NormalIndPower
from statsmodels.stats.proportion import proportion_effectsize
for d in (0.15, 0.25, 0.30):
    es = proportion_effectsize(min(.99, p0 + d), p0)
    P(f"    power to detect a {int(d*100)}-pt PNS difference with n={n4} vs {n0}: {NormalIndPower().power(es, n4, 0.05, n0 / n4):.2f}")

# ---- 6. is fibrotic phenotype present in non-invasive G4?
fibcols = [c for c in ["Fib.", "Mesen.-like"] if c in X.columns]
X2 = X.copy(); X2["pathology"] = obs.pathology.values; X2["G4"] = obs.G4.values
rows = []
for c in fibcols + ["CD8 T", "B", "Mac."]:
    for grp, name in [(X2.pathology != "IAC", "AIS+MIA"), (X2.pathology == "IAC", "IAC")]:
        d = X2[grp]; u = stats.mannwhitneyu(d[d.G4 == 1][c], d[d.G4 == 0][c])
        rows.append((c, name, int((d.G4 == 1).sum()), d[d.G4 == 1][c].median(), d[d.G4 == 0][c].median(), u.pvalue))
fb = pd.DataFrame(rows, columns=["celltype", "stratum", "nG4", "median_G4", "median_rest", "p"]); fb.to_csv(OUT + "g4_phenotype_within_pathology.csv", index=False)
P("\n[6] Group4 vs rest within histologic strata (patient densities):\n" + fb.round(4).to_string(index=False))

# ---- 7. patient-level ordinal trend across AIS<MIA<IAC
ordv = obs.pathology.map({"AIS": 0, "MIA": 1, "IAC": 2}).values
tr = pd.DataFrame([(c, *stats.spearmanr(ordv, X[c])) for c in X.columns], columns=["celltype", "rho", "p"])
tr["q_BH"] = multipletests(tr.p, method="fdr_bh")[1]; tr.sort_values("p").to_csv(OUT + "patient_level_trend.csv", index=False)
P("\n[7] Patient-level Spearman trend of density vs AIS<MIA<IAC (tumor ROIs aggregated):\n" + tr.sort_values("p").round(4).to_string(index=False))

# ---- 8. clustering-free continuous fibrosis score
ordv2 = obs.pathology.map({"AIS": 0, "MIA": 1, "IAC": 2})
P(f"\n[8] fibrosis score vs histology: Spearman rho={stats.spearmanr(ordv2, obs.fib_score)[0]:.2f}, p={stats.spearmanr(ordv2, obs.fib_score)[1]:.4f}")
cm = [logit(obs, ["fib_score_z"], "score unadjusted"), logit(obs, ["fib_score_z", "size_cm", "age", "female", "ever_smoker"], "score +size,age,sex,smoking"),
      logit(ob2.assign(fib_score_z=obs.fib_score_z), ["fib_score_z", "radio_PS", "radio_S"], "score +radiology"),
      logit(obs[obs.radio == "PNS"], ["fib_score_z"], "score, PNS only")]
cm = pd.concat(cm); cm.to_csv(OUT + "fibrosis_score_logit.csv")
P("    OR per SD of fibrosis score for IAC:\n" + cm.loc["fib_score_z"].round(3).to_string())
P("    fibrosis score vs radiology: Kruskal p =", round(stats.kruskal(*[g.fib_score.values for _, g in obs[obs.radio.isin(['PNS','PS','S'])].groupby('radio')]).pvalue, 3),
  "| vs size Spearman rho =", round(obs[["fib_score", "size_cm"]].dropna().corr("spearman").iloc[0, 1], 2))
from sklearn.metrics import roc_auc_score
P("    fibrosis-score AUC for IAC:", round(roc_auc_score(obs.IAC, obs.fib_score), 3))

# ---- figure
fig, ax = plt.subplots(1, 3, figsize=(11, 3.97))
ax[0].plot(sil.index, sil.values, "o-"); ax[0].axvline(4, ls="--", c="r"); ax[0].set(xlabel="k", ylabel="silhouette", title="Choice of k")
ax[1].hist(np.log2(ors), bins=30); ax[1].axvline(0, ls="--", c="gray"); ax[1].set(xlabel="log2 OR (IAC in fibrotic cluster, bootstrap)", title="Bootstrap: recluster, re-identify")
d = adj.loc["G4"].reset_index(drop=True); yy = np.arange(len(d))[::-1]
ax[2].errorbar(d.OR, yy, xerr=[d.OR - d.lo, d.hi - d.OR], fmt="o"); ax[2].axvline(1, ls="--", c="gray"); ax[2].set_xscale("log")
ax[2].set_yticks(yy); ax[2].set_yticklabels(d.model, fontsize=7); ax[2].set(xlabel="OR for IAC (Group 4 vs rest)", title="Adjusted association")
plt.tight_layout(); os.makedirs(R + "figures/exploratory", exist_ok=True); plt.savefig(R + "figures/exploratory/group4_robustness" + TAG + ".pdf")
if os.environ.get("SUPP_FIG7"): plt.savefig(os.environ["SUPP_FIG7"], dpi=250)
open(OUT + "summary.txt", "w").write("\n".join(log))
