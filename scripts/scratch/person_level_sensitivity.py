"""Lesion IDs (GGO###) are not unique people. Infer person = identical sex, race, smoking status, pack-years and age AND study IDs within 6 of each other
(de-identified data: an inference, to be confirmed against the clinical key). Re-test the fibroblast-density vs IAC association accounting for clustering."""
import numpy as np, pandas as pd, anndata as ad, statsmodels.api as sm, warnings; warnings.filterwarnings("ignore")
d = pd.read_excel("metadata/De-identified J&J Clinical Annotations_UpdatedAAH031523 (1).xlsx")
d["id"] = "GGO" + d["DNA SEQUENCED CASES"].astype(str).str.extract(r"(?i)gg[o0](\d+)")[0].fillna(d["TMA: GGO# (T)"].astype(str).str.extract(r"(?i)ggo\s*(\d+)")[0]).astype(str)
o = ad.read_h5ad("results/patient_celltype_broad_density_group_det.h5ad").obs
a = d[d.id.isin(o.index)].drop_duplicates("id").copy()
a["sex"] = a.Gender.astype(str).str.strip().str.upper().str[0]
for c in ("Race", "Smoking Status"): a[c] = a[c].astype(str).str.strip().str.upper()
a["n"] = a.id.str[3:].astype(int); a = a.sort_values("n")
person = {}; last = {}; k = 0
for r in a.itertuples():
    key = (r.sex, r.Race, a.loc[r.Index, "Smoking Status"], str(r.Packyrs), str(r.Age))
    if key in last and r.n - last[key][0] <= 6: pid = last[key][1]
    else: k += 1; pid = k
    person[r.id] = pid; last[key] = (r.n, pid)
s = pd.Series(person, name="person"); sizes = s.value_counts()
print(f"lesion IDs {len(s)} -> inferred people {s.nunique()}; people with >1 lesion {int((sizes>1).sum())}, covering {int(sizes[sizes>1].sum())} lesions; max {sizes.max()}")
s.to_csv("results/robustness_det/inferred_person.csv")
f = pd.read_csv("results/robustness_det/fibroblast_density_scores.csv", index_col=0); print("score columns:", list(f.columns))
col = [c for c in f.columns if "comb" in c.lower() or "both" in c.lower() or "mean" in c.lower()]; col = col[0] if col else f.columns[-1]
x = f[col]; x = (x - x.mean()) / x.std()
df = pd.DataFrame({"x": x, "iac": (o.loc[f.index, "pathology"].astype(str) == "IAC").astype(int), "person": s.reindex(f.index)}).dropna()
def show(name, res, n): ci = np.exp(np.asarray(res.conf_int())[1]); print(f"{name}: OR {np.exp(np.asarray(res.params)[1]):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={np.asarray(res.pvalues)[1]:.2g} n={n}")
X = sm.add_constant(df.x)
show("naive logistic", sm.Logit(df.iac, X).fit(disp=0), len(df))
show("cluster-robust by person", sm.Logit(df.iac, X).fit(disp=0, cov_type="cluster", cov_kwds={"groups": df.person}), len(df))
show("GEE exchangeable by person", sm.GEE(df.iac, X, groups=df.person, family=sm.families.Binomial(), cov_struct=sm.cov_struct.Exchangeable()).fit(), len(df))
rng = np.random.default_rng(0); ors = []
for _ in range(1000):
    one = df.sample(frac=1, random_state=int(rng.integers(1e9))).drop_duplicates("person")
    ors.append(np.exp(np.asarray(sm.Logit(one.iac, sm.add_constant(one.x)).fit(disp=0).params)[1]))
print(f"one lesion per person (1000 draws): median OR {np.median(ors):.2f}, 2.5-97.5% {np.percentile(ors,2.5):.2f}-{np.percentile(ors,97.5):.2f}, n={df.person.nunique()}")
