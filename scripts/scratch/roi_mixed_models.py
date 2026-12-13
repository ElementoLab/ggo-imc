"""Patient-aware re-analysis of Fig 2/3/4c density comparisons (NC/NPO revision). WIP in scripts/scratch.

Original method: ROI-level densities, pairwise two-sided Mann-Whitney U across Normal/AIS/MIA/IAC + BH
(imc.tl.grouped_mwu_test; unit of observation = ROI, patient clustering ignored).
Here: (a) LMM log1p(density) ~ stage + (1|patient) ; (b) patient-aggregated trend tests; both BH-corrected.
"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import os, re, warnings, itertools
import numpy as np, pandas as pd, anndata as ad
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
R = (_ROOT + "/"); OUT = R + "results/robustness/"; os.makedirs(OUT, exist_ok=True)
log = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

# ---- ROI -> patient map from cell-level obs
m = []
for pnl in ("panel_g", "panel_h"):
    o = ad.read_h5ad(R + f"results/{pnl}.celltyped.h5ad", backed="r").obs[["roi", "description"]].drop_duplicates()
    m.append(o)
m = pd.concat(m).drop_duplicates("roi").set_index("roi")["description"].astype(str)
pat = m.str.extract(r"^(GGO\d+)")[0]; tis = m.str.extract(r"^GGO\d+([TN])")[0]
P(f"ROI->patient map: {len(m)} ROIs, {pat.nunique()} patients")

def load(f, groups):
    a = ad.read_h5ad(R + f"results/{f}.h5ad")
    X = pd.DataFrame(a.X.toarray() if hasattr(a.X, "toarray") else a.X, index=a.obs_names, columns=a.var_names)
    out = pd.DataFrame({k: X[v].sum(axis=1) for k, v in groups.items()})
    out["stage"] = a.obs["pathology"].astype(str).values; out["patient"] = pat.reindex(out.index).values
    out["area"] = a.obs["ROI_area"].values
    return out
G = load("panel_g.roi.celltype_broad", {"B": ["B"], "CD4 T": ["CD4 T"], "CD8 T": ["CD8 T"], "T reg": ["T reg"], "NK": ["NK"],
        "Macrophage": ["Macrophage"], "Endothelial": ["Endothelial"], "Fibroblast (aSMA+)": ["Fibroblast"], "Mesenchymal-like": ["Mesenchymal-like"],
        "Epithelial-like": ["Epithelial-like", "Epithelial-like (Ki67+)"]})
H = load("panel_h.roi.celltype", {"B": ["B"], "CD4 T": ["CD4 T"], "CD8 T": ["CD8 T"], "Mast": ["Mast"], "Monocyte": ["Mono."], "PMN-MDSC": ["PMN-MDSC"],
        "Macrophage": ["Mac. (CD68+, CD163-)", "Mac. (CD163+)"], "Endothelial": ["Endo. (CD31+, aSMA+)"], "Fibroblast (aSMA+)": ["Fib. (aSMA+)"],
        "Epi. RAGE+": ["Epi. (RAGE+)"], "Epi. PanCK+": ["Epi.-like (PanCK+)", "Epi.-like (PanCK++)", "Epi.-like (PanCK++, SFTPC+)", "Epi.-like (PanCK+, RAGE+, SFTPC+)"]})
P("patient missing:", G.patient.isna().sum(), H.patient.isna().sum())
PERSON = pd.read_csv(R + "metadata/deidentified_patient_key.csv", index_col=0)["person"].to_dict()
for D in (G, H): D["person"] = D.patient.map(lambda i: f"P{PERSON[i]}" if i in PERSON else i)   # lesion ID -> person; mixed models group by person
ORDER = ["N", "AIS", "MIA", "IAC"]; RANK = {s: i for i, s in enumerate(ORDER)}
PAIRS = [("N", "AIS"), ("AIS", "MIA"), ("MIA", "IAC"), ("AIS", "IAC"), ("N", "MIA"), ("N", "IAC")]

rows = []
for pname, D in (("G", G), ("H", H)):
    P(f"\nPanel {pname}: ROIs by stage {D.stage.value_counts().reindex(ORDER).to_dict()}; patients {D.patient.nunique()}; ROIs/patient median {D.groupby('patient').size().median():.0f}")
    for ct in [c for c in D.columns if c not in ("stage", "patient", "person", "area")]:
        d = D[["stage", "patient", "person", "area", ct]].dropna(subset=["patient"]).copy()
        d["y"] = np.log1p(d[ct]); d["rank"] = d.stage.map(RANK)
        # (0) original: ROI-level pairwise MWU
        for a_, b_ in PAIRS:
            x, y = d.loc[d.stage == a_, ct], d.loc[d.stage == b_, ct]
            rows.append(dict(panel=pname, celltype=ct, test="ROI_MWU", contrast=f"{a_}->{b_}", p=stats.mannwhitneyu(x, y).pvalue,
                             effect=np.log2((y.mean() + 1) / (x.mean() + 1))))
        # (a) LMM categorical contrasts (reference N), pairwise via Wald on coefficient differences
        try:
            mm = smf.mixedlm("y ~ C(stage, Treatment('N'))", d, groups=d["person"]).fit(reml=True, method="lbfgs")
            names = list(mm.fe_params.index); cov = mm.cov_params().loc[names, names]
            beta = {"N": 0.0, **{s: mm.fe_params[f"C(stage, Treatment('N'))[T.{s}]"] for s in ORDER[1:]}}
            idx = {s: names.index(f"C(stage, Treatment('N'))[T.{s}]") for s in ORDER[1:]}
            for a_, b_ in PAIRS:
                L = np.zeros(len(names))
                if b_ != "N": L[idx[b_]] += 1
                if a_ != "N": L[idx[a_]] -= 1
                est = float(L @ mm.fe_params.values); se = float(np.sqrt(L @ cov.values @ L)); z = est / se
                rows.append(dict(panel=pname, celltype=ct, test="LMM", contrast=f"{a_}->{b_}", p=2 * stats.norm.sf(abs(z)), effect=est / np.log(2)))
            # linear trend N<AIS<MIA<IAC and trend within tumors
            tr = smf.mixedlm("y ~ rank", d, groups=d["person"]).fit(reml=True, method="lbfgs")
            rows.append(dict(panel=pname, celltype=ct, test="LMM", contrast="trend(N<AIS<MIA<IAC)", p=tr.pvalues["rank"], effect=tr.params["rank"] / np.log(2)))
            dt = d[d.stage != "N"]
            tt = smf.mixedlm("y ~ rank", dt, groups=dt["person"]).fit(reml=True, method="lbfgs")
            rows.append(dict(panel=pname, celltype=ct, test="LMM", contrast="trend(AIS<MIA<IAC)", p=tt.pvalues["rank"], effect=tt.params["rank"] / np.log(2)))
            nt = d.assign(tumor=(d.stage != "N").astype(int))
            nm = smf.mixedlm("y ~ tumor", nt, groups=nt["person"]).fit(reml=True, method="lbfgs")
            rows.append(dict(panel=pname, celltype=ct, test="LMM", contrast="normal->tumor", p=nm.pvalues["tumor"], effect=nm.params["tumor"] / np.log(2)))
        except Exception as e:
            P("LMM fail", pname, ct, e)
        # (b) patient-aggregated: mean density per patient x stage; lesion stage = patient's tumor stage
        agg = d.groupby(["patient", "stage"])[ct].mean().unstack()
        tum = d[d.stage != "N"].groupby("patient").agg(v=(ct, "mean"), st=("stage", "first"))
        rho, p_tr = stats.spearmanr(tum.st.map(RANK), tum.v); rows.append(dict(panel=pname, celltype=ct, test="PATIENT_trend", contrast="Spearman AIS<MIA<IAC", p=p_tr, effect=rho))
        if "N" in agg:
            pr = agg[["N"]].join(tum.v, how="inner").dropna()
            if len(pr) > 5: rows.append(dict(panel=pname, celltype=ct, test="PATIENT_paired", contrast="Wilcoxon normal vs tumor", p=stats.wilcoxon(pr.N, pr.v).pvalue,
                                             effect=np.log2((pr.v.mean() + 1) / (pr.N.mean() + 1))))
res = pd.DataFrame(rows)
res["q_BH"] = res.groupby("test").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
res.to_csv(OUT + "roi_mixed_models_all.csv", index=False)

def show(test, contrast, cts=None, panel=None):
    r = res[(res.test == test) & (res.contrast == contrast)]
    if cts: r = r[r.celltype.isin(cts)]
    if panel: r = r[r.panel == panel]
    return r[["panel", "celltype", "effect", "p", "q_BH"]].round(5).to_string(index=False)
LYM = ["B", "CD4 T", "CD8 T"]
P("\n== Claim: lymphocytes rise most at initiation N->AIS (manuscript adj p=1.78e-11, ROI-level MWU) ==")
for t in ("ROI_MWU", "LMM"):
    P(f"[{t}] N->AIS:\n" + show(t, "N->AIS", LYM))
P("\n== AIS->MIA / MIA->IAC / AIS->IAC (manuscript: 'p <= 0.03' across tumor subtypes) ==")
for c in ("AIS->MIA", "MIA->IAC", "AIS->IAC"):
    for t in ("ROI_MWU", "LMM"):
        P(f"[{t}] {c}:\n" + show(t, c, LYM))
P("\n== Stromal (Fig 3a, manuscript 'adjusted p up to 0.046') ==")
STR = ["Endothelial", "Fibroblast (aSMA+)", "Mesenchymal-like"]
for c in ("AIS->IAC", "N->AIS", "trend(AIS<MIA<IAC)", "trend(N<AIS<MIA<IAC)"):
    for t in ("ROI_MWU", "LMM"):
        if (res[(res.test == t) & (res.contrast == c)]).empty: continue
        P(f"[{t}] {c}:\n" + show(t, c, STR))
P("\n== Innate: Mast, PMN-MDSC acute rise then plateau; MDM/macrophage ==")
for c in ("N->AIS", "AIS->IAC"):
    for t in ("ROI_MWU", "LMM"): P(f"[{t}] {c}:\n" + show(t, c, ["Mast", "PMN-MDSC", "Monocyte", "Macrophage"], "H"))
P("\n== Patient-level (aggregated) trend + paired normal vs tumor ==")
P(show("PATIENT_trend", "Spearman AIS<MIA<IAC")); P(show("PATIENT_paired", "Wilcoxon normal vs tumor"))

# ---- correlation Treg ~ CD8 / CD4 (Fig 2e, manuscript rho 0.65 / 0.66)
P("\n== Treg-CD8 / Treg-CD4 correlation (manuscript rho 0.65 / 0.66) ==")
g = G.dropna(subset=["patient"]).copy()
for other in ("CD8 T", "CD4 T"):
    rho, p = stats.spearmanr(g["T reg"], g[other])
    # partial (remove stage-rank means, then patient-level)
    res_t = g["T reg"] - g.groupby("stage")["T reg"].transform("mean"); res_o = g[other] - g.groupby("stage")[other].transform("mean")
    rp, pp = stats.spearmanr(res_t, res_o)
    gt = g[g.stage != "N"].groupby("patient")[["T reg", other]].mean(); rq, pq = stats.spearmanr(gt["T reg"], gt[other])
    # LMM-style: patient-clustered via within-patient-centred
    cen_t = g["T reg"] - g.groupby("patient")["T reg"].transform("mean"); cen_o = g[other] - g.groupby("patient")[other].transform("mean")
    rw, pw = stats.spearmanr(cen_t, cen_o)
    P(f"Treg~{other}: ROI-level rho={rho:.2f} (p={p:.1e}); stage-adjusted ROI rho={rp:.2f}; patient-mean (tumor) rho={rq:.2f}; within-patient rho={rw:.2f} (p={pw:.1e})")

# ---- verdict table for ledger
def get(test, contrast, ct, panel):
    r = res[(res.test == test) & (res.contrast == contrast) & (res.celltype == ct) & (res.panel == panel)]
    return (r.p.iloc[0], r.q_BH.iloc[0]) if len(r) else (np.nan, np.nan)
open(OUT + "roi_mixed_models_summary.txt", "w").write("\n".join(log))
