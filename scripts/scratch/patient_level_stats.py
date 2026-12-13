"""Patient-level re-test of Fig 2/3 comparisons: paired normal vs tumor, ordinal trend, pairwise stage tests (BH)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import anndata as ad, pandas as pd, numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
R=(_ROOT + "/"); rows=[]
def dens(f):
    a=ad.read_h5ad(R+f"results/{f}.h5ad"); X=a.X.toarray() if hasattr(a.X,"toarray") else np.asarray(a.X)
    return pd.DataFrame(X/a.obs["ROI_area"].values[:,None],index=a.obs_names,columns=a.var_names), a.obs
for panel in ["g","h"]:
    N,_=dens(f"panel_{panel}.normal.patient.celltype_broad"); T,o=dens(f"panel_{panel}.tumor.patient.celltype_broad")
    path=o["pathology"].astype(str)
    for ct in T.columns:
        if ct in("Low Expr.","Other","B / Memory T","Naive B"): continue
        both=N.index.intersection(T.index); n=N.loc[both,ct]; t=T.loc[both,ct]
        pw=stats.wilcoxon(n,t).pvalue if (n!=t).any() else np.nan
        tt=T[ct]; m=path.isin(["AIS","MIA","IAC"]); rho,pt=stats.spearmanr(path[m].map({"AIS":0,"MIA":1,"IAC":2}),tt[m])
        g=lambda s:tt[path==s]
        rows.append(dict(panel=panel,celltype=ct,n_paired=len(both),med_normal=n.median(),med_tumor=t.median(),p_paired_normal_vs_tumor=pw,
          rho_AIS_MIA_IAC=rho,p_trend=pt,p_AIS_vs_MIA=stats.mannwhitneyu(g("AIS"),g("MIA")).pvalue,p_MIA_vs_IAC=stats.mannwhitneyu(g("MIA"),g("IAC")).pvalue))
d=pd.DataFrame(rows)
for c in ["p_paired_normal_vs_tumor","p_trend","p_AIS_vs_MIA","p_MIA_vs_IAC"]:
    d["q_"+c[2:]]=multipletests(d[c].fillna(1),method="fdr_bh")[1]
d.to_csv(R+"results/robustness/patient_level_fig2_fig3.csv",index=False)
pd.set_option("display.width",250); print(d.round(4)[["panel","celltype","n_paired","med_normal","med_tumor","q_paired_normal_vs_tumor","rho_AIS_MIA_IAC","q_trend","q_AIS_vs_MIA","q_MIA_vs_IAC"]].to_string(index=False))
