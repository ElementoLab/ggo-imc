import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import numpy as np, pandas as pd, anndata as ad, warnings, statsmodels.api as sm
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score
from statsmodels.miscmodels.ordinal_model import OrderedModel
warnings.filterwarnings("ignore"); R=(_ROOT + "/")
s=pd.read_csv(R+"results/robustness/crosspanel_scores.csv",index_col=0)
o=ad.read_h5ad(R+"results/patient_celltype_broad_density_group.h5ad").obs
d=s.join(o[["EGFR","KRAS","TP53","RBM10","Smoking Status"]]); d["pathology"]=d.pathology.astype(str)
d=d[d.radio.isin(["PNS","PS","S"])].copy()
d["PS"]=(d.radio=="PS")*1.; d["S"]=(d.radio=="S")*1.; d["score"]=d.s_comb_z
print("n =",len(d))
# 1. incremental value over radiology
def fit(cols): return sm.Logit(d.IAC,sm.add_constant(d[cols])).fit(disp=0)
m0,m1=fit(["PS","S"]),fit(["PS","S","score"]); lr=2*(m1.llf-m0.llf)
print(f"[1] LRT radiology -> +score: chi2={lr:.2f}, p={stats.chi2.sf(lr,1):.4f}; AIC {m0.aic:.1f} -> {m1.aic:.1f}")
rs=RepeatedStratifiedKFold(n_splits=5,n_repeats=50,random_state=0); aucs={0:[],1:[]}
for tr,te in rs.split(d,d.IAC):
    for k,cols in ((0,["PS","S"]),(1,["PS","S","score"])):
        m=LogisticRegression(C=1e6,max_iter=500).fit(d.iloc[tr][cols],d.IAC.iloc[tr]); aucs[k].append(roc_auc_score(d.IAC.iloc[te],m.predict_proba(d.iloc[te][cols])[:,1]))
a0,a1=np.array(aucs[0]),np.array(aucs[1]); print(f"    repeated 5-fold CV AUC: radiology {a0.mean():.3f}; radiology+score {a1.mean():.3f}; paired gain {np.mean(a1-a0):.3f} (95% {np.percentile(a1-a0,2.5):.3f} to {np.percentile(a1-a0,97.5):.3f}), >0 in {np.mean(a1>a0):.0%} of splits")
# 2. ordinal across AIS<MIA<IAC
d["ord"]=pd.Categorical(d.pathology,categories=["AIS","MIA","IAC"],ordered=True)
for cols,l in ((["score"],"score"),(["PS","S","score"],"score + radiology")):
    m=OrderedModel(d["ord"],d[cols],distr="logit").fit(method="bfgs",disp=0); ci=np.exp(m.conf_int().iloc[0]); print(f"[2] ordinal (AIS<MIA<IAC) {l}: OR/SD={np.exp(m.params.iloc[0]):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={m.pvalues.iloc[0]:.4f}")
# 3. confounding by genotype / smoking
for c in ["EGFR","KRAS","TP53","RBM10"]:
    x=d.dropna(subset=[c]); print(f"[3] score by {c}: MUT median {x.score[x[c]=='MUT'].median():.2f} vs WT {x.score[x[c]=='WT'].median():.2f}, MWU p={stats.mannwhitneyu(x.score[x[c]=='MUT'],x.score[x[c]=='WT']).pvalue:.3f}")
g=d.dropna(subset=["EGFR","KRAS","TP53"]).copy()
for c in ["EGFR","KRAS","TP53"]: g[c+"_m"]=(g[c]=="MUT")*1.
g["smk"]=(g["Smoking Status"].astype(str).isin(["Former smokes","Current smokes"]))*1.
m=sm.Logit(g.IAC,sm.add_constant(g[["score","PS","S","EGFR_m","KRAS_m","TP53_m","smk","size"]].dropna())).fit(disp=0) if False else None
cols=["score","PS","S","EGFR_m","KRAS_m","TP53_m","smk","size"]; gg=g.dropna(subset=cols); m=sm.Logit(gg.IAC,sm.add_constant(gg[cols])).fit(disp=0); ci=np.exp(m.conf_int().loc["score"])
print(f"    IAC ~ score + radiology + EGFR/KRAS/TP53 + smoking + size: score OR/SD={np.exp(m.params['score']):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={m.pvalues['score']:.4f} n={len(gg)}")
