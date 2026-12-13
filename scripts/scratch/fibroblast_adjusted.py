import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import numpy as np, pandas as pd, anndata as ad, warnings, statsmodels.api as sm
from scipy import stats
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
warnings.filterwarnings("ignore"); R=(_ROOT + "/"); log=[]
def P(*a): s=" ".join(map(str,a)); print(s); log.append(s)
f=pd.read_csv(R+"results/robustness_det/fibroblast_density_scores.csv",index_col=0)
s=pd.read_csv(R+"results/robustness/crosspanel_scores.csv",index_col=0); o=ad.read_h5ad(R+"results/patient_celltype_broad_density_group_det.h5ad").obs
d=s.join(o[["EGFR","KRAS","TP53","RBM10","Smoking Status"]]).join(f[["comb"]].rename(columns={"comb":"fib"}))
d["PS"]=(d.radio=="PS")*1.; d["S"]=(d.radio=="S")*1.; d.loc[~d.radio.isin(["PNS","PS","S"]),["PS","S"]]=np.nan
for c in ["EGFR","KRAS","TP53","RBM10"]: d[c+"_m"]=(d[c]=="MUT")*1.; d.loc[d[c].isna(),c+"_m"]=np.nan
d["smk"]=(d["Smoking Status"].astype(str).str.lower().str.contains("former|current"))*1.; d.loc[d["Smoking Status"].isna(),"smk"]=np.nan
PM=pd.read_csv(R+"metadata/deidentified_patient_key.csv",index_col=0)["person"]   # de-identified patient key
def fit(cols):
    g=d.dropna(subset=cols+["IAC"]); m=sm.Logit(g.IAC,sm.add_constant(g[cols])).fit(disp=0,cov_type="cluster",cov_kwds={"groups":PM.reindex(g.index).values}); ci=np.exp(m.conf_int().loc["fib"]); return f"OR/SD={np.exp(m.params['fib']):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={m.pvalues['fib']:.4f} n={len(g)}"
P("fib + size, radiology:",fit(["fib","size","PS","S"]))
P("fib + radiology + EGFR/KRAS/TP53 + smoking + size:",fit(["fib","size","PS","S","EGFR_m","KRAS_m","TP53_m","smk"]))
P("fib + EGFR/KRAS/TP53/RBM10 only:",fit(["fib","EGFR_m","KRAS_m","TP53_m","RBM10_m"]))
for c in ["EGFR","KRAS","TP53","RBM10"]:
    x=d.dropna(subset=[c]); P(f"fib by {c}: MUT median {x.fib[x[c]=='MUT'].median():.2f} (n={(x[c]=='MUT').sum()}) vs WT {x.fib[x[c]=='WT'].median():.2f}, MWU p={stats.mannwhitneyu(x.fib[x[c]=='MUT'],x.fib[x[c]=='WT']).pvalue:.3f}")
# cross-validated AUC: radiology vs radiology+fib
g=d.dropna(subset=["PS","S","fib","IAC"]); rs=RepeatedStratifiedKFold(n_splits=5,n_repeats=50,random_state=0)
def cvauc(cols):
    a=[]; X=g[cols].values; yv=g.IAC.values
    for r in range(50):
        pred=np.zeros(len(g))
        from sklearn.model_selection import StratifiedGroupKFold
        for tr,te in StratifiedGroupKFold(5,shuffle=True,random_state=r).split(X,yv,groups=PM.reindex(g.index).values):
            pred[te]=LogisticRegression(max_iter=2000).fit(X[tr],yv[tr]).predict_proba(X[te])[:,1]
        a.append(roc_auc_score(yv,pred))
    return np.mean(a)
P(f"cross-validated AUC radiology {cvauc(['PS','S']):.2f} -> + fibroblast {cvauc(['PS','S','fib']):.2f} (n={len(g)}); fibroblast alone {cvauc(['fib']):.2f}")
open(R+"results/robustness_det/fibroblast_adjusted.txt","w").write("\n".join(log))
