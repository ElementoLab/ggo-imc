import pandas as _pd
from sklearn.model_selection import StratifiedGroupKFold as _SGK
_PM=_pd.read_csv("/Users/junbumkim/Documents/projects/active/ggo-imc/results/robustness_det/inferred_person.csv",index_col=0)["person"]
"""Stress tests of the fibrotic/immune-poor axis: (1) random-signature null, (2) cross-panel train/test in held-out patients, (3) ordinal model, (4) leave-one-type-out."""
import numpy as np, pandas as pd, anndata as ad, warnings, itertools
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm
from statsmodels.miscmodels.ordinal_model import OrderedModel
warnings.filterwarnings("ignore"); R="/Users/junbumkim/Documents/projects/active/ggo-imc/"; OUT=R+"results/robustness_det/"; log=[]
def P(*a): s=" ".join(map(str,a)); print(s); log.append(s)
def load(f):
    a=ad.read_h5ad(R+f"results/{f}.h5ad"); X=a.X.toarray() if hasattr(a.X,"toarray") else a.X; return pd.DataFrame(X,index=a.obs_names,columns=a.var_names)
G=load("panel_g.tumor.patient.celltype_broad"); H=load("panel_h.tumor.patient.celltype_broad")
o=ad.read_h5ad(R+"results/patient_celltype_broad_density_group_det.h5ad").obs
idx=o.index.intersection(G.index).intersection(H.index); o=o.loc[idx]; G=G.loc[idx]; H=H.loc[idx]
y=(o.pathology.astype(str)=="IAC").astype(int).values; ordy=o.pathology.astype(str).map({"AIS":0,"MIA":1,"IAC":2}).values
z=lambda D:(D-D.mean())/D.std(); Gz,Hz=z(G),z(H)
shared=[c for c in Gz if c in Hz and c not in("Low Expr.","Other")]; P("shared types:",shared,"n=",len(idx))
def orsd(s):
    s=np.asarray((s-s.mean())/s.std()); m=sm.Logit(y,sm.add_constant(s)).fit(disp=0); return np.exp(m.params[1]),m.pvalues[1],roc_auc_score(y,s)
# observed pre-specified score on shared types only, identical in both panels
def score(Z,fib,imm): return Z[fib].mean(1)-Z[imm].mean(1)
fib,imm=["Fib."],["CD4 T","CD8 T"]
sg,sh=score(Gz,fib,imm),score(Hz,fib,imm); comb=(z(pd.DataFrame({"g":sg,"h":sh})).mean(1))
for n,s in [("G",sg),("H",sh),("combined",comb)]: P(f"[0] identical-definition score ({n}; fibroblast minus CD4+CD8, the only types measured by both panels): OR/SD={orsd(s)[0]:.2f}, p={orsd(s)[1]:.4f}, AUC={orsd(s)[2]:.2f}")
# (1) exhaustive signature null: every 1-vs-2 split of the 6 shared types (60 signatures), combined across panels, two-sided
obs_stat=abs(np.log(orsd(comb)[0])); null={}
import itertools
for a in shared:
    rest=[c for c in shared if c!=a]
    for b in itertools.combinations(rest,2):
        sc=(score(Gz,[a],list(b))+score(Hz,[a],list(b)))/2; null[(a,b)]=abs(np.log(orsd(sc)[0]))
v=np.array(list(null.values())); rank=(v>=obs_stat-1e-9).sum()
P(f"[1] all {len(v)} one-vs-two signatures of the shared types: observed |logOR|={obs_stat:.3f}; rank {rank} of {len(v)}; null median {np.median(v):.3f}, 95th pct {np.percentile(v,95):.3f}")
top=sorted(null.items(),key=lambda kv:-kv[1])[:3]; P("    top signatures:",[(k,round(x,2)) for k,x in top])
# direction-agnostic: any single type
P("[1b] single-type |logOR| rank of observed score among 16 shared types:",{c:round(abs(np.log(orsd((Gz[c]+Hz[c])/2)[0])),2) for c in shared})
# (2) cross-panel, held-out-patient validation: train L2 logistic on G in train fold, apply weights to H in test fold (and reverse)
def cv(trainZ,testZ,reps=50,C=0.1):
    aucs=[]
    for r in range(reps):
        pred=np.zeros(len(y))
        for tr,te in _SGK(5,shuffle=True,random_state=r).split(trainZ,y,groups=_PM.reindex(trainZ.index).values):
            m=LogisticRegression(C=C,max_iter=2000).fit(trainZ.values[tr],y[tr]); pred[te]=testZ.values[te]@m.coef_[0]
        aucs.append(roc_auc_score(y,pred))
    return np.mean(aucs),np.percentile(aucs,[2.5,97.5])
for nm,(a,b) in {"train G -> test H":(Gz[shared],Hz[shared]),"train H -> test G":(Hz[shared],Gz[shared]),"train G -> test G (same panel)":(Gz[shared],Gz[shared])}.items():
    m,ci=cv(a,b); P(f"[2] {nm}: out-of-fold AUC={m:.2f} (across 50 reshuffles {ci[0]:.2f}-{ci[1]:.2f})")
# label-permutation reference for [2]
rng=np.random.default_rng(0); perm=[]; yy=y.copy()
for r in range(200):
    y_=rng.permutation(yy); pred=np.zeros(len(y))
    for tr,te in _SGK(5,shuffle=True,random_state=r).split(Gz[shared],y_,groups=_PM.reindex(Gz.index).values):
        m=LogisticRegression(C=.1,max_iter=2000).fit(Gz[shared].values[tr],y_[tr]); pred[te]=Hz[shared].values[te]@m.coef_[0]
    perm.append(roc_auc_score(y_,pred))
m,_=cv(Gz[shared],Hz[shared],reps=20); P(f"    permuted-label G->H AUC: mean {np.mean(perm):.2f}, 95th pct {np.percentile(perm,95):.2f}; observed {m:.2f}; empirical p={(1+(np.array(perm)>=m).sum())/201:.3f}")
# (3) ordinal AIS<MIA<IAC
d=pd.DataFrame({"s":(comb-comb.mean())/comb.std()}); om=OrderedModel(ordy,d,distr="logit").fit(method="bfgs",disp=0)
b=om.params["s"]; ci=om.conf_int().loc["s"]; P(f"[3] proportional-odds (AIS<MIA<IAC), combined score: OR/SD={np.exp(b):.2f} ({np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f}), p={om.pvalues['s']:.4f}; Spearman rho with grade={stats.spearmanr(comb,ordy)[0]:.2f}, p={stats.spearmanr(comb,ordy)[1]:.3f}")
mia_ais=ordy<2; r=stats.mannwhitneyu(comb[ordy==1],comb[ordy==0]); P(f"    MIA vs AIS score difference (non-monotonic check): MWU p={r.pvalue:.2f}; medians AIS {np.median(comb[ordy==0]):.2f}, MIA {np.median(comb[ordy==1]):.2f}, IAC {np.median(comb[ordy==2]):.2f}")
m_=sm.Logit(y[ordy>=1],sm.add_constant(comb.values[ordy>=1])).fit(disp=0); P(f"    among invasive-capable MIA vs IAC only: OR/SD={np.exp(m_.params[1]):.2f}, p={np.asarray(m_.pvalues)[1]:.3f}")
# (4) leave-one-type-out for the score definition
for drop in imm:
    f2=[c for c in fib if c!=drop]; i2=[c for c in imm if c!=drop]
    s=(score(Gz,f2,i2)+score(Hz,f2,i2))/2; P(f"[4] drop {drop}: OR/SD={orsd(s)[0]:.2f}, p={orsd(s)[1]:.4f}")
open(OUT+"science_upgrades_grouped.txt","w").write("\n".join(log))
