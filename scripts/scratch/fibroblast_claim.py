"""Test whether fibroblast density (both panels) is the robust correlate of IAC: per-panel replication, family-wise correction over types, adjustments, ordinal and incremental value."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import numpy as np, pandas as pd, anndata as ad, warnings
from scipy import stats
import statsmodels.api as sm
from statsmodels.miscmodels.ordinal_model import OrderedModel
from sklearn.metrics import roc_auc_score
warnings.filterwarnings("ignore"); R=(_ROOT + "/"); OUT=R+"results/robustness_det/"; log=[]
def P(*a): s=" ".join(map(str,a)); print(s); log.append(s)
def load(f):
    a=ad.read_h5ad(R+f"results/{f}.h5ad"); X=a.X.toarray() if hasattr(a.X,"toarray") else a.X; return pd.DataFrame(X,index=a.obs_names,columns=a.var_names)
G=load("panel_g.tumor.patient.celltype_broad"); H=load("panel_h.tumor.patient.celltype_broad")
cs=pd.read_csv(R+"results/robustness/crosspanel_scores.csv",index_col=0)
idx=cs.index.intersection(G.index).intersection(H.index); cs=cs.loc[idx]; G=G.loc[idx]; H=H.loc[idx]
z=lambda D:(D-D.mean())/D.std(); Gz,Hz=z(G),z(H)
y=cs.IAC.values; path=cs.pathology.astype(str); ordy=path.map({"AIS":0,"MIA":1,"IAC":2}).values
fib=pd.DataFrame({"G":Gz["Fib."],"H":Hz["Fib."]}); fib["comb"]=z(fib[["G","H"]]).mean(1); fib["comb"]=(fib.comb-fib.comb.mean())/fib.comb.std()
P("n=",len(y),"IAC=",y.sum(),"| Fib. density G vs H Spearman rho=%.2f"%stats.spearmanr(fib.G,fib.H)[0])
PM=pd.read_csv(R+"metadata/deidentified_patient_key.csv",index_col=0)["person"]   # de-identified patient key
PER=PM.reindex(idx).values
def lg(x,extra=None,mask=None):
    X=pd.DataFrame({"x":x}); 
    if extra is not None: X=pd.concat([X,extra],axis=1)
    d=X.assign(y=y).dropna(); m=sm.Logit(d.y,sm.add_constant(d.drop(columns="y").astype(float))).fit(disp=0,cov_type="cluster",cov_kwds={"groups":PER[d.index.values]}); ci=np.exp(m.conf_int().loc["x"]); return f"OR/SD={np.exp(m.params['x']):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={m.pvalues['x']:.4f} n={len(d)}"
for n in ["G","H","comb"]: P(f"[1] fibroblast density, {n}:",lg(fib[n].values),f"| AUC={roc_auc_score(y,fib[n]):.2f}")
size=pd.to_numeric(cs["size"],errors="coerce"); rad=pd.get_dummies(cs.radio.where(cs.radio.isin(["PNS","PS","S"])),drop_first=True).astype(float)
rad.loc[cs.radio.isna()|~cs.radio.isin(["PNS","PS","S"])]=np.nan
P("[2] +size:",lg(fib.comb.values,pd.DataFrame({"size":size.values},index=fib.index).reset_index(drop=True)) if False else lg(fib.comb.values,pd.DataFrame({"size":size.values})))
P("    +radiology:",lg(fib.comb.values,rad.reset_index(drop=True)))
P("    +size+radiology:",lg(fib.comb.values,pd.concat([pd.DataFrame({"size":size.values}),rad.reset_index(drop=True)],axis=1)))
pn=(cs.radio=="PNS").values; m=sm.Logit(y[pn],sm.add_constant(fib.comb.values[pn])).fit(disp=0,cov_type="cluster",cov_kwds={"groups":PER[pn]}); ci=np.exp(m.conf_int()[1]); P(f"    PNS only: OR/SD={np.exp(m.params[1]):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={m.pvalues[1]:.3f} n={pn.sum()}")
# family-wise: max-|t| permutation over all 16 types (z within panel, average shared)
allT=pd.concat([Gz.drop(columns=["Low Expr.","Other"]).add_prefix("G:"),Hz.drop(columns=["Low Expr."]).add_prefix("H:")],axis=1)
def stat(Y): return np.array([abs(stats.spearmanr(allT[c],Y)[0]) for c in allT])
obs=stat(ordy); rng=np.random.default_rng(0); mx=[]
for _ in range(2000): mx.append(stat(rng.permutation(ordy)).max())
mx=np.array(mx); best=allT.columns[obs.argmax()]
P(f"[3] max-statistic permutation over {allT.shape[1]} panel-specific type densities, ordinal histology: best={best} |rho|={obs.max():.3f}; family-wise p={(1+(mx>=obs.max()).sum())/2001:.4f}")
for c in ["G:Fib.","H:Fib."]: P(f"    {c}: |rho|={obs[list(allT.columns).index(c)]:.3f}; family-wise p={(1+(mx>=obs[list(allT.columns).index(c)]).sum())/2001:.4f}")
# binary IAC version
def statb(Yb): return np.array([abs(stats.mannwhitneyu(allT[c][Yb==1],allT[c][Yb==0]).statistic/(Yb.sum()*(1-Yb).sum())-.5) for c in allT])
ob=statb(y); mxb=np.array([statb(rng.permutation(y)).max() for _ in range(2000)])
P(f"    binary IAC AUC-based max-stat: best={allT.columns[ob.argmax()]} AUC={ob.max()+.5:.3f}; family-wise p={(1+(mxb>=ob.max()).sum())/2001:.4f}; G:Fib. p={(1+(mxb>=ob[list(allT.columns).index('G:Fib.')]).sum())/2001:.4f}, H:Fib. p={(1+(mxb>=ob[list(allT.columns).index('H:Fib.')]).sum())/2001:.4f}")
# ordinal
om=OrderedModel(ordy,pd.DataFrame({"x":fib.comb.values}),distr="logit").fit(method="bfgs",disp=0); ci=np.exp(om.conf_int().loc["x"])
P(f"[4] proportional odds AIS<MIA<IAC, fibroblast density: OR/SD={np.exp(om.params['x']):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={om.pvalues['x']:.4f}; medians z AIS {fib.comb[ordy==0].median():.2f} MIA {fib.comb[ordy==1].median():.2f} IAC {fib.comb[ordy==2].median():.2f}")
# fibroblast vs immune: does dilution hurt? joint model
for c in ["CD4 T","CD8 T"]:
    t=(Gz[c]+Hz[c])/2; t=(t-t.mean())/t.std(); P(f"[5] {c} (avg both panels) alone:",lg(t.values),"| joint with fibroblast:",lg(fib.comb.values,pd.DataFrame({"t":t.values})))
# incremental value over radiology
d=pd.concat([pd.DataFrame({"f":fib.comb.values}),rad.reset_index(drop=True)],axis=1).assign(y=y).dropna()
m0=sm.Logit(d.y,sm.add_constant(d.drop(columns=["y","f"]))).fit(disp=0); m1=sm.Logit(d.y,sm.add_constant(d.drop(columns=["y"]))).fit(disp=0); lr=2*(m1.llf-m0.llf)
P(f"[6] LRT fibroblast over radiology: chi2={lr:.2f}, p={stats.chi2.sf(lr,1):.4f}; AUC radiology={roc_auc_score(d.y,m0.predict()):.2f} -> +fibroblast={roc_auc_score(d.y,m1.predict()):.2f} (apparent)")
bs=[]
for _ in range(1000):
    b=d.sample(len(d),replace=True,random_state=int(rng.integers(1e9)))
    try:
        a0=sm.Logit(b.y,sm.add_constant(b.drop(columns=["y","f"]))).fit(disp=0); a1=sm.Logit(b.y,sm.add_constant(b.drop(columns=["y"]))).fit(disp=0); bs.append(roc_auc_score(b.y,a1.predict())-roc_auc_score(b.y,a0.predict()))
    except Exception: pass
P(f"    bootstrap delta-AUC (apparent): median {np.median(bs):.3f}, 95% {np.percentile(bs,2.5):.3f} to {np.percentile(bs,97.5):.3f}")
# [7] one lesion per patient: max-statistic permutation and proportional odds on independent observations
r1=np.random.default_rng(1); BY=[np.flatnonzero(PER==u) for u in np.unique(PER)]; names=list(allT.columns); M=allT.values
res={"G:Fib.":[],"H:Fib.":[],"G:Mesen.-like":[]}; po=[]
for _ in range(100):
    pk=np.array([r1.choice(ix) for ix in BY]); A=stats.rankdata(M[pk],axis=0); A=(A-A.mean(0))/A.std(0); yr=stats.rankdata(ordy[pk]); yr=(yr-yr.mean())/yr.std()
    ob_=np.abs(A.T@yr)/len(pk); null=np.abs(A.T@np.array([r1.permutation(yr) for _ in range(2000)]).T).max(0)/len(pk)
    for k in res: res[k].append((1+(null>=ob_[names.index(k)]).sum())/2001)
    om_=OrderedModel(ordy[pk],pd.DataFrame({"x":fib.comb.values[pk]}),distr="logit").fit(method="bfgs",disp=0); po.append(np.exp(om_.params["x"]))
P("[7] one lesion per patient (100 draws), family-wise p median (2.5-97.5%):",{k:"%.4f (%.4f-%.4f)"%(np.median(v),*np.percentile(v,[2.5,97.5])) for k,v in res.items()},"| proportional-odds OR median %.2f"%np.median(po))
fib.to_csv(OUT+"fibroblast_density_scores.csv"); open(OUT+"fibroblast_claim.txt","w").write("\n".join(log))
