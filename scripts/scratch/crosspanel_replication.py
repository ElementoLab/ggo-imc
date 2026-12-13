"""Cross-panel replication of the fibrotic/immune-poor finding. Panels G and H measure the same patients with different antibody sets."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import numpy as np, pandas as pd, anndata as ad, re, warnings, scipy.cluster.hierarchy as sch
from scipy import stats; from scipy.spatial.distance import pdist
from sklearn.metrics import adjusted_rand_score as ari, roc_auc_score, silhouette_score
import statsmodels.api as sm
warnings.filterwarnings("ignore"); R=(_ROOT + "/"); OUT=R+"results/robustness/"; rng=np.random.default_rng(1); log=[]
def P(*a): s=" ".join(map(str,a)); print(s); log.append(s)
def load(f):
    a=ad.read_h5ad(R+f"results/{f}.h5ad"); X=a.X.toarray() if hasattr(a.X,"toarray") else a.X; return pd.DataFrame(X,index=a.obs_names,columns=a.var_names)
G=load("panel_g.tumor.patient.celltype_broad"); H=load("panel_h.tumor.patient.celltype_broad")
g=ad.read_h5ad(R+"results/patient_celltype_broad_density_group.h5ad").obs
obs=g[["pathology","radio","Group"]].copy(); obs["Group"]=obs.Group.astype(str); obs["IAC"]=(obs.pathology.astype(str)=="IAC").astype(int)
cl=pd.read_excel(R+"metadata/De-identified J&J Clinical Annotations_UpdatedAAH031523 (1).xlsx"); cl["id"]=cl["DNA SEQUENCED CASES"].map(lambda v: (lambda m: f"GGO{m.group(1)}" if m else None)(re.search(r"ggo\s*(\d+)",str(v),re.I)))
c2=cl.dropna(subset=["id"]).drop_duplicates("id").set_index("id")
obs["size"]=pd.to_numeric(c2["clinical tumor SIZE (cm)"],errors="coerce").reindex(obs.index)
idx=obs.index.intersection(G.index).intersection(H.index); obs=obs.loc[idx]; G=G.loc[idx]; H=H.loc[idx]; P("patients with both panels:",len(idx))
z=lambda D: (D-D.mean())/D.std()
Gz,Hz=z(G),z(H)
# panel-specific scores (z within panel)
fibG=Gz[["Fib.","Mesen.-like"]].mean(1); immG=Gz[["CD4 T","CD8 T","T reg","NK"]].mean(1); sG=fibG-immG
fibH=Hz[["Fib."]].mean(1);                immH=Hz[["CD4 T","CD8 T","B"]].mean(1);          sH=fibH-immH
obs["sG"]=sG; obs["sH"]=sH; obs["s_comb"]=(z(pd.DataFrame({"G":sG,"H":sH})).mean(1))
r,p=stats.spearmanr(sG,sH); P(f"[A] fibrotic/immune-poor score, panel G vs panel H: Spearman rho={r:.2f}, p={p:.1e} (independent antibody sets)")
r,p=stats.spearmanr(fibG,fibH); P(f"    stromal component only: rho={r:.2f}; immune component only: rho={stats.spearmanr(immG,immH)[0]:.2f}")
def logit(cols,d=obs):
    d=d.dropna(subset=cols+["IAC"]); m=sm.Logit(d.IAC,sm.add_constant(d[cols].astype(float))).fit(disp=0); ci=np.exp(m.conf_int()).iloc[1]
    return f"OR/SD={np.exp(m.params.iloc[1]):.2f} ({ci[0]:.2f}-{ci[1]:.2f}) p={m.pvalues.iloc[1]:.4f} n={len(d)}"
for c in ["sG","sH","s_comb"]:
    obs[c+"_z"]=z(obs[[c]])[c]; P(f"[B] {c} -> IAC:",logit([c+"_z"]),"| +size:",logit([c+"_z","size"]),f"| AUC={roc_auc_score(obs.IAC,obs[c]):.2f}")
# each panel's score predicts IAC; does G-derived rule replicate in H? (train threshold on G top tercile, test in H)
for c in ["sG","sH"]:
    top=obs[c]>=obs[c].quantile(2/3); t=[[obs.IAC[top].sum(),(1-obs.IAC[top]).sum()],[obs.IAC[~top].sum(),(1-obs.IAC[~top]).sum()]]
    P(f"    top tercile of {c}: IAC {obs.IAC[top].mean():.0%} vs {obs.IAC[~top].mean():.0%}, Fisher p={stats.fisher_exact(t)[1]:.4f}")
# cross-prediction: top tercile defined by G, evaluated by H score association and vice versa is the same; instead test conjunction
both=(obs.sG>=obs.sG.quantile(.6))&(obs.sH>=obs.sH.quantile(.6)); t=[[obs.IAC[both].sum(),(1-obs.IAC[both]).sum()],[obs.IAC[~both].sum(),(1-obs.IAC[~both]).sum()]]
P(f"    concordant high in BOTH panels (n={both.sum()}): IAC {obs.IAC[both].mean():.0%} vs {obs.IAC[~both].mean():.0%} Fisher p={stats.fisher_exact(t)[1]:.4f}; PNS fraction {(obs.radio[both]=='PNS').mean():.0%} vs {(obs.radio[~both]=='PNS').mean():.0%}")
# radiology independence
rr=obs[obs.radio.isin(["PNS","PS","S"])]
for c in ["sG","sH","s_comb"]: P(f"[C] {c} vs radiology Kruskal p={stats.kruskal(*[x[c].values for _,x in rr.groupby('radio')]).pvalue:.2f}; within PNS only -> IAC:",logit([c+'_z'],obs[obs.radio=='PNS']))
# panel-wise clustering + concordance
def wardk(Z,k=4): return sch.fcluster(sch.linkage(pdist(Z.values),"ward"),k,"maxclust")
lG,lH=wardk(Gz.drop(columns=[c for c in Gz if c in("Low Expr.","Other")])),wardk(Hz.drop(columns=[c for c in Hz if c in("Low Expr.",)]))
P(f"[D] Ward k=4 per panel: ARI(G,H)={ari(lG,lH):.2f}; ARI(G,published)={ari(lG,obs.Group):.2f}; ARI(H,published)={ari(lH,obs.Group):.2f}")
# properly merged matrix: z within panel, average shared, keep panel-specific
shared=[c for c in Gz if c in Hz and c not in("Low Expr.","Other")]
Mz=pd.concat([(Gz[shared]+Hz[shared])/2, Gz[[c for c in Gz if c not in shared+["Low Expr.","Other","B / Memory T","Naive B"]]], Hz[[c for c in Hz if c not in shared+["Low Expr."]]]],axis=1)
P("    merged features:",list(Mz.columns))
sil={k:silhouette_score(Mz.values,sch.fcluster(sch.linkage(pdist(Mz.values),"ward"),k,"maxclust")) for k in range(2,9)}; P("    silhouette by k (merged, z-within-panel):",{k:round(v,3) for k,v in sil.items()})
for k in (3,4,5):
    l=wardk(Mz,k); sc=(Mz["Fib."]+Mz["Mesen.-like"])/2 if "Mesen.-like" in Mz else Mz["Fib."]
    f=max(np.unique(l),key=lambda c: sc[l==c].mean()); m=pd.Series(l==f,index=Mz.index); t=[[obs.IAC[m].sum(),(1-obs.IAC[m]).sum()],[obs.IAC[~m].sum(),(1-obs.IAC[~m]).sum()]]
    P(f"    k={k}: ARI vs published={ari(l,obs.Group):.2f}; fibrotic cluster n={m.sum()}, IAC {obs.IAC[m].mean():.0%} vs {obs.IAC[~m].mean():.0%}, OR={stats.fisher_exact(t)[0]:.2f}, p={stats.fisher_exact(t)[1]:.4f}, PNS {(obs.radio[m]=='PNS').mean():.0%} vs {(obs.radio[~m]=='PNS').mean():.0%}")
# bootstrap CI for combined score OR
ors=[]
for _ in range(2000):
    b=obs.sample(len(obs),replace=True,random_state=int(rng.integers(1e9)))
    try: ors.append(np.exp(sm.Logit(b.IAC,sm.add_constant(b[["s_comb_z"]])).fit(disp=0).params.iloc[1]))
    except Exception: pass
P(f"[E] bootstrap OR/SD for combined score: median {np.median(ors):.2f}, 95% {np.percentile(ors,2.5):.2f}-{np.percentile(ors,97.5):.2f}")
obs.to_csv(OUT+"crosspanel_scores.csv"); open(OUT+"crosspanel_summary.txt","w").write("\n".join(log))
