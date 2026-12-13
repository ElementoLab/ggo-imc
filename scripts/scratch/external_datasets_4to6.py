#!/usr/bin/env python3
"""Datasets 4-6 of external_replication_prereg.md (Addendum C). Usage: python3 external_datasets_4to6.py d4|d6|d5|pool
Histology/patient labels come only from GEO series-matrix text; nothing inferred."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import gzip, os, re, sys, glob, tarfile, collections
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats

SC = "/private/tmp/claude-501/s/438230047978/scratchpad/ext"
OUT = (_ROOT + "/results/external_replication")
os.makedirs(OUT, exist_ok=True)
FIB = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP"]
EPI = ["EPCAM", "NKX2-1", "NAPSA", "KRT7", "KRT18"]
rng = np.random.default_rng(20261213)
NB = 2000
LOG = []
def say(s=""):
    print(s, flush=True); LOG.append(str(s))

def meta(p):
    d = collections.defaultdict(list)
    for l in gzip.open(p, "rt"):
        if l.startswith("!Sample_"):
            d[l.split("\t")[0]].append([x.strip('"\n') for x in l.rstrip("\n").split("\t")[1:]])
    n = len(d["!Sample_title"][0]); out = []
    for i in range(n):
        r = {"title": d["!Sample_title"][0][i], "gsm": d["!Sample_geo_accession"][0][i],
             "source": d["!Sample_source_name_ch1"][0][i]}
        for c in d["!Sample_characteristics_ch1"]:
            if c[i] and ": " in c[i]:
                k, v = c[i].split(": ", 1); r.setdefault(k.strip(), v)
        out.append(r)
    return pd.DataFrame(out)

def auc(a, b):  # P(b > a)
    a, b = np.asarray(a, float), np.asarray(b, float)
    return ((b[:, None] > a[None]).sum() + .5 * (b[:, None] == a[None]).sum()) / (len(a) * len(b))

def auc_ci(lo, hi):
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    est = auc(lo, hi)
    bs = [auc(rng.choice(lo, len(lo)), rng.choice(hi, len(hi))) for _ in range(NB)]
    return est, *np.percentile(bs, [2.5, 97.5]), np.std(bs, ddof=1)

def primary(name, lo, hi, rows, write=True):
    est, l, h, se = auc_ci(lo, hi)
    p1 = stats.mannwhitneyu(hi, lo, alternative="greater").pvalue
    p2 = stats.mannwhitneyu(hi, lo, alternative="two-sided").pvalue
    say(f"{name}: n_lo={len(lo)} n_hi={len(hi)} AUC={est:.3f} ({l:.3f}-{h:.3f}) one-sided p={p1:.4f} two-sided p={p2:.4f}")
    rows.append(dict(test=name, n_lo=len(lo), n_hi=len(hi), AUC=est, CI_lo=l, CI_hi=h, boot_se_auc=se, p_one_sided=p1, p_two_sided=p2))

# ============================ D4 ============================
def d4():
    import statsmodels.api as sm
    from statsmodels.miscmodels.ordinal_model import OrderedModel
    d = f"{SC}/GSE166720"
    m = meta(f"{d}/series_matrix.txt.gz")
    say("=== Dataset 4: GSE166720 (bulk RNA-seq FPKM) ===")
    say("GEO histology counts (all samples): " + str(m.histology.fillna("MISSING").value_counts().to_dict()))
    say("Samples without histology in GEO metadata (excluded, not inferred): " + str(m[m.histology.isna()].title.tolist()))
    m = m[m.histology.notna()].copy()
    X = pd.read_csv(f"{d}/fpkm.gz", sep="\t", index_col=0, compression="gzip")
    X = X.groupby(level=0).mean()
    m = m[m.title.isin(X.columns)].set_index("title")
    X = X[m.index]
    say(f"Matrix: {X.shape[0]} genes x {X.shape[1]} labelled tumors; per-histology used: {m.histology.value_counts().to_dict()}")
    def zm(genes):
        miss = [g for g in genes if g not in X.index]
        if miss: say(f"  missing genes: {miss}")
        x = np.log2(X.loc[[g for g in genes if g in X.index]] + 1)
        z = x.sub(x.mean(1), axis=0).div(x.std(1, ddof=1), axis=0)
        return z.mean(0), z
    s1, z = zm(FIB); pur, _ = zm(EPI)
    grp = m.histology.map({"AIS": "lo", "MIA": "lo", "LPA": "mid", "AC": "inv", "SOL": "inv", "MP": "inv", "PAP": "inv"})
    ordv = m.histology.map({"AIS": 0, "MIA": 1, "LPA": 2, "AC": 3, "SOL": 3, "MP": 3, "PAP": 3})
    rows = []
    primary("D4 PRIMARY IAC-spectrum (AC+SOL+MP+PAP) vs AIS+MIA, S1", s1[grp == "lo"].values, s1[grp == "inv"].values, rows)
    primary("D4 sensitivity: invasive vs AIS+MIA, epithelial purity score (not a hypothesis test)", pur[grp == "lo"].values, pur[grp == "inv"].values, rows)
    for g in FIB:
        if g in z.index:
            primary(f"D4 descriptive per-gene z {g}", z.loc[g][grp == "lo"].values, z.loc[g][grp == "inv"].values, rows)
    r, p = stats.spearmanr(ordv, s1); say(f"D4 secondary Spearman AIS<MIA<LPA<invasive on S1: rho={r:.3f} p={p:.4f} (n={len(s1)})")
    rows.append(dict(test="D4 Spearman ordinal S1", AUC=np.nan, p_two_sided=p, rho=r, n_lo=len(s1)))
    for cov in (False, True):
        Xd = pd.DataFrame({"S1": (s1 - s1.mean()) / s1.std(ddof=1)})
        if cov: Xd["purity"] = (pur - pur.mean()) / pur.std(ddof=1)
        mod = OrderedModel(ordv.astype(int), Xd, distr="logit").fit(method="bfgs", disp=0, maxiter=500)
        b, ci, pp = mod.params["S1"], mod.conf_int().loc["S1"], mod.pvalues["S1"]
        say(f"D4 secondary ordinal logit{' +purity' if cov else ''}: OR/SD={np.exp(b):.2f} ({np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f}) p={pp:.4f}")
        rows.append(dict(test=f"D4 ordinal logit{' +purity' if cov else ''}", OR_per_SD=np.exp(b), CI_lo=np.exp(ci[0]), CI_hi=np.exp(ci[1]), p_two_sided=pp))
    sel = grp.isin(["lo", "inv"]); y = (grp[sel] == "inv").astype(int)
    for cov in (False, True):
        Xd = pd.DataFrame({"S1": (s1[sel] - s1[sel].mean()) / s1[sel].std(ddof=1)})
        if cov: Xd["purity"] = (pur[sel] - pur[sel].mean()) / pur[sel].std(ddof=1)
        mod = sm.Logit(y, sm.add_constant(Xd)).fit(disp=0)
        b, ci, pp = mod.params["S1"], mod.conf_int().loc["S1"], mod.pvalues["S1"]
        say(f"D4 secondary logistic invasive vs AIS+MIA{' +purity' if cov else ''}: OR/SD={np.exp(b):.2f} ({np.exp(ci[0]):.2f}-{np.exp(ci[1]):.2f}) p={pp:.4f}")
        rows.append(dict(test=f"D4 logistic{' +purity' if cov else ''}", OR_per_SD=np.exp(b), CI_lo=np.exp(ci[0]), CI_hi=np.exp(ci[1]), p_two_sided=pp))
    say("D4 mean S1 by histology: " + str(s1.groupby(m.histology).mean().round(3).to_dict()))
    pd.DataFrame({"sample": s1.index, "histology": m.histology.values, "group": grp.values, "S1": s1.values, "purity": pur.values}).to_csv(f"{OUT}/gse166720_scores.csv", index=False)
    pd.DataFrame(rows).to_csv(f"{OUT}/gse166720_tests.csv", index=False)
    open(f"{OUT}/gse166720_summary.txt", "w").write("\n".join(LOG) + "\n")

# ============================ D6 ============================
def d6():
    d = f"{SC}/GSE150938"
    m = meta(f"{d}/series_matrix.txt.gz")
    say("=== Dataset 6: GSE150938 (scRNA-seq GGN; descriptive) ===")
    cl = pd.read_csv(f"{d}/clusters.gz", sep="\t", compression="gzip")
    say("Author clusters: " + str(cl.majorCluster.value_counts().to_dict()))
    say("Sample->histology: " + str(dict(zip(m.title, m.histology))))
    say("Patient_ID values: " + str(sorted(cl.Patient_ID.unique())))
    # marker check of the author's cell classes in the raw matrix (cheap: stream and only keep marker rows)
    mk = ["COL1A1", "COL1A2", "DCN", "LUM", "EPCAM", "PTPRC", "PECAM1", "PDGFRA", "FAP", "COL3A1"]
    vals = {}; ncell = None
    with gzip.open(f"{d}/raw.gz", "rt") as f:
        bcs = f.readline().rstrip("\n").split("\t")
        if bcs[0] == "": bcs = bcs[1:]
        for l in f:
            g, rest = l.split("\t", 1)
            if g in mk: vals[g] = np.asarray(rest.rstrip("\n").split("\t"), dtype=np.float32)
    M = pd.DataFrame(vals, index=bcs).reindex(cl.UniqueCell_ID.values)
    M["maj"] = cl.majorCluster.values
    say("Raw-count marker means by author majorCluster (QC of the author's fibroblast label; raw counts, cells with >0 shown in parentheses omitted):")
    say(M.groupby("maj")[[g for g in mk if g in M]].mean().round(2).to_string())
    cl["is_fib"] = cl.majorCluster.str.contains("ibroblast", case=False)
    cl["is_epi"] = cl.majorCluster.str.contains("pithelial", case=False)
    hist = dict(zip(m.title, m.histology))
    per = cl.groupby("Sample_ID").agg(n_cells=("is_fib", "size"), n_fib=("is_fib", "sum"), n_epi=("is_epi", "sum")).reset_index()
    per["histology"] = per.Sample_ID.map(hist)
    pat = per.copy(); pat["Patient_ID"] = pat.Sample_ID.map(dict(zip(cl.Sample_ID, cl.Patient_ID)))
    pp = pat.groupby("Patient_ID").agg(n_cells=("n_cells", "sum"), n_fib=("n_fib", "sum"), n_epi=("n_epi", "sum"),
                                       histology=("histology", lambda s: "/".join(sorted(set(s))))).reset_index()
    pp["frac_fib"] = pp.n_fib / pp.n_cells; pp["frac_fib_nonepi"] = pp.n_fib / (pp.n_cells - pp.n_epi)
    say("\nPer-patient fibroblast fraction (author-labelled fibroblasts; descriptive only):")
    say(pp.round(4).to_string())
    lo = pp[pp.histology.isin(["AIS", "MIA"])].frac_fib; hi = pp[pp.histology == "IAC"].frac_fib
    est = auc(lo, hi)
    say(f"D6 descriptive effect size: IAC (n={len(hi)}) vs AIS+MIA (n={len(lo)}) AUC={est:.2f} (no p-value or CI claimed); median IAC {hi.median():.4f} vs AIS+MIA {lo.median():.4f}")
    say("Mean fibroblast fraction by histology: " + str(pp.groupby("histology").frac_fib.mean().round(4).to_dict()))
    pp.to_csv(f"{OUT}/gse150938_per_patient.csv", index=False)
    open(f"{OUT}/gse150938_summary.txt", "w").write("\n".join(LOG) + "\n")

# ============================ D5 ============================
MARK = {"fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"], "epithelial": ["EPCAM", "NKX2-1", "KRT7", "KRT8", "KRT18"],
        "immune": ["PTPRC"], "endothelial": ["PECAM1", "VWF"], "pericyte_SMC": ["RGS5", "ACTA2"]}
SUB = 3000

def d5():
    import scanpy as sc, anndata as ad, scipy.io as sio, harmonypy
    d = f"{SC}/GSE164789"; raw = f"{d}/raw"
    m = meta(f"{d}/series_matrix.txt.gz")
    say("=== Dataset 5: GSE164789 (scRNA-seq 10x; tumor libraries only) ===")
    m["patient"] = m.title.str.replace(r"-(K?[AT])\d*$", "", regex=True)
    tum = m[(m.source == "lung neoplasm-tumor") & ~m.title.str.contains("TCR")].copy()
    say(f"Tumor libraries: {len(tum)}; patients (title prefix): {tum.patient.nunique()}; library histology: {tum.histology.value_counts().to_dict()}")
    rk = {"AIS": 0, "MIA": 1, "IAC": 2}
    tum["g"] = tum.histology.map(rk)
    ph = tum.groupby("patient").g.max().map({v: k for k, v in rk.items()})
    disc = tum.groupby("patient").histology.nunique(); disc = disc[disc > 1].index.tolist()
    say(f"Patient-level histology = highest-grade tumor library (declared before fractions were computed). Patients with discordant libraries: {disc}")
    say(f"Patients per histology: {ph.value_counts().to_dict()} (n={len(ph)})")
    cache = f"{d}/pooled.h5ad"
    if not os.path.exists(cache):
        ads = []
        for r in tum.itertuples():
            b = f"{raw}/{r.gsm}_{r.title}"
            X = sio.mmread(b + ".matrix.mtx.gz").T.tocsr().astype(np.float32)
            g = pd.read_csv(b + ".genes.tsv.gz", sep="\t", header=None)
            sym = g.iloc[:, 1].astype(str).values
            bc = pd.read_csv(b + ".barcodes.tsv.gz", header=None)[0].values
            ng = np.asarray((X > 0).sum(1)).ravel(); tot = np.asarray(X.sum(1)).ravel()
            mt = np.array([x.upper().startswith("MT-") for x in sym])
            pmt = np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(tot, 1) * 100
            keep = np.where((ng >= 200) & (pmt < 20))[0]
            nq = len(keep)
            if nq > SUB: keep = np.sort(np.random.default_rng(0).choice(keep, SUB, replace=False))
            a = ad.AnnData(X[keep], obs=pd.DataFrame({"library": r.title, "patient": r.patient, "n_qc": nq, "n_raw": len(bc)}, index=[f"{r.title}_{x}" for x in bc[keep]]),
                           var=pd.DataFrame(index=sym))
            a.var_names_make_unique(); ads.append(a)
            say(f"  {r.title}: raw {len(bc)}, QC {nq}, used {len(keep)}")
        A = ad.concat(ads, join="inner"); del ads
        sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A); A.layers["lognorm"] = A.X.copy()
        sc.pp.highly_variable_genes(A, n_top_genes=3000, batch_key="patient", flavor="seurat")
        allm = [g for v in MARK.values() for g in v if g in A.var_names]
        A.var.loc[allm, "highly_variable"] = True
        B = A[:, A.var.highly_variable].copy(); sc.pp.scale(B, max_value=10); sc.tl.pca(B, n_comps=30, random_state=0)
        ho = harmonypy.run_harmony(B.obsm["X_pca"], B.obs, "patient", random_state=0)
        Z = np.asarray(ho.Z_corr); B.obsm["X_h"] = Z.T if Z.shape[0] == 30 else Z
        sc.pp.neighbors(B, use_rep="X_h", n_neighbors=15, random_state=0)
        sc.tl.leiden(B, resolution=1.0, random_state=0, flavor="igraph", n_iterations=2, directed=False)
        A.obs["leiden"] = B.obs["leiden"].values
        mk = {k: [g for g in v if g in A.var_names] for k, v in MARK.items()}
        genes = sorted({g for v in mk.values() for g in v})
        E = pd.DataFrame(A[:, genes].layers["lognorm"].toarray(), columns=genes, index=A.obs_names)
        cm = E.groupby(A.obs["leiden"].values).mean(); cs = (cm / cm.max(0).replace(0, np.nan)).fillna(0)
        sets = pd.DataFrame({k: cs[v].mean(1) for k, v in mk.items()})
        lab = sets.idxmax(1); lab[sets.max(1) < 0.25] = "other"
        excl = cs[[g for g in ["EPCAM", "PTPRC", "PECAM1"] if g in cs]].max(1)
        lab[(lab == "fibroblast") & (excl >= 0.5)] = "other"
        sets["assigned"] = lab; sets["n_cells"] = A.obs["leiden"].value_counts().reindex(sets.index).values
        sets.to_csv(f"{OUT}/gse164789_cluster_scores.csv"); cm.to_csv(f"{OUT}/gse164789_cluster_marker_means.csv")
        A.obs["cell_class"] = A.obs["leiden"].map(lab).astype(str)
        A.obs.to_csv(f"{d}/obs_annotated.csv")
        pd.Series(1).to_csv(cache + ".flag")
        open(cache, "w").write("done")
    obs = pd.read_csv(f"{d}/obs_annotated.csv", index_col=0)
    say(f"Cells analysed: {len(obs)}; classes: {obs.cell_class.value_counts().to_dict()}")
    classes = ["fibroblast", "epithelial", "immune", "endothelial", "pericyte_SMC", "other"]
    lib = pd.crosstab(obs.library, obs.cell_class).reindex(columns=classes, fill_value=0)
    lib["total"] = lib.sum(1); lib["frac_fib"] = lib.fibroblast / lib.total
    lib["frac_fib_nonepi"] = lib.fibroblast / (lib.total - lib.epithelial)
    lib["frac_stromal"] = (lib.fibroblast + lib.pericyte_SMC) / lib.total
    lib = tum.set_index("title")[["patient", "histology"]].join(lib); lib.to_csv(f"{OUT}/gse164789_counts_per_library.csv")
    pat = lib.groupby("patient")[["frac_fib", "frac_fib_nonepi", "frac_stromal"]].mean()  # tumor libraries averaged per patient
    pat["histology"] = ph; pat["grade"] = pat.histology.map(rk)
    pat.to_csv(f"{OUT}/gse164789_per_patient.csv")
    rows = []
    for col, nm in [("frac_fib", "PRIMARY fibroblast fraction of all cells"), ("frac_fib_nonepi", "secondary fibroblast / non-epithelial cells"),
                    ("frac_stromal", "extra: fibroblast+pericyte/SMC")]:
        primary(f"D5 {nm}: IAC vs AIS+MIA (patients)", pat[pat.grade < 2][col].values, pat[pat.grade == 2][col].values, rows)
        r, p = stats.spearmanr(pat.grade, pat[col]); say(f"   Spearman AIS<MIA<IAC [{col}]: rho={r:.3f} p={p:.4f}")
        rows.append(dict(test=f"D5 Spearman {col}", rho=r, p_two_sided=p, n_lo=len(pat)))
    # sensitivity (declared after seeing counts differ from the scout's): discordant patient HYY (IAC lib + MIA lib) coded MIA, as in the Addendum C counts
    p2 = pat.copy(); p2.loc["HYY", "grade"] = 1
    primary("D5 sensitivity HYY coded MIA (IAC 14 vs AIS+MIA 15): fibroblast fraction", p2[p2.grade < 2].frac_fib.values, p2[p2.grade == 2].frac_fib.values, rows)
    say("D5 mean fibroblast fraction by histology: " + str(pat.groupby("histology").frac_fib.mean().round(4).to_dict()))
    pd.DataFrame(rows).to_csv(f"{OUT}/gse164789_tests.csv", index=False)
    open(f"{OUT}/gse164789_summary.txt", "w").write("\n".join(LOG) + "\n")

def pool():
    """Random-effects (DerSimonian-Laird) meta-analysis of AUC on the logit scale: D2 (GSE282617), D4, D5.
    SE(logit) = (logit(CI_hi)-logit(CI_lo))/(2*1.96) from each bootstrap percentile CI (D2 only its CI was kept)."""
    lg = lambda x: np.log(x / (1 - x))
    D = [("D2 GSE282617", 0.54, 0.39, 0.69, 23, 37)]
    for nm, f, t in [("D4 GSE166720", "gse166720_tests.csv", "D4 PRIMARY"), ("D5 GSE164789", "gse164789_tests.csv", "D5 PRIMARY")]:
        r = pd.read_csv(f"{OUT}/{f}"); r = r[r.test.str.startswith(t)].iloc[0]
        D.append((nm, r.AUC, r.CI_lo, r.CI_hi, int(r.n_lo), int(r.n_hi)))
    y = np.array([lg(a) for _, a, *_ in D]); se = np.array([(lg(h) - lg(l)) / 3.92 for _, _, l, h, *_ in D])
    w = 1 / se**2; fe = (w * y).sum() / w.sum(); Q = (w * (y - fe)**2).sum(); k = len(y)
    tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w**2).sum() / w.sum()))
    wr = 1 / (se**2 + tau2); re = (wr * y).sum() / wr.sum(); sre = np.sqrt(1 / wr.sum())
    inv = lambda z: 1 / (1 + np.exp(-z))
    say("=== Pooled AUC (IAC-spectrum higher than AIS+MIA), random effects on logit(AUC) ===")
    for (nm, a, l, h, n0, n1), yy, ss in zip(D, y, se): say(f"{nm}: AUC {a:.3f} ({l:.3f}-{h:.3f}) n={n0} vs {n1}; logit {yy:.3f} SE {ss:.3f}")
    pz = 1 - stats.norm.cdf(re / sre)
    say(f"Q={Q:.2f} (df {k-1}, p={1-stats.chi2.cdf(Q,k-1):.3f}); tau2={tau2:.4f}; I2={max(0,(Q-(k-1))/Q)*100 if Q>0 else 0:.0f}%")
    say(f"Fixed-effect AUC {inv(fe):.3f} ({inv(fe-1.96/np.sqrt(w.sum())):.3f}-{inv(fe+1.96/np.sqrt(w.sum())):.3f})")
    say(f"Random-effects AUC {inv(re):.3f} ({inv(re-1.96*sre):.3f}-{inv(re+1.96*sre):.3f}); one-sided p (AUC>0.5) = {pz:.4f}")
    open(f"{OUT}/summary_d4to6.txt", "w").write("\n".join(
        [open(f"{OUT}/{f}").read() for f in ["gse166720_summary.txt", "gse164789_summary.txt", "gse150938_summary.txt"]] + ["\n".join(LOG)]) + "\n")

if __name__ == "__main__":
    {"d4": d4, "d5": d5, "d6": d6, "pool": pool}.get(sys.argv[1], lambda: None)()
