#!/usr/bin/env python3
"""Dataset 3 of external_replication_prereg.md (Addendum A): GSE308103 snRNA-seq.
Fibroblast fraction vs invasiveness (AIS/MIA vs LUAD).

Stages (cached): load+QC per sample -> pooled HVG/PCA/Harmony(sample)/Leiden ->
score-based cluster annotation (markers fixed in Addendum A) -> per-sample/patient counts -> tests.
Run: python3 external_gse308103.py   (raw dir / cache dir hardcoded below)
"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import gzip, os, re, sys, glob, json
import numpy as np, pandas as pd, scipy.sparse as sp
from multiprocessing import Pool

RAW = "/private/tmp/claude-501/s/438230047978/scratchpad/ext/gse308103/raw"
CACHE = "/private/tmp/claude-501/s/438230047978/scratchpad/ext/gse308103/cache"
OUT = (_ROOT + "/results/external_replication")
SERIES = "/private/tmp/claude-501/s/438230047978/scratchpad/ext/gse308103/GSE308103_series_matrix.txt.gz"
os.makedirs(CACHE, exist_ok=True); os.makedirs(OUT, exist_ok=True)
RNG = np.random.default_rng(0)

# ---------- sample table from GEO titles (no inference) ----------
def sample_table():
    t = {}
    with gzip.open(SERIES, "rt") as f:
        for l in f:
            if l.startswith("!Sample_title") or l.startswith("!Sample_geo_accession"):
                k = l.split("\t")[0]; t[k] = [x.strip('"\n') for x in l.rstrip("\n").split("\t")[1:]]
    df = pd.DataFrame({"gsm": t["!Sample_geo_accession"], "title": t["!Sample_title"]})
    def parse(s):
        m = re.search(r"patient (\d+)", s); pat = int(m.group(1))
        st = re.search(r"\b(normal|AAH|AIS|MIA|LUAD)\b", s, re.I).group(1)
        st = {"normal": "Normal"}.get(st.lower(), st.upper() if st.lower() != "normal" else "Normal")
        return pat, st, ("second" in s.lower())
    df[["patient", "histology", "second"]] = [parse(s) for s in df.title]
    files = {re.match(r"(GSM\d+)", os.path.basename(p)).group(1): p for p in glob.glob(RAW + "/*.mtx.txt.gz")}
    df["file"] = df.gsm.map(files)
    df["sample_id"] = df.gsm + "_P" + df.patient.astype(str) + "_" + df.histology
    return df

# ---------- stage 1: load + QC ----------
def load_qc(args):
    gsm, path, sid = args
    out = f"{CACHE}/{sid}.npz"
    if os.path.exists(out + ".done"):
        return sid, None
    with gzip.open(path, "rt") as f:
        bcs = f.readline().rstrip("\n").split("\t")
        genes, rows = [], []
        for l in f:
            p = l.rstrip("\n").split("\t")
            genes.append(p[0])
            rows.append(sp.csr_matrix(np.asarray(p[1:], dtype=np.float32)))
    X = sp.vstack(rows).T.tocsr()  # cells x genes
    assert X.shape == (len(bcs), len(genes)), (X.shape, len(bcs), len(genes))
    ng = np.diff(X.indptr) if False else np.asarray((X > 0).sum(1)).ravel()
    tot = np.asarray(X.sum(1)).ravel()
    mt = np.array([g.upper().startswith("MT-") for g in genes])
    pmt = np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(tot, 1) * 100 if mt.any() else np.zeros(len(bcs))
    keep = (ng >= 200) & (pmt < 20)
    sp.save_npz(out, X[keep].tocsr())
    pd.DataFrame({"barcode": np.array(bcs)[keep], "n_genes": ng[keep], "total": tot[keep], "pct_mt": pmt[keep]}).to_csv(out + ".obs.csv", index=False)
    pd.Series(genes).to_csv(out + ".genes.csv", index=False)
    open(out + ".done", "w").write(f"{len(bcs)},{keep.sum()},{mt.sum()}")
    return sid, (len(bcs), int(keep.sum()), int(mt.sum()))

# ---------- marker rules (Addendum A, fixed in advance) ----------
MARK = {
    "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "epithelial": ["EPCAM", "NKX2-1", "KRT7", "KRT8", "KRT18"],
    "immune": ["PTPRC"],
    "endothelial": ["PECAM1", "VWF"],
    "pericyte_SMC": ["RGS5", "ACTA2"],
}

def main():
    import scanpy as sc, anndata as ad
    df = sample_table()
    assert df.file.notna().all(), df[df.file.isna()]
    df.drop(columns="file").to_csv(f"{OUT}/gse308103_sample_map.csv", index=False)
    jobs = [(r.gsm, r.file, r.sample_id) for r in df.itertuples()]
    with Pool(6) as p:
        qc = dict(p.map(load_qc, jobs, chunksize=1))
    print("stage1 done", flush=True)

    pooled = f"{CACHE}/pooled_annotated.h5ad"
    if not os.path.exists(pooled):
        adatas = []
        for r in df.itertuples():
            X = sp.load_npz(f"{CACHE}/{r.sample_id}.npz")
            obs = pd.read_csv(f"{CACHE}/{r.sample_id}.npz.obs.csv")
            genes = pd.read_csv(f"{CACHE}/{r.sample_id}.npz.genes.csv").iloc[:, 0].astype(str).values
            a = ad.AnnData(X, obs=obs.set_index(obs.barcode + "_" + r.sample_id), var=pd.DataFrame(index=genes))
            a.obs["sample_id"] = r.sample_id; a.obs["patient"] = str(r.patient); a.obs["histology"] = r.histology
            a.var_names_make_unique()
            adatas.append(a)
        A = ad.concat(adatas, join="inner"); del adatas
        A.obs["patient"] = A.obs["patient"].astype("category")
        print("pooled", A.shape, flush=True)
        # per-sample (library-size) normalization to 1e4, log1p
        sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
        A.layers["lognorm"] = A.X.copy()
        sc.pp.highly_variable_genes(A, n_top_genes=3000, batch_key="patient", flavor="seurat")
        # make sure fixed marker genes are used in embedding
        allm = [g for v in MARK.values() for g in v if g in A.var_names]
        A.var.loc[allm, "highly_variable"] = True
        B = A[:, A.var.highly_variable].copy()
        sc.pp.scale(B, max_value=10); sc.tl.pca(B, n_comps=30, random_state=0)
        import harmonypy
        ho = harmonypy.run_harmony(B.obsm["X_pca"], B.obs, "patient", random_state=0)
        Z = np.asarray(ho.Z_corr); Z = Z.T if Z.shape[0] == 30 else Z
        B.obsm["X_pca_harmony"] = Z
        sc.pp.neighbors(B, use_rep="X_pca_harmony", n_neighbors=15, random_state=0)
        sc.tl.leiden(B, resolution=1.0, random_state=0, flavor="igraph", n_iterations=2, directed=False)
        A.obs["leiden"] = B.obs["leiden"].values
        # ---- cluster annotation: per-gene cluster mean scaled by max across clusters, then set mean
        mk = {k: [g for g in v if g in A.var_names] for k, v in MARK.items()}
        genes = sorted({g for v in mk.values() for g in v})
        E = pd.DataFrame(A[:, genes].layers["lognorm"].toarray() if sp.issparse(A.layers["lognorm"]) else A[:, genes].layers["lognorm"], columns=genes, index=A.obs_names)
        cm = E.groupby(A.obs["leiden"].values).mean()
        cs = cm / cm.max(0).replace(0, np.nan)   # 0..1 per gene
        cs = cs.fillna(0)
        sets = pd.DataFrame({k: cs[v].mean(1) for k, v in mk.items()})
        lab = sets.idxmax(1)
        lab[sets.max(1) < 0.25] = "other"
        # fibroblast must not be EPCAM/PTPRC/PECAM1-high: argmax already enforces; additionally require
        # lineage-exclusion (cluster mean of EPCAM, PTPRC, PECAM1 below 0.5 of their max)
        excl = cs[[g for g in ["EPCAM", "PTPRC", "PECAM1"] if g in cs]].max(1)
        lab[(lab == "fibroblast") & (excl >= 0.5)] = "other"
        sets["assigned"] = lab; sets["n_cells"] = A.obs["leiden"].value_counts().reindex(sets.index).values
        sets.to_csv(f"{OUT}/gse308103_cluster_scores.csv")
        cm.to_csv(f"{OUT}/gse308103_cluster_marker_means.csv")
        A.obs["cell_class"] = A.obs["leiden"].map(lab).astype(str)
        A.obs.drop(columns=[c for c in A.obs.columns if c.startswith("_")], errors="ignore").to_csv(f"{CACHE}/obs_annotated.csv")
        del A

    obs = pd.read_csv(f"{CACHE}/obs_annotated.csv", index_col=0)
    analyse(obs, df, qc)

# ---------- stage 3: counts + tests ----------
def auc_boot(x, y, groups=None, B=2000, seed=1):
    """AUC of y(1) > x(0); bootstrap resampling patients (clusters) if groups given."""
    rng = np.random.default_rng(seed)
    def auc(a, b):
        a, b = np.asarray(a), np.asarray(b)
        return ((b[:, None] > a[None]).sum() + .5 * (b[:, None] == a[None]).sum()) / (len(a) * len(b))
    return auc, rng

def analyse(obs, smap, qc):
    from scipy import stats
    import statsmodels.formula.api as smf
    classes = ["fibroblast", "epithelial", "immune", "endothelial", "pericyte_SMC", "other"]
    ct = pd.crosstab(obs.sample_id, obs.cell_class).reindex(columns=classes, fill_value=0)
    ct["total"] = ct.sum(1)
    ct = smap.set_index("sample_id")[["gsm", "patient", "histology", "second", "title"]].join(ct).fillna({c: 0 for c in classes + ["total"]})
    ct["qc_in"] = [qc.get(s) and qc[s][0] for s in ct.index] if qc else np.nan
    ct["frac_fib"] = ct.fibroblast / ct.total
    ct["frac_fib_nonepi"] = ct.fibroblast / (ct.total - ct.epithelial)
    ct["frac_stromal"] = (ct.fibroblast + ct.pericyte_SMC) / ct.total
    ct.to_csv(f"{OUT}/gse308103_counts_per_sample.csv")
    pc = ct.groupby(["patient", "histology"])[classes + ["total"]].sum().reset_index()
    pc.to_csv(f"{OUT}/gse308103_counts_per_patient_histology.csv", index=False)

    L = []
    def P(*a):
        s = " ".join(str(x) for x in a); print(s); L.append(s)
    P("GSE308103 snRNA-seq: nuclei after QC (>=200 genes, mito<20%) per class")
    P(ct[classes + ["total"]].sum().astype(int).to_string())
    P("\nSamples per histology:", ct.histology.value_counts().to_dict(), "| patients:", ct.patient.nunique())
    P("Patients per histology:", ct.groupby("histology").patient.nunique().to_dict())
    P("Patients with AIS/MIA and LUAD:", sorted(set(ct[ct.histology.isin(["AIS", "MIA"])].patient) & set(ct[ct.histology == "LUAD"].patient)))

    les = ct[ct.histology.isin(["AIS", "MIA", "LUAD"])].copy()
    les["invasive"] = (les.histology == "LUAD").astype(int)
    les["grade"] = les.histology.map({"AIS": 0, "MIA": 1, "LUAD": 2})
    pat_hi = les.groupby("patient").grade.max()
    P("\nPre-registered unit: highest-grade lesion per patient ->", pat_hi.map({0: "AIS", 1: "MIA", 2: "LUAD"}).value_counts().to_dict(),
      "(degenerate: every patient has a LUAD sample; the AIS+MIA arm of the primary test is empty)")

    def aucf(a, b):
        a, b = np.asarray(a, float), np.asarray(b, float)
        return ((b[:, None] > a[None]).sum() + .5 * (b[:, None] == a[None]).sum()) / (len(a) * len(b))

    def cluster_boot(d, col, B=2000, seed=1):
        rng = np.random.default_rng(seed); pats = d.patient.unique(); res = []
        for _ in range(B):
            s = rng.choice(pats, len(pats)); dd = pd.concat([d[d.patient == p] for p in s])
            a, b = dd[dd.invasive == 0][col], dd[dd.invasive == 1][col]
            if len(a) and len(b): res.append(aucf(a, b))
        return np.percentile(res, [2.5, 97.5])

    rows = []
    def test_pair(name, d, col):
        a, b = d[d.invasive == 0][col], d[d.invasive == 1][col]
        auc = aucf(a, b); lo, hi = cluster_boot(d, col)
        p1 = stats.mannwhitneyu(b, a, alternative="greater").pvalue
        p2 = stats.mannwhitneyu(b, a, alternative="two-sided").pvalue
        # patient random intercept on logit-free linear scale (fraction), LUAD vs AIS/MIA
        try:
            m = smf.mixedlm(f"{col} ~ invasive", d, groups=d.patient).fit(reml=True)
            beta, bp = m.params["invasive"], m.pvalues["invasive"]
        except Exception:
            beta = bp = np.nan
        rows.append(dict(test=name, outcome=col, n_AISMIA=len(a), n_LUAD=len(b), AUC=auc, CI_lo=lo, CI_hi=hi,
                         p_one_sided_naive=p1, p_two_sided_naive=p2, mixed_beta=beta, mixed_p=bp))
        P(f"{name} [{col}] n={len(a)}/{len(b)} AUC={auc:.2f} ({lo:.2f}-{hi:.2f}) p1={p1:.3f} p2={p2:.3f} mixed beta={beta:.4f} p={bp:.3f}")

    P("\n=== Sensitivity/effective analysis: all lesion samples, AIS+MIA vs LUAD (patient-clustered bootstrap, mixed intercept) ===")
    for col in ["frac_fib", "frac_fib_nonepi", "frac_stromal"]:
        test_pair("all-lesion-samples", les, col)
    # patient-paired: patients with both
    both = sorted(set(les[les.invasive == 0].patient) & set(les[les.invasive == 1].patient))
    P("\n=== Within-patient paired (patients with AIS/MIA and LUAD; mean over samples per arm) n =", len(both), "===")
    pr = les[les.patient.isin(both)].groupby(["patient", "invasive"])[["frac_fib", "frac_fib_nonepi", "frac_stromal"]].mean().unstack()
    prow = []
    for col in ["frac_fib", "frac_fib_nonepi", "frac_stromal"]:
        d = pr[col][1] - pr[col][0]
        w = stats.wilcoxon(d, alternative="greater") if (d != 0).any() else None
        P(f"[{col}] LUAD - AIS/MIA median diff {d.median():.4f}; LUAD higher in {(d>0).sum()}/{len(d)}; Wilcoxon one-sided p={w.pvalue:.3f}" if w else f"[{col}] no diffs")
        prow.append(dict(outcome=col, n_pairs=len(d), median_diff=d.median(), n_LUAD_higher=int((d > 0).sum()), wilcoxon_p_one_sided=w.pvalue if w else np.nan))
    pd.DataFrame(prow).to_csv(f"{OUT}/gse308103_paired_within_patient.csv", index=False)
    pr.to_csv(f"{OUT}/gse308103_paired_values.csv")

    P("\n=== Ordinal trend AIS<MIA<LUAD (Spearman on grade; all lesion samples) ===")
    for col in ["frac_fib", "frac_fib_nonepi", "frac_stromal"]:
        r, p = stats.spearmanr(les.grade, les[col])
        P(f"[{col}] rho={r:.2f} p={p:.3f} (naive; samples not independent)")
        rows.append(dict(test="spearman_grade", outcome=col, n_AISMIA=int((les.invasive == 0).sum()), n_LUAD=int(les.invasive.sum()), AUC=np.nan, CI_lo=np.nan, CI_hi=np.nan, p_two_sided_naive=p, mixed_beta=r))
    P("\n=== Descriptive: mean fraction by histology (all samples) ===")
    P(ct.groupby("histology")[["frac_fib", "frac_fib_nonepi", "frac_stromal"]].agg(["mean", "median"]).round(4).to_string())
    pd.DataFrame(rows).to_csv(f"{OUT}/gse308103_tests.csv", index=False)
    open(f"{OUT}/summary_gse308103.txt", "w").write("\n".join(L) + "\n")

if __name__ == "__main__":
    main()
