#!/usr/bin/env python3
"""Datasets 7-9 (Addendum D of external_replication_prereg.md): pattern/grade axis in invasive LUAD.
cBioPortal raw JSON in SC (pulled with curl); run with python3 -I. Direction tests are one-sided (positive)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import json, os, re, collections
import numpy as np, pandas as pd
from scipy import stats

SC = "/private/tmp/claude-501/s/438230047978/scratchpad/ext/cbio"
OUT = (_ROOT + "/results/external_replication")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261213)
NB = 2000
GENES = {1277: "COL1A1", 1278: "COL1A2", 1634: "DCN", 4060: "LUM", 5156: "PDGFRA", 2191: "FAP"}
LOG = []
def say(s=""):
    print(s, flush=True); LOG.append(str(s))

def clin(study, kind):
    d = collections.defaultdict(dict)
    for x in json.load(open(f"{SC}/{kind}_{study}.json")):
        d[x["sampleId"] if kind == "cs" else x["patientId"]][x["clinicalAttributeId"]] = x["value"]
    return d

def expr(f, log2=False):
    m = collections.defaultdict(dict)
    for x in json.load(open(f"{SC}/{f}.json")):
        try: v = float(x["value"])
        except (TypeError, ValueError): continue
        m[x["sampleId"]][GENES[x["entrezGeneId"]]] = np.log2(v + 1) if log2 else v
    return pd.DataFrame(m).T

def s1(df):
    z = (df - df.mean()) / df.std(ddof=1)
    return z.mean(axis=1), list(df.columns)

def stage_num(s):
    m = re.match(r"\s*([1-4]|I{1,3}V?|IV)", str(s or ""))
    if not m: return np.nan
    t = m.group(1)
    return float({"I": 1, "II": 2, "III": 3, "IV": 4}.get(t, t if t.isdigit() else np.nan))

PAT_ORD = {"lepidic": 0, "acinar": 1, "papillary": 1, "solid": 2, "micropapillary": 2}
def pat_label(s):
    s = str(s).lower()
    for k in PAT_ORD:
        if re.fullmatch(rf"({k}( predominant| adenocarcinoma \(\d+\))?|{k})", s): return k
    return None

def auc(a, b):  # P(b > a)
    a, b = np.asarray(a, float), np.asarray(b, float)
    return ((b[:, None] > a[None]).sum() + .5 * (b[:, None] == a[None]).sum()) / (len(a) * len(b))

def spearman_ci(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    r, p2 = stats.spearmanr(x, y)
    n = len(x)
    p1 = p2 / 2 if r > 0 else 1 - p2 / 2
    bs = []
    for _ in range(NB):
        i = rng.integers(0, n, n)
        if len(set(x[i])) > 1: bs.append(stats.spearmanr(x[i], y[i])[0])
    return r, *np.percentile(bs, [2.5, 97.5]), p1, p2, n

def ordlogit(df, xcols, label):
    from statsmodels.miscmodels.ordinal_model import OrderedModel
    d = df.dropna(subset=["ord"] + xcols).copy()
    X = d[xcols].astype(float)
    X = (X - X.mean()) / X.std(ddof=1)  # per SD
    try:
        r = OrderedModel(d["ord"].astype(int), X, distr="logit").fit(method="bfgs", disp=False, maxiter=500)
        b, se, p = r.params[xcols[0]], r.bse[xcols[0]], r.pvalues[xcols[0]]
        p1 = p / 2 if b > 0 else 1 - p / 2
        say(f"  ordinal logit [{label}] n={len(d)}: OR per SD S1={np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}-{np.exp(b+1.96*se):.2f}) one-sided p={p1:.4f} two-sided p={p:.4f}")
        return dict(model=label, n=len(d), OR_per_SD=np.exp(b), OR_lo=np.exp(b-1.96*se), OR_hi=np.exp(b+1.96*se), p_one=p1, p_two=p)
    except Exception as e:
        say(f"  ordinal logit [{label}] failed: {e}"); return dict(model=label, error=str(e))

def analyse(name, df, ordcol, ordlabel, groupcol, covars, rows, extra_cols=()):
    """df: index patient; columns score, ord (0/1/2), stage, purity, group label."""
    d = df.dropna(subset=["score", "ord"]).copy()
    say(f"\n=== {name}: {ordlabel} (n={len(d)}) ===")
    say("  counts by group: " + str({k: int(v) for k, v in d[groupcol].value_counts().items()}))
    gm = d.groupby("ord")["score"].agg(["count", "mean", "median"]).round(3)
    say("  S1 by ordinal level:\n" + gm.to_string())
    gl = d.groupby(groupcol)["score"].agg(["count", "mean"]).round(3)
    say("  S1 mean by label:\n" + gl.to_string())
    r, lo, hi, p1, p2, n = spearman_ci(d["ord"], d["score"])
    say(f"  PRIMARY Spearman trend: rho={r:.3f} (boot 95% CI {lo:.3f}-{hi:.3f}) one-sided p={p1:.4f} two-sided p={p2:.4f} n={n}")
    rows.append(dict(dataset=name, test=f"spearman_{ordlabel}", n=n, rho=r, CI_lo=lo, CI_hi=hi, p_one_sided=p1, p_two_sided=p2))
    mono = gm["mean"].is_monotonic_increasing
    say(f"  group-mean monotone increasing: {mono}")
    if ordlabel == "pattern":
        hi_ = d.loc[d["ord"] == 2, "score"].values; lo_ = d.loc[d["ord"] < 2, "score"].values
        if len(hi_) and len(lo_):
            a = auc(lo_, hi_)
            bs = [auc(rng.choice(lo_, len(lo_)), rng.choice(hi_, len(hi_))) for _ in range(NB)]
            pm = stats.mannwhitneyu(hi_, lo_, alternative="greater").pvalue
            say(f"  AUC solid+micropapillary ({len(hi_)}) vs rest ({len(lo_)}): {a:.3f} ({np.percentile(bs,2.5):.3f}-{np.percentile(bs,97.5):.3f}) one-sided p={pm:.4f}")
            rows.append(dict(dataset=name, test="AUC_solidMP_vs_rest", n=len(d), n_hi=len(hi_), n_lo=len(lo_), AUC=a,
                             CI_lo=np.percentile(bs, 2.5), CI_hi=np.percentile(bs, 97.5), p_one_sided=pm))
    for cv, lab in covars:
        o = ordlogit(d, ["score"] + cv, lab)
        o.update(dataset=name, test=f"ordlogit_{ordlabel}"); rows.append(o)
    return r, n

def run():
    rows, extra = [], []
    pool = []
    # ---------------- CAS (Xu 2020) ----------------
    cs = clin("luad_cas_2020", "cs")
    e = expr("ex_cas_rna", log2=True)
    sc, used = s1(e)
    say(f"CAS: mRNA profile luad_cas_2020_rna_seq_mrna (FPKM, log2(x+1)); samples with mRNA {len(e)}; genes available {used} (COL1A2, PDGFRA not in portal data); S1 over available genes")
    allc = collections.Counter(v.get("HISTOLOGICAL_SUBTYPE") for v in cs.values())
    say(f"CAS clinical predominant counts (all 103): {dict(allc)}")
    df = pd.DataFrame({"score": sc})
    df["label"] = [pat_label(cs[i].get("HISTOLOGICAL_SUBTYPE")) for i in df.index]
    say(f"CAS labels among mRNA samples (incl. unlabeled): {dict(collections.Counter(cs[i].get('HISTOLOGICAL_SUBTYPE') for i in df.index))}")
    df["ord"] = df["label"].map(PAT_ORD)
    df["stage"] = [stage_num(cs[i].get("TUMOR_STAGE")) for i in df.index]
    df["purity"] = [pd.to_numeric(cs[i].get("TUMOR_PURITY"), errors="coerce") for i in df.index]
    df["stroma"] = [pd.to_numeric(cs[i].get("STROMA"), errors="coerce") for i in df.index]
    df["grade"] = [{"Well-differentiated": 0, "Moderate": 1, "Poor": 2}.get(cs[i].get("DIFFERENTIATION_DEGREE")) for i in df.index]
    df["gradelab"] = [cs[i].get("DIFFERENTIATION_DEGREE") for i in df.index]
    df.to_csv(f"{OUT}/pattern_axis_cas_scores.csv")
    r, n = analyse("CAS", df, "ord", "pattern", "label", [(["stage"], "adj stage"), (["stage", "purity"], "adj stage+purity(TUMOR_PURITY)")], rows)
    pool.append(("CAS", r, n))
    # validity: STROMA %
    d = df.dropna(subset=["stroma", "score"])
    rr, p2 = stats.spearmanr(d["stroma"], d["score"])
    bs = [stats.spearmanr(d["stroma"].values[i], d["score"].values[i])[0] for i in (rng.integers(0, len(d), len(d)) for _ in range(NB))]
    say(f"\nCAS validity: Spearman S1 vs pathologist STROMA % rho={rr:.3f} (CI {np.percentile(bs,2.5):.3f}-{np.percentile(bs,97.5):.3f}) p={p2:.2g} n={len(d)}")
    rows.append(dict(dataset="CAS", test="validity_S1_vs_STROMApct", n=len(d), rho=rr, CI_lo=np.percentile(bs, 2.5), CI_hi=np.percentile(bs, 97.5), p_two_sided=p2))
    # extra: STROMA % vs pattern trend (descriptive, not preregistered)
    dd = df.dropna(subset=["ord", "stroma"])
    rs, _, _, ps1, ps2, ns = spearman_ci(dd["ord"], dd["stroma"])
    say(f"CAS extra (descriptive): STROMA % vs pattern ordinal rho={rs:.3f} one-sided p={ps1:.4f} n={ns}")
    rows.append(dict(dataset="CAS", test="extra_STROMApct_vs_pattern", n=ns, rho=rs, p_one_sided=ps1, p_two_sided=ps2))
    # extra: grade (descriptive)
    dg = df.dropna(subset=["grade", "score"])
    rg, _, _, pg1, pg2, ng = spearman_ci(dg["grade"], dg["score"])
    say(f"CAS extra (descriptive): S1 vs differentiation degree (well<mod<poor) rho={rg:.3f} one-sided p={pg1:.4f} n={ng}; means {dg.groupby('gradelab')['score'].mean().round(3).to_dict()}")
    rows.append(dict(dataset="CAS", test="extra_grade_spearman", n=ng, rho=rg, p_one_sided=pg1, p_two_sided=pg2))

    # ---------------- CPTAC ----------------
    cs = clin("luad_cptac_2020", "cs"); cp = clin("luad_cptac_2020", "cp")
    e = expr("ex_cptac_rna")  # already log-scale (range ~3-11)
    sc, used = s1(e)
    say(f"\nCPTAC: mRNA profile luad_cptac_2020_mrna (continuous, log-scale, range 3-11 so used as is); samples {len(e)}; genes {used}")
    say(f"CPTAC clinical dominant subtype counts (all 110): {dict(collections.Counter(v.get('DOMINANT_HISTOLOGICAL_SUBTYPE') for v in cs.values()))}")
    df = pd.DataFrame({"score": sc})
    df["label"] = [pat_label(cs[i].get("DOMINANT_HISTOLOGICAL_SUBTYPE")) for i in df.index]
    df["ord"] = df["label"].map(PAT_ORD)
    df["stage"] = [stage_num(cp.get(i, {}).get("STAGE")) for i in df.index]
    df["purity"] = [pd.to_numeric(cs[i].get("TUMOR_PURITY_BYESTIMATE_RNASEQ"), errors="coerce") for i in df.index]
    df["estimate_stromal"] = [pd.to_numeric(cs[i].get("ESTIMATE STROMALSCORE"), errors="coerce") for i in df.index]
    # secondary: protein S1 (COL1A1, DCN, LUM, FAP only)
    pr = expr("ex_cptac_prot")
    pg = ["COL1A1", "DCN", "LUM", "FAP"]
    z = ((pr[pg] - pr[pg].mean()) / pr[pg].std(ddof=1))
    df["prot_score"] = z.mean(axis=1)
    df.to_csv(f"{OUT}/pattern_axis_cptac_scores.csv")
    r, n = analyse("CPTAC", df, "ord", "pattern", "label", [(["stage"], "adj stage"), (["stage", "purity"], "adj stage+purity(ESTIMATE RNA)")], rows)
    pool.append(("CPTAC", r, n))
    d = df.dropna(subset=["estimate_stromal", "score"])
    rr, p2 = stats.spearmanr(d["estimate_stromal"], d["score"])
    bs = [stats.spearmanr(d["estimate_stromal"].values[i], d["score"].values[i])[0] for i in (rng.integers(0, len(d), len(d)) for _ in range(NB))]
    say(f"\nCPTAC validity: Spearman S1 vs ESTIMATE stromal score rho={rr:.3f} (CI {np.percentile(bs,2.5):.3f}-{np.percentile(bs,97.5):.3f}) p={p2:.2g} n={len(d)}")
    rows.append(dict(dataset="CPTAC", test="validity_S1_vs_ESTIMATE_stromal", n=len(d), rho=rr, CI_lo=np.percentile(bs, 2.5), CI_hi=np.percentile(bs, 97.5), p_two_sided=p2))
    d = df.dropna(subset=["prot_score", "score"])
    rp, pp = stats.spearmanr(d["prot_score"], d["score"])
    say(f"CPTAC extra: Spearman RNA S1 vs protein score (COL1A1/DCN/LUM/FAP) rho={rp:.3f} p={pp:.2g} n={len(d)}")
    rows.append(dict(dataset="CPTAC", test="extra_RNA_vs_protein", n=len(d), rho=rp, p_two_sided=pp))
    d = df.dropna(subset=["prot_score", "ord"])
    say(f"\n--- CPTAC secondary readout: PROTEIN score vs pattern (n={len(d)}) ---")
    rpp, lo, hi, p1, p2, n2 = spearman_ci(d["ord"], d["prot_score"])
    say(f"  Spearman protein-score trend rho={rpp:.3f} (CI {lo:.3f}-{hi:.3f}) one-sided p={p1:.4f} n={n2}; means by ord {d.groupby('ord')['prot_score'].mean().round(3).to_dict()}")
    rows.append(dict(dataset="CPTAC", test="secondary_protein_spearman_pattern", n=n2, rho=rpp, CI_lo=lo, CI_hi=hi, p_one_sided=p1, p_two_sided=p2))
    d2 = df.dropna(subset=["estimate_stromal", "ord"])
    re_, _, _, pe1, _, ne = spearman_ci(d2["ord"], d2["estimate_stromal"])
    say(f"CPTAC extra (descriptive): ESTIMATE stromal vs pattern rho={re_:.3f} one-sided p={pe1:.4f} n={ne}")
    rows.append(dict(dataset="CPTAC", test="extra_ESTIMATEstromal_vs_pattern", n=ne, rho=re_, p_one_sided=pe1))

    # ---------------- ONCOSG ----------------
    cs = clin("luad_oncosg_2020", "cs"); cp = clin("luad_oncosg_2020", "cp")
    e = expr("ex_onco_z")
    sc, used = s1(e)  # z-score profile (all-sample); mean of per-gene z
    say(f"\nONCOSG: mRNA profile luad_oncosg_2020_rna_seq_v2_mrna_median_all_sample_Zscores (Z-SCORE ONLY; no continuous profile; rank-based tests); samples with mRNA {len(e)}; genes {used}")
    say(f"ONCOSG clinical WHO2015 counts (all 305; 211 labelled): {dict(collections.Counter(v.get('ADENOCARCINOMA_SUBTYPE_WHO2015') for v in cp.values()))}")
    say(f"ONCOSG grade counts (all): {dict(collections.Counter(v.get('HISTOLOGICAL_GRADE') for v in cp.values()))}")
    df = pd.DataFrame({"score": sc})
    pid = {i: i for i in df.index}  # sampleId == patientId in this study
    df["label"] = [pat_label(cp.get(i, {}).get("ADENOCARCINOMA_SUBTYPE_WHO2015")) for i in df.index]
    df["ord"] = df["label"].map(PAT_ORD)
    df["stage"] = [stage_num(cp.get(i, {}).get("STAGE")) for i in df.index]
    df["purity"] = [pd.to_numeric(cs.get(i, {}).get("PURITY"), errors="coerce") for i in df.index]
    GR = {"Well differentiated": 0, "Moderately differentiated": 1, "Poorly differentiated": 2}
    df["gradelab"] = [cp.get(i, {}).get("HISTOLOGICAL_GRADE") for i in df.index]
    df["grade"] = df["gradelab"].map(GR)
    df.to_csv(f"{OUT}/pattern_axis_oncosg_scores.csv")
    r, n = analyse("ONCOSG", df, "ord", "pattern", "label", [(["stage"], "adj stage"), (["stage", "purity"], "adj stage+purity(PURITY)")], rows)
    pool.append(("ONCOSG", r, n))
    d = df.dropna(subset=["grade", "score"]).rename(columns={"grade": "ord2"})
    d["ord"] = d["ord2"]
    say(f"\nONCOSG GRADE trend (well<moderate<poor; intermediate 'X to Y' excluded)")
    analyse("ONCOSG", d.assign(ord=d["ord2"]), "ord", "grade", "gradelab", [(["stage"], "adj stage"), (["stage", "purity"], "adj stage+purity(PURITY)")], rows)

    # ---------------- pooled random-effects Spearman (Fisher z) ----------------
    zs = np.array([np.arctanh(r) for _, r, _ in pool]); v = np.array([1 / (n - 3) for _, _, n in pool])
    w = 1 / v; fe = (w * zs).sum() / w.sum()
    Q = (w * (zs - fe) ** 2).sum(); k = len(zs)
    tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    ws = 1 / (v + tau2); re_z = (ws * zs).sum() / ws.sum(); se = np.sqrt(1 / ws.sum())
    p1 = 1 - stats.norm.cdf(re_z / se)
    I2 = max(0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0
    say("\n=== POOL: random-effects (DerSimonian-Laird) Spearman, Fisher z; pattern trend CAS+CPTAC+ONCOSG ===")
    for (nm, r, n_), z_ in zip(pool, zs): say(f"  {nm}: rho={r:.3f} n={n_}")
    say(f"  pooled rho={np.tanh(re_z):.3f} (95% CI {np.tanh(re_z-1.96*se):.3f}-{np.tanh(re_z+1.96*se):.3f}) one-sided p={p1:.4f}; Q={Q:.2f} (p={1-stats.chi2.cdf(Q,k-1):.2f}) tau2={tau2:.4f} I2={I2:.0f}%")
    rows.append(dict(dataset="POOL", test="RE_spearman_pattern", n=sum(n for _, _, n in pool), rho=np.tanh(re_z),
                     CI_lo=np.tanh(re_z - 1.96 * se), CI_hi=np.tanh(re_z + 1.96 * se), p_one_sided=p1))
    pd.DataFrame(rows).to_csv(f"{OUT}/pattern_axis_tests.csv", index=False)
    open(f"{OUT}/summary_pattern_axis.txt", "w").write("\n".join(LOG) + "\n")

if __name__ == "__main__":
    run()
