"""External replication of fibroblast score vs invasiveness (see
manuscript/nc-v2/repro/external_replication_prereg.md).

Run: python -I scripts/scratch/external_fibroblast_replication.py <altorki_fpkm.gz> <gse282617_processed.gz> <geo_altorki_soft.gz>

Labels: GSE282617 group->histology from the GEO series text (FLA=LUSC, JRX=IAC,
WJR=MIA, YWA=AIS, ZCF=normal). Altorki CT class (pNS vs solid) from GEO sample
characteristics. Altorki per-sample histology (AIS/MIA/IAC) is NOT in GEO and was
not obtainable from an allowed source, so the Altorki primary test is not run.
"""
import gzip
import io
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.miscmodels.ordinal_model import OrderedModel

ALT, ZHU, SOFT = sys.argv[1:4]
OUT = Path("results/external_replication")
OUT.mkdir(parents=True, exist_ok=True)
FIB = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP"]
EPI = ["EPCAM", "NKX2-1", "NAPSA", "KRT7", "KRT18"]
NB = 2000
rng = np.random.default_rng(20261213)
log = []


def say(s=""):
    print(s)
    log.append(s)


def zmean(expr, genes):
    """mean over genes of per-gene z-score (across samples) of log2(x+1)."""
    miss = [g for g in genes if g not in expr.index]
    if miss:
        say(f"  missing genes: {miss}")
    x = np.log2(expr.loc[[g for g in genes if g in expr.index]] + 1)
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1, ddof=1), axis=0)
    return z.mean(axis=0), z


def auc_boot(hi, lo):
    """AUC = P(hi > lo) (+0.5 ties), stratified bootstrap percentile CI."""
    def auc(a, b):
        return (np.sum(a[:, None] > b[None, :]) + 0.5 * np.sum(a[:, None] == b[None, :])) / (len(a) * len(b))
    est = auc(hi, lo)
    bs = [auc(rng.choice(hi, len(hi)), rng.choice(lo, len(lo))) for _ in range(NB)]
    return est, np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def two_group(name, score, grp, hi_lab, lo_lab, rows):
    hi = score[grp == hi_lab].values
    lo = score[grp == lo_lab].values
    w2 = stats.mannwhitneyu(hi, lo, alternative="two-sided")
    w1 = stats.mannwhitneyu(hi, lo, alternative="greater")
    a, l, h = auc_boot(hi, lo)
    say(f"{name}: n_hi={len(hi)} n_lo={len(lo)} AUC={a:.3f} [{l:.3f},{h:.3f}] "
        f"two-sided p={w2.pvalue:.4f} one-sided(hi>lo) p={w1.pvalue:.4f}")
    rows.append(dict(test=name, n_hi=len(hi), n_lo=len(lo), auc=a, ci_lo=l, ci_hi=h,
                     p_two_sided=w2.pvalue, p_one_sided=w1.pvalue))


def logit_adj(name, score, purity, y, rows):
    """logistic y ~ S1 (per SD) [+ purity], OR per SD."""
    for cov in (False, True):
        X = pd.DataFrame({"S1": (score - score.mean()) / score.std(ddof=1)})
        if cov:
            X["purity"] = (purity - purity.mean()) / purity.std(ddof=1)
        try:
            m = sm.Logit(y, sm.add_constant(X)).fit(disp=0)
            b, ci, p = m.params["S1"], m.conf_int().loc["S1"], m.pvalues["S1"]
            say(f"{name} logistic{' +purity' if cov else ''}: OR/SD={np.exp(b):.2f} "
                f"[{np.exp(ci[0]):.2f},{np.exp(ci[1]):.2f}] p={p:.4f}")
            rows.append(dict(test=f"{name} logistic{' +purity' if cov else ''}", or_per_sd=np.exp(b),
                             ci_lo=np.exp(ci[0]), ci_hi=np.exp(ci[1]), p_two_sided=p))
        except Exception as e:  # noqa: BLE001
            say(f"{name} logistic failed: {e}")


def ordinal(name, score, purity, ordv, rows):
    for cov in (False, True):
        X = pd.DataFrame({"S1": (score - score.mean()) / score.std(ddof=1)})
        if cov:
            X["purity"] = (purity - purity.mean()) / purity.std(ddof=1)
        m = OrderedModel(ordv.astype(int), X, distr="logit").fit(method="bfgs", disp=0, maxiter=500)
        b, ci, p = m.params["S1"], m.conf_int().loc["S1"], m.pvalues["S1"]
        say(f"{name} ordinal logit{' +purity' if cov else ''}: OR/SD={np.exp(b):.2f} "
            f"[{np.exp(ci[0]):.2f},{np.exp(ci[1]):.2f}] p={p:.4f}")
        rows.append(dict(test=f"{name} ordinal{' +purity' if cov else ''}", or_per_sd=np.exp(b),
                         ci_lo=np.exp(ci[0]), ci_hi=np.exp(ci[1]), p_two_sided=p))


def read_expr(path, sep, genecol, drop=()):
    df = pd.read_csv(path, sep=sep, compression="gzip")
    df = df.drop(columns=list(drop))
    df = df.groupby(genecol).mean(numeric_only=True)  # duplicate symbols -> mean
    return df


# ---------------- Dataset 1: GSE193725 (Altorki) ----------------
say("=== Dataset 1: GSE193725 (Altorki 2022, Weill Cornell lineage; overlap caveat) ===")
cls = {}
with gzip.open(SOFT, "rt") as fh:
    t = None
    for line in fh:
        if line.startswith("!Sample_title"):
            t = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_characteristics_ch1") and t:
            v = line.split(":", 1)[1].strip()
            cls[t] = {"Pure non-solid CT density Tumor": "pNS", "Solid CT density Tumor": "solid",
                      "Tumor adjacent normal lung": "normal"}[v]
            t = None
alt = read_expr(ALT, "\t", "Gene")
lab = {}
for c in alt.columns:
    key = re.sub(r"\.\d$", "", c) if c.startswith("GGO_95") else c
    lab[c] = cls.get(key)
unm = [c for c, v in lab.items() if v is None]
say(f"GEO CT class matched for {len(alt.columns)-len(unm)}/{len(alt.columns)} matrix columns; unmatched: {unm}")
say(f"GEO lists {sum(v=='pNS' for v in cls.values())} pNS / {sum(v=='solid' for v in cls.values())} solid / "
    f"{sum(v=='normal' for v in cls.values())} normal samples (GGO_95 appears twice in matrix as .1/.2)")
alab = pd.Series(lab)
tum = alab[alab.isin(["pNS", "solid"])].index
at = alt[tum]
s1a, _ = zmean(at, FIB)
pura, _ = zmean(at, EPI)
g = alab[tum]
say(f"n per CT class (tumors in matrix): {g.value_counts().to_dict()}")
say("Primary (within pNS: IAC vs AIS+MIA): NOT RUN - per-sample histology not available from GEO "
    "and supplement not retrievable (Europe PMC supplement 403/bot check). Labels not inferred.")
rows_a = []
two_group("Altorki secondary: solid vs pNS on S1", s1a, g, "solid", "pNS", rows_a)
two_group("Altorki secondary: solid vs pNS on epithelial purity (descriptive)", pura, g, "solid", "pNS", rows_a)
logit_adj("Altorki solid vs pNS", s1a, pura, (g == "solid").astype(int), rows_a)
for gene in FIB:
    if gene in at.index:
        two_group(f"Altorki descriptive: solid vs pNS {gene}", np.log2(at.loc[gene] + 1), g, "solid", "pNS", rows_a)
pd.DataFrame({"sample": tum, "ct_class": g.values, "S1": s1a.values, "purity": pura.values}) \
    .to_csv(OUT / "altorki_scores.csv", index=False)
pd.DataFrame(rows_a).to_csv(OUT / "altorki_tests.csv", index=False)

# ---------------- Dataset 2: GSE282617 ----------------
say("\n=== Dataset 2: GSE282617 (Zhu 2022 Exp Mol Med; bulk RNA-seq) ===")
raw = pd.read_csv(ZHU, compression="gzip")
fp = [c for c in raw.columns if c.startswith("FPKM.")]
ct = [c for c in raw.columns if c.startswith("count.")]
say(f"FPKM columns: {len(fp)}; count columns: {len(ct)} (same samples; counts are raw read counts of the same libraries)")
zd = raw[["gene_name"] + fp].groupby("gene_name").mean(numeric_only=True)
zd.columns = [c.replace("FPKM.", "") for c in zd.columns]
GMAP = {"JRX": "IAC", "WJR": "MIA", "YWA": "AIS", "WYA": "AIS", "FLA": "LUSC", "ZCF": "normal"}
zlab = pd.Series({c: GMAP[c[:3]] for c in zd.columns})
say("Group->histology from GEO series overall_design (JRX=IAC, WJR=MIA, YWA=AIS, FLA=LUSC, ZCF=normal). "
    "Column 'WYA12' treated as typo for YWA12 (AIS); sensitivity run excluding it.")
say(f"n per group (all): {zlab.value_counts().to_dict()}")
rows_z = []


def run_z(excl=()):
    tag = f" [excl {','.join(excl)}]" if excl else ""
    keep = [c for c in zlab[zlab.isin(["AIS", "MIA", "IAC"])].index if c not in excl]
    d = zd[keep]
    s1, _ = zmean(d, FIB)
    pu, _ = zmean(d, EPI)
    h = zlab[keep]
    say(f"-- tumors only{tag}: {h.value_counts().to_dict()}")
    inv = pd.Series(np.where(h == "IAC", "IAC", "AISMIA"), index=keep)
    r = []
    two_group(f"GSE282617 IAC vs AIS+MIA on S1{tag}", s1, inv, "IAC", "AISMIA", r)
    logit_adj(f"GSE282617 IAC vs AIS+MIA{tag}", s1, pu, (inv == "IAC").astype(int), r)
    ordinal(f"GSE282617 AIS<MIA<IAC{tag}", s1, pu, h.map({"AIS": 0, "MIA": 1, "IAC": 2}), r)
    rho, p = stats.spearmanr(h.map({"AIS": 0, "MIA": 1, "IAC": 2}), s1)
    say(f"GSE282617 Spearman trend{tag}: rho={rho:.3f} p={p:.4f}")
    r.append(dict(test=f"GSE282617 Spearman trend{tag}", rho=rho, p_two_sided=p))
    two_group(f"GSE282617 MIA vs AIS on S1 (descriptive){tag}", s1, h, "MIA", "AIS", r)
    two_group(f"GSE282617 IAC vs MIA on S1 (descriptive){tag}", s1, h, "IAC", "MIA", r)
    if not excl:
        for gene in FIB:
            if gene in d.index:
                two_group(f"GSE282617 descriptive: IAC vs AIS+MIA {gene}", np.log2(d.loc[gene] + 1), inv, "IAC", "AISMIA", r)
        pd.DataFrame({"sample": keep, "histology": h.values, "S1": s1.values, "purity": pu.values}) \
            .to_csv(OUT / "gse282617_scores.csv", index=False)
    rows_z.extend(r)


run_z()
run_z(excl=("WYA12",))
pd.DataFrame(rows_z).to_csv(OUT / "gse282617_tests.csv", index=False)

say("\nNot run: S2 MCP-counter, S3 EPIC, ESTIMATE (R packages MCPcounter/EPIC/estimate not installed; "
    "no pip distribution). Dataset 3 (GSE308103) not attempted. Patient-level clustering for GSE282617 not possible "
    "(no patient IDs in GEO).")
(OUT / "summary.txt").write_text("\n".join(log) + "\n")
