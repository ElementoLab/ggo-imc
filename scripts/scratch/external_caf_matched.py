"""EXPLORATORY (prereg Addendum E): activated-CAF-matched score S_CAF vs pre-registered S1.

S1 = mean over genes of the per-gene z-score (across labelled tumors) of log2(FPKM+1), using the
7 genes of all prior analyses (COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, FAP).
S_CAF = identical construction on ACTA2, TAGLN, FAP, POSTN, THBS2, COL11A1, PDPN, MMP11.
D2 GSE282617: binary IAC vs AIS+MIA (all 60 tumors); ordinal Spearman AIS<MIA<IAC.
D4 GSE166720: binary IAC-spectrum (AC+SOL+MP+PAP) vs AIS+MIA, LPA excluded from binary test;
  z-scored over all 52 labelled tumors; ordinal Spearman AIS<MIA<LPA<invasive over the 52.
Run: python -I scripts/scratch/external_caf_matched.py
"""
import collections
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
SC = Path("/private/tmp/claude-501/s/438230047978/scratchpad/ext")
OUT = ROOT / "results" / "external_replication"
OUT.mkdir(parents=True, exist_ok=True)
S1G = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP"]
CAF = ["ACTA2", "TAGLN", "FAP", "POSTN", "THBS2", "COL11A1", "PDPN", "MMP11"]
NB = 2000
rng = np.random.default_rng(20261213)
log = []


def say(s=""):
    print(s)
    log.append(str(s))


def zmean(expr, genes, tag):
    present = [g for g in genes if g in expr.index]
    missing = [g for g in genes if g not in expr.index]
    say(f"  [{tag}] genes present {len(present)}/{len(genes)}; missing: {missing or 'none'}")
    x = np.log2(expr.loc[present].astype(float) + 1)
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1, ddof=1), axis=0)
    return z.mean(axis=0)


def auc(h, l):
    return (np.sum(h[:, None] > l[None, :]) + 0.5 * np.sum(h[:, None] == l[None, :])) / (len(h) * len(l))


def auc_ci(h, l):
    h, l = np.asarray(h, float), np.asarray(l, float)
    bs = [auc(rng.choice(h, len(h)), rng.choice(l, len(l))) for _ in range(NB)]
    return auc(h, l), np.percentile(bs, 2.5), np.percentile(bs, 97.5)


def histology_by_title(path):
    d = collections.defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_"):
                d[line.split("\t")[0]].append([x.strip('"\n') for x in line.rstrip("\n").split("\t")[1:]])
    titles = d["!Sample_title"][0]
    hist = {t: None for t in titles}
    for c in d["!Sample_characteristics_ch1"]:
        for t, v in zip(titles, c):
            if v.startswith("histology: "):
                hist[t] = v.split(": ", 1)[1].strip()
    return hist


rows, per_gene, score_tabs = [], [], []


def analyse(ds, expr, binary, hi, lo, ordv):
    """expr: genes x samples (all labelled tumors). binary: Series label (NaN = not in binary test).
    ordv: Series ordinal rank for all samples (Spearman)."""
    s1 = zmean(expr, S1G, f"{ds} S1")
    sc = zmean(expr, CAF, f"{ds} S_CAF")
    score_tabs.append(pd.DataFrame({"dataset": ds, "sample": expr.columns, "rank_group": ordv.reindex(expr.columns).values,
                                    "binary_group": binary.reindex(expr.columns).values, "S1": s1.values, "S_CAF": sc.values}))
    for name, score in [("S1", s1), ("S_CAF", sc)]:
        h = score[binary[binary == hi].index].values
        l = score[binary[binary == lo].index].values
        est, cl, ch = auc_ci(h, l)
        p1 = stats.mannwhitneyu(h, l, alternative="greater").pvalue
        p2 = stats.mannwhitneyu(h, l, alternative="two-sided").pvalue
        r, pr = stats.spearmanr(ordv.loc[expr.columns].values, score.loc[expr.columns].values)
        say(f"  {ds} {name}: n_hi={len(h)} n_lo={len(l)} AUC {est:.3f} ({cl:.3f}-{ch:.3f}) "
            f"one-sided p={p1:.4f} two-sided p={p2:.4f}; ordinal Spearman rho={r:.3f} p={pr:.4f}")
        rows.append(dict(dataset=ds, score=name, n_hi=len(h), n_lo=len(l), AUC=est, CI_lo=cl, CI_hi=ch,
                         p_one_sided=p1, p_two_sided=p2, spearman_rho=r, spearman_p=pr))
    for gene in CAF:
        if gene in expr.index:
            v = np.log2(expr.loc[gene].astype(float) + 1)
            est, cl, ch = auc_ci(v[binary[binary == hi].index].values, v[binary[binary == lo].index].values)
            per_gene.append(dict(dataset=ds, gene=gene, AUC=est, CI_lo=cl, CI_hi=ch))
            say(f"  {ds} per-gene {gene} (descriptive): AUC {est:.3f} ({cl:.3f}-{ch:.3f})")
    return s1


# ---------------- D2: GSE282617 ----------------
say("=== D2 GSE282617 (bulk RNA-seq; Zhu 2022) ===")
raw = pd.read_csv(SC / "gse282617" / "p.gz", compression="gzip")
fp = [c for c in raw.columns if c.startswith("FPKM.")]
zd = raw[["gene_name"] + fp].groupby("gene_name").mean(numeric_only=True)
zd.columns = [c.replace("FPKM.", "") for c in zd.columns]
GMAP = {"JRX": "IAC", "WJR": "MIA", "YWA": "AIS", "WYA": "AIS"}  # WYA12 treated as AIS, as in S1 analysis
h2 = pd.Series({c: GMAP[c[:3]] for c in zd.columns if c[:3] in GMAP})
zd = zd[h2.index]
binary2 = h2.map(lambda h: "IAC" if h == "IAC" else "AIS+MIA")
ord2 = h2.map({"AIS": 0, "MIA": 1, "IAC": 2})
say(f"  tumors {len(h2)}: {h2.value_counts().to_dict()}")
s1_d2 = analyse("D2", zd, binary2, "IAC", "AIS+MIA", ord2)

# ---------------- D4: GSE166720 ----------------
say("\n=== D4 GSE166720 (bulk RNA-seq FPKM; Mount Sinai) ===")
hist4 = histology_by_title(SC / "GSE166720" / "series_matrix.txt.gz")
X4 = pd.read_csv(SC / "GSE166720" / "fpkm.gz", sep="\t", index_col=0, compression="gzip").groupby(level=0).mean()
lab4 = pd.Series({t: h for t, h in hist4.items() if h is not None and t in X4.columns})
say(f"  unlabelled (excluded, not inferred): {[t for t, h in hist4.items() if h is None]}")
X4 = X4[lab4.index]
say(f"  labelled tumors: {len(lab4)}: {lab4.value_counts().to_dict()}")
bin4 = lab4.map({"AIS": "AIS+MIA", "MIA": "AIS+MIA", "AC": "IAC-spectrum", "SOL": "IAC-spectrum",
                 "MP": "IAC-spectrum", "PAP": "IAC-spectrum", "LPA": "LPA"}).where(lambda s: s != "LPA")
ord4 = lab4.map({"AIS": 0, "MIA": 1, "LPA": 2, "AC": 3, "SOL": 3, "MP": 3, "PAP": 3})
s1_d4 = analyse("D4", X4, bin4, "IAC-spectrum", "AIS+MIA", ord4)

# ---------------- Consistency check vs saved S1 ----------------
say("\n=== Consistency: recomputed S1 vs saved prior S1 ===")
for ds, s, f in [("D2", s1_d2, "gse282617_scores.csv"), ("D4", s1_d4, "gse166720_scores.csv")]:
    prev = pd.read_csv(OUT / f, index_col=0)["S1"]
    common = prev.index.intersection(s.index)
    say(f"  {ds}: n={len(common)} of prior {len(prev)}; max |diff|={np.max(np.abs(s[common] - prev[common])):.2e}")

# ---------------- Outputs ----------------
pd.concat(score_tabs).to_csv(OUT / "caf_matched_scores.csv", index=False)
pd.DataFrame(per_gene).to_csv(OUT / "caf_matched_per_gene.csv", index=False)
T = pd.DataFrame(rows)

lg = lambda x: np.log(x / (1 - x))
inv = lambda z: 1 / (1 + np.exp(-z))
say("\n=== Pooled D2+D4 (DerSimonian-Laird, logit AUC, SE from CI width) ===")
for score in ["S1", "S_CAF"]:
    t = T[T.score == score]
    y = lg(t.AUC.values)
    se = (lg(t.CI_hi.values) - lg(t.CI_lo.values)) / 3.92
    w = 1 / se**2
    fe = (w * y).sum() / w.sum()
    Q = (w * (y - fe) ** 2).sum()
    tau2 = max(0, (Q - (len(y) - 1)) / (w.sum() - (w**2).sum() / w.sum()))
    wr = 1 / (se**2 + tau2)
    mu = (wr * y).sum() / wr.sum()
    sd = np.sqrt(1 / wr.sum())
    p1 = 1 - stats.norm.cdf(mu / sd)
    say(f"  {score}: AUC {inv(mu):.3f} ({inv(mu-1.96*sd):.3f}-{inv(mu+1.96*sd):.3f}); one-sided p={p1:.4f}; "
        f"Q={Q:.2f}, tau2={tau2:.4f}")
    rows.append(dict(dataset="D2+D4 pooled (RE)", score=score, AUC=inv(mu), CI_lo=inv(mu - 1.96 * sd),
                     CI_hi=inv(mu + 1.96 * sd), p_one_sided=p1))
pd.DataFrame(rows).to_csv(OUT / "caf_matched_tests.csv", index=False)

say("\nEXPLORATORY. Two scores tested (S1 pre-registered; S_CAF Addendum E). S_CAF is not a replication.")
(OUT / "caf_matched_summary.txt").write_text("\n".join(log) + "\n")
