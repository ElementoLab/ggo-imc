"""Supplementary Fig. 8 (cross-panel concordance of fibroblast density as the correlate of invasive histology).
Inputs: results/robustness/crosspanel_scores.csv (IAC, size, radiology) + results/robustness_det/fibroblast_density_scores.csv (scripts/scratch/fibroblast_claim.py)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import sys, numpy as np, pandas as pd, statsmodels.api as sm
from scipy import stats
from statsmodels.nonparametric.smoothers_lowess import lowess
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.lines import Line2D
sys.path.insert(0, (_ROOT + "/scripts"))
import plot_params as pp
R = (_ROOT + "/"); FIG = R + "manuscript/nc-v2/figures/"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42})
d = pd.read_csv(R + "results/robustness/crosspanel_scores.csv", index_col=0); d["pathology"] = d.pathology.astype(str)
f = pd.read_csv(R + "results/robustness_det/fibroblast_density_scores.csv", index_col=0)
zz = lambda v: (v - v.mean()) / v.std()
d["sG"], d["sH"], d["s_comb"] = f.G.reindex(d.index), f.H.reindex(d.index), f.comb.reindex(d.index)
for c in ["sG", "sH", "s_comb"]: d[c + "_z"] = zz(d[c])
d["PS"] = (d.radio == "PS") * 1.0; d["S"] = (d.radio == "S") * 1.0; d.loc[~d.radio.isin(["PNS", "PS", "S"]), ["PS", "S"]] = np.nan
order = ["AIS", "MIA", "IAC"]; C = pp.STAGE_COLORS

PERSON = pd.read_csv(R + "metadata/deidentified_patient_key.csv", index_col=0)["person"]
def logit(df, cols):
    df = df.dropna(subset=cols + ["IAC"]); m = sm.Logit(df.IAC, sm.add_constant(df[cols].astype(float))).fit(disp=0, cov_type="cluster", cov_kwds={"groups": PERSON.reindex(df.index).values}); ci = np.exp(m.conf_int()).iloc[1]
    return np.exp(m.params.iloc[1]), ci[0], ci[1], len(df)
rows = [("IMC panel G", pp.PANEL_COLORS["G"], logit(d, ["sG_z"])), ("IMC panel H", pp.PANEL_COLORS["H"], logit(d, ["sH_z"])),
        ("Combined", "black", logit(d, ["s_comb_z"])), ("Combined\n+ size", "black", logit(d, ["s_comb_z", "size"])), ("Combined\n+ size, radiology", "black", logit(d, ["s_comb_z", "size", "PS", "S"])),
        ("Combined,\nPNS nodules only", "black", logit(d[d.radio == "PNS"], ["s_comb_z"]))]
rho, p = stats.spearmanr(d.sG, d.sH); rh, ph = stats.spearmanr(d.pathology.map({"AIS": 0, "MIA": 1, "IAC": 2}), d.s_comb)

fig = plt.figure(figsize=(13.2, 4.4)); gs = gridspec.GridSpec(1, 3, width_ratios=[1, 0.85, 1.5], wspace=0.5, figure=fig)
# a
ax = fig.add_subplot(gs[0])
for k in order:
    m = d.pathology == k; ax.scatter(d.sG[m], d.sH[m], s=22, c=C[k], edgecolor="#555", lw=0.4, alpha=0.95, zorder=2)
lw_ = lowess(d.sH, d.sG, frac=0.7); ax.plot(lw_[:, 0], lw_[:, 1], color="black", lw=1.5, zorder=3)
ax.set(xlabel="Fibroblast density, panel G (z)", ylabel="Fibroblast density, panel H (z)"); ax.set_ylim(d.sH.min() - .3, d.sH.max() + .3)
ax.set_title("a   Cross-panel correlation", loc="left"); ax.spines[["top", "right"]].set_visible(False)
ax.text(0.97, 0.03, f"Spearman \u03c1 = {rho:.2f}, p {'< 0.001' if p < 1e-3 else '= %.3f' % p}\nn = {len(d)} lesions; line: LOWESS", transform=ax.transAxes, va="bottom", ha="right", fontsize=7.6, bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.5))
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc=C[k], mec="#555", label=f"{k} (n = {(d.pathology == k).sum()})") for k in order], loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False, fontsize=7.5, handletextpad=0.2, columnspacing=0.9)
# b
ax = fig.add_subplot(gs[1]); data = [d.s_comb[d.pathology == k].values for k in order]
bp = ax.boxplot(data, positions=range(3), widths=0.55, showfliers=False, patch_artist=True, medianprops=dict(color="k", lw=1.6), whiskerprops=dict(lw=0.8), capprops=dict(lw=0.8))
for b, k in zip(bp["boxes"], order): b.set(facecolor=C[k], edgecolor="#444", lw=0.8)
rng = np.random.default_rng(0)
for i, (k, v) in enumerate(zip(order, data)): ax.scatter(rng.normal(i, 0.07, len(v)), v, s=9, c="#333", alpha=0.45, zorder=3)
ax.set_xticks(range(3)); ax.set_xticklabels([f"{k}\nn = {len(v)}" for k, v in zip(order, data)])
ax.set(ylabel="Fibroblast density, both panels (z)"); ax.set_title("b   Fibroblast density by histology", loc="left"); ax.spines[["top", "right"]].set_visible(False)
ax.text(0.5, -0.2, f"Spearman \u03c1 with histologic grade = {rh:.2f}, p {'< 0.001' if ph < 1e-3 else '= %.3f' % ph}\n(medians: AIS {np.median(data[0]):.2f}, MIA {np.median(data[1]):.2f}, IAC {np.median(data[2]):.2f})", transform=ax.transAxes, ha="center", va="top", fontsize=7.2)
# c
ax = fig.add_subplot(gs[2]); y = np.arange(len(rows))[::-1]
for yi, (lab, col, (o, lo, hi, n)) in zip(y, rows):
    incl = lo <= 1
    ax.errorbar(o, yi, xerr=[[o - lo], [hi - o]], fmt="o", color=col, mfc=("white" if incl else col), capsize=2.5, ms=6, lw=1.4)
    ax.text(1.05, yi, f"{o:.2f} ({lo:.2f}–{hi:.2f}){chr(0x2020) if incl else ''}", transform=ax.get_yaxis_transform(), va="center", fontsize=7.6)
    ax.text(1.42, yi, f"{n}", transform=ax.get_yaxis_transform(), va="center", ha="center", fontsize=7.6)
ax.text(1.05, 1.0, "OR (95% CI)", transform=ax.transAxes, fontsize=7.6, fontweight="bold", va="bottom"); ax.text(1.42, 1.0, "n", transform=ax.transAxes, fontsize=7.6, fontweight="bold", va="bottom", ha="center")
ax.axvline(1, ls="--", color="gray", lw=1); ax.set_xscale("log"); ax.set_xticks([1, 2, 4, 8]); ax.set_xticklabels(["1", "2", "4", "8"]); ax.set_xlim(0.8, 9); ax.minorticks_off()
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=8); ax.set_ylabel("Model"); ax.set_xlabel("Odds ratio for IAC per s.d. of fibroblast density")
ax.set_title("c   Association with IAC (patient-clustered CI)", loc="left"); ax.spines[["top", "right"]].set_visible(False)
fig.savefig(FIG + "supp_fig8_crosspanel.png", dpi=250, bbox_inches="tight"); fig.savefig(FIG + "supp_fig8_crosspanel.pdf", bbox_inches="tight")
from PIL import Image; im = Image.open(FIG + "supp_fig8_crosspanel.png"); print("size", im.size, "aspect h/w", round(im.size[1] / im.size[0], 4))
print({r[0].replace("\n", " "): tuple(round(float(x), 2) for x in r[2]) for r in rows}, "rho", round(rho, 2), p, "grade rho", round(rh, 3), round(ph, 3))
