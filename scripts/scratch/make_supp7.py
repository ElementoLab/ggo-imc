"""Supplementary Fig. 7 (robustness of the fibrotic patient subgroup). Reads saved statistics from
results/robustness_det/ (deterministic k-means Group 4 labels); no statistics are recomputed here.
Run scripts/scratch/group4_robustness.py with GROUP_FILE=patient_celltype_broad_density_group_det.h5ad RUN_TAG=_det to regenerate inputs."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import gridspec
sys.path.insert(0, (_ROOT + "/scripts"))
import plot_params as pp
R = (_ROOT + "/"); D = R + "results/robustness_det/"; FIG = R + "manuscript/nc-v2/figures/"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42})
sil = pd.read_csv(D + "silhouette_by_k.csv", index_col=0)["silhouette"]
boot = pd.read_csv(D + "bootstrap_fibrotic_cluster.csv"); nvalid = len(boot); NB = 500
adj = pd.read_csv(D + "group4_adjusted_logit.csv", index_col=0); g4 = adj.loc[adj.index == "G4"].reset_index(drop=True)
med = boot.OR.median(); lo, hi = np.percentile(boot.OR, [2.5, 97.5]); pgt1 = (boot.OR > 1).mean()
c4 = pp.GROUP_COLORS["Group4"]

fig = plt.figure(figsize=(13.2, 4.3)); gs = gridspec.GridSpec(1, 3, width_ratios=[1, 1.05, 1.55], wspace=0.55, figure=fig)
# a: silhouette
ax = fig.add_subplot(gs[0]); ax.plot(sil.index, sil.values, "o-", color="#444", lw=1.4, ms=5)
ax.axvline(4, ls="--", color=c4, lw=1.2); ax.text(4.08, 0.172, "k = 4\n(used for groups)", color=c4, fontsize=8, va="top")
ax.set(xlabel="Number of clusters, k", ylabel="Mean silhouette width", ylim=(0, 0.2), xticks=range(2, 9), title="a   Cluster structure is weak", )
ax.text(0.0, -0.27, "Ward linkage on z-scored lesion densities (sensitivity analysis);\nthe groups themselves were defined by k-means.\nWidths < 0.25 indicate weak cluster structure.", transform=ax.transAxes, fontsize=6.8, color="#444", va="top")
ax.spines[["top", "right"]].set_visible(False)
# b: bootstrap OR
ax = fig.add_subplot(gs[1]); x = np.log2(boot.OR.values)
ax.hist(x, bins=30, color="#9aa5ab", edgecolor="white")
ax.axvline(0, ls="--", color="gray", lw=1, ymax=0.72); ax.axvline(np.log2(med), color=c4, lw=1.6, ymax=0.72)
for v in (lo, hi): ax.axvline(np.log2(v), color=c4, lw=1.1, ls=":", ymax=0.72)
tk = [0.25, 0.5, 1, 2, 4, 8, 16, 32]; ax.set_xticks(np.log2(tk)); ax.set_xticklabels([str(t) for t in tk]); ax.set_xlim(np.log2(0.2), np.log2(40)); ax.set_ylim(0, 80)
ax.set(xlabel="Odds ratio for IAC in the fibrotic cluster (log scale)", ylabel="Count of bootstrap resamples", title="b   Patient bootstrap, Ward fibrotic cluster")
ax.text(0.5, 0.995, f"valid resamples: {nvalid} of {NB}\nmedian OR {med:.1f} (solid)\n95% interval {lo:.1f}–{hi:.1f} (dotted)\nOR > 1 in {100*pgt1:.0f}% of resamples", transform=ax.transAxes, ha="center", va="top", fontsize=7.2)
ax.spines[["top", "right"]].set_visible(False)
# c: forest
labels = ["Unadjusted", "+ tumor size", "+ size, age, sex,\nsmoking", "+ radiology", "+ radiology, size,\nage, sex, smoking"]
ax = fig.add_subplot(gs[2]); y = np.arange(len(g4))[::-1]
for yi, r in zip(y, g4.itertuples()):
    incl = r.lo <= 1
    ax.errorbar(r.OR, yi, xerr=[[r.OR - r.lo], [r.hi - r.OR]], fmt="o", color=c4, mfc=("white" if incl else c4), capsize=2.5, ms=6, lw=1.4)
    ax.text(1.06, yi, f"{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f}){chr(0x2020) if incl else ''}", transform=ax.get_yaxis_transform(), va="center", fontsize=7.6)
    ax.text(1.50, yi, f"{int(r.n)}", transform=ax.get_yaxis_transform(), va="center", ha="center", fontsize=7.6)
ax.text(1.06, 1.0, "OR (95% CI)", transform=ax.transAxes, fontsize=7.6, fontweight="bold", va="bottom"); ax.text(1.50, 1.0, "n", transform=ax.transAxes, fontsize=7.6, fontweight="bold", va="bottom", ha="center")
ax.axvline(1, ls="--", color="gray", lw=1); ax.set_xscale("log"); ax.set_xticks([1, 2, 5, 10]); ax.set_xticklabels(["1", "2", "5", "10"]); ax.set_xlim(0.8, 14)
ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8); ax.set_ylabel("Adjustment set"); ax.set_xlabel("Odds ratio for IAC, Group 4 vs other lesions")
ax.set_title("c   Group 4, patient-clustered CI", loc="left"); ax.spines[["top", "right"]].set_visible(False)
fig.savefig(FIG + "supp_fig7_robustness.png", dpi=250, bbox_inches="tight"); fig.savefig(FIG + "supp_fig7_robustness.pdf", bbox_inches="tight")
from PIL import Image; im = Image.open(FIG + "supp_fig7_robustness.png"); print("size", im.size, "aspect h/w", round(im.size[1] / im.size[0], 4), "valid", nvalid, med, lo, hi, pgt1)
