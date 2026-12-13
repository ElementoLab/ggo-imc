"""Remake Fig 2 / Fig 3 / Fig 4c with patient-aware statistics (NC/NPO revision). WIP in scripts/scratch.

Original plotting code (scripts/t_cell_analysis.py, myeloid_analysis.py, epithelial_characterization.py, ue_analysis.py)
depends on `imc_analysis`, which is not installable here, so densities are recomputed from archived ROI-level tables and
cell-level AnnData (results/*.h5ad). Statistics: linear mixed model on log1p(density) ~ stage + (1|patient), pairwise Wald
contrasts, Benjamini-Hochberg across ALL pairwise contrasts within a figure (family stated in legends).
Raster-only panels (UMAPs, schematics, IMC images, heatmap, KDE) are cropped from the original figure images.
Outputs: manuscript/nc-v2/figures/fig2_v2.{png,pdf}, fig3_v2.*, fig4c_v2.*, results/robustness/fig2_3_4c_lmm.csv
"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import os, re, warnings, sys, textwrap
import numpy as np, pandas as pd, anndata as ad
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from PIL import Image
warnings.filterwarnings("ignore")
R = (_ROOT + "/"); FIG = R + "manuscript/nc-v2/figures/"; MEDIA = R + "manuscript/nc-v2/_media/02_ggo_figures_main/media/"
OUT = R + "results/robustness/"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42})
ORDER = ["N", "AIS", "MIA", "IAC"]; RANK = {s: i for i, s in enumerate(ORDER)}
sys.path.insert(0, R + "scripts"); sys.path.insert(0, R + "scripts/scratch"); from plot_params import STAGE_COLORS, TCELL_COLORS, EPI_PHENOTYPE_COLORS
from pdf_overlay import overlay   # shared palette (scripts/plot_params.py)
COL = STAGE_COLORS
PAIRS = [("N", "AIS"), ("AIS", "MIA"), ("MIA", "IAC"), ("AIS", "IAC")]
CYTOKINE = ['IFNg', 'IL1alpha', 'IL1beta', 'IL1R1', 'IL12p40', 'IL17A', 'IL23p19', 'IL23R']

# ------------------------------------------------------------------ ROI tables + patient map
def roi_table(pnl):
    a = ad.read_h5ad(R + f"results/panel_{pnl}.roi.celltype.h5ad")
    X = a.X.toarray() if hasattr(a.X, "toarray") else a.X
    d = pd.DataFrame(X, index=a.obs_names, columns=a.var_names); d["stage"] = a.obs.pathology.astype(str).values; d["area"] = a.obs.ROI_area.values
    return d
m = []
for pnl in ("panel_g", "panel_h"):
    o = ad.read_h5ad(R + f"results/{pnl}.celltyped.h5ad", backed="r").obs[["roi", "description"]].drop_duplicates(); m.append(o)
m = pd.concat(m).drop_duplicates("roi").set_index("roi")["description"].astype(str)
PAT = m.str.extract(r"^(GGO\d+)")[0]
G, H = roi_table("g"), roi_table("h")
PERSON = pd.read_csv(R + "metadata/deidentified_patient_key.csv", index_col=0)["person"].to_dict()   # lesion ID -> person (make_person_map.py)
for D in (G, H): D["patient"] = PAT.reindex(D.index).map(lambda i: f"P{PERSON[i]}" if i in PERSON else i).values
G["T reg"] = G["T reg"]; print("ROIs: G", len(G), "H", len(H), "| missing patient:", G.patient.isna().sum(), H.patient.isna().sum())

def pos_density(path, mask_fn, pos_fn, roi_ref):
    a = ad.read_h5ad(path); mk = mask_fn(a); sub = a[mk]; pos = pos_fn(sub)
    cnt = pd.Series(pos.astype(int), index=sub.obs["roi"].astype(str).values).groupby(level=0).sum()
    return (cnt.reindex(roi_ref.index).fillna(0) / roi_ref["area"]).values
def marker(a, genes): return np.asarray(a[:, genes].X.todense() if hasattr(a.X, "todense") else a[:, genes].X)

series = {}   # key -> (DataFrame with density, stage, patient)
def add(key, D, values): series[key] = pd.DataFrame({"v": values, "stage": D.stage.values, "patient": D.patient.values, "area": D.area.values}, index=D.index).dropna(subset=["patient"])
# Fig 2 (G): lymphocytes
Gb = ad.read_h5ad(R + "results/panel_g.roi.celltype_broad.h5ad"); Gb = pd.DataFrame(Gb.X.toarray() if hasattr(Gb.X, "toarray") else Gb.X, index=Gb.obs_names, columns=Gb.var_names)
for k, c in (("B", "B"), ("CD8 T", "CD8 T"), ("CD4 T", "CD4 T"), ("Treg", "T reg")): add("f2_" + k, G, Gb.reindex(G.index)[c].values)
# functional states from cell-level data
def gz(a):
    sub = a; return marker(sub, ["GranzymeB"]).ravel() > 0
add("f2_GZMB+ CD8 T", G, pos_density(R + "results/g_lymphocytes.h5ad", lambda a: (a.obs.celltype.astype(str) == "CD8 T").values, lambda s: marker(s, ["GranzymeB"]).ravel() > 0, G))
add("f2_CTLA4+ Treg", G, pos_density(R + "results/g_lymphocytes.h5ad", lambda a: (a.obs.celltype.astype(str) == "T reg").values, lambda s: marker(s, ["CTLA4"]).ravel() > 0, G))
add("f2_Cytokine+ T", H, pos_density(R + "results/h_lymphocytes.h5ad", lambda a: np.ones(a.n_obs, bool), lambda s: marker(s, CYTOKINE).mean(axis=1) > 0, H))
# innate (H)
for k, c in (("Mast", ["Mast"]), ("PMN-MDSC", ["PMN-MDSC"]), ("Monocyte", ["Mono."]), ("Macrophage", ["Mac. (CD68+, CD163-)", "Mac. (CD163+)"])):
    add("f2_" + k, H, H[c].sum(axis=1).values)
# M2 / non-M2 macrophages (H)
hm = R + "results/h_myeloid.h5ad"
add("f2_non-M2-like Mac", H, pos_density(hm, lambda a: (a.obs.celltype_broad.astype(str) == "Macrophage").values, lambda s: marker(s, ["CD163"]).ravel() <= 0, H))
add("f2_M2-like Mac", H, pos_density(hm, lambda a: (a.obs.celltype_broad.astype(str) == "Macrophage").values, lambda s: marker(s, ["CD163"]).ravel() > 0, H))
# Fig 3
add("f3_CD31+ cells", G, Gb.reindex(G.index)["Endothelial"].values)
add("f3_aSMA+ cells", G, G["Fib. (aSMA+)"].values)
add("f3_Vimentin+ cells", G, G["Mesen.-like (Vim+)"].values)
add("f3_RAGE+ epithelial-like", H, H["Epi. (RAGE+)"].values)
add("f3_PanCK+ tumor-like", H, H[["Epi.-like (PanCK+)", "Epi.-like (PanCK++)", "Epi.-like (PanCK++, SFTPC+)", "Epi.-like (PanCK+, RAGE+, SFTPC+)"]].sum(axis=1).values)
add("f3_PanCK+Ki67+ tumor-like", G, G["Epi. Prol. (PanCK+, Ki67+)"].values)
# Fig 4c: UTAG niche area per ROI (panel G)
u = ad.read_h5ad(R + "results/panel_g.utag.labeled.h5ad", backed="r").obs[["roi", "uE_broad", "area"]]
u["roi"] = u["roi"].astype(str); u["uE_broad"] = u["uE_broad"].astype(str)
ar = u.groupby(["roi", "uE_broad"])["area"].sum().unstack().fillna(0) / 1e6
for nm, key in (("Epithelial/Tumor Microenvironment", "Epithelial/tumor"), ("Tumor/Stroma interface", "Tumor/stroma interface"), ("Tertiary Lymphoid Structure", "Tertiary lymphoid structure")):
    add("f4_" + key, G, ar.reindex(G.index)[nm].fillna(0).values * 100)   # 1e-2 mm^2 units for log1p
for k, v in series.items(): print(f"{k:34s} n_ROI={len(v)}", {s: round(v.v[v.stage == s].median(), 1) for s in ORDER})

# ------------------------------------------------------------------ patient-aware statistics
def lmm(d):
    d = d.copy(); d["y"] = np.log1p(d.v); d["rank"] = d.stage.map(RANK); res = {}
    mm = smf.mixedlm("y ~ C(stage, Treatment('N'))", d, groups=d["patient"]).fit(reml=True, method="lbfgs")
    names = list(mm.fe_params.index); cov = mm.cov_params().loc[names, names]; idx = {s: names.index(f"C(stage, Treatment('N'))[T.{s}]") for s in ORDER[1:]}
    for a_, b_ in PAIRS:
        L = np.zeros(len(names))
        if b_ != "N": L[idx[b_]] += 1
        if a_ != "N": L[idx[a_]] -= 1
        est = float(L @ mm.fe_params.values); se = float(np.sqrt(L @ cov.values @ L)); res[f"{a_}-{b_}"] = (2 * stats.norm.sf(abs(est / se)), est / np.log(2))
    dt = d[d.stage != "N"]; tt = smf.mixedlm("y ~ rank", dt, groups=dt["patient"]).fit(reml=True, method="lbfgs")
    res["trend"] = (tt.pvalues["rank"], tt.params["rank"] / np.log(2)); return res
rows = []
for k, d in series.items():
    try: r = lmm(d)
    except Exception as e: print("LMM fail", k, e); continue
    for c, (p, eff) in r.items(): rows.append(dict(series=k, fig=k[:2], contrast=c, p=p, log2fc=eff))
S = pd.DataFrame(rows)
S["q"] = np.nan
for fig in S.fig.unique():       # BH family = all pairwise contrasts + tumor trends within a figure
    mk = S.fig == fig; S.loc[mk, "q"] = multipletests(S.loc[mk, "p"], method="fdr_bh")[1]
S.to_csv(OUT + "fig2_3_4c_lmm.csv", index=False)
Q = {(r.series, r.contrast): r.q for r in S.itertuples()}
NPAT = {k: {s: d[d.stage == s].patient.nunique() for s in ORDER} for k, d in series.items()}
NROI = {k: {s: int((d.stage == s).sum()) for s in ORDER} for k, d in series.items()}
def stars(q): return "****" if q < 1e-4 else "***" if q < 1e-3 else "**" if q < 1e-2 else "*" if q < .05 else "ns"

# ------------------------------------------------------------------ plotting helpers
from PIL import ImageDraw
def fx(t): return t.replace("⁺", "$^{+}$").replace("⁻", "$^{-}$")
def qf(q):
    if q >= .01: return f"{q:.2f}"
    m_, e_ = f"{q:.1e}".split("e"); return f"{m_}×10$^{{{int(e_)}}}$"
FOOT = ("Boxes: median and IQR; whiskers 1.5×IQR; points: individual ROIs. Brackets: pairwise contrasts from a linear mixed model "
        "(patient random intercept, log(1+density)); four prespecified contrasts were tested (N–AIS, AIS–MIA, MIA–IAC, AIS–IAC; N–MIA and N–IAC were not), "
        "and only BH q<0.05 are bracketed. n = ROIs per stage.")
def box(ax, key, title, ylabel=None, nbr=None, top_pct=99.5, headroom=1.0):
    d = series[key]; rng = np.random.default_rng(0)
    for i, s in enumerate(ORDER):
        v = d.v[d.stage == s].values
        ax.boxplot([v], positions=[i], widths=.55, showfliers=False, patch_artist=True, boxprops=dict(facecolor=COL[s], alpha=.55, lw=.5, edgecolor="#444"),
                   medianprops=dict(color="k", lw=1), whiskerprops=dict(lw=.5, color="#444"), capprops=dict(lw=.5, color="#444"))
        ax.scatter(rng.normal(i, .09, len(v)), v, s=1.4, c="#333", alpha=.35, lw=0, zorder=3)
    ax.set_ylim(0, np.nanpercentile(d.v, top_pct) * headroom); span = ax.get_ylim()[1]
    sig = [(a_, b_) for a_, b_ in PAIRS if Q.get((key, f"{a_}-{b_}"), 1) < .05]
    for j, (a_, b_) in enumerate(sig):
        q = Q[(key, f"{a_}-{b_}")]; xa, xb = RANK[a_], RANK[b_]; yy = span * (1.04 + j * .11)
        ax.plot([xa, xa, xb, xb], [yy - span * .015, yy, yy, yy - span * .015], c="k", lw=.4, clip_on=False)
        ax.text((xa + xb) / 2, yy - span * .005, stars(q), ha="center", va="bottom", fontsize=5.5, clip_on=False)
    ax.set_title(fx(title), fontsize=6.5, pad=5 + 8.5 * max(len(sig) if nbr is None else nbr, 1) + 3)
    ax.set_xticks(range(4)); ax.set_xticklabels([f"{s}\n{NROI[key][s]}" for s in ORDER], fontsize=5.5); ax.set_xlabel("n = ROIs", fontsize=4.6, labelpad=1)
    qt = Q.get((key, "trend"), np.nan)
    ax.text(.5, -.66, f"trend test, tumors only (AIS<MIA<IAC)\nq = {qf(qt)}", transform=ax.transAxes, ha="center", va="top", fontsize=4.8, color="#333", linespacing=1.2)
    if ylabel: ax.set_ylabel(fx(ylabel), fontsize=6)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(length=2, width=.5, labelsize=6)
import colorsys
def recolor_phenotypes(im, skip=None):
    """Fig 3c-d: swap the blue/green/orange epithelial-phenotype colors (which read as N / MIA stage colors) for the non-stage palette in plot_params."""
    src = {"PanCK+": (31, 119, 180), "RAGE+": (44, 160, 101), "PanCK+SFTPC+": (255, 127, 14)}
    dst = {k: tuple(int(EPI_PHENOTYPE_COLORS[k].lstrip("#")[i:i + 2], 16) for i in (0, 2, 4)) for k in src}
    a = np.asarray(im).astype(float); out = a.copy(); W = np.array([255., 255., 255.])
    for k, c in src.items():
        c = np.array(c, float); d = c - W; t = ((a - W) @ d) / (d @ d)                   # position along white -> colour line
        resid = np.linalg.norm(a - (W + t[..., None] * d), axis=-1); m = (t > .35) & (t < 1.15) & (resid < 22)
        for (x0, y0, x1, y1) in (skip or []): m[y0:y1, x0:x1] = False                              # leave the viridis heatmap and colour bar untouched
        new = W + np.clip(t, 0, 1)[..., None] * (np.array(dst[k], float) - W); out[m] = new[m]
    return Image.fromarray(out.clip(0, 255).astype("uint8"))
def green_to_blue(im, hue=210 / 360):
    """Fig 2l: normal-tissue boxes were green; rotate green hues to the normal-tissue blue, keeping saturation/value."""
    a = np.asarray(im).astype(float) / 255; out = a.copy()
    for yy in range(a.shape[0]):
        for xx in range(a.shape[1]):
            h, sat, v = colorsys.rgb_to_hsv(*a[yy, xx])
            if sat > .18 and .30 < h < .52: out[yy, xx] = colorsys.hsv_to_rgb(hue, sat, v)
    return Image.fromarray((out * 255).astype("uint8"))
def crop(name, box_, ax, white=None, swap_rb=False, pad_top=0, text=None, fn=None):
    """Bitmap panel as LAYERS (editable in Illustrator/Inkscape): [1] untouched original image, [2] recolored/channel-swapped image on top (only when
    needed), [3] white-out rectangles and annotation text as vector objects. Delete a layer to see what is underneath."""
    from matplotlib.patches import Rectangle
    im0 = Image.open(MEDIA + name).convert("RGB").crop(box_); im = im0
    if swap_rb: r_, g_, b_ = im.split(); im = Image.merge("RGB", (b_, g_, r_))
    if fn: im = fn(im)
    if im is not im0: ax.imshow(im0, zorder=0); ax.images[-1].set_gid("original_bitmap")
    ax.imshow(im, zorder=1); ax.images[-1].set_gid("recolored_bitmap" if im is not im0 else "original_bitmap")
    ax.axis("off")
    if pad_top: ax.set_ylim(im.height, -pad_top)
    if white:
        x0, y0, x1, y1 = white; r = Rectangle((x0, y0), x1 - x0, y1 - y0, fc="white", ec="none", zorder=3); r.set_gid("whiteout_box"); ax.add_patch(r)
    for (x_, y_, t_, kw) in (text or []): ax.text(x_, y_, t_, zorder=4, **kw)
REC = []
def vec(ax, src, clip, **kw):
    ax.axis("off"); REC.append(dict(ax=ax, src=src, clip=clip, **kw))
def L(fig, ax, s, dx=-.045, dy=.012):
    b = ax.get_position(); fig.text(b.x0 + dx, b.y1 + dy, s, fontsize=11, fontweight="bold", va="bottom", ha="left")
DEN = "Cell density (cells/mm²)"; DENs = "cells/mm²"
def counts_table():
    out = {}
    for lab, keys in (("G", ["f2_B", "f2_Treg"]), ("H", ["f2_Mast", "f2_Cytokine+ T"])):
        d = series[keys[0]]; out[lab] = {s: (int((d.stage == s).sum()), d[d.stage == s].patient.nunique()) for s in ORDER}
    return out
CT = counts_table(); print("ROIs/patients per stage (panel G, panel H):", CT)

# ================================================================== FIG 2
fig = plt.figure(figsize=(7.4, 10.6)); fig.suppressComposite = True; gs = gridspec.GridSpec(6, 12, figure=fig, left=.075, right=.99, top=.98, bottom=.085, hspace=1.45, wspace=2.2,
                                                               height_ratios=[1.0, 1.25, 1.3, 1.25, 1.5, 1.25])
ax = fig.add_subplot(gs[0, 0:4]); vec(ax, "Figure2", (32, 50, 164, 158), left=True); L(fig, ax, "a", dx=-.04, dy=-.005)
ax = fig.add_subplot(gs[0, 4:12]); vec(ax, "Figure2", (171, 50, 592, 156), left=True); L(fig, ax, "b", dx=-.01, dy=-.005)
for j, (k, t) in enumerate((("B", "B"), ("CD8 T", "CD8 T"), ("CD4 T", "CD4 T"))):
    ax = fig.add_subplot(gs[1, 2 * j:2 * j + 2]); box(ax, "f2_" + k, t, DEN if j == 0 else DENs)
    if j == 0: L(fig, ax, "c", dx=-.06)
ax = fig.add_subplot(gs[1, 6:8]); box(ax, "f2_Treg", "FoxP3⁺ CD4 T (Treg)", DEN); L(fig, ax, "d", dx=-.045, dy=.022)
ax = fig.add_subplot(gs[1, 9:12]); L(fig, ax, "e", dx=-.075)
g_ = G.dropna(subset=["patient"]).copy(); gb = Gb.reindex(g_.index); cols = {"CD4 T": TCELL_COLORS["CD4 T"], "CD8 T": TCELL_COLORS["CD8 T"]}
lines = ["Spearman ρ: ROI | stage-adj. | within-patient"]; pmax = 0
for o in ("CD4 T", "CD8 T"):
    ax.scatter(gb[o], gb["T reg"], s=1.6, c=cols[o], alpha=.4, lw=0, label=o)
    b = np.polyfit(gb[o], gb["T reg"], 1); xs = np.linspace(0, 900, 20); ax.plot(xs, np.polyval(b, xs), c=cols[o], lw=1)
    r0, p0 = stats.spearmanr(gb[o], gb["T reg"]); pmax = max(pmax, p0)
    rs = stats.spearmanr(gb[o] - gb.groupby(g_.stage.values)[o].transform("mean"), gb["T reg"] - gb.groupby(g_.stage.values)["T reg"].transform("mean"))[0]
    rw = stats.spearmanr(gb[o] - gb.groupby(g_.patient.values)[o].transform("mean"), gb["T reg"] - gb.groupby(g_.patient.values)["T reg"].transform("mean"))[0]
    lines.append(f"{o}: {r0:.2f} | {rs:.2f} | {rw:.2f}")
lines.append(f"ROI-level p < {10**np.floor(np.log10(pmax)):.0e} (descriptive)")
ax.set_xlim(0, 900); ax.set_ylim(0, 150); ax.set_xlabel("CD4 or CD8 T density (cells/mm²)", fontsize=6); ax.set_ylabel("Treg density (cells/mm²)", fontsize=6)
ax.text(.03, .98, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=4.6, linespacing=1.3)
lg = ax.legend(frameon=False, fontsize=5.5, loc="upper center", bbox_to_anchor=(.5, -.42), ncol=2, markerscale=3, handletextpad=.2)
for h_ in lg.legend_handles: h_.set_alpha(1)
ax.set_title(f"Treg vs CD4/CD8 T (ROIs, n={len(gb)})", fontsize=6.5, pad=8); ax.tick_params(labelsize=6, length=2)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax = fig.add_subplot(gs[2, 0:3]); vec(ax, "Figure2", (37, 283, 143, 398), left=True); L(fig, ax, "f", dx=-.04, dy=-.005)
ax = fig.add_subplot(gs[2, 3:6]); box(ax, "f2_Cytokine+ T", "Cytokine⁺ lymphocytes (IMC panel H)", DEN); L(fig, ax, "g", dx=-.075)
ax = fig.add_subplot(gs[2, 6:9]); box(ax, "f2_GZMB+ CD8 T", "GZMB⁺ CD8 T (IMC panel G)", DENs)
ax = fig.add_subplot(gs[2, 9:12]); box(ax, "f2_CTLA4+ Treg", "CTLA4⁺ Treg (IMC panel G)", DENs); L(fig, ax, "h", dx=-.045, dy=.022)
ax = fig.add_subplot(gs[3, 0:3]); vec(ax, "Figure2", (35, 408, 187, 514), left=True); L(fig, ax, "i", dx=-.04, dy=-.005)
for j, (k, t) in enumerate((("Mast", "Mast"), ("PMN-MDSC", "PMN-MDSC"), ("Monocyte", "Monocyte"), ("Macrophage", "Macrophage"))):
    ax = fig.add_subplot(gs[3, 3 + 2 * j:5 + 2 * j]) if j < 3 else fig.add_subplot(gs[3, 9:12]); box(ax, "f2_" + k, t, DEN if j == 0 else DENs)
    if j == 0: L(fig, ax, "j", dx=-.075)
ax = fig.add_subplot(gs[4, 0:3]); vec(ax, "Figure2", (40, 527, 146, 647), left=True); L(fig, ax, "k", dx=-.02, dy=-.005)
ax = fig.add_subplot(gs[4, 3:12]); vec(ax, "Figure2", (143, 521, 592, 645), left=True, mask=[(146, 522, 155, 541)]); L(fig, ax, "l", dx=-.012, dy=.012)
ax = fig.add_subplot(gs[5, 0:3]); box(ax, "f2_non-M2-like Mac", "non-M2-like (CD163⁻) macrophages", DEN); L(fig, ax, "m", dx=-.062)
ax = fig.add_subplot(gs[5, 3:6]); box(ax, "f2_M2-like Mac", "M2-like (CD163⁺) macrophages", DENs)
fig.text(.01, .004, "\n".join(textwrap.wrap(FOOT + " Panel l: ROI-level Mann–Whitney statistics (see legend).", 175)), fontsize=4.6, color="#333", va="bottom")
fig.savefig(FIG + "fig2_v2.pdf", dpi=400); overlay(FIG + "fig2_v2.pdf", fig, REC, epi=EPI_PHENOTYPE_COLORS, out_png=FIG + "fig2_v2.png", dpi=250); plt.close(fig); REC.clear()

# ================================================================== FIG 3 (explicit inch layout)
W3, H3, OFF = 7.4, 8.05, 0.35
fig = plt.figure(figsize=(W3, H3)); fig.suppressComposite = True
def A(x, y, w, h): return fig.add_axes([x / W3, (y + OFF) / H3, w / W3, h / H3])
def LI(ax, s, dx=-.5, dy=.02):
    b = ax.get_position(); fig.text(b.x0 + dx / W3, b.y1 + dy / H3, s, fontsize=11, fontweight="bold", va="bottom", ha="left")
xs3 = [0.65, 1.85, 3.05]; wb, hb = 0.85, 1.05
row_a = (("CD31+ cells", "CD31⁺ cells"), ("aSMA+ cells", "αSMA⁺ cells"), ("Vimentin+ cells", "Vimentin⁺ cells"))
row_b = (("RAGE+ epithelial-like", "RAGE⁺ epithelial-like (IMC panel H)"), ("PanCK+ tumor-like", "PanCK⁺ tumor-like (IMC panel H)"), ("PanCK+Ki67+ tumor-like", "PanCK⁺Ki67⁺ tumor-like (IMC panel G)"))
for j, (k, t) in enumerate(row_a):
    ax = A(xs3[j], 5.95, wb, hb); box(ax, "f3_" + k, t, DEN if j == 0 else DENs, nbr=3)
    if j == 0: LI(ax, "a", dx=-.6, dy=.12)
for j, (k, t) in enumerate(row_b):
    ax = A(xs3[j], 3.3, wb, hb); box(ax, "f3_" + k, t, DEN if j == 0 else DENs, nbr=3)
    if j == 0: LI(ax, "b", dx=-.6, dy=.12)
ax = A(0.35, 1.28, 1.8, 0.95); vec(ax, "Figure3", (17, 318, 176, 397)); LI(ax, "c", dx=0, dy=.02); ax.text(.99, .005, "z-scored expression", transform=ax.transAxes, ha="right", va="top", fontsize=4.2)
ax = A(2.75, 1.46, 1.3, 0.78)
_d = {"N": (40.9, 30.1, 29.0), "AIS": (55.1, 16.4, 28.5), "MIA": (58.1, 14.2, 27.7), "IAC": (64.1, 8.2, 27.7)}   # % PanCK+, RAGE+, PanCK+SFTPC+ (values printed on the original Fig. 3d)
_cols = [EPI_PHENOTYPE_COLORS["PanCK+"], EPI_PHENOTYPE_COLORS["RAGE+"], EPI_PHENOTYPE_COLORS["PanCK+SFTPC+"]]
for xi, (k, vals) in enumerate(_d.items()):
    b0 = 0
    for v, c in zip(vals, _cols):
        ax.bar(xi, v / 100, bottom=b0, width=.7, color=c, lw=0); ax.text(xi, b0 + v / 200, f"{v:.1f}%", ha="center", va="center", fontsize=4.6, color="white", fontweight="bold"); b0 += v / 100
ax.set_xticks(range(4)); ax.set_xticklabels(list(_d)); ax.set_ylim(0, 1); ax.set_yticks([0, .25, .5, .75, 1]); ax.set_ylabel("Fraction of epithelial cells", fontsize=5)
ax.tick_params(labelsize=5, length=2); [ax.spines[x].set_visible(False) for x in ("top", "right")]; LI(ax, "d", dx=-.3, dy=.02)
ax = A(0.35, -0.02, 3.3, 1.2); ax.axis("off")   # 3e: native-resolution rasters from the Illustrator master (Fig3.pdf) / Drive originals; R<->B swapped so RAGE=blue, PanCK=red (as 3f)
import os; DRV = os.path.expanduser("~/Library/CloudStorage/GoogleDrive-jkim0810@gmail.com/My Drive/01. WCM/GGO/Manuscipt-figures/subfigures/IMAGES/")
from matplotlib.patches import Rectangle as _RB
for x_ in (41.4, 136.9, 232.3): ax.add_patch(_RB((x_, 418.8), 95.4, 101.5, fc="black", ec="none", zorder=-1))
SC = 0.0764   # axes units per native pixel (1 px = 1 um), identical for all three images so one 200 um bar is true for each
for nm_, fn_, xc_ in (("N", "N_GGO305N_BluePanCytokeratin_RedRAGE_LimeSFTPC.tiff", 89.1), ("AIS", "PNS_AIS_GGO305T_1_BluePanCytokeratin_RedRAGE_LimeSFTPC.tiff", 184.6), ("IAC", "PS_AIS_GGO289T_2_BluePanCytokeratin_RedRAGE_LimeSFTPC.tiff", 279.4)):
    im_ = Image.open(DRV + fn_).convert("RGB"); r_, g_, b_ = im_.split(); w_, h_ = im_.size[0] * SC, im_.size[1] * SC; ex_ = (xc_ - w_ / 2, xc_ + w_ / 2, 418.8 + h_, 418.8)
    ax.imshow(im_, extent=ex_, zorder=0, interpolation="lanczos"); ax.images[-1].set_gid(f"original_bitmap_{nm_}")
    ax.imshow(Image.merge("RGB", (b_, g_, r_)), extent=ex_, zorder=1, interpolation="lanczos"); ax.images[-1].set_gid(f"recolored_bitmap_{nm_}")
ax.set_xlim(41.4, 327.1); ax.set_ylim(522, 392)
for x_, t_ in ((89, "Adjacent Normal"), (184.7, "Initiation"), (279, "Progression")): ax.text(x_, 411, t_, ha="center", va="center", fontsize=7.2, zorder=4)
from matplotlib.patches import Rectangle as _R
ax.add_patch(_R((42.5, 419.8), 62, 8.4, fc="#808080", ec="none", zorder=3))
for x_, t_, c_ in ((44, "RAGE", "#3333FF"), (61, "SFTPC", "#00CC00"), (81, "PanCK", "#FF2020")): ax.text(x_, 424, t_, fontsize=4.2, color=c_, va="center", ha="left", zorder=4)
ax.plot([312 - 200 * SC, 312], [501.5, 501.5], color="white", lw=1.2, zorder=4); ax.text(312 - 100 * SC, 498.3, "200 μm", color="white", fontsize=3.8, ha="center", va="bottom", zorder=4)
LI(ax, "e", dx=0, dy=.02)
ax = A(4.1, 2.62, 3.2, 5.0); vec(ax, "Figure3", (338, 42, 592, 413)); LI(ax, "f", dx=0, dy=-.17)
ax = A(4.0, 1.0, 3.35, 1.3); vec(ax, "Figure3", (329, 426, 592, 525)); LI(ax, "g", dx=0, dy=.02)
fig.text(.01, .004, "\n".join(textwrap.wrap(FOOT + " Marker colors as labeled on each image (PanCK red, RAGE blue, SFTPC green in e).", 175)), fontsize=4.6, color="#333", va="bottom")
fig.savefig(FIG + "fig3_v2.pdf", dpi=400); overlay(FIG + "fig3_v2.pdf", fig, REC, epi=EPI_PHENOTYPE_COLORS, out_png=FIG + "fig3_v2.png", dpi=250); plt.close(fig); REC.clear()

# ================================================================== FIG 4c
fig, axs = plt.subplots(1, 3, figsize=(6.6, 2.7)); fig.subplots_adjust(wspace=.6, bottom=.36, top=.66, left=.1, right=.99)
for ax, (k, t) in zip(axs, (("Epithelial/tumor", "Epithelial/tumor\nmicroenvironment"), ("Tumor/stroma interface", "Tumor/stroma\ninterface"), ("Tertiary lymphoid structure", "Tertiary lymphoid\nstructure"))):
    box(ax, "f4_" + k, t, "Area occupied (×10$^{-2}$ mm$^{2}$ per ROI)" if k.startswith("Epi") else "×10$^{-2}$ mm$^{2}$ per ROI", nbr=3, top_pct=100, headroom=1.04)
fig.text(.01, .01, "\n".join(textwrap.wrap(FOOT.replace("log(1+density)", "log(1+area)").replace("points: individual ROIs", "points: individual ROIs; raw area plotted"), 150)), fontsize=4.4, color="#333", va="bottom")
fig.text(.008, .985, "c", fontsize=11, fontweight="bold", va="top"); fig.text(.99, .985, "patients per stage (N/AIS/MIA/IAC): 89/42/40/34", fontsize=5.5, ha="right", va="top", color="#333")
fig.savefig(FIG + "fig4c_v2.png", dpi=250); fig.savefig(FIG + "fig4c_v2.pdf"); plt.close(fig)
print("done")
