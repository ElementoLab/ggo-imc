"""Supplementary Fig. 1 with demographics (c-e) counted once per patient. Panels a, b, f are kept from the original composite
(b and f are per lesion). Inputs: de-identified clinical workbook + metadata/deidentified_patient_key.csv."""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
sys.path.insert(0, "scripts"); import plot_params as pp
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42})
x = pd.read_excel("metadata/De-identified J&J Clinical Annotations_UpdatedAAH031523 (1).xlsx", sheet_name="Sheet1")
gid = x["DNA SEQUENCED CASES"].astype(str).str.extract(r"(?i)gg[o0]\s*(\d+)")[0].fillna(x["TMA: GGO# (T)"].astype(str).str.extract(r"(?i)ggo\s*(\d+)")[0]); x["id"] = "GGO" + gid.astype(str)
k = pd.read_csv("metadata/deidentified_patient_key.csv").set_index("id").person
a = x[x.id.isin(k.index)].drop_duplicates("id").set_index("id"); a["person"] = k.reindex(a.index); a["Age"] = pd.to_numeric(a.Age, errors="coerce")
a = a.sort_values("Age"); d = a.groupby("person").first()          # one row per patient, age at first resection
assert len(d) == 106
sex = d.Gender.astype(str).str.strip().str.lower().str[0].map({"f": "F", "m": "M"})
smoke = d["Smoking Status"].astype(str).str.strip().map({"Never": "Never", "Former smokes": "Former smokes", "Current smokes": "Current smokes"})
race = d.Race.astype(str).str.strip().replace({"Black or African American": "Black / African American", "African American": "Black / African American"})
src = np.asarray(Image.open("manuscript/nc-v2/_media/04_ggo_supplementary_information/media/image8.png").convert("RGB"))
H, W = src.shape[:2]; f = W / 1858.0
img = src.copy()
for x0, y0, x1, y1 in ((760, 822, 1420, 1190), (0, 1205, 1185, 1600), (1170, 1305, 1192, 1370)): img[int(y0 * f):int(y1 * f), int(x0 * f):int(x1 * f)] = 255
img = img[:int(1590 * f)]; h = img.shape[0]
fig = plt.figure(figsize=(7.5, 7.5 * h / W)); bg = fig.add_axes([0, 0, 1, 1]); bg.imshow(img, interpolation="none"); bg.axis("off")
box = lambda x0, y0, x1, y1: fig.add_axes([x0 * f / W, 1 - y1 * f / h, (x1 - x0) * f / W, (y1 - y0) * f / h])
def letter(s, px, py): bg.text(px * f, py * f, s, fontsize=13, fontweight="bold", va="center")
# c
ax = box(920, 855, 1390, 1080); bins = [(0, 49, "<50"), (50, 59, "50s"), (60, 69, "60s"), (70, 79, "70s"), (80, 120, "80s")]
for off, g, lab in ((-0.2, "F", "Female"), (0.2, "M", "Male")):
    n = [int(((d.Age >= lo) & (d.Age <= hi) & (sex == g)).sum()) for lo, hi, _ in bins]
    ax.bar(np.arange(5) + off, n, 0.4, color=pp.SEX_COLORS[g], label=f"{lab} (n = {(sex == g).sum()})")
ax.set_xticks(range(5)); ax.set_xticklabels([b[2] for b in bins]); ax.set_ylabel("Patients", fontsize=8); ax.set_xlabel("Age (years)", fontsize=8)
ax.tick_params(labelsize=8); ax.spines[["top", "right"]].set_visible(False); ax.legend(frameon=False, fontsize=7, loc="upper left"); ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
letter("c", 780, 845)
def pie(ax, s, cats, labels, cols):
    n = np.array([(s == c).sum() for c in cats]); w, _ = ax.pie(n, colors=cols, startangle=90, counterclock=False, wedgeprops=dict(ec="white", lw=0.6))
    ax.legend(w, [f"{l}: {v} ({100 * v / n.sum():.1f}%)" for l, v in zip(labels, n)], loc="center left", bbox_to_anchor=(0.97, 0.5), frameon=False, fontsize=7)
    ax.set_title(f"n = {n.sum()} patients", fontsize=7)
cats = ["Never", "Former smokes", "Current smokes"]
pie(box(60, 1270, 340, 1550), smoke, cats, ["Never", "Former", "Current"], [pp.SMOKING_COLORS[c] for c in cats]); letter("d", 45, 1240)
cats = list(pp.RACE_COLORS)
pie(box(600, 1270, 880, 1550), race, cats, ["White", "Asian", "Black", "Other", "Unknown"], [pp.RACE_COLORS[c] for c in cats]); letter("e", 580, 1240)
fig.savefig("manuscript/nc-v2/figures/supp_fig1.pdf", dpi=300); fig.savefig("manuscript/nc-v2/figures/supp_fig1.png", dpi=300)
ns = smoke.notna().sum()
print("n", len(d), "| female", (sex == "F").sum(), "of", sex.notna().sum(), "| age median", d.Age.median(), "range", d.Age.min(), d.Age.max(), "n", d.Age.notna().sum(), "| 60+", (d.Age >= 60).sum(),
      "| ever smoker", int(smoke.isin(["Former smokes", "Current smokes"]).sum()), "of", ns, "| race", race.value_counts().to_dict(), "| under 50:", int((d.Age < 50).sum()))
