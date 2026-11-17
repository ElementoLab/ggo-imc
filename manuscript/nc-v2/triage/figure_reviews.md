# Figure reviews and deck triage: IMC early-stage LUAD (NC target)

Source images: `manuscript/nc-v2/_media/02_ggo_figures_main/media/image1..5.png` (image N = Figure N, confirmed by on-image titles and legends_main.md). Higher-res PDFs (jco_revision/Manuscipt-figures/Figure*.pdf) were NOT opened. Items tagged [approximate] or [illegible] below may resolve at PDF resolution. Caption provided: yes (legends_main.md). Target claim: not provided; derived from caption titles. Venue context: Nature Communications (print column ~89 mm single, ~183 mm double; main figures are full-width, so a 6.5 in image is ~165 mm).

Global observations that apply to every figure (not repeated per panel):
- G1. N per group is never printed on any quantitative panel or in any legend. Whether dots are ROIs, patients, or lesions is unstated. Fig 5a says 122 patients; Fig 1b says 123 lesions with 98 matched normals. (FAIL on rubric item 2 throughout.)
- G2. Error bars in bar charts (2g,h,m) are unnamed. Box hinges/whiskers in boxplots are not named.
- G3. Statistics: legends name two-sided Mann-Whitney U + BH, which is appropriate non-parametric. But ROIs from the same patient are pseudo-replicated (2 tumors + 1 normal, each imaged twice), so independence is violated. No mixed-effects or patient-level aggregation is stated.
- G4. Stats in 2, 3, 4c compare every tumor group to N, but N differs in kind (normal tissue vs lesion), so the "N vs AIS" significance is nearly guaranteed and uninformative for progression. The informative contrasts (AIS vs MIA vs IAC) are mostly unmarked or n.s.
- G5. Reproducibility pointers (code/data availability, UMAP parameters, clustering linkage, scaling) are absent from figure and legends; presumably in Methods. Not verifiable here. FLAG throughout.
- G6. PanCK/αSMA channel colors change between figures (PanCK red in 2f, 3f, 4b, 5b but blue in 1e, 3e; αSMA green in 2f, yellow elsewhere). Fixed disease palette N green / AIS yellow / MIA orange / IAC red is consistent across Figs 1-5 (a strength).

---

# Review of Figure 1 (image1.png) — study design and data overview

## Metadata
- Panels: 5 (a-e, with e1-e5 sub-images). Plot types: a schematic; b contingency table; c heatmap + bar; d UMAP; e PCA scatter + IMC images.
- Load-bearing panel(s): e (PCA, only panel carrying a biological finding: normal separates from lesions; PC2 labeled "fibrotic") and b (cohort composition, chi-square). a, c, d are infrastructure.

## Extraction
### Panel a — schematic
- Axes: n/a. Legend: "x4 Tumor, x2 Adj. Normal", "x35 Tumor, x37 Immune Abs, Functional Abs" [legible]. N: not shown. Error/stats: none. Scale bar: none. Note: schematic says x4 tumor and x2 normal, legend text says two tumors + one normal each imaged twice (consistent only if "x4 = 2 x 2 sections") [inferred].
- Role: schematic/decorative (context). 

### Panel b — contingency table
- Rows N/AIS/MIA/IAC; columns N, PNS, PS, S, Unk., Total [legible]. Counts: N 98; AIS 24/9/7/4 =44; MIA 30/10/4/0 =44; IAC 8/12/13/2 =35; Totals 62/31/24/6; 123(98) [legible].
- Stats: chi2 = 17.83, p = 0.0013 [legible]. Test is not named for df; I recomputed chi2 on the 3x3 histology x radiology block (Unk excluded): chi2 = 17.83, p = 0.00133, df 4. Matches.
- Role: carries cohort context; supports "radiology tracks histology" and is the baseline for Fig 5e (All Groups bar matches: PNS 39/48/13% AIS/MIA/IAC; S 29/17/54%).

### Panel c — heatmap + bar
- X: marker panel (PanCK ... CD8a), categorical [legible]. Y: 12 cell phenotypes [legible]. Colorbar "Mean expression" 0 to 1, rainbow/jet-like (blue-cyan-yellow-red) [legible]; scaling (min-max per marker?) not stated [missing]. Bar: cells per phenotype, Tumor-like 423.2k, Macrophage 114.4k, aSMA+ 116.9k ... PMN-MDSC 8.9k [legible]. Total approx 1.0M cells [approximate].
- Macrophage row is saturated (dark red) on CD14, CD16, CD68, IL1R1, CD163, CD117, NKp44 simultaneously [legible].
- Role: validation of phenotyping.

### Panel d — UMAP
- Axes UMAP1/UMAP2 with tiny L-shaped scale, no ticks [legible]. 12 colors; ~1M points, heavy overplotting; Tumor-like (red) covers a large region [legible]. No batch/patient-colored counterpart; no parameters. Role: validation.

### Panel e — PCA + 5 IMC images
- X: "PC1 (21.84%)" with annotation "Normal-like <-> Tumor-like"; Y: "PC2 (9.16%)" with "Non-fibrotic <-> Fibrotic" [legible]; no tick values [missing]. Points ~330 ROIs, colored N/AIS/MIA/IAC [approximate count]. N points cluster left/center; AIS, MIA, IAC overlap extensively on right/lower right; some IAC points sit among N [legible]. Arrows link points to e1-e5 images, 200 um scale bar on e3 only [legible]; channel legends per image. Annotated TLS and lymphocyte networks in e3.
- Role: carries the PCA finding; e1-e5 are illustrative.

## Rubric
Panel b: 1 N/A; 2 PASS (counts are the data); 8 FLAG (test named only as chi2 value, "chi-square" not in legend; ordinal trend test e.g. Cochran-Armitage would fit better; the 4 Unk. excluded unstated); 9 N/A.
Panel c: 1 FLAG (colorbar 0-1 without stated normalization); 4 FLAG (color hue encodes magnitude); 7 FAIL (rainbow/jet-like colormap on sequential data, item 7); 12 FLAG (scaling undisclosed, no clustering dendrogram though rows are ordered by category; saturated Macrophage row suggests spillover/max-normalization artifacts).
Panel d: 1 PASS (UMAP axes declared); 7 FLAG (12 categoricals, pale pink/peach/grey hard to separate, CVD marginal); 12 FLAG (no batch-colored counterpart, parameters absent, overplotting hides structure; cluster adjacency should not be read as relatedness).
Panel e: 1 FLAG (no tick values on either axis; percent variance given); 2 FAIL (N points/patients not given); 5 PASS; 7 FLAG (yellow AIS points have low contrast against white); 12 FLAG (PCA on what features and scaling unnamed in panel; "Fibrotic" axis label asserted without loadings; AIS/MIA/IAC not separable); 10 see below.
Fig-level: 10 FLAG; 11 FLAG (axis labels "Fibrotic"/"Tumor-like" are interpretations of PCs, no loadings; caption says "visualizes general molecular trends"); 13 FLAG (PanCK blue in e1-e5 but red in most other figures); 14 FLAG (no pointers).
Worst axis: item 7 (panel c colormap) and item 2 (N).

## Red flags
- c: rainbow colormap on sequential mean expression.
- c: dense saturation of Macrophage row on unrelated markers (CD3-independent, NKp44, CD117): possible lateral spillover in phenotyping; undermines "validation".
- e: PC axis semantic labels ("Fibrotic") unsupported by loadings; AIS/MIA/IAC overlap means progression is not resolved by PCA.
- Whole fig: placement of 5 sub-images makes figure crowded; text in e legends and heatmap ticks is small (heatmap marker labels ~5-6 pt at print).

## Caption-claim alignment
- Verdict: FLAG. Legend claims "visualizes general molecular trends." The panel shows normal separated from lesions; it does not show stage separation within lesions. b supports the radiology-histology link.

## Verdict
- Overall: weak trend (as a results figure); as a design/overview figure it is acceptable. Confidence: medium (all key fields legible; PDF not checked).
- Readiness: REVISE (colormap, N, PCA ticks).

## Earns its place?
Yes as Figure 1 (every NC paper needs design + cohort), but a, c, d are low-information and could be compressed; c and d should be 1 row. e is the most valuable panel; consider enlarging and coloring by Group (Fig 5d) so it carries the main finding. Readability at NC size: heatmap tick labels and e-panel channel legends are borderline; UMAP axis labels illegible at 89 mm.

## Strengthen
1. e: add PC loadings or top-contributing cell types to justify "Fibrotic"/"Tumor-like" axes; add tick values and N.
2. c: replace rainbow colormap with viridis/magma and state normalization; address the saturated macrophage row.
3. b: name the test and the df, state that Unk was excluded; add a trend test.
4. d: add patient/batch-colored inset (or Supplement) and UMAP parameters; reduce point size/rasterize.
5. a: shrink; give N patients/ROIs/cells in text on the schematic.

---

# Review of Figure 2 (image2.png) — immune cell characterization

## Metadata
- Panels: 13 (a-m). Types: a UMAP; b schematic; c boxplots (3 panels); d boxplot; e scatter+regression; f IMC image; g,h bar (3 panels); i UMAP; j boxplots (4); k IMC image; l boxplots (4); m bars (2).
- Load-bearing: c, d (adaptive cells rise N to tumor); j, l (innate); g/h and m are weaker. a, b, i are infrastructure; f, k illustrative.

## Extraction
### a — UMAP: B (yellow), CD4 T (light blue), CD8 T (dark blue); axes UMAP1/2, no ticks [legible]. 
### b — schematic: lymphocyte hierarchy; cytokine/checkpoint labeling with green checks/red crosses [legible]. Decorative.
### c — boxplots B, CD8 T, CD4 T: Y "Cell density (cells/mm2)", linear, ranges ~0-750 (B), 0-400+ (CD8 T), 0-600 (CD4 T) [approximate]; X N/AIS/MIA/IAC; per-sample dots overlaid; black median line overlay; error: boxes, hinges unnamed. Stars bracket lines for ~6 pairs, **** between N and each tumor group; some brackets overlapped/clipped at top [legible]. B-cell median is 0 in all groups; CD8 T median ~0 in N (!) vs ~170-230 elsewhere [approximate]. N per group not shown [missing]; N group has ~100 dots [approximate].
### d — Treg boxplot: y 0-60 cells/mm2; Treg median ~2 (N), ~5, ~8, ~10 [approximate]; stars mostly ****.
### e — scatter: x "Cell density (cells/mm2)" 0-1000, y "Treg density" 0-80; two colors CD4 T (light blue), CD8 T (dark blue), regression lines with CI bands; rho=0.66, p=8.9e-45 and rho=0.65, p=9.1e-44 [legible]. ~500+ points per color [approximate]. Colors differ by tiny hue; overlapping.
### f — IMC image, PanCK red, aSMA green, CD4 magenta, CD8 cyan, scale bar 200 um, annotations "Active Lymphocytes", "Inactive Lymphocytes" with dashed outlines [legible]. Image appears pixelated/low-res (blocky).
### g — bars: Cytokine+ T cell density ~100 (N), ~155, ~170, ~200 cells/mm2; GZMB+ CD8 T ~65, 92, 102, 115; error bars unnamed, CI-like [approximate]; stars **** for N vs tumor.
### h — bar CTLA4+ Treg: ~16, 15, 18, 26; error bars very large for N (~7-30) [approximate]; stars **, *** [legible]. 
### i — UMAP of myeloid: Macrophage, Mast, NK, Monocyte, PMN-MDSC [legible] (NK in a myeloid UMAP).
### j — boxplots Mast, PMN-MDSC, Monocyte, Macrophage; title "Innate Immune Cells - Initiation only"; Monocytes DECREASE N to tumor; stars up to ****.
### k — IMC image: CD117 cyan, CD163 magenta, CD15 blue, CD66b white; arrows PMN-MDSC, Mast Cell; scale 200 um. Cells are sparse and small, hard to see at print size.
### l — boxplots Alveolar Macrophages (decrease), Immature Myeloid, TAMs, M-MDSCs (increase).
### m — bars M1-polarized macrophage density (~75, 100, 100, 105) vs M2-polarized (~80, 260, 255, 280) [approximate]; error bars unnamed; stars **/***, ****.
Stats: legend: two-sided Mann-Whitney U + BH [legible]. Scale: f,k 200 um [legible].

## Rubric
Per-panel summary (c, d, j, l boxplots; g, h, m bars; e scatter):
- 1: PASS for density axes (cells/mm2, linear). e PASS. UMAPs PASS.
- 2: FAIL all quantitative panels (N unstated).
- 3: FAIL for g, h, m (error bars unnamed); FLAG boxplots (hinges not named).
- 4: PASS position encoding (c, d, e, j, l); g/h/m PASS (length).
- 5: PASS (y from 0; though c panel has different y ranges per subplot, expected for different cell types).
- 6: PASS for boxplots (points overlaid, n~100 anyway); FAIL for g, h, m (bars with no points; also these re-present the same data as boxes: in 2g-h/m the information is redundant with boxplot style in c/j, inconsistent encoding within one figure).
- 7: FLAG: yellow AIS vs orange MIA vs red IAC with green N is OK for most CVD but red/green N/IAC pairing is deuteranopia-risky; the AIS pale-yellow is faint. e: two near-identical blues FAIL for CVD/print (CD4 T vs CD8 T hard to separate).
- 8: FLAG: test named and appropriate (MWU) but for ROI-level data with repeated ROIs per patient: non-independence. 
- 9: PASS in legend (BH), but family size not stated; many comparisons (~6 pairs x ~25 panels); BH applied "per panel" or across the figure is unspecified. FLAG.
- 12: boxplot sub-checks: hinges unnamed (FLAG); zero-inflation (B cells median 0 across groups, CD8 T N median ~0) not addressed. Dot sub-check N/A. UMAP: no batch counterpart (FLAG). Image: scale bars present (PASS) but no quantification of f, k.
- e specific: FAIL on independence/circularity: Treg is a subset of CD4 T cells (b), so correlating Treg density with CD4 T density is partly built-in; p = 1e-44 is inflated by pseudoreplication.
Fig-level: 10 FLAG (see below); 11 FLAG: "Active lymphocytes were populated towards the bottom left of the ROI where the tumor cells are" and 2h "Immunosuppressive CTLA4+ Treg" are functional labels from marker positivity; "Active/Inactive" is inferred from one ROI; 13 FLAG (aSMA green in f vs yellow in Fig 1/3; panel c titled "Initiation & Progression" and j "Initiation only" while both plot N vs lesions); 14 FLAG.
Worst axis: item 2 (N) plus item 6/3 on g, h, m.

## Red flags
- c, j, l: monotone "trend lines" connecting medians across N, AIS, MIA, IAC imply a continuum, but the data are four categories and the largest step is N vs AIS; AIS to MIA to IAC is mostly flat (e.g., CD8 T, Macrophage, TAMs, Mast). Visual story = "everything rises at initiation, then plateaus", which contradicts the "progression" language.
- c: median lines at 0 for B cells; trend line overlay conveys no information.
- e: circular correlation (Treg subset of CD4 T) + pseudoreplication; p-values of 1e-44 not credible as evidence.
- h: CTLA4+ Treg stars (**, ***) with huge overlapping error bars in N; stars may reflect BH on zero-inflated data; interpretation "immunosuppressive" is by labeling.
- m: label mismatch: caption says "non-M2-like (CD163-) and M2-like (CD163+)", panel says "M1-polarized"; CD163- macrophages are not equivalent to M1.
- j: monocytes are the one lineage that DECREASES; not discussed in caption.
- Panel count (13) with ~25 sub-plots of the same design: density.
- k: pixelation/low-res and tiny cells; f: blocky image.

## Caption-claim alignment
- Verdict: FLAG. Caption title "Characterization of immune cells in early-stage LUAD": delivered as a catalogue. No single claim. The most defensible message ("immune infiltration rises at the N to AIS step and then plateaus; M2 macrophages dominate") is not stated; caption e claim "Tregs were more common in lymphocyte infiltrated ROIs" is trivially true given subset structure.

## Verdict
- Overall: weak trend (descriptive effect real at N vs lesion; stage-wise progression claims unsupported; stats need patient-level handling). Confidence: medium.
- Readiness: REVISE (MAJOR for e).

## Earns its place?
Panels c (CD8 T, CD4 T), d, j (macrophage), m (M2) carry the content. a, b, i are infrastructure (b could be Supp or Methods). f, k should be quantified or moved. g, h, m duplicate the box-style data in bar form. At NC print size x-axis category labels and bracket stars are small but legible; tiny stars at brackets overlap and clip (c, j, l top). Whole figure is too dense: ~13 panels with subpanels at 6.5 in width.

## Strengthen
1. e: remove (or Supp) or replace with Treg fraction of CD4 T across groups; patient-level.
2. c, j, l: drop N from the family or analyze lesion-only trend (Jonckheere-Terpstra) and report AIS vs MIA vs IAC; aggregate to patient; print N.
3. g, h, m: replace bars with boxplots+points consistent with c; name error bars.
4. Condense to ~6 panels: heavy hitters CD8, CD4, Treg, M2 macrophage, TAM, M-MDSC; move rest to Supplement.
5. f, k: raster-quality images, quantification, consistent channel colors.
6. m: correct label (M1-polarized vs CD163-); justify M1/M2 definition.

---

# Review of Figure 3 (image3.png) — stromal, epithelial, tumor cells, EMP

## Metadata
- Panels: 7 (a-g). Types: a boxplots (3); b boxplots (3); c heatmap; d stacked bar; e IMC images; f IMC images with insets; g KDE contours (4).
- Load-bearing: g (EMP claim), f (mechanism visual), a (stromal expansion). d and b carry epithelial composition. c validation, e illustrative.

## Extraction
### a — boxplots CD31+, aSMA+, Vimentin+ density; y "Cellular Density (cells/mm2)", 0-~450, 0-~850, 0-~750 [approximate]; medians: CD31+ ~110 (N) to ~240 (IAC); aSMA+ ~90 to ~470; Vim+ ~195 to ~410 [approximate]. Stars: **** N vs tumor; extra brackets AIS-IAC. Points overlaid. N not shown.
### b — boxplots Epithelial-like (DEcreases N~185 to ~95-110), Tumor-like (~630 N to ~1250 AIS, ~1150), Tumor-like Ki67+ (~0 to ~50-60) [approximate]; title "Initiation only".
### c — heatmap of PanCK, RAGE, SFTPC per cell (columns = cells), viridis-like colorbar 0-2 unlabeled [legible, units absent]; color bar on top (blue/green/orange) marks 3 subtypes; legend: PanCK+, RAGE+, PanCK+SFTPC+.
### d — stacked bar fractions of 3 subtypes: N: 40.9% PanCK+, 30.1% RAGE+, 29.0% PanCK+SFTPC+; AIS 55.1/16.4/28.5; MIA 58.1/14.2/27.7; IAC 64.1/8.2/27.7 [legible]. No N, no stats, no CI. y 0-1 (fraction) while labels percent.
### e — IMC images, RAGE red, SFTPC green, PanCK blue; Adjacent Normal, Initiation, Progression; scale 200 um.
### f — 3 ROIs with zoomed insets, labels "Basal Gain of Vimentin", "Loss of Polarization", "Loss of Polarization & Epithelial Detachment", "Basal Gain of Vimentin & Epithelial Detachment in Aggregate"; scale bars 200/100/50 um [legible]; PanCK red, Vim green, aSMA yellow, CD3 cyan, CD20 white, CD163 magenta; arrowheads, dashed outlines.
### g — KDE contour plots of Vimentin (y, -3 to 2.5) vs PanCK (x, -2.5 to 2.5) per N/AIS/MIA/IAC; units: z-scored? [approximate, not stated]; grey dashed box (PanCK low, Vim high) containing a small second mode that grows from N to IAC [legible]; red gradient "Disease Progression" triangle. Population plotted (all epithelial cells? tumor-like?) not stated; n cells and density normalization not stated [missing]. No test.

## Rubric
a: 1 PASS; 2 FAIL; 3 FLAG; 4 PASS; 5 PASS; 6 PASS; 7 FLAG (as G6); 8 FLAG (as G3); 9 FLAG; 12 FLAG (hinges, "Initiation & Progression" vs b "Initiation only" with no explanation).
b: same; additionally 10: epithelial-like falls while tumor-like rises, but the ratio could be read directly.
c: 1 FLAG (unlabeled colorbar units, z-score?); 4 FLAG; 7 PASS (viridis); 12 FLAG (thousands of columns, 3 column blocks sorted by class: circular, shows gating not discovery; scaling undisclosed).
d: 1 PASS; 2 FAIL; 3 FAIL (no uncertainty on proportions); 4 PASS but in-bar percent labels crowd; 8 FAIL (no test for any trend); 12 FLAG (stacked bars OK, sum-to-one OK; percentages pooled across patients: dominated by ROIs with many cells).
e: 12 FLAG (scale bar PASS; no quantification; adjacent normal RAGE-red vs others low contrast); no cross-sample shared intensity scaling disclosed.
f: 12 FLAG: scale bars present (PASS) but n=1 ROI per phenomenon; no quantification across patients (Bik rule: companion quantification missing). 11 FAIL-ish see below.
g: 1 FLAG (no units, z-scored?); 4 FLAG (contours/color density); 5 PASS; 7 FLAG (sequential yellow-red, fine); 12 FLAG: KDE normalized per panel; cannot see counts/proportion, so the "growth" of the gray-box mode is a shape comparison, not a count; N cells missing; 8 FAIL (no test for the claimed "predominant EMP in invasive subtypes").
Fig-level: 10 FLAG (g shows a growing low-PanCK/high-Vim mode, but this could be stromal contamination or segmentation spill; need to show that these are epithelial cells by other markers and per-patient proportion); 11 FAIL (caption: "Visualization of ongoing epithelial-mesenchymal plasticity" and "loss of polarization and epithelial detachment" in static cross-sectional images; "Basal gain of vimentin" interpretive; "ongoing" and "initiation/progression" imply temporal process); 13 FLAG (PanCK red in f vs blue in e: switch inside same figure; aSMA yellow in f); 14 FLAG.
Worst axis: item 11 (mechanism language on cross-sectional images) and item 8 on g/d.

## Red flags
- g: "EMP" population defined as PanCK-low, Vim-high gated box; adjacent normal (N) also shows a diffuse tail in the box. No quantification of fraction; no patient-level stat; overlap with fibroblast/endothelial vimentin+ PanCK-low cells (which increase 2x in panel a) means the gray-box mode may represent stromal cell contamination at the epithelial border (IMC 1 um resolution, segmentation spillover).
- a vs b vs g: stromal density (including Vim+ cells) rises concurrently with the PanCK-low/Vim-high mode: consistent with segmentation bleed as much as EMP.
- f: causal/temporal language from static ROIs; cherry-picked single ROIs; insets with varied magnification.
- d: epithelial composition changes (PanCK+ up, RAGE+ down) is mostly the loss of AT1 cells in lesions (expected), not progression within lesions (AIS to IAC difference 55 to 64%).
- b: "Initiation only" and a "Initiation & Progression" labeling confusing; Tumor-like cells peak at AIS, then plateau/fall: non-monotonic, but trend line smooths.

## Caption-claim alignment
- Verdict: FLAG. Title says "Characterization of stromal, epithelial, and tumor cells"; g legend says "predominant EMP in invasive histological subtypes". Panel g shows a small PanCK-low/Vim+ density mode growing across stages; "predominant" is not supported (main mode remains PanCK-high/Vim-low in all stages), and no quantification.

## Verdict
- Overall: weak trend (stromal expansion is a clean signal at N vs lesion; EMP claim is a weak trend without quantification). Confidence: medium.
- Readiness: REVISE.

## Earns its place?
Yes: stromal expansion (a), the epithelial/EMP findings (f, g) and fibrosis are conceptually the heart of the paper's "fibrotic subgroup" story. a is nearly redundant with the aSMA/fibroblast information in Fig 5. c and e are validation/illustration: c can go to Supp; e can be reduced to a single row or merged with Fig 1. b and d partially redundant (both epithelial composition). f is large (about 45% of the figure) for qualitative evidence. NC print size: f insets and g axis labels small; heatmap c tick labels OK; stars crowd.

## Strengthen
1. g: quantify the fraction of PanCK-low/Vim+ epithelial cells per patient/ROI by stage (boxplot with points); name population, z-score, and n; add test (e.g., trend lesions only).
2. g/f: rule out segmentation spillover (e.g., co-expression with a second epithelial marker such as E-cadherin or SFTPC; distance to stromal cells).
3. f: change caption verbs to observation ("is associated with", "consistent with"); show >= 3 patients per phenomenon or a quantified EMP score.
4. d: add N and CI or move to Supp; merge with b.
5. a/b: print N, name hinges, patient-level aggregation.
6. c, e: move to Supplement or compress.

---

# Review of Figure 4 (image4.png) — microenvironments and interactions

## Metadata
- Panels: 6 (a-f). Types: a schematic; b images (raw/celltype/UTAG); c violins (3); d,e dotplots; f clustered diverging heatmap.
- Load-bearing: c (niche area), f (interaction); d, e carry functional shift claims but are exploratory; a, b are method/illustration.

## Extraction
### a — schematic of UTAG; no data [legible].
### b — 2 ROIs: raw IMC (PanCK red, aSMA yellow, CD3 cyan, CD20 white, CD206 magenta), celltype map, microenvironment map; microenvironment colors (purple, brown, orange, blue, red, green) have no legend [missing]. No scale bar [missing].
### c — violins (with embedded box): "Epithelial/Tumor Micronenvironment" [sic], "Tumor/Stroma Interface", "Tertiary Lymphoid Structure"; y "Area Occupied by Microenvironment (mm2)", linear; ranges 0-0.6, 0-0.22, 0-0.24 [approximate]; medians: Epi/Tumor ~0.11 (N), ~0.29, ~0.28, ~0.31; Interface ~0.03, 0.07, 0.08, 0.10; TLS ~0.005, 0.02, 0.03, 0.04 [approximate]. Violin tails extend below 0 (negative area) [legible]. Stars: **** for N vs lesions; brackets AIS-IAC with * or **. Points not shown; N not shown.
### d — dotplot TLS functional shift: columns N, AIS, MIA, IAC; rows groups by stage brackets (N: CCR4, CD57, CD11b, HLADR; AIS: GZMB, ICOS, CD57, CD206; MIA: CD45RA, CD28, GZMB, TIM3; IAC: CCR7, CD11b, CD45RA, CD27). Dot size = fraction of cells in group, legend 20-100% [legible]; color = Wilcoxon score, diverging blue-white-red, colorbar approx -40 to +40, ticks -25, 0, 25 [legible]. No p-values, no N of cells/ROIs.
### e — dotplot Cluster of Macrophages: rows by stage (N: CD27, CD45RA, CD45RO, CCR4; AIS: CD28, CD45RA, Ki67, CD4; MIA: CD28, LAG3, CD163, Ki67; IAC: CD11b, TIM3, CD45RO, ICOS). Contains lymphocyte markers (CD27, CD28, CD4, CD45RA, ICOS) on "macrophage" cluster [legible].
### f — clustered heatmap "Differential Cell Interaction Between Normal and Tumor": 13x13 cell types; diverging colormap -0.4 to 0.4 [legible]; dendrograms (partially drawn), dotted boxes in black, blue, green, red. Strong positive epi-epi (dark red ~0.4+), strong negative epithelial-like vs B, CD8 T, CD4 T (blue ~ -0.4); T-T, B-CD8/CD4 positive (red box ~0.2-0.3) [approximate]. Interaction metric unnamed, no significance, no N.

## Rubric
c: 1 PASS; 2 FAIL; 3 N/A (violin) but quartile box inside unnamed FLAG; 4 PASS; 5 FLAG (violin KDE tails below zero for an area variable: smoothing artifact exaggerates range); 6 FAIL-ish FLAG (violin without points; n~100/group presumably so fine as distribution); 7 PASS/FLAG (as G6); 8 FLAG (MWU + BH named in caption; pseudoreplication); 9 PASS (BH named); 12 FLAG (area occupied depends on ROI area and tissue coverage; UTAG parameters, number of niches and selection of 3 of N niches not shown).
d: 1 PASS; 2 FAIL (cells/ROIs per stage unstated; cell-level Wilcoxon scores with 1e5 cells are inflated); 4 FLAG (size + color encoding, area on 20-100% scale rated low Cleveland-McGill); 5 PASS (midpoint 0); 7 PASS (diverging RdBu midpoint 0; CVD OK though pale values near 0 hard); 8 FAIL (Wilcoxon score has no p-value or FDR; selection of "top" markers per stage is post hoc); 9 FAIL (many marker/stage tests without stated correction); 12 PASS size legend present and color legend present; selection bias FLAG.
e: same as d; additionally 12 FLAG: macrophage cluster expressing CD28, CD4, CD27, CD45RA suggests lymphocyte contamination (segmentation) or mislabeled cluster; "clusters of macrophages" have no names or cluster IDs.
f: 1 FLAG (axis categorical; metric unspecified); 4 FLAG (color); 5 PASS (symmetric -0.4 to 0.4); 7 PASS (diverging, midpoint 0, but low saturation at +/-0.1); 8 FAIL (no test; "differential" scores shown with no permutation significance); 9 FAIL; 12 FLAG (cell-type labels overlap and partially clipped "Mesenchymal-like"; dendrograms truncated; overlapping dotted boxes of 4 colors reduce clarity); N missing.
b: 12 FLAG (no scale bar, no microenvironment legend, ROIs representative n=2).
Fig-level: 10 FLAG: caption says "dynamics of microenvironment"; panels c, d, e, f are different analyses with little connecting story; 11 FLAG (caption: "functional shift", "interaction", "avoidance" are observational; mostly OK); 13 PASS/FLAG (stage order consistent; palette consistent with Figs 1-3); 14 FLAG (UTAG parameters absent).
Worst axis: items 8/9 on d-f; item 2.

## Red flags
- d, e: cell-level Wilcoxon with huge n; no uncertainty; stage-versus-rest comparison with N having few TLS (area ~0.005 mm2) so N TLS dots derive from very few cells. Marker lists chosen per stage by rank (circular).
- e: lymphocyte markers (CD4, CD28, CD27, CD45RA, ICOS) in macrophage clusters => contamination or mislabeled.
- f: cross-tissue "tumor vs normal" difference only (not stage); interaction scores confounded by composition changes (epithelial density shift).
- c: negative violin tails; "Micronenvironment" typo.
- b: microenvironment colors unlabeled; two ROIs.
- f: "Positive interaction indicates relative proximity" but the sign of the difference (tumor minus normal vs normal minus tumor) is not in the colorbar label.

## Caption-claim alignment
- Verdict: FLAG. Caption claims "Dynamics of microenvironment and cellular interactions". c supports increase in epithelial/tumor and TLS niche area at N to lesion; d-f assert functional shifts and interactions without effect-size or error. The panel that would carry "dynamics" (c) mostly shows N vs lesion step with plateau AIS to IAC except TLS (monotone increase).

## Verdict
- Overall: weak trend. Confidence: medium (all values legible; stat treatment undisclosed).
- Readiness: REVISE.

## Earns its place?
c (TLS and tumor-stroma interface) yes, concise, supports a spatial claim. f has the most interesting spatial finding (epithelial cells avoid lymphocytes in tumor; T-B clustering grows) but needs stats. d/e are dense exploratory dotplots: Supplement-grade. a/b illustrate UTAG (a can go to Supp). At NC print size, d/e row labels and dot color distinctions are small; f labels cut off.

## Strengthen
1. f: add permutation-based significance (mask n.s. cells), name the interaction metric and sign convention, compute at patient level.
2. d, e: replace with patient-level pseudobulk marker comparisons with FDR, or move to Supp; fix macrophage cluster identity.
3. c: use boxplots with points or truncate violin at 0 (cut=0); print N; correct typo.
4. b: add microenvironment legend and scale bar.
5. Add a niche-level analysis connecting niches to the Fig 5 groups (e.g., TLS-rich in G3, fibrotic niche in G4): the link is currently missing.

---

# Review of Figure 5 (image5.png) — patient stratification

## Metadata
- Panels: 5 (a-e). Types: a annotated clustered heatmap; b IMC images; c violins (7); d PCA with ellipses; e stacked bars.
- Load-bearing: e (clinical relevance: IAC probability by radiology and group), c (what defines groups), a (the stratification itself), b (representative images). d is secondary.

## Extraction
### a — heatmap: 122 patients (per legend) as columns clustered by dendrogram into Group 1 (~40), Group 2 (~7), Group 3 (~50), Group 4 (~25) [approximate; from e percentages 32.8/5.7/41.0/20.5]. Annotation rows: Histology, Radiology, EGFR, KRAS, RBM10, TP53, Smoking Status, Gender, Race. Rows: B, CD8 T, CD4 T, T reg, Epithelial-like, Prol. Epithelial, Mesenchymal-like, Fibroblast, Endothelial, Mast, Monocyte, Macrophages, NK, Neutrophil, PMN-MDSC. Colorbar "Relative Density" -2 to 2, blue-white-red diverging [legible]. Patterns: G4 high Mesenchymal-like/Fibroblast/Endothelial, low B/T, high NK/Neutrophil/PMN-MDSC; G3 high B/T/epithelial-like; G1 low most immune; G2 small, mixed. Text: row labels ~6 pt, legend text small [approximate]. Dendrogram linkage/distance not stated [missing]. Genotype bars: EGFR MUT (dark), KRAS, RBM10, TP53 sparse; no summary statistics.
### b — 4 IMC ROIs (G1-G4), "Representative PNS AIS images" per caption; PanCK red, aSMA yellow, CD3 cyan, CD20 magenta; scale 200 um on G4 only [legible]. G4: extensive yellow aSMA; G3: TLS with CD20 magenta; G2: aSMA bands; G1: sparse alveolar.
### c — 7 violins: EMP, Epithelial, Mesenchymal, Fibrosis, Angiogenesis, B&T, Pan-Immune scores; y -4 to 3 (z-scores; unnamed units) [approximate]; groups G1-G4 colored; G4 highest EMP/Mesenchymal/Fibrosis/Angiogenesis (EMP median ~1.3, others ~0-1) and lowest Epithelial (~-1), B&T (~-0.7), Pan-immune (~-0.6); G3 highest Epithelial/B&T. Violin has embedded boxes; no points, no N, no test annotated [missing]. Score definitions absent in caption [missing]. G2 violin truncated/narrow (n~7).
### d — PCA with PC1 21.84%, PC2 9.16%; points N (green), Group 1-4, ellipses per group (green N ellipse, grey G4, pink G3), arrows N to G3 (pink) and N to G4 (black) [legible]. No tick values. Ellipses overlap heavily, G4 ellipse sits between N and G3 and above.
### e — stacked bars P(Histology | Radiology, Group): All Groups, G1 32.8%, G2 5.7%, G3 41.0%, G4 20.5%; x PNS/PS/S; y 0-100 (percent); AIS/MIA/IAC colors [legible]. All Groups PNS: AIS 39%, MIA 48%, IAC 13%; S: 29/17/54% [approximate, matches Fig 1b counts]. G4: PNS IAC ~30%, PS ~60%, S ~80%; G1 PS/S IAC ~12%/25%; G2 bars 100% for single histologies (PNS 50/50 AIS/MIA; PS 50/50 MIA/IAC; S 100% AIS) [approximate]. Y axis label "P(Histology|Radiology,Group)" while the caption says "Conditional probability of IAC". N per bar not shown [missing]. The 52.0% vs 28.5% stat quoted in caption is not on the panel. I verified 28.5% = 35/123; 52.0% = 13/25 for G4 is compatible with 20.5% of 122 = 25. A Fisher exact test (G4 IAC 13/25 vs rest ~22/97) gives p about 0.006 unadjusted, 2-sided [my calculation, approximate, post hoc].

## Rubric
a: 1 FLAG (no axis; legend OK); 2 FAIL (patient N 122 in caption only; group Ns not printed); 4 FLAG (color heatmap; acceptable); 5 PASS (diverging midpoint 0); 7 PASS/FLAG (RdBu OK; annotation palettes many, some pale; Race, Smoking tones brown similar); 8 N/A; 12 FLAG: clustering method/linkage/distance not disclosed, cut height unstated, number of clusters (4) chosen with no justification (no silhouette/gap/stability); 4 groups with G2 ~7 patients; no consensus clustering or bootstrap stability.
b: 12 FLAG (one representative ROI per group; scale bar only on G4; "Representative PNS AIS" but no stated selection criterion; cannot be generalized; legibility of G4 ok).
c: 1 FLAG (score units: z; definitions missing); 2 FAIL; 3 N/A; 6 FLAG (violin with n~7 for G2 with no points); 8 FAIL (no test; and circular: groups defined from the same densities that make up the scores, so differences are guaranteed by construction); 9 FAIL; 12 FLAG (box hinges, KDE tails extend beyond observed data e.g. B&T and Fibrosis). 
d: 1 FLAG; 2 FAIL (points are ROIs; patient mapping unclear); 4 PASS; 5 PASS; 7 FLAG (Group1 pale grey-green and N green similar; Group 2 pale peach; Group 4 dark grey vs Group 3 pink: CVD ok but Group1/Group2 are hard to see); 12 FLAG (ellipses = mean and covariance: overlapping; arrows from N to G3/G4 are drawn by hand not by method). 
e: 1 FLAG (y-axis label "P(Histology|...)" but values in percent, x PNS/PS/S, stacked); 2 FAIL (bar-level N absent: G2 S bar = 100% AIS probably 1-2 patients; G4 PNS ~ few patients); 3 FAIL (no CI on proportions); 4 PASS (stacked bars but 3 categories; the IAC segment is on top, so compare IAC across groups needs common baseline: only the top segment is tough to read across bars? it's at top aligned to 100: IAC=length from top, aligned at the top: OK PASS/FLAG); 8 FAIL (claim 52.0% vs 28.5% has no test; Fisher exact on my calculation p ~0.006 unadjusted for one of 4 groups, chosen post hoc, with no adjustment for radiology; need CMH/logistic regression); 9 FLAG (four groups post hoc); 12 FLAG (compare to deconvolution: sum-to-one PASS, CIs absent).
Fig-level: 10 FLAG: the claim "patient stratification gives information beyond radiology" is visually plausible in e (G4 has more IAC across all radiology strata: PNS 30% vs 13%) but unquantified; 11 FAIL/FLAG: d arrows "Trajectory from normal to Group 3 and Group 4" imply temporal trajectories from cross-sectional data; G4 "fibrosis" and "immune hotness" described as proxies; 13 FLAG (group colors consistent in b, c, d, e headers; but PCA of ROIs from Fig 1e re-used; ROI-vs-patient level unclear); 14 FLAG (clustering parameters, seed).
Worst axis: item 8/9 (circular scores, no tests on e) and item 2 (bar Ns).

## Red flags
- c: circularity: scores computed from the same cell densities used to build groups; statistical differences guaranteed. Present as descriptors, not evidence.
- e: tiny-N bars (G2) shown as 100% bars with equal visual weight; G4 PNS etc. likely n < 10; no CIs.
- e: post hoc grouping, 4 groups, no correction; no adjustment for radiology; no multivariable model; no external validation/cross-validation; potential overfit.
- d: arrows imply trajectory.
- a: Group count (4) chosen without stability analysis; G2 (n~7) is probably a cluster artifact.
- a: genotype annotations (EGFR, KRAS, RBM10, TP53) shown with no result: no enrichment test; if there is no association, say so.
- b: "representative" images but chosen from PNS AIS only; single ROI each; scale bar only in last image.
- a: text size tiny at print.

## Caption-claim alignment
- Verdict: FLAG. Claim (from title): patient stratification based on cellular architecture. Panel e supports "Group 4 (fibrotic) is enriched for IAC within each radiology stratum" visually, and 52.0% vs 28.5% is in the caption. But no test is displayed, strata Ns missing; the claim "IMC subgroups provide information beyond CT" is not tested. The caption never states the fibrosis-vs-CT message that is the paper's strongest.

## Verdict
- Overall: weak trend (directionally consistent, post hoc, small N in subgroups, no tests on the load-bearing panel). Confidence: medium.
- Readiness: REVISE (approaching MAJOR REVISE for e/c as they are the paper's main clinical claim).

## Earns its place?
Yes, this is the highest-impact figure in the set: it is the only one with a translational result (stratification vs CT). It is currently placed last and under-powered visually. b (images) is the best figure-level evidence for the fibrotic subgroup and should be promoted; c can be shortened to 3-4 scores; d is redundant with Fig 1e once recolored. At NC print size, heatmap row and annotation labels and violin titles are too small; e's y-axis label is rotated and overlaps.

## Strengthen
1. e: add N above each bar, 95% CI (Wilson) for IAC fraction, and print the 52.0% vs 28.5% test; add CMH or logistic regression with radiology as covariate for Group 4 vs rest; consider restricting to PNS/PS (the clinically relevant subsolid population).
2. a: report clustering method/linkage/distance, justify k=4 (consensus/stability), merge or flag G2 (n~7); add enrichment tests for genotype annotations.
3. c: reduce to the scores that define the biology (Fibrosis, Mesenchymal, EMP, B&T), label as descriptors (not tested), define scores in caption.
4. d: remove arrows or compute actual pseudotime; or use Fig 1e coordinates colored by group.
5. b: three patients per group or quantified ROI-level fibrosis; scale bar on each.
6. Validate in held-out patients or by cross-validation (even a split) to counter circularity.

---

# Deck-level synthesis

## What the five figures currently do
Fig 1 design + cohort; Fig 2 immune catalog; Fig 3 stroma/epithelium/EMP; Fig 4 niches and interactions; Fig 5 patient groups. The story is built bottom-up (cell types, then compartments, then niches, then patients) and ends with the patient stratification; a reader reaches the paper's novel finding (fibrotic subgroup enriched for IAC within each CT category, in particular G4 PNS AIS lesions) at the last figure. Figs 2-4 are descriptive "N vs lesion" catalogues where most effect is the N to AIS step; the main novelty claims depend on the AIS/MIA/IAC contrasts which are mostly flat. The strongest, rarest-in-literature element is fibrotic/mesenchymal stroma + EMP in radiologically indolent lesions (and its link to IAC), but this is split across Fig 1e (PC2 "fibrotic"), Fig 3 (stroma, EMP), Fig 5 (groups).

## Does the order tell the story best? Is the "lead with fibrotic subgroup vs CT" candidate better?
Recommendation: yes, partially. Leading with the stratification finding makes the paper's message and clinical relevance appear in Figure 1-2 and recasts Figs 3-5 as "what defines each subgroup". Dependency: the groups depend on cell-type definitions (Fig 1c-d), so cell typing must come first, in Fig 1. Proposed order:
1. Fig 1: design, cohort (b), cell types (c, d compressed), PCA (e, recolored by Group). Keep one fibrotic-vs-normal image row. Add radiology-pathology concordance as b.
2. Fig 2 (new, from old 5): patient groups: a heatmap (reduced annotations), b images (promoted; add 2-3 patients), e (probability of IAC by CT category and group, with N, CI, CMH/logistic result), a small version of c (3-4 scores). This is the "headline" figure.
3. Fig 3 (old 3 trimmed): stromal/fibrotic remodeling + EMP, now framed as the biology of Group 4 (add panels showing aSMA/Vim/EMP by group, not only by histology).
4. Fig 4 (old 2 trimmed): immune architecture: Group 3 (B/T-rich, TLS) vs Group 4 (immune-cold, fibrotic). Show lymphocyte and macrophage panels by group and histology; move catalog panels to Supplement.
5. Fig 5 (old 4 trimmed): spatial niches and interactions (c, f), with niche-by-group comparison.
Caveat: if the lead is "fibrotic subgroup vs CT", the paper must show that the groups carry information beyond CT: needs a formal, adjusted test and a validation step. Without them, leading with it exposes the weakest statistics (post hoc clusters, small bars, circular scores) to reviewers first. Reorder only if the CMH/logistic and stability analyses are added; otherwise keep the current build-up but move the Fig 5 preview into the abstract and Fig 1 (PCA colored by group).

## Panel-level triage

| Fig / panel | Action | Rationale |
|---|---|---|
| 1a | Shrink / merge | Schematic; keep but half-size. |
| 1b | Keep; add test name | Cohort composition; anchor for 5e. |
| 1c | Redraw (non-rainbow); compress | Validation; rainbow colormap. |
| 1d | Move to Supp or shrink | Overplotted UMAP, no new finding. |
| 1e | Promote and redraw (color by Group, loadings, ticks) | Only integrative panel; central to fibrosis story. |
| 2a, 2b, 2i | Supp (or Methods) | Infrastructure. |
| 2c (CD8, CD4), 2d | Keep, redraw (patient-level, N) | Core adaptive immune result. |
| 2c (B cells) | Redraw or cut | Median 0 everywhere; show % positive patients or TLS-based. |
| 2e | Cut / Supp | Circular (Treg is CD4 subset) and pseudoreplicated. |
| 2f, 2k | Supp or quantify | Illustrative, pixelated. |
| 2g, 2h | Merge into one boxplot style row or Supp | Bars with unnamed error; redundant. |
| 2j | Keep macrophage/monocyte; rest Supp | Decrease in monocytes is notable. |
| 2l | Keep TAM and M-MDSC only; Supp rest | |
| 2m | Merge to a single M1:M2 ratio panel or Supp; fix label | Mislabeled M1. |
| 3a | Keep; merge with fibrosis score by Group | Stromal expansion is the core. |
| 3b, 3d | Merge into one epithelial-composition panel (Supp) | Redundant. |
| 3c, 3e | Supp | Validation. |
| 3f | Keep, trim to 2 insets; add quantification | EMP evidence; qualitative only. |
| 3g | Promote; quantify per patient | Main EMP evidence. |
| 4a | Supp/Methods | Schematic. |
| 4b | Keep small with legend | Niche example. |
| 4c | Keep (TLS and interface), redraw w/o negative tails | Spatial result. |
| 4d, 4e | Supp; fix macrophage cluster identity | Exploratory, no stats. |
| 4f | Promote with permutation stats | Most novel spatial result (epithelial-lymphocyte avoidance, T-B clustering). |
| 5a | Keep, simplify annotation (drop genotype/race unless informative) | Stratification. |
| 5b | Promote; 2-3 patients per group | Best fibrotic-subgroup evidence. |
| 5c | Trim to 3-4 scores; label as descriptors | Circular. |
| 5d | Merge with 1e | Redundant PCA. |
| 5e | Promote and redraw (N, CI, test, adjusted model) | The headline clinical claim. |

## Cross-figure issues to fix before submission
1. Patient/lesion counts: 123 lesions (1b) vs 122 patients (5a) vs 98 matched normals: reconcile in all legends and add a CONSORT-like flow.
2. Unit of analysis: state ROI vs patient everywhere; aggregate or use mixed models.
3. Stage contrasts: compare lesion stages (AIS/MIA/IAC) with a trend test; present N as reference only.
4. Channel color conventions fixed across figures (PanCK, aSMA).
5. Typography: minimum ~6-7 pt at final width (NC); heatmap labels (1c, 5a), dotplots (4d,e), violin titles (5c) currently below this when shrunk to column width.
6. Figure-level data: source data file, parameters (UMAP, UTAG, clustering) pointers.
7. Overclaim verbs: "ongoing EMP" (3f), "trajectory" (5d), "functional shift" (4d,e): use associative language.

## Overall verdicts
| Fig | Verdict | Readiness |
|---|---|---|
| 1 | weak trend (design figure: acceptable) | REVISE |
| 2 | weak trend | REVISE |
| 3 | weak trend | REVISE |
| 4 | weak trend | REVISE |
| 5 | weak trend (highest-value, under-supported) | REVISE (MAJOR for e statistics) |

No figure is noise-as-signal; none is insufficient info at this resolution. Limitation: reviewed from the docx-extracted PNGs; higher-res PDFs not opened. Hinge definitions, N, and parameters are missing from the figures themselves and may be in Methods (not checked).
