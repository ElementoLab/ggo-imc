# Review of /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig2_v2.png

## Metadata
- Figure path: /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig2_v2.png
- Caption provided: yes (legends_main.md, read only after extraction)
- Target claim provided: derived-from-caption (immune cell densities change across N/AIS/MIA/IAC; Tregs track lymphocyte infiltration)
- Panels: 13 panels: a, b, c (3 subplots), d, e, f, g (2 subplots), h, i, j (4 subplots), k, l (4 subplots), m (2 subplots)
- Plot types per panel: a UMAP; b schematic; c box+strip x3; d box+strip; e scatter+fit lines; f IMC image; g box+strip x2; h box+strip; i UMAP; j box+strip x4; k IMC image; l box+strip x4 (tiny); m box+strip x2
- Load-bearing panel(s): c, d, g, h, j, m (density vs stage); e (Treg-lymphocyte correlation)

## Extraction (Phase 1, literal)

### Panel a - UMAP
- X/Y axis: "UMAP1"/"UMAP2" tiny arrows [approximate]; no ticks (expected)
- Legend: B (yellow), CD4 (blue), CD8 (dark blue); text very small [approximate]
- N: not shown [missing]; Error: none; Stats: none; Scale bar: none
- Trend: three separated clusters; B right, CD4/CD8 left/center

### Panel b - schematic
- Text very small [approximate]; bottom of cell cartoons (FoxP3 cell) appears cut off at y~215 [approximate]
- Contents: B (CD20+), T (CD3+), CD8, CD4, Treg FoxP3; checkmark/cross table for cytokines/checkpoints (IFNg, IL1alpha, GZMB, ICOS, CD25, CCR4, CCR7, PD-1, TIM3). Rotated side labels tiny.

### Panel c - box + strip (B, CD8 T, CD4 T)
- X: categorical N/AIS/MIA/IAC with ROI counts beneath (95/91/87/76), no "n=" label [legible]
- Y: "Cell density (cells/mm²)", linear, B 0-1300, CD8 0-480, CD4 0-600 [legible]; y-label only on first and no shared axis; each subplot own scale
- Colors: N light blue, AIS green, MIA orange, IAC pink [legible]
- Error: box/whiskers, hinge/whisker definition not on panel [missing]
- Stats: **** bracket N-AIS in each; "tumor trend q=0.56 / 0.74 / 0.13" under each [legible]; test not named on panel
- Trend: medians rise N->AIS, plateau after; B medians ~0 in all groups with a few outliers

### Panel d - box + strip (FoxP3+ CD4 T (Treg))
- Y "Cell density (cells/mm²)" 0-65 [legible]; n 95/91/87/76; **** N-AIS; tumor trend q=0.13
- Panel letter d sits directly against the CD4 T subplot of c (tick labels IAC ~x=840, letter x=865) [approximate]

### Panel e - scatter
- X "Cell density (cells/mm²)" 0-900; Y "Treg density (cells/mm²)" 0-90 [legible]
- Title "Treg vs CD4/CD8 T (ROIs, n=349)"; legend CD4 T (blue), CD8 T (orange) placed inside data region over points [legible]
- Annotation text: "ρ: ROI / stage-adj. / within-patient; CD4 T: 0.67/0.42/0.61; CD8 T: 0.67/0.44/0.61" [legible]
- Fit lines (orange, blue) without CI; fit type not stated [missing]; no p-values [missing]
- Heavy overplotting near origin; several points at y=0

### Panel f - IMC image
- Channel header PanCK red, aSMA green, CD4 magenta, CD8 cyan on gray bar; text low contrast, aSMA/CD8 hard to read [approximate]
- On-image labels "Inactive Lymphocytes", "Active Lymphocytes" (white) overlay image; scale bar 200 um [legible]
- Dashed outline of ROI; no definition of how "active/inactive" were assigned

### Panel g - box + strip (Cytokine+ lymphocytes, GZMB+ CD8 T)
- Y "Cell density (cells/mm²)" 0-900 / 0-250; first subplot n 95/91/89/77, second n 95/91/87/76 [legible]
- **** N-AIS both; tumor trend q=0.54, q=0.72 [legible]
- Title says "lymphocytes"; caption says "Cytokine+ T cells" [legible]

### Panel h - box + strip (CTLA4+ Treg)
- Y "Cell density (cells/mm²)" 0-55 (no y-label repeated, ok); n 95/91/87/76; **** N-AIS; tumor trend q=0.23 [legible]
- Sits in same row as g-subplots with no visual separation other than the letter

### Panel i - UMAP
- Axes UMAP1/UMAP2 tiny [approximate]; legend: Macrophage (purple), Mast (violet), NK (light pink), Monocyte (magenta), PMN-MDSC (very pale pink) [approximate]; NK and PMN-MDSC hard to tell apart; NK absent from panel j
- N: not shown [missing]

### Panel j - box + strip (Mast, PMN-MDSC, Monocyte, Macrophage)
- Y "Cell density (cells/mm²)" shown only on first; ranges 0-440, 0-270, 0-350, 0-1000 [legible]; n 95/91/89/77
- Stats: **** (Mast), **** (PMN-MDSC), * (Monocyte), **** (Macrophage), all N-AIS; tumor trend q=0.9, 0.41, 0.2, 0.81 [legible]
- Stray small mark at top-left of axis (x~435,y~1175) [approximate]
- PMN-MDSC: N has high-density outliers; median in N near 0; AIS/MIA/IAC lower than the macrophage-type pattern (declines after AIS)

### Panel k - IMC image
- Channel header CD117 cyan, CD163 magenta, CD15 blue, CD66b white on gray; blue CD15 on dark gray nearly illegible [approximate]
- Arrows: PMN-MDSC (white), Mast Cell (cyan); scale bar 200 um [legible]; stray mark above top-left corner [approximate]
- Image small; large empty area to its right (x 400-770)

### Panel l - box + strip + median line (Alveolar Macrophages, Immature Myeloid Cells, TAMs, M-MDSCs)
- Fonts tiny, y-label "Cell density (cells / mm²)" [approximate]; tick numbers tiny [approximate]
- Colors: N green, AIS yellow/green, MIA orange, IAC red - different from other panels [legible]
- Stacked stat brackets with ***, ****, ** markers crowd/overlap above plots; rightmost "****" in TAMs touches the M-MDSCs plot [approximate]
- Black median-connecting line with dots; n not shown on panel [missing]; test not on panel (caption: Mann-Whitney, uncorrected status unstated)
- Cluster names (Alveolar Macrophages, Immature Myeloid, TAMs, M-MDSCs) do not match labels in i/j

### Panel m - box + strip (non-M2-like CD163-, M2-like CD163+ macrophages)
- Y "Cell density (cells/mm²)" 0-450 / 0-700; n 95/91/89/77 [legible]; **** N-AIS both; tumor trend q=0.92, 0.76 [legible]
- Large blank space right of m

Load-bearing / decorative: c,d,g,h,j,m carry the main claim; e orthogonal; a,i supply cell identity; b schematic; f,k illustrative; l [inferred] orthogonal/mechanism but illegible.

## Rubric
(Panel groups assessed together where identical.)

**c, d, g, h, j, m**
- 1 Axes: PASS - labelled with units, linear; y-label missing on non-leftmost subplots (acceptable, minor)
- 2 N per group: FLAG - ROI counts under ticks but unlabeled ("n=" absent); patient counts only in caption; counts differ between subplots without explanation
- 3 Error/box definition: FLAG - whisker/hinge definition absent on panel and caption
- 4 Channel: PASS
- 5 Lie factor: PASS - zero baseline; but free y per subplot
- 6 Points: PASS - ROI points overlaid
- 7 Palette: FLAG - four stage colors reasonably distinct; not CVD-verified; pastel pink/blue low contrast
- 8 Test: FLAG - test and q family only in caption; "tumor trend" undefined on figure
- 9 Multiple testing: PASS (BH in caption) but FLAG on figure: not stated; non-significant contrasts unmarked so "tested, ns" vs "not tested" ambiguous
- 12 Box plot: FLAG - hinges unnamed; median line invisible when median=0 (B, CD4 N)

**a, i** - 1 FLAG (axes tiny), 2 FAIL (no cell counts), 12 FLAG (no batch/patient-colored counterpart, params undisclosed), 7 FLAG (i: NK vs PMN-MDSC indistinguishable pinks)

**b** - schematic; legibility FLAG (tiny text, apparent cropping)

**e** - 1 PASS; 2 PASS (n=349 in title); 3 FAIL (fit lines with no CI, no stated method, no p); 8 FAIL/FLAG (three rhos unlabeled as to which is which beyond cryptic header; no test/p/q); 12 FLAG (overplotting, legend over data, CD4/CD8 colors reuse the stage palette blue/orange)

**f, k** - scale bars PASS; channel labels FLAG (low contrast; CD15 blue illegible in k); k small with large empty area beside it

**l** - 1 FLAG; 2 FAIL (no n); 8 FLAG (Mann-Whitney, ROI-level, inconsistent with rest of figure); 9 FLAG (correction not stated); 7 FAIL for 13 (palette differs from rest); fonts illegible (FAIL legibility)

**[FIG]**
- 10 Claim legible: FLAG - bracket only N-AIS everywhere; all tumor-trend q are 0.13-0.92 (none significant); reader sees "increase at AIS then plateau", not progression
- 11 Mechanism: PASS - no causal verbs seen in the figure (caption: "Tregs were more common in lymphocyte-infiltrated ROIs" is observational)
- 13 Cross-panel consistency: FAIL - panel l palette and cluster naming differ from c-m; e reuses stage colors for cell types; legend panel letters G/H vs figure g/h (see below)
- 14 Reproducibility: FLAG - UMAP params, whisker definition not given in figure

**Worst axis:** 13 / legibility of panel l, and caption-figure labelling mismatch.

## Red flags
- l: fonts and bracket stack illegible; overlapping significance markers; no n.
- l: different color scheme (green/yellow/orange/red) than stage palette (blue/green/orange/pink) used in c-m.
- l: stats are ROI-level uncorrected-status Mann-Whitney while the rest uses mixed-model BH q; mixed inference in one figure.
- e: legend placed over data; fit lines without CI/method; no p; 3 rho values cryptically labeled; color reuse (CD4=blue = N color, CD8=orange = MIA color).
- g/h/m/j: caption calls boxplots "Barplot"; caption refers to "panel G"/"panel H" (uppercase) for ROI counts (G: 95/91/87/76; H: 95/91/89/77) but figure panels g (two plots with different n: 89/77 and 87/76) and h (87/76) do not map to that; panel m and j have 89/77 so also "H".
- g title "Cytokine+ lymphocytes" vs caption "Cytokine+ T cells".
- c-m: non-significant contrasts (AIS-MIA, AIS-IAC, MIA-IAC) are hidden; only trend q under plot; "tumor trend" is not defined on figure; q format inconsistent (q=0.9, q=0.2 vs q=0.56).
- j: PMN-MDSC and caption claims; NK in UMAP (i) not quantified in j.
- Stray tick-like artifacts near top-left of j and above k.
- b: schematic bottom appears cropped; text tiny.
- d adjacent to c with no gutter; g/h subplot grouping unclear.
- Large blank areas right of k and m, while l is shrunk to illegibility.
- f/k: channel header text low-contrast on gray; CD15 (blue) unreadable.
- Zero-inflated B/CD4 N groups: median line indistinguishable from the axis.

## Caption-claim alignment
- Verdict: FLAG
- Evidence: panels c,d,g,h,j,m show N-AIS jump (****) but every tumor-trend q is nonsignificant (0.13-0.92); caption does not state this is an N vs AIS effect, and caption mislabels boxplots as barplots and G/H.
- Caption "Active lymphocytes were populated towards the bottom left" in f: annotation shows "Active" at left/upper-left; ambiguous.

## Verdict
- Overall: weak trend
- Reasoning: Decision tree branch: N disclosed, test named (in caption), correction stated, individual points shown, axes zero-based, so no noise-as-signal; but only N-AIS contrasts are significant and the progression trend q values are all >0.1, and panel l/e have disclosure gaps. Readiness: REVISE.
- Confidence: medium (c-m legible; a, b, i, k, l partially illegible)

## Strengthen
1. l: enlarge to a legible size (use blank space beside k), harmonize palette with stage colors, define cluster names, add n, or recompute with mixed model.
2. Caption: fix "Barplot" -> boxplot, define whiskers, replace G/H with actual panel letters or per-plot n, resolve "lymphocytes" vs "T cells".
3. c-m: label ticks as "n ROIs", define "tumor trend" on figure, and indicate n.s. (or show all contrasts) so non-bracketed comparisons are not ambiguous.
4. e: move legend off data, change CD4/CD8 colors away from stage palette, label three rho columns clearly with p/CI, show CI on fit lines.
5. a, i, b: enlarge fonts/legends; fix cropping in b; separate NK and PMN-MDSC colors; add n cells.
6. f, k: increase header contrast, brighten CD15, remove stray marks, add gutter between c and d.
