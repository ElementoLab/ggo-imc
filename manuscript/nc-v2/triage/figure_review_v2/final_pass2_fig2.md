# Review of /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig2_v2.png

## Metadata
- Figure path: /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig2_v2.png (1850x2650 PNG; vector source fig2_v2.pdf not opened)
- Caption provided: yes (legends_main.md, Fig. 2 section) plus a 3-line in-figure footnote
- Target claim provided: derived-from-caption (immune lymphocyte and myeloid composition changes with stage in early LUAD; Tregs track CD4/CD8 infiltration; N-to-AIS step in most populations)
- Panels: 13 lettered panels a, b, c, d, e, f, g, h, i, j, k, l, m (c, g, j, l, m contain several sub-plots)
- Plot types per panel: a UMAP; b schematic; c boxplots x3; d boxplot; e scatter + fit lines; f IMC image; g boxplots x2; h boxplot; i UMAP; j boxplots x4; k IMC image; l boxplots x4 with overlaid line; m boxplots x2
- Load-bearing panel(s): c, d, g, h, j, m (stage-wise densities with mixed-model brackets); e (Treg vs CD4/CD8 claim). a, b, f, i, k are context. l is a legacy panel with different statistics.

## Extraction

### Panel a — UMAP
- Plot type: UMAP, lymphocytes
- X axis: "UMAP1" (arbitrary), range n/a, text very small [approximate]
- Y axis: "UMAP2" (arbitrary) [approximate]
- Legend / groups: B (olive-yellow), CD4 (mid blue), CD8 (indigo); legend text ~4 pt [approximate]
- Colorbar: none
- N / sample size: not shown on panel [missing]
- Error representation: none
- Statistical annotations: none
- Scale bar: none
- Other: panel occupies about 12% of figure width; large empty area to the right of legend
- Visible trend: three separated clouds (B right, CD4 upper left, CD8 centre) [legible]

### Panel b — schematic
- Plot type: schematic
- Axes: none
- Legend / groups: cell icons; green check / red X tables for cytokines (IFNg, IL1alpha, IL1beta, IL23R, IL23p19) and checkpoints (GZMB, ICOS, CD25, CCR4, CCR7, PD-1, TIM3) [approximate]
- N: n/a; Error: n/a; Stats: none; Scale bar: none
- Other: sub-headers "Cytokine+ labeling" and "Immune checkpoint+ labeling" sit tight and nearly touch; rotated side labels ("Cytokines", "Inflammatory chemokines and checkpoints", "Regulatory checkpoints") are ~3-4 pt [approximate]; gene lists ~4 pt
- Visible trend: n/a

### Panel c — boxplots, 3 sub-plots (B, CD8 T, CD4 T)
- Plot type: box + jittered points
- X axis: categorical N, AIS, MIA, IAC; n under each tick (95, 91, 87, 76) plus "n = ROIs" [legible]
- Y axis: "Cell density (cells/mm²)" on B only; "cells/mm²" on CD8 T, CD4 T; linear; B 0-~1300, CD8 0-~470, CD4 0-~620 [legible]
- Legend / groups: stage colors N blue, AIS pale yellow, MIA orange, IAC red [legible]
- N: 95/91/87/76 ROIs [legible]; patient counts not on panel [missing]
- Error representation: box = IQR, whiskers per legend 1.5xIQR; not named on panel, named in footnote [legible]
- Statistical annotations: bracket N-AIS "****" in all three; under each plot "tumor trend (AIS<MIA<IAC) q = 0.56 / 0.74 / 0.13" [legible]
- Scale bar: none
- Other: B-panel N box collapsed at 0 (no visible box or median); one outlier ~1300 in B
- Visible trend: large N-to-AIS step; AIS, MIA, IAC roughly plateau or rise slightly (CD4 T median ~240 to ~320) [approximate]

### Panel d — boxplot (FoxP3+ CD4 T, Treg)
- Plot type: box + points
- X axis: N/AIS/MIA/IAC with n 95/91/87/76 [legible]
- Y axis: "Cell density (cells/mm²)", linear, 0-~65 [legible]
- Legend: stage palette [legible]
- N: 95/91/87/76 [legible]
- Error: IQR/1.5xIQR per footnote [legible]
- Stats: N-AIS "****"; trend q = 0.13 [legible]
- Other: title is nearer to the plot than to the "d" letter; letter sits above-left of title
- Visible trend: medians ~1, ~5, ~8, ~10; IQR overlap among AIS/MIA/IAC [approximate]

### Panel e — scatter + regression lines
- Plot type: scatter, Treg vs CD4 (purple) and CD8 (teal) density, ROI-level
- X axis: "CD4 or CD8 T density (cells/mm²)", linear, 0-~900 [legible]
- Y axis: "Treg density (cells/mm²)", linear, 0-150 [legible]
- Legend: CD4 T purple, CD8 T teal [legible]
- N: title "ROIs, n=349" [legible]
- Error: none on lines (no CI band) [missing]
- Stats: text "Spearman rho: ROI | stage-adj. | within-patient; CD4 T: 0.67 | 0.42 | 0.61; CD8 T: 0.67 | 0.44 | 0.61; ROI-level p < 1e-46 (descriptive)" [legible]
- Other: two straight lines starting near the origin; fit type not stated; points heavily overplotted near 0-400 x; y axis extends to 150 while data reach ~65 (space reserved for text)
- Visible trend: both lines rise to ~45-55 at x = 900 [approximate]

### Panel f — IMC image
- Plot type: IMC composite with dashed ROI annotations
- Axes: none
- Legend: header strip "PanCK (red), aSMA (green), CD4 (magenta), CD8 (cyan)" printed in channel colors on grey [approximate]; labels "Inactive Lymphocytes", "Active Lymphocytes"
- N: single ROI
- Scale bar: "200 um", white, lower right, ~29 px long vs ~139 px core width in rendered view [approximate]
- Other: green and cyan key text on grey is low contrast; annotation text over busy tissue
- Visible trend: n/a

### Panel g — boxplots, 2 sub-plots (Cytokine+ lymphocytes (H), GZMB+ CD8 T (G))
- X: stage; n 95/91/89/77 (cytokine) and 95/91/87/76 (GZMB) [legible]
- Y: "Cell density (cells/mm²)" (first), "cells/mm²" (second); linear [legible]
- Stats: N-AIS "****" both; trend q = 0.54, 0.72 [legible]
- Other: titles contain "(H)" and "(G)", which are IMC panel names but read as figure panels g/h
- Visible trend: N-to-AIS step, then flat or slight rise [approximate]

### Panel h — boxplot (CTLA4+ Treg (G))
- X: stage; n 95/91/87/76 [legible]
- Y: "cells/mm²", 0-~55 [legible]
- Stats: N-AIS "****"; trend q = 0.23 [legible]
- Other: letter "h" is placed over this single plot, at a different height from "g"
- Visible trend: medians ~1, ~5, ~6, ~8; wide overlap [approximate]

### Panel i — UMAP (myeloid)
- X/Y: "UMAP1/UMAP2", tiny [approximate]
- Legend: Macrophage (purple), Mast (light pink-violet), NK (pink), Monocyte (magenta), PMN-MDSC (very pale pink); ~4 pt [approximate]
- N: not shown [missing]; Error/Stats: none
- Other: pale clusters at top edge and the right faint region of the plot are nearly invisible on white
- Visible trend: macrophage cloud dominant; smaller separate clusters

### Panel j — boxplots, 4 sub-plots (Mast, PMN-MDSC, Monocyte, Macrophage)
- X: stage; n 95/91/89/77 [legible]
- Y: "Cell density (cells/mm²)" first, "cells/mm²" others; linear [legible]
- Stats: N-AIS "****" Mast, PMN-MDSC, Macrophage; "*" Monocyte; trend q = 0.90, 0.41, 0.20, 0.81 [legible]
- Other: Macrophage and PMN-MDSC N boxes have median at/near 0
- Visible trend: Mast, Monocyte, Macrophage rise N to AIS; PMN-MDSC peaks AIS then declines [approximate]

### Panel k — IMC image
- Legend: header "CD117 (cyan), CD163 (magenta), CD15 (blue), CD66b (white)" on grey; blue and magenta text low contrast [approximate]
- Annotations: arrows "PMN-MDSC" (white), "Mast Cell" (cyan)
- Scale bar: "200 um", ~30 px vs ~155 px core width [approximate]
- Other: a column of tiny stray dash/dot fragments at the right edge of the image (x~283) [approximate]
- N: single ROI

### Panel l — boxplots with overlaid line, 4 sub-plots (Alveolar Macrophages, Immature Myeloid Cells, TAMs, M-MDSCs)
- X: N/AIS/MIA/IAC; no n shown [missing]
- Y: "Cell density (cells / mm²)" on first only; four different y ranges (0-300, 0-700, 0-700, 0-500) [legible]
- Error: box/whiskers; black line connecting stage points (statistic unnamed: mean or median) [inferred]
- Stats: 3-6 stacked horizontal bracket lines per sub-plot with stars (***, ****, **, *) at tiny size; endpoints ambiguous; some stars cut off or collide at right edge (TAMs, M-MDSCs) [approximate]
- Other: fonts ~5 pt, smaller than every other panel; sub-plots tightly packed
- Visible trend: Alveolar macrophages fall N to AIS; Immature myeloid and TAMs rise sharply N to AIS; M-MDSCs rise gradually [approximate]

### Panel m — boxplots, 2 sub-plots (non-M2-like CD163-, M2-like CD163+ macrophages)
- X: stage; n 95/91/89/77 [legible]
- Y: "Cell density (cells/mm²)" first, "cells/mm²" second [legible]
- Stats: N-AIS "****" both; trend q = 0.92, 0.76 [legible]
- Other: M2-like N box shows no visible median (at 0); the panel "m" letter sits at x~22, left of all other letters
- Visible trend: M2-like rises N to AIS (~0 to ~230) then flat; non-M2 modest rise (~30 to ~75) [approximate]

Load-bearing roles: c, d, g, h, j, m = (a) main claim (stage-wise density); e = (b) orthogonal; f, k = (c) illustrative examples; a, i = (e) context/validation; b = (e) schematic; l = (d) legacy validation.

## Rubric

### Panel-level (summarised across sub-plots)
- c/d/g/h/j/m
  - 1 Axes: FLAG, units present, but y label alternates between "Cell density (cells/mm²)" and "cells/mm²" within a row; scale (linear) not stated.
  - 2 N: PASS for ROIs (under ticks); FLAG for patient counts (legend only).
  - 3 Error: PASS, box = IQR, whiskers 1.5xIQR (footnote).
  - 4 Channel: PASS, position on common scale.
  - 5 Lie factor: PASS, zero baselines.
  - 6 Points: PASS, individual ROIs overlaid.
  - 7 Palette: FLAG, stage palette pale yellow vs orange differs weakly for deuteranopia; not verified.
  - 8 Test: PASS, mixed model with patient random intercept, Wald contrasts (footnote/legend).
  - 9 Correction: PASS, BH named.
  - 12 Box plots: FLAG, zero-inflated N groups (c-B, g-GZMB, m-M2) have collapsed boxes with no visible median.
- a, i (UMAP)
  - 1 FLAG, axes ~4 pt. 2 FAIL, N cells not disclosed. 7 FAIL for i, since Mast/NK/PMN-MDSC pale pinks are not distinguishable. 12 FLAG, no parameters or batch-coloured counterpart, legend illegible at print size.
- b: N/A for most items; FLAG on legibility (3-5 pt text, crowded sub-headers).
- e
  - 1 PASS. 2 PASS (n=349). 3 FLAG, no CI on fit lines. 4 PASS. 5 PASS. 8 FLAG, Spearman reported but fit lines are of an unnamed type (appear to start at origin). 12 FLAG, overplotting; p<1e-46 shown although ROIs are non-independent (flagged "descriptive", acceptable). 7 FLAG, colours differ from panel a (see 13).
- f, k: 12 FLAG. Scale bars present; key text low contrast; cores show different scale bar/core ratios although declared the same ROI; stray fragments beside k.
- l
  - 1 FLAG. 2 FAIL, no n on panel. 3 FAIL, overlaid line statistic unnamed. 8 FLAG, Mann-Whitney named only in legend. 9 FAIL, no correction stated for ~4-6 pairwise tests per sub-plot (the footnote's "BH q<0.05" contradicts it). 12 FAIL, brackets stacked, ambiguous and clipped; fonts illegible at print size.

### Figure-level
- 10 Caption claim legible: FLAG. Panels c/d/g/h/j/m show a large N-to-AIS step with plateau; the "tumor trend" q is 0.13-0.92 in every sub-plot, so no progression claim is supported. Legend must not imply AIS<MIA<IAC.
- 11 Mechanism vs observation: FLAG. Legend e: "consistent with Treg accumulation alongside effector infiltration" (acceptable hedge). f: "Active lymphocytes lay towards the lower left... near tumor cells" is an observation from one ROI.
- 13 Cross-panel consistency: FAIL. (i) Cell-type colours differ between a and e (CD4 blue in a, purple in e; CD8 indigo in a, teal in e). (ii) B's olive-yellow in a is the AIS colour of the stage palette. (iii) Panel letters are misaligned (see Red flags). (iv) "(G)"/"(H)" in titles collide with panel letters g/h. (v) Font sizes vary (l ~5 pt versus ~14 pt elsewhere). (vi) Y-label wording alternates.
- 14 Reproducibility: FLAG. UMAP parameters, seed and software are not visible; the legend gives the model but not code or data pointers. Not checkable from the figure.

Worst axis: 13 (cross-panel consistency) and panel l (items 2, 9, 12).

## Red flags
- Panel l: legacy panel with Mann-Whitney on ROIs (pseudoreplication) beside mixed-model panels; stacked brackets lack labelled endpoints; stars clipped or colliding at the TAMs/M-MDSCs right edge; ~5 pt text; no n; unexplained overlaid line. Footnote's BH q rule does not apply to this panel.
- Panels c-m: all "tumor trend" q-values are non-significant (0.13-0.92); only N-AIS is bracketed. N-AIS is not a tumour-progression contrast (normal vs. lesion), so the "progression" framing is unsupported.
- Panels g/h titles "(H)"/"(G)" collide with panel letters g/h (e.g. "Cytokine+ lymphocytes (H)" in panel g, "CTLA4+ Treg (G)" in panel h).
- Panels f/k: declared the same ROI, but scale-bar/core-width ratio differs (~0.21 vs ~0.19) and the cores render at different sizes (~139 vs ~155 px) [approximate]; verify against the native TIFFs.
- Panel k: stray dash/dot fragments to the right of the image (likely remnants of a removed key).
- Panels f/k: header key colours (green, cyan, blue, magenta on grey) are low contrast; text labels over tissue are hard to read.
- Panel a/e colour conflict (CD4/CD8 hues change between panels); the B colour reuses the AIS yellow.
- Panel i: Mast/NK/PMN-MDSC pale pinks nearly indistinguishable; NK appears in the UMAP legend but is not quantified in j.
- Panel e: fit lines of unnamed type apparently forced through the origin, no CI; a Spearman correlation is paired with linear lines.
- Panel letters: c at y~348 vs d at ~325 vs e ~348; f ~765, g ~730, h ~705; k ~1530 vs l ~1490; m at x~22 vs others at x~57-97. Letters a/b/f/i/k are well left of the plots while g/j/l letters float at x~390-495.
- Layout: large white bands between row a/b and row c (~140 px) and below row k/l (~150 px); a and i are tiny relative to space; plot widths differ per row (c narrow, g/j wide).
- Footnote: "from the original figure" is draft language; says "Panels ... l are image panels" while l is a plot; the footnote sits very close to the bottom edge and covers only ~70% of the width; duplicates the legend.
- "tumor trend ... q = " lines sit ~50 px under the n labels, detached from their plot; no "ns" label so readers cannot tell significance.
- N-group boxes with median 0 (c-B, g-GZMB, m-M2, j-PMN-MDSC) have no visible median line.
- Stage abbreviations (N, AIS, MIA, IAC) are not defined on the figure.

## Caption-claim alignment
- Verdict: FLAG
- Evidence: Panels c/d/g/h/j/m show the N-to-AIS step with brackets matching the legend (only significant contrasts bracketed; BH q). n per stage matches the legend counts (95/91/87/76 for panel G; 95/91/89/77 for panel H), checked for all series. Legend says brackets cover N-AIS, AIS-MIA, MIA-IAC, AIS-IAC but only N-AIS ever appears, which is consistent but leaves the reader unsure whether the other contrasts were tested. The legend asserts a "tumor trend" test, yet every trend q is >0.1 and not flagged as non-significant. Panel l statistics contradict the figure-wide BH statement.
- Not a FAIL: nothing in the panels clearly contradicts the legend's data claims, but the legend should state explicitly that no AIS-to-IAC progression trend was significant.

## Verdict
- Overall: weak trend
- Reasoning: Decision-tree branch: error structure named, N disclosed, appropriate patient-aware model with BH correction, no truncated axes, so the N-to-AIS increases are a real signal in the load-bearing boxplots (c, d, g, h, j, m). But the progression claim (AIS<MIA<IAC) is not supported, as all trend q-values are 0.13-0.92 with overlapping IQRs. That makes it a weak trend for progression; honest framing requires "increase at the normal-to-AIS transition, plateau thereafter". Panel l and cross-panel inconsistencies add localized defects. Readiness: REVISE (not MAJOR REVISE; no caption-claim FAIL).
- Confidence: medium. Load-bearing numeric fields are [legible]; UMAP/schematic/panel l fields are [approximate].

## Strengthen
1. Panel l: redo with the same patient-aware mixed model and BH correction as the other panels, or drop it. Label bracket endpoints (or show only q<0.05 N-AIS-style brackets), enlarge fonts to match the rest, add n, name the overlaid line statistic.
2. Rename "(G)"/"(H)" in panel g/h titles to "IMC panel G/H" (or move to a footnote) to avoid collision with panel letters; reconsider why g and h are split where they are.
3. Unify cell-type colours across a, e, and i (CD4/CD8/B), and avoid re-using stage-palette hues for cell types; make the Mast/NK/PMN-MDSC colours in i distinguishable and CVD-safe.
4. Verify and unify scale bars on f and k (declared same ROI): same core size and bar length; remove stray fragments right of k; raise contrast of key header text.
5. Align panel letters on a common grid (same left margin, same baseline per row); fill the white bands (enlarge a, b, i) or tighten row spacing; make font sizes consistent (b, a/i legends, l).
6. Make "tumor trend" results readable: append "ns" or move into the plot, shrink the gap to the n labels, and reword the legend to say that no progression trend was significant.
7. Panel e: name the fit (OLS/through origin?), add CI, tone down overplotting (alpha, hexbin), trim y-axis to the data; drop "bar" wording "from the original figure" in the footnote and keep the footnote to what the legend lacks.
