# Review of /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig3_v2.png

## Metadata
- Figure path: /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig3_v2.png (PDF source not opened; PNG 1850x2013 reviewed, plus zoomed crops of panel f)
- Caption provided: yes (Fig. 3 section of legends_main.md)
- Target claim provided: derived-from-caption (title: "Characterization of stromal, epithelial, and tumor cells in early-stage LUAD"; g: PanCK-/Vimentin+ population increases in invasive stages, "consistent with EMP")
- Panels: 7 panels: a, b, c, d, e, f (3 cores, 4 insets), g
- Plot types per panel: a boxplot+points (3 plots); b boxplot+points (3 plots); c heatmap with annotation bar; d stacked bar; e IMC tissue overlay (3 cores); f IMC overlays with zoom insets; g 2D KDE plots (4 stages)
- Load-bearing panel(s): a, b (quantitative stage comparisons, the only panels with statistics); f and g (carry the EMP narrative, qualitative or descriptive only)
- Note: the legend contains unresolved "[AUTHOR TO CONFIRM BEFORE SUBMISSION]" tags (d cell numbers; f keys). The figure PNG also carries an embedded mini-caption.

## Extraction

### Panel a — boxplot + jittered points (3 sub-plots: CD31+, aSMA+, Vimentin+ cells)
- Plot type: box (median, IQR, 1.5xIQR whiskers) with individual ROI points
- X axis: categories N / AIS / MIA / IAC with n per group printed under each tick (95/91/87/76), categorical [legible]
- Y axis: "Cell density (cells/mm²)" on the first plot only; "cells/mm²" on the other two, linear, ranges ~0-520 / ~0-780 / ~0-750 [approximate]
- Legend / groups: N blue, AIS pale yellow, MIA orange, IAC red/salmon; no legend, x-ticks label groups [legible]
- Colorbar: none
- N / sample size: "n = ROIs" 95/91/87/76 under ticks [legible]
- Error representation: boxes = IQR, whiskers 1.5xIQR, named only in embedded mini-caption and legend [legible]
- Statistical annotations: brackets only. CD31: N-AIS ****; aSMA: N-AIS ****; Vimentin: N-AIS ****, AIS-IAC ****, MIA-IAC **. Text under each plot: "tumor trend (AIS<MIA<IAC) q = 0.63 / 0.06 / 1.2x10^-5" [legible]
- Scale bar: none
- Other annotations: plot titles (CD31+ cells etc.); the "a" letter sits ~75 px below the title row [legible]
- Visible trend: N median ~100-110 (CD31), ~100 (aSMA), ~190 (Vim); AIS roughly 1.8-2.8x N; MIA and IAC progressively higher for Vimentin (~340 to ~410) [approximate]
- Role: (a) carries the stromal claim [inferred]

### Panel b — boxplot + jittered points (RAGE+ epithelial-like (H), PanCK+ tumor-like (H), PanCK+Ki67+ tumor-like (G))
- Plot type: as a
- X axis: N/AIS/MIA/IAC; n = 95/91/89/77 (RAGE, PanCK; panel H), 95/91/87/76 (Ki67; panel G) [legible]
- Y axis: "Cell density (cells/mm²)" first plot, "cells/mm²" others; ranges ~0-1700 / ~0-2700 / ~0-280 [approximate]
- Legend / groups: same stage palette [legible]
- N / sample size: n = ROIs under ticks [legible]
- Error representation: IQR/1.5xIQR (legend only) [legible]
- Statistical annotations: RAGE: N-AIS ****, AIS-IAC *; PanCK: N-AIS ****, AIS-IAC *, MIA-IAC *; Ki67: N-AIS ****. Trend text: "tumor trend (AIS<MIA<IAC) q = 0.12 / 0.10 / 0.98" [legible]
- Other annotations: titles carry "(H)" / "(G)" suffixes (IMC panel names) [legible]
- Visible trend: RAGE median falls N ~300 to AIS ~100, then rises to IAC ~160; PanCK rises N ~500 to AIS ~1250, then falls to IAC ~1030; Ki67 N ~10 to AIS ~50, flat after [approximate]
- Role: (a) with a; carries the epithelial/tumor claim [inferred]

### Panel c — heatmap
- Plot type: heatmap, rows PanCK/RAGE/SFTPC, columns = cells, top annotation bar (indigo / brown / pink)
- X axis: cells, not labeled, no count [missing]
- Y axis: PanCK, RAGE, SFTPC [legible]
- Legend: indigo PanCK+, brown RAGE+, pink PanCK+, SFTPC+ [legible]
- Colorbar: "z-scored expression" 0 to 2 (label at 11 px, displaced to the lower right, under the "e" letter), viridis-like sequential [legible]; midpoint n/a; negative z-scores are not represented in the 0-2 range [approximate]
- N: not shown; error: none; stats: none; scale bar: none
- Trend: the RAGE+ block is high on RAGE; the pink block is high on SFTPC, with PanCK present across rows [approximate]
- Role: (d) validates the phenotype definitions [inferred]

### Panel d — stacked bar
- Plot type: 100% stacked bar by stage
- Y axis: "Fraction of epithelial cells" 0-1.00 [legible]; X: N, AIS, MIA, IAC [legible]
- Legend: none on the panel (colors as in c) [missing]
- N: not shown (legend contains an unresolved placeholder) [missing]
- Error: none; stats: none
- On-panel annotations: percentages in bars. PanCK+: 40.9/55.1/58.1/64.1; RAGE+: 30.1/16.4/14.2/8.2; PanCK+SFTPC+: 29.0/28.5/27.7/27.7. Each column sums to 100.0 [legible]
- Role: (b) orthogonal confirmation of the epithelial shift [inferred]

### Panel e — IMC overlays, 3 cores
- Plot type: image, 3 cores in one black strip; titles "Adjacent Normal", "Initiation", "Progression"
- Key: one small gray box over the first core reading "RAGE SFTPC PanCK" in blue/green/red (blue and green low-contrast on gray) [approximate]
- Scale bar: a single "200 um" bar at the lower right (~38 px; core diameter ~210 px, i.e. ~1.1 mm) [approximate]
- Stats/N: none; no stage mapping (AIS/MIA/IAC) and no core IDs [missing]
- Visible: normal = blue-dominant thin septa, initiation = mostly red outlines, progression = red with green/yellow admixture [approximate]
- Role: (d) validates/illustrates c-d [inferred]

### Panel f — IMC overlays with insets (3 cores, 4 insets)
- Plot type: image
- Keys (gray boxes): core 1 "PanCK Vim aSMA / CD3 CD20 CD163"; core 2 "PanCK Vim aSMA / CD163"; core 3 "PanCK Vim / Ki-67" [legible]
- Inset titles: "Basal Gain of Vimentin"; "Loss of Polarization"; "Loss of Polarization & Epithelial Detachment"; "Basal Gain of Vimentin & Epithelial Detachment in Aggregate" [legible]
- Scale bars: cores "200 um" ~77 px (core 1), ~62 px (core 2), ~75 px (core 3); insets "50 um" (~65 px, core 1), "50 um" (~69 px, core 2 small), "100 um" (~62-77 px, core 2 large), "50 um" (~53-60 px, core 3) [approximate, measured from the PNG]
- Other: white dashed ovals in inset 1 (unexplained); 4 white arrowheads in inset 3 (unexplained); dashed connector lines; core 3 is a partial (non-circular) core [legible]
- N: one core per phenotype; no selection criteria [missing]; stats: none
- Role: (c) mechanism/illustration of the EMP claim [inferred]

### Panel g — 2D KDE by stage
- Plot type: filled KDE contours, 4 sub-panels (N, AIS, MIA, IAC)
- X: "PanCK" (single shared label), ticks -2.5/0/2.5, linear, units not stated (presumably z-scored) [approximate]
- Y: "Vimentin" ticks -2/0/2, on the first sub-panel only [legible]
- Legend / colorbar: none for density (the legend says darker = denser); yellow-to-dark-red sequential [missing]
- Annotations: dashed gray box (PanCK<0, Vim approx -1.5 to 2.2); triangular "Disease Progression" wedge below [legible]
- N cells per stage: not shown [missing]; stats: none (legend: "descriptive")
- Visible: a second mode inside the dashed box is absent or faint in N, faint in AIS, and clear in MIA and IAC; the main mode is at PanCK ~ +1, Vim ~ -0.5 to -1 [approximate]
- Role: (b) supports the EMP narrative [inferred]

## Rubric

### Panel a
- 1. Axes labeled with units and scale: FLAG. Only the first plot carries "Cell density (cells/mm²)"; the others say "cells/mm²" at a smaller size; linear scale inferable.
- 2. N per group: PASS. Per-tick ROI counts plus "n = ROIs"; patient counts are in the legend only.
- 3. Error representation: PASS. IQR/1.5xIQR boxes plus points (named in the legend and the embedded text).
- 4. Channel: PASS. Position on a common scale.
- 5. Lie factor: PASS. Zero-based y axes.
- 6. Points when n<30: PASS (points shown, n~90).
- 7. Palette: FLAG. The AIS pale yellow and MIA orange boxes are close in lightness and weakly separable for CVD readers (no other redundant cue).
- 8. Test named: FLAG. The test is described in the legend (linear mixed model, patient random intercept, Wald contrasts) but nothing on the panel says so. The pairwise set is N-AIS, AIS-MIA, MIA-IAC, AIS-IAC; the absence of N-MIA/N-IAC is not explained.
- 9. Multiple testing: PASS. BH q, stated in the legend and the mini-caption.
- 12. Box/violin best practice: PASS. Hinges and whiskers are named.

### Panel b
- 1: FLAG (same label inconsistency as a).
- 2: PASS. The n differs by sub-panel (89/77 for H, 87/76 for G), consistent with the legend.
- 3: PASS. 4: PASS. 5: PASS. 6: PASS.
- 7: FLAG (same as a).
- 8: FLAG. The test is not on the panel. The "tumor trend (AIS<MIA<IAC)" label is a fixed hypothesis string, but the data go the other way for PanCK+ (AIS ~1250 to IAC ~1030, with * brackets) and the sign is not given. The reader sees a significant AIS-IAC bracket next to q = 0.10-0.12 and cannot reconcile them without an explanation.
- 9: PASS.
- 12: FLAG. Titles carry "(H)" / "(G)", which collides with the panel letter g and is undefined on the figure.

### Panel c
- 1: FLAG. The columns (cells) are unlabeled and there is no cell count; the colorbar label is tiny and displaced.
- 2: FAIL. No cell count anywhere.
- 3: N/A. 4: FLAG (color hue encodes the quantity; acceptable for a heatmap). 5: FLAG. The scale is 0-2, so negative z-scores are clipped or hidden and a z-score is not shown with a pivot.
- 7: PASS. Viridis-like scale.
- 8, 9: N/A.
- 12: FLAG. Scaling is stated (z-scored) but the clustering or ordering method is not; the "z-scored expression" label is detached from the colorbar.

### Panel d
- 1: PASS. 2: FAIL. N cells per stage is absent (a placeholder is still in the legend). 3: FAIL. Proportions have no CI (acknowledged in the legend). 4: PASS (length). 5: PASS.
- 7: FLAG. Purple/brown/pink is distinct but there is no key on the panel; the reader must go to c.
- 8, 9: N/A. No test is applied although the text implies a shift (PanCK+ 41% to 64%).
- 12: FLAG. The stacked-bar best-practice sub-check (CI / point estimate stated) is partially unmet.

### Panel e
- 1: N/A. 2: FAIL. Number of cores and patients are not given; one core per class.
- 7: FLAG. The blue (RAGE) channel on black is poorly visible, and the key text is blue/green on gray.
- 12: FLAG. A scale bar is present (one bar for three cores, plausible at ~1 mm per core), but the stage mapping (AIS/MIA/IAC) is not given and core selection criteria are absent.

### Panel f
- 12: FLAG. Scale bars are present and the core 1 and core 3 insets are self-consistent (core 1 box ~290 um vs inset ~283 um). The core 2 bars look inconsistent (see Red flags). The anti-duplication/representativeness check is not possible: one core per phenotype with no quantification.
- 7: FLAG. Red/green is the main contrast (a CVD problem); the white key text for CD20/Ki-67 and the cyan CD3 are low-contrast on the gray key boxes.
- 2: FAIL. No number of cores or patients showing the phenomenon.

### Panel g
- 1: FLAG. The x label is shared, units are not stated, and the y label appears once.
- 2: FAIL. No cell counts.
- 4: FLAG. Density encoded in color and contour with no scale.
- 5: PASS.
- 12: FLAG. No density colorbar; the dashed box is hand-placed and its content is not quantified (fraction of cells inside the box per stage would be a positional encoding).

### Figure-level
- 10. Caption claim legible from the panel: FLAG. The a/b trends are visible. The EMP claim rests on single cores in f with interpretive titles and on the descriptive g, with no quantification; "consistent with EMP" is hedged.
- 11. Mechanism vs observation: FLAG. "Basal Gain of Vimentin", "Loss of Polarization" and "Epithelial Detachment" are mechanistic/process labels on single static images; "plasticity" is inferred. No causal anti-phrase from the list is used.
- 13. Cross-panel consistency: FLAG. The stage palette (a, b) is not used in c-g; legend-justified for c-d. Green means vimentin in f but SFTPC in e; brown/indigo/pink in c-d vs RAGE blue in e. The panel letters are not aligned (see below). Fonts and sizes are inconsistent.
- 14. Reproducibility: FLAG. Statistical model details are in the legend; no data/code pointer on the figure (acceptable for a Nature-family main figure if in Methods). Unresolved placeholders are present.

**Worst axis:** Item 2 (N missing for c, d, e, f, g) and the unresolved placeholders; then scale bar consistency in f (core 2).

## Red flags
- f (core 2, middle row): scale bars look inconsistent with the insets. Core bar "200 um" is ~62 px, against ~75-77 px on cores 1 and 3 drawn at the same display diameter (cores would be ~1.16 mm vs ~0.97 mm). The large dashed box (~182 px wide) implies ~490-590 um from the core bar, but the large inset (258 px, "100 um" bar ~62-77 px) spans ~340-420 um. The small box (~90 px) implies ~240-300 um, but the small inset (183 px with a "50 um" bar ~65-69 px) spans only ~130-140 um (about 2x discrepancy). Either the inset is not a crop of the box drawn, or a bar is wrong. Verify numerically against the TIFFs.
- f (core 1, inset 1): the "50 um" label at the lower right runs against or past the inset edge (text clipped or touching).
- f (all cores): scale bars strike through their own labels ("200 um", "100 um", "50 um"); the bar is drawn through the lower part of the text.
- f (core 2 large inset): the white title "Loss of Polarization & Epithelial Detachment" is over bright tissue (low contrast, partly illegible) with dashed connector lines running through it. The core 2 connectors cross each other.
- f: inset titles sit over image area for insets 2 and 4 but above the image for 1 and 3; the "Loss of Polarization" label sits immediately below inset 1 and could be read as belonging to the core 1 inset.
- f: the panel letter "f" touches the top-left of the core 1 key box and is not aligned with the other letters.
- f: unexplained graphical elements (white dashed ovals in inset 1; four arrowheads in inset 3) are not described in the legend.
- f, e: key boxes are gray with low-contrast text (green "Vim", white "CD20", blue "RAGE", cyan "CD3"); in e the key text is barely legible and the key box overlaps the core.
- f: single core per phenotype, no quantification; "Basal Gain of Vimentin" etc. are interpretive labels.
- a/b: y-axis label inconsistent (full label only on the first plot, shorter at smaller size on the others).
- a/b: panel letter placement is inconsistent: "a" sits below the title row, "b" sits between the title row and the plots; c and e are indented and d, f, g at various x positions.
- a/b: the "tumor trend (AIS<MIA<IAC)" string is the same for all six plots even when the data run the other way (b PanCK+: decreasing; the q is for a one-directional label). Also located ~100 px below the axis with large empty gaps (wasted vertical space of roughly 12% of the figure height around the a-b rows).
- b: significant AIS-IAC pairwise brackets (RAGE *, PanCK *) sit beside non-significant trend q (0.12, 0.10) without explanation.
- b: titles "(H)" / "(G)" read as figure-panel references and collide with panel g.
- c: colorbar 0-2 only; its label "z-scored expression" is displaced far from the bar and is the smallest text in the figure; the heatmap has no cell count.
- c/e: the "e" panel letter sits directly under the c colorbar label, crowding the label.
- d: no legend or cell count; the legend carries an unresolved placeholder.
- e: stage naming ("Adjacent Normal / Initiation / Progression") does not map to N/AIS/MIA/IAC; an underline appears under "Adjacent Normal" only.
- g: no density colorbar; "Disease Progression" wedge is detached from the plots; the x-axis label is not repeated per sub-panel (acceptable) but units are missing.
- Whole figure: embedded mini-caption at the bottom (~10 px text) includes working-note language ("image/density panels from the original analysis") and should be removed from the submitted figure.
- Whole figure: font sizes are inconsistent (a/b ticks ~17 px, c labels ~20 px, g ticks ~14 px, colorbar label ~11 px); empty area to the right of e and below g (~1000x300 px) is wasted.

## Caption–claim alignment
- Verdict: FLAG
- Evidence: a/b stats match the legend: brackets are only N-AIS, AIS-IAC, MIA-IAC, per-tick n matches the legend (G 95/91/87/76; H 95/91/89/77), and the trend q's are printed. Mismatches or gaps: (1) the legend says "AIS<MIA<IAC" trend while the b PanCK+ data decrease; (2) the legend says insets are native-resolution crops of the boxed regions, but core 2 bar/box geometry does not match (above); (3) the legend states the keys are on each core and they are, but the legend's arrowheads/dashed ovals are not described; (4) the d legend still contains "[AUTHOR TO CONFIRM]" placeholders, and the f legend one too.
- If FAIL: not applicable (FLAG); the f/g EMP claim is supported only descriptively.

## Verdict
- Overall: weak trend
- Reasoning: Decision-tree branch taken: error structure shown and named, per-group N disclosed and the test and correction stated (legend) for a/b, but the effect pattern is mixed. Vimentin+ cells and the N-to-AIS jumps are clearly separated; several trends are non-significant (trend q = 0.63, 0.06, 0.12, 0.10, 0.98) and the PanCK+ and RAGE+ patterns are non-monotonic. The EMP claim rests on single cores (f), an unquantified KDE (g) and proportions without N or CI (d), so hedged language is appropriate. Readiness: REVISE, bordering on MAJOR REVISE until the f scale-bar inconsistency and the author placeholders are resolved.
- Confidence: medium (a/b numbers legible; scale-bar lengths measured from the PNG are approximate)

## Strengthen
1. [Blocking] Panel f core 2: re-verify the scale bars against the native TIFFs (core bar ~62 px vs ~75 px on cores 1/3; both insets look 1.2-2x off from the boxes drawn) and regenerate bars and boxes from pixel size.
2. [Blocking] Resolve the "[AUTHOR TO CONFIRM]" placeholders in the legend (d cell counts per stage; f keys) and delete the embedded mini-caption from the figure.
3. [Major] Panels c, d, g: add N cells per stage and a CI on d (or a statement of point estimates); add a density colorbar to g and quantify the fraction of PanCK-/Vim+ cells per stage; widen c's colorbar to include negative z-scores and move the label next to it.
4. [Major] Panel b: replace the fixed "tumor trend (AIS<MIA<IAC)" string with the signed direction (up or down) per plot, explain pairwise vs trend q in the legend, and rename "(H)/(G)" so it does not collide with panel g.
5. [Major] Panel f: state n cores/patients showing each EMP phenotype and the selection criterion; define the white dashed ovals and arrowheads in the legend; temper "Loss of Polarization" / "Epithelial Detachment" titles or support them with a quantified readout.
6. [Minor] Re-lay out: align all panel letters to a common left margin and title baseline, move "f" off the key box, give the scale bars clear space under their labels, fix the clipped "50 um" in the core 1 inset, increase key-box contrast, unify fonts, and shrink the whitespace between plot rows and the "tumor trend" text and in the empty area right of e / below g.
7. [Minor] Panel e: add stage mapping (AIS/MIA/IAC) and core IDs, a readable key outside the image, and use a CVD-safe channel set (e.g. magenta/green/white) for RAGE/SFTPC/PanCK across e and f.
