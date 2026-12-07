# Review of fig4c_v2.png, supp_fig7_robustness.png, supp_fig8_crosspanel.png (Pass 2)

Venue context: Nature-family submission, imaging mass cytometry of LUAD precursors (N / AIS / MIA / IAC).
Files: /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/
Legend sources: figures/legends_main.md (Fig. 4), text/supplementary.md (Supp. Figs 7, 8).
Method: panel-by-panel literal extraction first, then rubric (rubric.md) and defect hunt. Numeric positions on log axes were re-derived from pixel positions (OR points and CI ends in Supp 7c, 8c and the Supp 7b median and 95% interval lines all match their printed values; no plotting errors found there). Rubric item 14 (reproducibility) judged from the legends and methods pointers only.

File facts (PIL): fig4c_v2 1650x675 px, supp7 3177x1225 px, supp8 3093x1163 px, all 250 dpi (so native widths 6.6 in, 12.7 in, 12.4 in). Supp 7 and 8 must be shrunk about 2x to a 6.5 in page width, which my estimate puts at tick labels of roughly 5-6 pt and the in-figure footnotes at roughly 4 pt [approximate].

---------------------------------------------------------------------------
# FIGURE 1 - fig4c_v2.png (Fig. 4c)

## Metadata
- Figure path: .../nc-v2/figures/fig4c_v2.png
- Caption provided: yes (legends_main.md, Fig. 4c part)
- Target claim: derived-from-caption (area occupied by each microenvironment changes with stage; tumor trend AIS<MIA<IAC tested)
- Panels: 3 sub-panels in one row, no letters (Epithelial/tumor microenvironment; Tumor/stroma interface; Tertiary lymphoid structure)
- Plot types: box + jitter, with bracketed contrasts
- Load-bearing: all three (they carry the claim together)

## Extraction
### Sub-panel 1 - Epithelial/tumor microenvironment (box + jitter)
- X: categorical N / AIS / MIA / IAC, with n printed under the tick labels (95 / 91 / 87 / 76) and "n = ROIs" in small type [legible]
- Y: "Area occupied (×10⁻² mm² per ROI)", linear, 0 to ~57 (ticks 0, 20, 40) [legible]
- Legend: none; stage colors on the boxes (N blue, AIS pale yellow, MIA orange, IAC salmon-red) [legible]
- N: ROIs only; patients not given [legible]
- Error: box = IQR, whiskers 1.5×IQR (footnote) [legible]
- Stats: one bracket, N-AIS ****; no other bracket. Text under axis: "tumor trend (AIS<MIA<IAC) q = 0.47" [legible]
- Trend: N median ~11; AIS ~29; MIA ~27; IAC ~31 [approximate]

### Sub-panel 2 - Tumor/stroma interface
- Y: "×10⁻² mm² per ROI" (no "Area occupied" prefix), 0 to ~19.5 (ticks 0, 5, 10, 15) [legible]
- n: same 95/91/87/76 [legible]
- Stats: N-AIS ****, AIS-MIA *, MIA-IAC *, AIS-IAC ****; trend q = 1.9×10⁻⁵ [legible]
- Trend: medians ~3.3, 7, 8, 9.8 [approximate]

### Sub-panel 3 - Tertiary lymphoid structure
- Y: "×10⁻² mm² per ROI", 0 to ~22 (ticks 0, 10, 20) [legible]
- Stats: N-AIS ****, AIS-IAC **; trend q = 0.01; no AIS-MIA, MIA-IAC, N-MIA or N-IAC brackets [legible]
- Trend: N median ~0.3 (box collapsed against zero), AIS ~2, MIA ~3, IAC ~3.8 [approximate]

Common: footnote at bottom left, ~4.5 pt, wraps at about 62% of the figure width: "Boxes: median and IQR; whiskers 1.5×IQR; points: individual ROIs; raw area plotted. Brackets: pairwise contrasts from a linear mixed model (patient random intercept), log(1+area), BH q<0.05 only; no bracket = not significant. n = ROIs per stage." Star thresholds are not in the figure. Scale bar N/A. No panel letter "c" on the file.

## Rubric (per sub-panel unless stated)
- 1 Axes/units/scale: FLAG. Y units are ok and linear, but only sub-panel 1 carries "Area occupied". Sub-panels 2 and 3 carry just "×10⁻² mm² per ROI" with different font size/position. "×10⁻² mm²" reads awkwardly; consider mm² ×10⁻² in the label or plain "% of ROI" if the ROI areas are fixed.
- 2 N per group: FLAG. ROIs are given; patients are not, yet the stats are patient-clustered. No patient n per stage is given in the figure or the Fig. 4 legend.
- 3 Error named: PASS (IQR, 1.5×IQR whiskers; points overlaid).
- 4 Channel: PASS (position on common scale).
- 5 Lie factor: PASS (y starts at 0). Y limits differ per sub-panel and the legend does not say so (FLAG-minor).
- 6 Points when n<30: N/A (n is 76-95), but points are shown anyway, which is good.
- 7 Palette: FLAG. Pale yellow (AIS) on white and against grey jitter points is low contrast, and the yellow/orange/red ordering is not CVD-robust. Colors also differ from Supp 8 (see item 13).
- 8 Test named: FLAG. LMM and Wald contrasts are named in the legend, but the family of contrasts is not defined (see Red flags).
- 9 Multiple testing: FLAG. BH named in the legend ("across Fig. 4c"), but the number of contrasts is not stated and the contrast family is unclear.
- 10 Claim legible: FLAG (contrast family unclear; "tumor trend" excludes N, which is not stated on the figure).
- 11 Mechanism: PASS (descriptive).
- 12 Box/violin/strip: PASS (hinges named, points overlaid).
- 13 Cross-panel consistency: FLAG. Y labels inconsistent across sub-panels; stage colors in 4c are semi-transparent and muted, but saturated in Supp 8 (IAC is a pure red there).
- 14 Reproducibility: FLAG. Model is specified, but the raster is 250 dpi with no vector source.

## Red flags
- Sub-panels 1 and 3: stat annotations do not follow the legend. The legend says "pairwise contrasts ... no bracket = not significant". But in sub-panel 1 N-AIS is **** (medians ~11 vs ~29), so N-MIA (~11 vs ~27, n = 95 vs 87) and N-IAC (~11 vs ~31) must also be significant under the same model, and they are not bracketed. The same holds in sub-panel 3 (N median ~0.3 vs IAC ~3.8). In sub-panel 2 the four brackets (N-AIS, AIS-MIA, MIA-IAC, AIS-IAC) look like a pre-specified contrast set, not all 6 pairs. Either brackets are missing or the legend wording is wrong; either way, a reviewer will read "no bracket = not significant" as false for N-MIA and N-IAC.
- Sub-panel 1: "tumor trend q = 0.47" next to **** on N-AIS reads as contradictory unless the reader knows that the trend excludes N and tests only AIS<MIA<IAC. The label alone ("tumor trend") does not say this.
- Raster at 250 dpi (6.6 in): below the usual 300 dpi-plus for halftone or 600 dpi for line art; the asterisks and the "n = ROIs" text are small and soft.
- Footnote and legend duplicate the same method text, and the footnote lacks the star key.

## Caption-claim alignment
- Verdict: FLAG. The caption's numbers match (95/91/87/76 ROIs, BH, mixed model; total 349 ROIs with 95 normal agrees with the Fig. 5 legend). Mismatches: (1) legend says "pairwise contrasts" but only a subset is displayed (see Red flags); (2) the legend says "from IMC panel G", but the figure never says so; (3) the legend mentions *** (q<0.001) that never appears (fine), but the footnote omits the star key.

## Verdict
- Overall: weak trend for panels 1 and 3 (AIS-to-IAC separation is within noise; the epithelial trend q = 0.47 is itself non-significant), clean-signal-leaning for panel 2 (q = 1.9×10⁻⁵).
- Reasoning: group n disclosed, points shown, test and correction named, y starts at 0; the decision tree stops at weak-trend overall because the annotation set is internally inconsistent with the stated rule and patient n is absent.
- Confidence: high (all load-bearing fields legible).
- Readiness: REVISE.

## Strengthen (Fig. 4c)
1. State the contrast family in the legend (e.g. "four contrasts per niche: N-AIS, AIS-MIA, MIA-IAC, AIS-IAC; BH over all 12 plus 3 trend tests"). Alternatively show all six brackets (N-MIA and N-IAC would be ****). Fix "no bracket = not significant".
2. Replace "tumor trend (AIS<MIA<IAC)" with "trend across AIS→MIA→IAC (N excluded)" and add patient n per stage (the "n = ROIs" line has room).
3. Use the full label "Area occupied (×10⁻² mm² per ROI)" on all three sub-panels, or use one shared y-label with identical fonts. Say in the legend that y-axes are independent.
4. Re-export as vector PDF, or PNG at 600 dpi; enlarge the "n = ROIs", bracket asterisk and trend text sizes (currently ~4-5 pt).
5. Add letter "c" if the file is meant to stand alone; otherwise confirm it is added in assembly. Define N/AIS/MIA/IAC/ROI in the legend, and the star key in the footnote or legend.
6. Remove the dead space between the x-axis n labels and the trend text (~15% of height) and extend the footnote to the full width; move the trend line closer to the axis or into the title line.
7. Use one shared stage palette (see Supp 8) and a stronger yellow outline/darker AIS fill.

---------------------------------------------------------------------------
# FIGURE 2 - supp_fig7_robustness.png (Supplementary Fig. 7)

## Metadata
- Caption provided: yes (supplementary.md, Supp. Fig. 7)
- Target claim: derived-from-caption (robustness of the fibrotic patient subgroup)
- Panels: 3 (a line plot, b histogram, c forest plot)
- Load-bearing: c (adjusted OR) and b (bootstrap OR); a is supporting caveat

## Extraction
### Panel a - line + points
- X: "Number of clusters, k", categorical/linear 2-8 [legible]. Y: "Mean silhouette width", linear 0-0.200 [legible]
- Values: k=2 ~0.125; k=3 ~0.070; k=4 ~0.086; k=5 ~0.099; k=6 ~0.099; k=7 ~0.106; k=8 ~0.112 [approximate]
- Dashed vertical at k=4 with label "k = 4 (used for groups)" [legible]
- N: not shown. Error: none. Stats: none.
- Footnote (below the panel, ~4 pt): "Ward linkage on z-scored patient densities (sensitivity analysis); the groups themselves were defined by k-means. Widths < 0.25 indicate weak cluster structure." [legible]

### Panel b - histogram on log2 x-axis
- X: "Odds ratio for IAC in the fibrotic cluster (log scale)", ticks 0.25...32 [legible]. Y: "Count of bootstrap resamples", 0-80 [legible]
- In-panel text: "valid resamples: 486 of 500; median OR 2.8 (solid); 95% interval 0.7-11.1 (dotted); OR > 1 in 92% of resamples" [legible]
- Lines: solid median (read off ~2.8), dashed OR = 1 (not explained in the in-panel text), dotted ~0.73 and ~10.9 [approximate]. Max bar ~52 near OR 3-4; tail to ~25 with counts of 1-2 [approximate]
- Error: percentile bootstrap interval. N: 486 valid of 500 (resamples, not patients; patient n not shown) [legible]

### Panel c - forest plot
- X: "Odds ratio for IAC, Group 4 vs all other patients", log-spaced ticks 1, 2, 5, 10; the word "log" is absent [legible]. Y: "Adjustment set" [legible]
- Rows (OR, 95% CI, n): Unadjusted 3.69 (1.48-9.24) n=122; + tumor size 3.44 (1.31-9.04) 115; + size, age, sex, smoking 3.31 (1.24-8.81) 112; + radiology 4.07 (1.37-12.14) 116; + radiology, size, age, sex, smoking 3.17 (0.97-10.35)† 106 (open symbol) [legible]
- Dashed OR=1. "†" is not defined on the figure. CI named in header "OR (95% CI)" [legible]

## Rubric
Panel a
- 1: FLAG. Axes labeled; k is integer; silhouette lacks the statement that max=1. Y max (0.20) is below the 0.25 threshold in the footnote, so the "weak" reference line is off-chart.
- 2: FLAG. Patient n (122) is not shown.
- 3: N/A (single deterministic metric; no variability, e.g. across seeds).
- 4/5: PASS (position; y from 0).
- 8/9: N/A.
- 12: FLAG. No reference threshold shown; the legend's "continuum" interpretation is not demonstrated by low silhouette.

Panel b
- 1: FLAG. Log axis is labeled; ticks present; no minor ticks.
- 2: FLAG. Resample count given; patient n absent.
- 3: PASS (percentile interval named in text, "95% interval").
- 4: PASS. 5: PASS (counts from 0).
- 8: FLAG (bootstrap is described in methods; test N/A).
- 12: FLAG. The 95% interval (0.7-11.1) spans 1, which is not discussed on the figure; the 0.5 continuity correction (legend only) shapes the tails; the three line styles are only partly explained.

Panel c
- 1: FLAG. Log axis not labeled as log (b does label it); "Adjustment set" y-label rotates sideways and takes space.
- 2: FLAG. n shown per row (122-106) but not defined (patients) or split by events/Group 4 size.
- 3: PASS (Wald 95% CI named in column header).
- 4/5: PASS. Wide CIs are shown honestly.
- 8: FLAG. Logistic model named in methods only.
- 12: FLAG. Rows are not on a common sample: n falls from 122 to 106, so change in OR conflates adjustment with sample loss.

Figure-level
- 10: FLAG. The legend title says "Robustness of the fibrotic patient subgroup", but panel b's interval and panel c's fully adjusted CI include 1.
- 11: FLAG. Panel a is read as "patients form a continuum rather than discrete clusters" (legend); low silhouette supports "weak structure", not continuum.
- 13: FLAG. Panel b is the Ward fibrotic cluster and panel c is k-means Group 4; the difference sits only in two titles and a legend. Panel letters are plain-weight lowercase, not bold.
- 14: PASS. Bootstrap B=500, seed and methods pointers in text/supplementary.md (partial).

## Red flags
- Panel a: the label "k = 4 (used for groups)" abuts the dashed line (text starts at the line, no padding).
- Panel b/c: different exposures (Ward cluster vs k-means Group 4) share one figure with identical wording ("fibrotic"); easy to read as the same quantity.
- Panel c: † and the open symbol are defined only in the legend.
- Layout: the lower ~20% of the figure is empty; the footnote (3 lines, ~4 pt) is attached only under panel a and is the smallest text in the figure; wide gap between the forest plot and the OR/n columns.
- Consistency check: bar counts imply ~6-8% of resamples below OR 1, consistent with "92% > 1". Median/dotted/dashed positions and all forest-plot point and CI positions verified against their printed numbers: no discrepancies.

## Caption-claim alignment
- Verdict: FLAG. Numbers (486/500, median 2.8, 0.7-11.1, 92%, ORs and n) match the legend. The tension is in framing: "Robustness" vs evidence that includes a 95% bootstrap interval spanning 1 and a fully adjusted CI of 0.97-10.35. The legend is honest about this (open symbol, †), but the figure title and panel-a title ("Cluster structure is weak") sit awkwardly with a robustness claim.

## Verdict
- Overall: weak trend (consistently >1 point estimates, 3.2-4.1, but intervals wide and the fully adjusted CI includes 1).
- Reasoning: directionally consistent, honest disclosure, but not strong; hedged language needed ("consistent with", not "robust").
- Confidence: high.
- Readiness: REVISE (no blocking defects found, but multiple majors).

## Strengthen (Supp 7)
1. Panel c: add a row "unadjusted, complete-case n = 106" so the change in OR is attributable to adjustment, not sample loss; state events and Group 4 size per row.
2. Retitle the figure/legend (e.g. "Sensitivity of the fibrotic patient subgroup") or state explicitly that the bootstrap 95% interval and fully adjusted CI include 1; soften "continuum" to "weak cluster structure".
3. Define † and the open symbol in the figure footnote; label panel c's x-axis "(log scale)"; put OR=1 dashed line in the in-panel text of panel b.
4. Put the exposure in each panel title ("Ward fibrotic cluster" in b, "k-means Group 4" in c); extend panel a's y-axis to 0.25 with a dotted threshold line.
5. Pad the "k = 4" label away from the dashed line; make letters bold; reduce the empty bottom band; set the footnote across the full width and at ≥5 pt at the final page size.
6. Replace the rotated "Adjustment set" label (redundant) and tighten the gap between forest plot and numeric columns.

---------------------------------------------------------------------------
# FIGURE 3 - supp_fig8_crosspanel.png (Supplementary Fig. 8)

## Metadata
- Caption provided: yes (supplementary.md, Supp. Fig. 8)
- Target claim: derived-from-caption (fibroblast density replicates across IMC panels G and H as a correlate of IAC)
- Panels: 3 (a scatter, b box + jitter, c forest)
- Load-bearing: c (OR per s.d., per panel); a shows concordance between panels

## Extraction
### Panel a - scatter with LOWESS
- X: "Fibroblast density, panel G (z)", linear, -2 to ~3.3; Y: "Fibroblast density, panel H (z)", -2 to ~4 [legible]
- Legend (below the plot): AIS (n=44) pale yellow, MIA (n=43) orange, IAC (n=35) red [legible]
- In-panel text: "Spearman ρ = 0.68, p = 7.0e-18; n = 122 patients; line: LOWESS" [legible]
- LOWESS line has a visible kink near x ~ 1.4 and runs to x ~ 2.25 [approximate]. No 1:1 line; axes not square.

### Panel b - box + jitter
- X: AIS n = 44, MIA n = 43, IAC n = 35 [legible]. Y: "Fibroblast density, both panels (z)", -2 to ~3.5 [legible]
- Medians: AIS -0.47, MIA -0.37, IAC 0.59 (printed and match the box centerlines) [legible]
- Below the axis: "Spearman ρ with histologic grade = 0.36, p = 0.00" [legible]. Error: box IQR, whiskers 1.5×IQR (legend); outliers as points [legible]

### Panel c - forest
- X: "Odds ratio for IAC per s.d. of fibroblast density", log ticks 1, 2, 4, 8, not labeled as log [legible]. Y: "Model" [legible]
- Rows (OR, CI, n): IMC panel G (purple) 2.02 (1.32-3.10) 122; IMC panel H (teal) 2.69 (1.66-4.36) 122; Combined 2.59 (1.62-4.15) 122; Combined + size 2.95 (1.75-4.96) 115; Combined + size, radiology 3.07 (1.71-5.54) 109; Combined, PNS nodules only 2.23 (1.12-4.44) 61 [legible]
- Positions checked against numbers: consistent.

## Rubric
Panel a
- 1: PASS (z, both axes labeled; scale linear).
- 2: PASS (n=122 and per-class n in the legend).
- 3: FLAG (LOWESS has no band or bandwidth).
- 4/5: PASS.
- 6: N/A (n=122; points shown).
- 7: FLAG (yellow/orange/red palette, CVD weak; pale yellow points vs white).
- 8: FLAG (Spearman named; p printed as "7.0e-18").
- 12: FLAG (non-square axes, no 1:1 line; no within-histology correlation, so shared histology dependence cannot be separated).

Panel b
- 1: FLAG. "(z)" for an average of two z-scores is not unit-variance; clarify (mean of panel-G and panel-H z-scores).
- 2: PASS (n per class on the axis).
- 3: PASS (box and whisker definition in the legend).
- 8: FAIL. "p = 0.00" is impossible (the legend says p<0.001; for n=122 and ρ=0.36 the actual p is ~4×10⁻⁵).
- 9: N/A.
- 12: PASS (points overlaid; box definition named in the legend).

Panel c
- 1: FLAG. Log x-axis not labeled; ticks at 1, 2, 4, 8 with the axis start ~0.75; "Model" label rotated, adds width.
- 2: PASS (n per row, though no event counts).
- 3: PASS (95% CI in header).
- 4/5: PASS.
- 8: FLAG (logistic regression named in methods; OR defined "per s.d." but the "Combined" s.d. is of an average of two z, not 1).
- 12: FLAG. Rows differ in n (122 / 115 / 109 / 61), so not comparable; the 3.2 (1.6-6.1; n=94) EGFR/KRAS/TP53 + smoking result is mentioned only in the legend, "not shown".

Figure-level
- 10: FLAG. The title says "cross-panel replication"; both panels measured the same 122 patients (adjacent sections), so this is concordance, not independent replication.
- 11: PASS (association language).
- 13: FLAG. Histology colors differ in saturation from Fig. 4c (IAC pure red here vs salmon there; MIA more saturated orange), and panel G purple / panel H teal in c re-use hues that the Fig. 5 legend assigns to patient Groups 3 and 2.
- 14: FLAG (methods pointer exists; the 5.0e-18 style p-values and LOWESS span not specified).

## Red flags
- Panel b: "p = 0.00" contradicts the legend's "p < 0.001" (and is a statistical impossibility). Blocking-class fix, trivial.
- Panel a: "7.0e-18" is software notation; the legend writes 7×10⁻¹⁸. The stats text is also in different positions in a (inside plot) and b (below axis), and in b is detached from the box plot.
- Panel a: correlation across the pooled cohort is partly driven by histology (IAC points sit top-right), which the ρ = 0.68 does not separate out. IAC outliers at (-1.7, 2.2) and (2.1, 3.9) are visible; no robust or within-class estimate is shown.
- Panel a: LOWESS kink at x ~ 1.4 and the unsupported tail beyond x ~ 2 (few points) draw the eye; bandwidth not stated.
- Panel c: purple/teal collisions with the Fig. 5 group palette (see item 13); "PNS" and "s.d." not defined on the figure.
- Layout: bottom ~8% below panel a/b is mostly empty, and the legend row sits far below the axis; the large gap between panels a and b, and between b and c, wastes width.

## Caption-claim alignment
- Verdict: FLAG. Legend numbers match the figure (n=122, ρ = 0.68, n per class, ρ = 0.36, all six rows, medians). Problems: "replication" overclaims independence (same patients), the p-value format conflicts ("0.00" vs "<0.001"), and legend mention of the "not shown" adjusted OR 3.2 (1.6-6.1; n=94) means part of the claimed robustness is not visible.

## Verdict
- Overall: clean signal for the direction of association (all six ORs 2.0-3.1 with CIs above 1, including n=61 PNS-only: 1.12-4.44), but the PNS-only lower bound of 1.12 is borderline, and the blocking stat typo has to be fixed before shipping.
- Reasoning: error bars named, n disclosed, points shown, effect sizes with CIs excluding 1 in every row; downgrade to weak-trend-on-replication-wording because the two panels are not independent.
- Confidence: high.
- Readiness: REVISE.

## Strengthen (Supp 8)
1. Panel b: replace "p = 0.00" with the actual value (≈4×10⁻⁵) or "p < 0.001"; in a, change "7.0e-18" to "7×10⁻¹⁸". Put both stats in the same place (in-panel top-left).
2. Retitle "Cross-panel replication" to "Concordance of fibroblast density between IMC panels G and H", or state that the panels share the patients. Add within-histology ρ (or partial ρ adjusting for histology) to panel a.
3. Add the EGFR/KRAS/TP53 + smoking row (OR 3.2, 1.6-6.1, n=94) to panel c, and a complete-case n=61 comparison or a note for the PNS-only row.
4. Use the shared stage palette from Fig. 4c/Fig. 5 (same hex values, same alpha) and recolor panel G/H rows with a non-group color pair; define PNS, s.d. and OR in the footnote; label the OR axis "(log scale)".
5. Panel a: set equal axis limits with a 1:1 dashed line, state the LOWESS fraction, and trim or cap the kinked tail; panel b label "mean of panel-G and panel-H z-scores".
6. Tighten the layout (remove empty bottom band, shrink inter-panel gaps), make panel letters bold, and check that the smallest text is ≥5 pt at 6.5 in width.

---------------------------------------------------------------------------
# Cross-figure notes
- Palette: three different red/orange/yellow renderings of AIS/MIA/IAC across Fig. 4c and Supp 8 (fix with a shared palette file, per project rule).
- Panel lettering: Fig. 4c has none; Supp 7 and 8 use plain lowercase letters (not bold) in line with the titles, while the legends use bold lowercase.
- Notation: p-values appear as "7.0e-18", "p = 0.00", "q = 1.9×10⁻⁵"; use one style throughout.
- Resolution: all three are 250 dpi rasters; supply vector PDFs for submission.
