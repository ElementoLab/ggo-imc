# Review of fig3_v2.png

## Metadata
- Figure path: /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig3_v2.png
- Caption provided: yes (read after extraction)
- Target claim provided: derived-from-caption
- Panels: 7 (a-g)
- Plot types: a boxplot+points (3 sub), b boxplot+points (3 sub), c heatmap, d stacked bar, e IMC images, f IMC images with insets, g KDE density
- Load-bearing: a, b (stage-wise density), g (EMP shift)

## Extraction
### Panel a (box+strip, 3 subplots)
- Y: "Cell density (cells/mm²)" linear, 0-~500 / ~800 / ~800, y-ranges differ per subplot [legible]
- X: N/AIS/MIA/IAC, n under labels 95/91/87/76 [legible]
- Error: boxes, hinges/whiskers unnamed in figure [missing]
- Stats: brackets ****, ****, ****+**** / ** ; "tumor trend q=0.63 / 0.058 / 1.2e-05" below; test name not on figure [legible]
- Colors: N blue, AIS green, MIA orange, IAC pink [legible]
- Titles "CD31+ cells", "αSMA+ cells", "Vimentin+ cells" [legible]; Vimentin title superscript "+" collides with the top bracket's **** [legible]

### Panel b (box+strip, 3 subplots)
- Y: "Cell density (cells/mm²)" shown only on left; ranges 0-1500, 0-2500, 0-250 [legible]
- n: 95/91/89/77; 95/91/89/77; 95/91/87/76 [legible]
- Titles: "RAGE+ epithelial-like (H)", "PanCK+ tumor-like (H)", "PanCK+Ki67+ tumor-like (G)" [legible]; "(H)"/"(G)" suffixes unexplained on figure
- Stats: ****, * brackets; q-values below (0.12, 0.099, 0.98) [legible]
- Third title extends close to/over the panel f edge [approximate]

### Panel c (heatmap)
- Rows PanCK, RAGE, SFTPC; colorbar 0-2 unlabeled (no label for quantity/scaling) [legible]/[missing]
- Top color bar blue/green/orange; legend: PanCK+, RAGE+, PanCK+,SFTPC+ [legible]
- Panel letter "c" sits at lower left; legend rows crowd the "e" letter below (e letter directly beneath colorbar/legend) [approximate]

### Panel d (stacked bar)
- Y 0.0-1.0 unlabeled [missing]; X N/AIS/MIA/IAC; no n [missing]
- Labels: N 40.9/30.1/29.0; AIS 55.1/16.4/28.5; MIA 58.1/14.2/27.7; IAC 64.1/8.2/27.7 [legible]
- Percent labels overlap segment boundaries/not centered (e.g., 30.1%, 16.4%, 14.2%, 8.2% straddle edges); IAC 8.2% text larger than its segment [legible]
- Colors match c legend (blue/green/orange) [legible]
- Lower edge of panel looks cropped (faint line below x labels) [approximate]

### Panel e (IMC images)
- Titles: Adjacent Normal / Initiation / Progression; channel legend RAGE (red) SFTPC (green) PanCK (blue); one scale bar 200 µm (bottom right only) [legible]
- Image bottom edge appears clipped at figure border [approximate]
- Titles not centered over their cores [approximate]

### Panel f (IMC images + insets)
- Channel legends PanCK red, Vim green, αSMA yellow, CD3 cyan, CD20 white, CD163 magenta; scale bars 200/50/100 µm [legible]
- Panel letter "f" overlaps the top-left channel legend box of the first image [legible]
- Title "Basal Gain of Vimentin" sits at/above the top edge, nearly clipped; stray tick mark above at top [approximate]
- Third image channel legend overlaps image; text over dark/bright background [legible]
- Third row uses same legend but images show only PanCK/Vim; Vim is green in rows 2-3, yellow dominates row 1 (αSMA) [legible]
- White annotation text over image insets (e.g., "Loss of Polarization & Epithelial Detachment") has low contrast against inset edge [approximate]

### Panel g (KDE)
- X "PanCK" (shared) range -2.5..2.5+; Y label "Vimentin" clipped/cut off (only fragments visible), ticks -2,0,2 [legible]
- Columns N, AIS, MIA, IAC; dashed gray box on PanCK-Vim+ region; gradient triangle "Disease Progression" [legible]
- No colorbar for density; no units/scaling (z-score?) stated; no n [missing]
- X tick labels "-2.5" in N and "-2.0/ -2.5" ticks crowd; IAC axis extends to 2.5 beyond [approximate]
- Panel letter "g" sits close to axis frame of N [approximate]

## Rubric
- 1 Axes: a/b PASS (units, linear); b FLAG (y label only left, differing ranges per subplot, fine); d FAIL (no y label); g FAIL (Vimentin label clipped, no scaling stated); c FLAG (colorbar unlabeled)
- 2 N: a/b PASS; c/d/g FAIL (no n)
- 3 Error: box hinges unnamed on figure; legend only says "medians in black" -> FLAG
- 4 Channel: PASS a/b/d; g FLAG (area/density contours)
- 5 Lie factor: PASS (zero-based axes)
- 6 Points: PASS (points overlaid)
- 7 Palette: c viridis PASS; blue/green/orange/pink categorical FLAG; f red/green CVD-marginal FLAG (red/green overlays dominant)
- 8 Test: FLAG, test named only in legend; panels show q-values "tumor trend" with no definition on figure
- 9 Multiple testing: PASS in legend (BH)
- 10 Claim legibility: g FLAG - "predominant EMP in invasive subtypes" only via small gray-box blob, not quantified; d PanCK+,SFTPC+ fraction flat (29.0 -> 27.7) while legend claims 3 subtypes shift
- 11 Mechanism: FLAG "ongoing epithelial-mesenchymal plasticity", "Visualization of ongoing EMP" is inferential from static images; "demonstrating predominant EMP"
- 12 Type-specific: heatmap scaling/colorbar label missing FAIL; spatial scale bar missing in e panels 1-2 (only one) FLAG; box hinges unnamed FLAG
- 13 Cross-panel: FLAG - Vimentin green in f, Vim axis in g; colors for PanCK red in f but blue in e (same marker, different colors); RAGE red in e vs green in c legend (different category semantic) FLAG
- 14 Reproducibility: FLAG, deferred to methods

## Red flags
- f: panel letter overlaps channel legend.
- g: y-axis label clipped.
- d: percent labels overlap segment boundaries; y axis unlabeled.
- e: PanCK is blue, f: PanCK is red (same marker, different colors).
- a (Vimentin): bracket **** collides with title superscript.
- Legend: "Panels c-g are unchanged from the original analysis" is revision-note text inside a legend; c-g lack the mixed-model stats of a-b.
- Legend refers to "panel G"/"panel H" (gating groups) not defined; figure shows "(H)/(G)" without definition.

## Caption-claim alignment
- Verdict: FLAG
- Evidence: Panel g displays shift in the PanCK-low/Vim-high region (dashed box) but without quantification; legend says "g is descriptive" yet text says "predominant EMP". Panel d is described as three subtypes; fine.

## Verdict
- Overall: weak trend
- Reasoning: a/b have named n, points, BH q-values and zero-based axes, supporting stage-wise density changes; but trend q-values are mostly non-significant (0.63, 0.058, 0.12, 0.099, 0.98) and hinges are unnamed. c-g lack n, scaling and statistics, and layout defects (clipped label, overlapping letters/text) reduce legibility.
- Confidence: medium

## Strengthen
1. g: fix clipped "Vimentin" y-label; add density colorbar, n, scaling statement.
2. f: move panel letter off the channel legend; unclip "Basal Gain of Vimentin" title and remove stray tick.
3. d: add y label ("Proportion of epithelial cells") and n; center/resize percent labels (small segments).
4. e/f: unify PanCK color (red vs blue) or state; add scale bars to all e images or note shared.
5. c: label colorbar (e.g., z-scored expression), separate "e" letter from the legend.
6. a: avoid the **** bracket colliding with the Vimentin title; name box hinges/whiskers and the test in a/b; define "(H)/(G)" and "tumor trend q".
7. Legend: delete "unchanged from the original analysis"; soften "demonstrating predominant EMP" to observational wording.
