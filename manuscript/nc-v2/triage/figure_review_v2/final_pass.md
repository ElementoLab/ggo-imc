# Final-pass blind review: fig2_v2, fig3_v2, fig5_v2

## Metadata
- Caption: yes (legends_main.md, Fig 2/3/5). Target claim: derived-from-caption. Review is defect-only, as requested.
- Fig 2: panels a-m (bitmaps: a, b, f, i, k, l). Fig 3: panels a-g (bitmaps: c-g; a, b are re-plotted). Fig 5: a-e (b bitmap).

## Extraction (literal, condensed)
Fig 2. Boxplots c, d, g, h, j, m: y = cell density (cells/mm2, linear), x = N/AIS/MIA/IAC with n = ROIs under each tick [legible]. N/AIS/MIA/IAC = 95/91/87/76 for panel G series and 95/91/89/77 for panel H series [legible]; this matches the legend. Brackets: only N-AIS is shown, except Monocyte (*) [legible]. Per-plot "tumor trend q" printed below each plot (0.13-0.92) [legible]. e: scatter, Treg vs CD4/CD8 density, n=349, Spearman text overlaid on points, CD4 purple and CD8 teal [legible]. l: bitmap, N box is green, tiny bracket stacks [approximate]. Footer defines boxes, brackets, BH q [legible].
Fig 3. a-b: same plot style and ROI n (a: 95/91/87/76; b: RAGE and PanCK-H plots 95/91/89/77; Ki67 87/76) [legible]. Vimentin q=1.2e-5 [legible]. c: heatmap (blue/green/orange bar, colorbar 0-2 z) [legible]. d: stacked bars N/AIS/MIA/IAC with percentages; each column sums to 100 [legible]; no key, no n [missing]. g: KDE per stage, axes PanCK/Vimentin, no colorbar or n [missing]. f: images with scale bars (200/100/50 um) [legible]. e: one scale bar, on the last core only [legible].
Fig 5. a: heatmap, groups G1 n=42, G2 n=3, G3 n=52, G4 n=25, colorbar relative density z -2..2 [legible]; key shows only a navy "Mutated" swatch [legible]. b: bitmap, G1-G4 tags, 200 um, no channel key [missing]. c: 7 violin panels, "KW p<0.001" each, n under each group (42/3/52/25) [legible]. d: PCA, Normal n=89, G1 74, G2 6, G3 99, G4 45 ROIs [legible]; arrows have no on-panel key [missing]. e: stacked histology by radiology, n above bars (61/31/24; 26/8/5; 3; 19/18/14; 13/5/5) [legible]; sums are 116, 39+3+51+23, as in the legend.

## Rubric / Red flags (defects only)
See bullets below. No stat-discipline failures: mixed model, BH q, brackets and n are disclosed and consistent with the legends, except where noted.

## Defects
1. Fig 2 panel letters (c/d, g/h): "d" sits at the right edge of the CD4 T plot, so CD4 T could belong to c or d. "h" sits over CTLA4 Treg only and GZMB has no letter, though the legend says "g-h". Severity med. Fix: put a letter at the top-left of each plot group, or add a spacer.
2. Fig 2 panel m: the letter "m" touches or clips the left canvas edge. Severity low. Fix: add left margin.
3. Fig 2 panel b (bitmap): the schematic text is cut off at the bottom (stray ".." marks) and there is a large blank gap under panels a and b. Severity med. Fix: re-export the schematic uncropped and tighten the row.
4. Fig 2 panel l (bitmap): N is green and the tiny bracket stacks are unreadable, so N is not N-blue. Severity med. Fix: recolor, or at least flag it in the legend. A re-plot is not possible if the labels were not archived.
5. Fig 2 panel e: the Spearman text block is drawn over the data points, and the CD4/CD8 colors are not distinguished from stage colors. Severity low. Fix: move the text outside the axes or above the plot.
6. Fig 2f vs Fig 3f (bitmaps): the Fig 2f key has aSMA green, the Fig 3f key has aSMA yellow and Vim green, and the Fig 2 legend says "aSMA green". Same marker, different color. Severity med. Fix: recolor f in one figure or state it explicitly in the legends. Also, Fig 2a UMAP CD4/CD8 dots are both blue and nearly indistinguishable (bitmap).
7. Fig 3d/3c: blue/green/orange are used for epithelial subtypes. Blue and orange are the N and MIA colors in the same figure, and panel d's x axis is stage, so a reader will read blue as N. d has no key (it relies on c). Percent labels straddle segment boundaries (8.2%, 14.2%, 29.0%), and there is no n cells. Severity high. Fix: use a non-stage palette (e.g. teal/purple/gray) and add a key and n to d.
8. Fig 3g: KDE has no colorbar, density key or n, and axis units are unstated (z-scored?). Severity med. Fix: add the key, n and units. Fig 3a vs 3b: titles carry (H)/(G) tags only in b. Severity low. Fix: add the tags to a. Fig 3f (bitmap): the "Basal Gain of Vimentin" title touches the image edge and the dashed line, and the 200 um bar overlaps its dashed line. Severity low.
9. Fig 5 group colors vs histology colors: G2 orange is close to MIA orange, and G3 red is close to IAC red. In panel e, the G2/G3 header strips sit over MIA/IAC-colored bars. Also, fig 5 histology colors (saturated orange #F28C0F, red #CC1100) are more saturated than the muted pale-yellow/orange/red used in Figs 2-3, and N blue in 5d is darker than N blue in Figs 2-3. Severity high. Fix: use one stage palette across all three figures, and give the groups a palette distinct from the stage colors.
10. Fig 5b (bitmap): no channel-to-color key (legend still contains "[AUTHOR TO CONFIRM BEFORE SUBMISSION ...]"). Severity high. Fix: add the key, or state it in the legend, and delete the placeholder.
11. Fig 5a: the mutation key shows only a navy "Mutated" swatch, but KRAS is light blue, RBM10 is mid-blue and TP53 is yellow, so the swatches are ambiguous. Row labels differ from Fig 2/3 naming ("T reg", "Epithelial (RAGE+)", "Neutrophil"). Severity med. Fix: add one swatch per gene, and align the labels with the Fig 2/3 names.
12. Fig 5 text and statistics mismatches: the legend says 122 patients but gives "35/123" for the cohort IAC rate. Panel d ROI counts (Normal 89, total 313) differ from Fig 2/3 N=95 and 349 with no explanation. Panel c "KW p<0.001" is the same for all seven panels with no note on the plot that it is G1/G3/G4 only (G2 is shown as points). Panel d arrows have no on-panel key. Severity med. Fix: reconcile 122 vs 123, state the ROI exclusions, add "G1/G3/G4" to the KW label, and add an arrow key.

## Caption-claim alignment
Fig 2 and Fig 3a-b: PASS (n, test and brackets match the legends). Fig 3c-g, 5b: FLAG (descriptive or bitmap, and missing keys). Fig 5: FLAG (see 9-12).

## Verdict
- Fig 2: minor fixes. Fig 3: minor fixes (the 3d palette is the main item). Fig 5: not ready until 5b key, palette and the 122/123 count are fixed.
- Confidence: medium-high (statistics and n legible; the bitmap panels are only partly judgeable).

## Strengthen
1. One shared stage palette and non-stage group/subtype palettes across Figs 2, 3 and 5.
2. Add the missing keys and n (3d, 3g, 5a mutation key, 5b, 5d arrows).
3. Fix the panel letter placement in Fig 2 (c/d, g/h, m).
