# Figure review: Fig. 4c v2, Supp Fig. 7, Supp Fig. 8
Extraction done on the images before the legends were read. Tags: [legible] unless noted.

## 1. fig4c_v2.png (three boxplot+jitter panels: epithelial/tumor ME, tumor/stroma interface, TLS)
Extraction: y = "Area occupied (x10^-2 mm^2 per ROI)" on the first panel only; panels 2 and 3 have no y label and different ranges (0-17, 0-15). x = N/AIS/MIA/IAC, with 95/91/87/76 printed under the ticks (unlabeled, so it is not clear they are ROIs). Boxes are blue/green/yellow/pink. Brackets with */**/**** are shown, and the note "tumor trend q=0.47 / 1.9e-05 / 0.014" sits below each panel. Box and whisker definitions are not on the panel [missing]. No panel letters.
Legend (read after extraction) covers: mixed model, BH q, n ROIs. It does not mention the "tumor trend q" note.
Defects:
- Colors: N blue, AIS green, MIA yellow, IAC pink. This conflicts with the paper palette (AIS pale yellow, MIA orange, IAC red).
- "tumor trend q" is undefined in the legend: no test name, and no statement of whether N is excluded. In panel 1 the trend q=0.47 sits beside an N vs AIS **** and no other significant brackets, which looks contradictory.
- The y-axis label and units appear only on the first panel. Panels 2 and 3 have different scales, so the units are ambiguous there.
- Tick-label n has no "n =" or "ROIs" label. The patient count is missing, although the model has a patient random intercept.
- Box and whisker definitions are absent. The AIS maximum in panel 1 touches the bracket. There is a large empty margin at the bottom.
- The tests are on log(1+area) but raw area is plotted. Non-significant contrasts are hidden without a legend note.

## 2. supp_fig7_robustness.png
Extraction: (a) silhouette vs k=2..8: 0.125, 0.070, 0.086 (k=4, red dashed), 0.099, 0.099, 0.106, 0.112. (b) histogram of log2 OR, about -1.5 to 4.8, mode around 1.2-1.8, dashed line at 0, y unlabeled (counts to about 52). (c) forest of 5 models, OR on a log axis with ticks only at 10^0 and 10^1; the last CI reaches or crosses 1. No OR values or n are printed. No panel letters.
Defects:
- 7b: the y axis has no label (count of bootstraps?). Nothing says how many of the 500 resamples gave a valid OR. Resamples with a zero cell, a missing fibrotic cluster or an infinite OR have undefined handling. Neither the median/percentile CI nor the fraction of resamples at or below 0 is marked. The x axis is log2 OR while the legend and panel c use OR on a log scale. The bootstrap uses the Ward fibrotic cluster, whereas panel c uses k-means Group 4, and the figure does not say so.
- 7a: k=4 is not distinguished by the data (k=2 is highest). The red dashed line has no label. The plot is Ward-based while the grouping used is k-means. The y axis runs 0.07-0.12 only, which exaggerates differences that the text calls "low throughout"; consider a 0-0.2 axis or a note.
- 7c: the model labels are tiny and long. The last model (+radiology,size,age,sex,smoking) has a CI that touches or crosses OR=1, and this is not flagged. The n per model appears only in the legend. There is no numeric OR (CI) column. Ticks are 10^0 and 10^1 only, with no 2/5. The y axis has no label.
- General: panel spacing is uneven with large gaps, the default matplotlib blue is used, and fonts differ from the other figures.

## 3. supp_fig8_crosspanel.png
Extraction: (a) scatter of panel G score (x, -2..2) vs panel H score (y, -2..3). Legend: AIS (n=44) green, MIA (n=43) gold, IAC (n=35) red. Dashed linear fit. Title "Independent panels agree, Spearman rho = 0.62". (b) boxes AIS/MIA/IAC with jitter, y = "Combined fibrotic/immune-poor score (z)", no n and no test on the panel. (c) forest: Panel G, Panel H, Combined, Combined + size, Combined PNS only, x = "Odds ratio for IAC per s.d.", log axis.
Defects:
- 8c: the x tick labels collide ("0.5" overlaps "6x10^-1" at the lower left, and "3x10^0" is stray scientific notation). Fix with explicit ticks 0.5, 1, 2, 4.
- Colors: AIS is green and MIA gold, which does not match the paper palette (AIS pale yellow, MIA orange, IAC red). They are also inconsistent with Fig. 4c, which uses green/yellow/pink.
- 8c: the n per row (122, 122, 122, 115, 61) is not on the figure. There are no numeric OR (CI) values. The PNS-only CI crosses 1 (lower bound about 0.9) and is not flagged. "Panel G/H" means IMC panels but reads as figure panel letters, and the figure has no a/b/c letters. Rename to "IMC panel G".
- 8a: "Independent panels" overstates independence because the same cell types (fibroblast, CD4/CD8/Treg) feed both scores. A dashed linear fit is paired with a Spearman rho; use a matching statistic or a monotone fit. The p value is not on the panel. The legend overlaps the data region at the lower right. The axis labels do not define the panel G vs panel H compositions.
- 8b: the n per group is missing, with no test and no p value. MIA median < AIS median, so the trend is non-monotonic, and the title "Score by histology" does not hint at this. Box styling (black boxes, orange median) differs from Fig. 4c.
- Caption-claim: the "replication" claim rests on rho and the 8c ORs. Both panel-level ORs are about 1.6-2, and the PNS-only CI includes 1, so claim wording should be hedged.

## Verdicts
Fig 4c: weak (fixable) with REVISE. Supp 7: REVISE (undefined bootstrap handling). Supp 8: REVISE (color, tick collisions, missing n).
