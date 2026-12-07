# Review of /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig5_v2.png

Reviewed from the PNG only (the vector PDF was not opened). Coordinates below are approximate, in the 1568x2340 display frame (multiply by 1.37 for original pixels).

## Metadata
- Figure path: /Users/junbumkim/Documents/projects/active/ggo-imc/manuscript/nc-v2/figures/fig5_v2.png
- Caption provided: yes (legends_main.md, Fig. 5 section)
- Target claim provided: derived-from-caption ("Patient stratification based on the cellular architecture of LUAD lesions": 4 k-means groups with distinct immune/stromal/epithelial architecture, and Group 4 is IAC-enriched)
- Panels: 5 panels: a, b, c, d, e (panel c has 7 sub-violins)
- Plot types per panel: a = annotated z-score heatmap; b = 4 IMC pseudocolor overlays; c = 7 violin/box plots (n=3 as points); d = PCA scatter with ellipses and arrows; e = 100% stacked bars
- Load-bearing panel(s): a (the stratification itself) and c (group differences). b is illustrative, d is supporting, and e carries the IAC enrichment claim only indirectly.

## Extraction

### Panel a — annotated heatmap
- Plot type: heatmap with 8 annotation tracks (Histology, Radiology, EGFR, KRAS, RBM10, TP53, Smoking, Sex) and 17 cell-type rows (B ... PMN-MDSC)
- X axis: patients (no labels or ticks), categorical, 4 blocks [legible]
- Y axis: cell-type names (B, CD8 T, CD4 T, T reg, NK, Epithelial-like, Epithelial (RAGE+), Prol. epithelial, Mesenchymal-like, Fibroblast (αSMA+), Endothelial, Mast, Monocyte, Macrophage, Neutrophil, PMN-MDSC), categorical [legible]
- Legend / groups: group headers colored text: Group 1 (n=42, 34.4%) green, Group 2 (n=3, 2.5%; exploratory) teal, smaller 3-line font, Group 3 (n=52, 42.6%) purple, Group 4 (n=25, 20.5%) dark slate. Three legend clusters below: Histology/radiology (AIS pale yellow, MIA orange, IAC red, PNS light grey, PS mid grey, S dark grey); Mutation (EGFR navy, KRAS pale blue, RBM10 royal blue, TP53 yellow, wild-type light grey, N/A white with outline); Smoking/sex (Never light grey, Former tan, Current dark brown, Female pink, Male steel blue) [legible]
- Colorbar: "Relative density (z)", range [-2, 2], blue-white-red diverging, midpoint 0 [legible]. Saturated blue and red (bwr).
- N / sample size: 42+3+52+25 = 122 [legible]
- Error representation: none (n/a) [legible]
- Statistical annotations: none [legible]
- Scale bar: n/a
- Other on-panel annotations: thin white vertical gaps between groups; white also encodes N/A in the tracks; no group color track above the heatmap; no row dendrogram or row grouping; no column dendrogram [legible]
- Visible trend / magnitude: Group 2's 3 columns show strongly red B, NK and PMN-MDSC. Group 3 is red in B, CD8/CD4 T and Epithelial-like. Group 4 is red in Mesenchymal-like, Fibroblast, Endothelial, Mast and Neutrophil, and blue in CD8 T and Epithelial-like. Group 1 is mostly blue/pale in immune rows. Many cells in Group 3/4 are at or near the ±2 clip [approximate]
- Load-bearing role: (a) carries the main claim

### Panel b — IMC overlays
- Plot type: image (4 TMA cores, pseudocolor)
- X axis: none. Y axis: none.
- Legend / groups: boxed labels G1 (green square), G2 (teal square), G3 (purple), G4 (dark square, white outline). Channel keys in colored text. G1/G3/G4: PanCK red, αSMA yellow, CD20 magenta, CD8a cyan, CD15 white. G2: PanCK, αSMA, CD20, CD3 (cyan), with no CD15 line [legible]
- Colorbar: none.
- N / sample size: one core per group, patient/core ID not shown [legible]
- Error representation: none
- Statistical annotations: none
- Scale bar: 200 µm in each core, equal length (~48 px display) [legible]. Core diameter is ~6 bar lengths, which is roughly 1.2 mm [approximate]
- Other on-panel annotations: cores abut each other on one black band with no gutter; band left edge (~x=240) does not align with the heatmap left edge (~x=187) [legible]
- Visible trend / magnitude: G1 sparse alveolar-like PanCK/αSMA rims with very little signal otherwise. G2 and G4 have dense αSMA (yellow) fibrous bundles. G3 has a large magenta CD20 aggregate and cyan/white speckle at left. Cyan and white signal is sparse in all cores [approximate]
- Load-bearing role: (e) illustrative

### Panel c — violins
- Plot type: 7 violin+box panels (EMP, Epithelial, Mesenchymal, Fibrosis, Angiogenesis, B&T, Pan-immune scores)
- X axis: groups G1, G2, G3, G4 with n beneath (42, 3, 52, 25), categorical [legible]
- Y axis: "<X> score (z)", linear, independent per panel (e.g. EMP about -2 to 4; Fibrosis about -2.5 to 3) [legible]
- Legend / groups: green, teal, purple, dark grey (consistent with a) [legible]
- Colorbar: none
- N / sample size: shown under each group tick [legible]
- Error representation: box = median/IQR, whiskers 1.5 IQR (named in caption only, not on panel) [legible]
- Statistical annotations: "KW p (G1/G3/G4) <0.001" repeated above every sub-panel [legible]. No post-hoc tests; no multiplicity statement.
- Scale bar: none
- Other on-panel annotations: G2 shown as 3 raw points. Violins are truncated flat at the data range (G4 B&T and Pan-immune, Angiogenesis G3 top). Panels 4-7 have a shorter axis height than 1-3; y-labels sit tight against the previous panel's x tick labels [legible]
- Visible trend / magnitude: EMP, Mesenchymal, Fibrosis and Angiogenesis medians increase G1<G3<G4 (EMP G4 ~ +1.3 vs about -0.3 for G1/G3). Epithelial is highest in G3. B&T and Pan-immune are low in G1 (about -0.8 to -1) and similar in G3 and G4. G2 points are lowest in Fibrosis (about -0.6 to -1.5) and highest in Pan-immune (about 1.5 to 3.1) [approximate]
- Load-bearing role: (a)/(b), the group-level confirmation

### Panel d — PCA
- Plot type: PCA scatter of ROIs, with 1 ellipse per group and 2 arrows
- X axis: "PC1 (21.8%)", linear, about -8.5 to 5 [legible]. Y axis: "PC2 (9.2%)", about -4.5 to 5.5 [legible]
- Legend / groups: Normal (n=89 ROIs) steel blue; G1 (74) sage green; G2 (6) teal; G3 (99) purple; G4 (45) dark grey. Total 313 [legible]. Legend text is small, below the axis.
- Colorbar: none
- N / sample size: given in legend [legible]
- Error representation: ellipses, level not stated (caption: "mean and covariance") [legible]
- Statistical annotations: none
- Scale bar: n/a
- Other on-panel annotations: dark arrow (Normal centroid to G4) and purple arrow (to G3) are not in the legend; no arrow for G1 or G2 [legible]
- Visible trend / magnitude: Normal sits at negative PC1. G1/G3/G4/G2 overlap heavily around PC1 -1 to 4, with G4 shifted to high PC2, G3 to low PC2, G2 at low PC2 [approximate]
- Load-bearing role: (b) orthogonal support

### Panel e — stacked bars
- Plot type: 100% stacked bars (histology by radiologic class)
- X axis: PNS, PS, S within 5 blocks (All patients; G1 34.4%; G2 2.5%; G3 42.6%; G4 20.5%), categorical [legible]
- Y axis: "P(histology | radiology, group) (%)", linear, 0-100, but the axis spine extends to ~112 [legible]
- Legend / groups: AIS pale yellow, MIA orange, IAC red; group color bars above blocks [legible]
- Colorbar: none
- N / sample size: n above bars (All 61/31/24; G1 26/8/5; G2 3/–/–; G3 19/18/14; G4 13/5/5) [legible]. Sums to 116, matching the caption.
- Error representation: none
- Statistical annotations: none. Caption says "shown descriptively".
- Scale bar: n/a
- Other on-panel annotations: "no patients" rotated grey text in G2 for PS and S [legible]
- Visible trend / magnitude: IAC fraction rises PNS<PS<S in All (about 13/39/54%). G4 IAC is about 31/60/80%; G4 PS has 0% AIS. G2 PNS is about 33% AIS and 67% MIA [approximate]
- Load-bearing role: (a) for the IAC-enrichment claim, but only indirectly

## Rubric

### Panel a
- 1. Axes labeled: FLAG. Rows are labeled and the colorbar has a label and units (z), but the x axis (patients) has no label and no per-patient ID; the z-score basis (per row, across 122 patients) is not on the panel.
- 2. N per group: PASS. Group n is in the headers.
- 3. Error representation: N/A.
- 4. Channel: FLAG. Quantitative density is encoded by color only, which is acceptable for a heatmap, but the saturated bwr colormap clips at ±2 and Group 3/4 cells look saturated.
- 5. Lie factor: FLAG. Symmetric ±2 around 0 (no midpoint distortion), but clipping is not stated.
- 6. Points when n<30: N/A.
- 7. Palette: FLAG. Diverging scheme with proper midpoint, but bwr is saturated. The track palette uses 3 similar blues (EGFR navy, RBM10 royal, KRAS pale) plus yellow TP53 near AIS yellow, and blue is also the heatmap's low end.
- 8/9. Stats: N/A. The k-means (k=4, 200 starts, seed 0) is in the caption.
- 12. Heatmap best practice: FLAG. Scaling is disclosed in the caption and in-group ordering is stated, but there is no group color track, no marker of which rows come from which IMC panel, and no row ordering rationale.

### Panel b
- 1. Axes: N/A (image).
- 2. N: FLAG. One core per group, with no patient/core ID.
- 4/5/7: FLAG. Cyan (CD8a / CD3) and white (CD15) are sparse and hard to read against black. Teal G2 box is close to the cyan channel color.
- 12. Image best practice: FLAG. Scale bars are present, identical and correct (PASS on that sub-check). No quantification of "hotness" beside the images in this panel, no histology/radiology label per core, and the channel key changes across cores (CD8a vs CD3).

### Panel c
- 1. Axes: PASS. Labels with (z) and categorical x.
- 2. N: PASS. n is under every tick.
- 3. Error: PASS. Box and whisker are defined in the caption (but not on the panel).
- 6. Points when n<30: FLAG. G2 (n=3) shows points; G4 (n=25) shows violin and box with no points.
- 8. Test: FLAG. Kruskal–Wallis is appropriate for the omnibus test, but the identical "KW p (G1/G3/G4) <0.001" is printed 7 times, with no exact values and no post-hoc pairwise comparisons.
- 9. Multiple testing: FAIL. 7 scores are tested with no correction stated.
- 12. Violin best practice: FLAG. Hinges are named in the caption only. Violin truncation is unstated, and independent y axes make cross-score magnitude comparison impossible (stated in the caption).

### Panel d
- 1. Axes: PASS. PC axes carry % variance.
- 2. N: PASS. ROI counts per group are in the legend.
- 3. Error: FLAG. The ellipse level is not stated and the covariance is not named on the panel.
- 4. Channel: PASS. Position on a common scale.
- 5. Lie factor: PASS.
- 7. Palette: FLAG. G1 sage green and G2 teal are close in lightness (CVD risk) and the ellipses overlap heavily.
- 12. PCA best practice: FLAG. No loadings or biplot to say what PC1/PC2 mean, ROIs are pseudo-replicated within patients, and the arrow meaning is only in the caption.

### Panel e
- 1. Axes: FLAG. The y-label "P(histology | radiology, group) (%)" is notation-heavy, and the spine runs past 100.
- 2. N: PASS. n above every bar.
- 3. Error: FLAG. No CIs on proportions with n=3 to 26.
- 4. Channel: PASS.
- 5. Lie factor: PASS.
- 6. Points: N/A.
- 8. Test: FAIL on legibility. The caption makes an inferential claim ("higher proportion of IAC", 52.0% vs 28.5%) with CIs that touch (33–71% vs 21–37%), and no test is named. The numbers are not shown on the panel.
- 12. Stacked bar: FLAG. The overall histology-by-group comparison that the caption claims is not displayed.

### Figure level
- 10. Caption claim legible from panel: FLAG. Panels a and c show differing profiles. The "immune hotness and fibrosis" claim in b is only weakly visible. The IAC claim for G4 requires summing across radiology bars in e.
- 11. Mechanism vs observation: PASS. Descriptive language ("illustrating", "descriptively").
- 13. Cross-panel consistency: FLAG. Group colors are consistent across a, b, c, d, e, and histology colors are consistent between a and e. But: panel-letter x/y positions are inconsistent (a ~x=47, b ~x=197, c ~x=90, d ~x=65, e ~x=678; d and e letters at different heights); labels are "Group 1 (n=42, 34.4%)" in a vs "G1 (34.4%)" in e; the G2 header font is smaller than the other group headers; right margins differ (colorbar/b ~x=1500 vs c/e ~x=1550-1565).
- 14. Reproducibility markers: FLAG. k-means seed and starts are in the caption. Software and code pointers are not in the figure or caption.

**Worst axis:** circular inference in panel c (item 8/9), plus the b/c/G2 contradiction (items 10/13).

## Red flags
- c: groups come from k-means on the same cell-type densities that feed the scores. The KW p<0.001 is therefore circular (selection-inference) and cannot be read as independent evidence of group difference. It needs wording or a permutation-based calibration.
- c: 7 repeated p<0.001 with no exact values, no multiplicity correction and no post-hoc, yet the violins imply specific pairwise differences (e.g. G3 vs G4 epithelial, G3≈G4 pan-immune).
- b / c: the G2 core shows dense αSMA fibrous tissue, while c shows the current G2 has the lowest Fibrosis score (about -0.6 to -1.5). The caption admits the core comes from the original, now-dissolved G2. A core labeled "G2" is therefore not from the current G2 and visually contradicts panel c.
- b: channel key changes across cores (cyan = CD8a in 3 cores, CD3 in G2; G2 has no CD15). The reader can misread cyan as one marker. The G2 teal label box is close to the cyan channel color.
- b: the caption still contains a placeholder, "[AUTHOR TO CONFIRM BEFORE SUBMISSION ...]".
- b: caption says "representative PNS AIS cores" but the panel gives no histology/radiology/patient label, and "immune hotness" is not obvious (cyan/white sparse everywhere except the G3 CD20 aggregate).
- d: pseudo-replication (313 ROIs from 122 patients), heavy overplotting, ellipse level unspecified. Arrows are shown for G3/G4 only, with no legend entry (G1 is omitted without reason).
- e: the IAC enrichment claim (52% vs 28.5%) is not visible on the panel. The CIs nearly overlap, the caption mixes patients and lesions (13/25 patients vs 35/123 lesions), and the figure's n=61/31/24 (116 patients) is a different denominator again.
- a: white means N/A in the tracks and also the group separator, so gaps can be misread as missing data. Group identity has no color track.
- a: heatmap saturation (±2 clip) is not stated.

## Caption–claim alignment
- Verdict: FLAG
- Evidence: a and c show distinct group profiles, but the grouping is circular. The "immune hotness and fibrosis" claim in b is weakly visible, and the G4 IAC-enrichment claim in e is not directly shown.
- If FAIL: n/a

## Verdict
- Overall: weak trend
- Reasoning: Following the decision tree, N is disclosed everywhere and the group profiles in a and c are visually consistent and large. But tests are circular and uncorrected (7 repeated KW tests), error bars or CIs are absent in e, and the b/G2 illustrative core is inconsistent with c. This is directionally consistent but would need hedged framing. It is not noise-as-signal, because there is no truncated axis or cherry-picked range on the load-bearing panels.
- Confidence: medium. Almost all fields on a, c and e were legible. Panel b detail and exact values in c/d/e are [approximate].
- Readiness: REVISE (submission is blocked until the legend placeholder is removed and the G2 core is resolved).

## Strengthen
1. **Blocking, b/legend:** remove the "[AUTHOR TO CONFIRM ...]" placeholder from the legend and resolve the channel key (confirm CD8a vs CD3 for the G2 core).
2. **Blocking, b:** replace the G2 core with one from the current G2 (n=3), or drop the G2 tile or label it "former G2". As is, it contradicts panel c (low Fibrosis).
3. **Blocking, c:** acknowledge that the groups were defined from the same densities (descriptive, not inferential). Remove or recalibrate the KW p-values and report exact p/effect sizes; if they are retained, state the correction across 7 scores and add Dunn post-hoc for G1/G3/G4.
4. **Major, c:** print the KW note once as a shared caption line, not 7 repeated titles. Overlay points for G4 (n=25) and ideally G1/G3. Equalize axis heights and add spacing between sub-panels.
5. **Major, e:** show overall histology by group (IAC %, with 95% CI) as the evidence for the G4 claim, and use consistent denominators (patients vs lesions). Trim the axis spine to 100.
6. **Major, a:** add a group color track above the heatmap, mark N/A vs group-separator distinctly, state the ±2 clip, and label which rows come from each IMC panel.
7. **Minor, layout:** align panel letters (common left edge and baseline), align right margins (colorbar, b, c, e), unify "Group 1" vs "G1" naming and group-header font size, give b a gutter between cores and a histology/radiology/ID label per core, name the ellipse level and add arrow entries to the d legend, and tighten the d/e whitespace.

## 10-line summary
BLOCKING 1: legend text still contains the "[AUTHOR TO CONFIRM BEFORE SUBMISSION]" placeholder for the b channel key.
BLOCKING 2: b — the G2 core (dense αSMA) comes from the retired G2 and contradicts c, where current G2 has the lowest fibrosis score.
BLOCKING 3: c — KW p<0.001 is circular (k-means groups tested on the same densities), repeated 7 times, uncorrected, with no post-hoc.
MAJOR 1: e — the G4 IAC enrichment (52% vs 28.5%, CIs nearly touching, patients vs lesions denominators) is not shown on the panel; there are no CIs on bars with n=3–26.
MAJOR 2: a — no group color track, white used for both N/A and group separators, saturation clip not stated, row source panel not marked.
MAJOR 3: b — "immune hotness" is barely visible (sparse cyan/white), no per-core ID or histology label, teal G2 box is near the cyan channel color.
MAJOR 4: d — pseudo-replicated ROIs, ellipse level unstated, arrows missing from the legend and G1 arrow omitted, no loadings.
MINOR 1: panel letters (a, b, c, d, e) are not left-aligned and d/e sit at different heights; right margins differ (colorbar/b vs c/e).
MINOR 2: inconsistent labels ("Group 1 (n=42, 34.4%)" in a vs "G1 (34.4%)" in e), smaller G2 header font, c sub-panels have uneven heights and cramped y-labels, e spine extends past 100.
MINOR 3: the legend repeats AIS/MIA/IAC in a and e; wasted whitespace around the a legends, b and the d legend; small legend text in b and d.
