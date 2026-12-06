# Patient-aware re-analysis of Fig 2/3/4c density comparisons (run 2026-12-06)

Script: `scripts/scratch/roi_mixed_models.py`; outputs `results/robustness/roi_mixed_models_all.csv`, `roi_mixed_models_summary.txt`.

**Original method** (`scripts/celltype_differential_abundance.py`): per-ROI densities (`imc.tl.celltype_density`), pairwise two-sided Mann-Whitney (`grouped_mwu_test`) + BH, unit = ROI; patient clustering ignored. ROIs: panel G 349, panel H 352; 123 patient IDs (GGO##), median 3 ROIs/patient/panel.
**New**: (a) LMM log1p(density) ~ stage + (1|patient) with Wald pairwise/trend contrasts; (b) patient-aggregated Spearman trend (AIS<MIA<IAC) and paired Wilcoxon (normal vs tumor). BH within each test family.

## Held
- Initiation (N->AIS) rise of B/CD4/CD8: ROI MWU BH q 2e-11 (G, B) to 6e-18; LMM q 6e-8 to 4e-26 (manuscript 1.78e-11 is consistent with ROI-level MWU, family unspecified). Exception: panel H B cells LMM q=0.07 (ROI MWU q=0.011).
- Mast, PMN-MDSC, macrophage early rise N->AIS (LMM q<1e-5) and no further rise AIS->IAC (q>=0.14): "acute early, static after" holds. Monocytes keep rising (AIS->IAC LMM q=0.049).
- All normal->tumor contrasts for all populations significant at patient level (paired Wilcoxon q<=0.003).
- Treg~CD8 rho 0.67, Treg~CD4 0.67 (ROI-level; manuscript 0.65/0.66 reproduced within rounding).
- Fibroblast (aSMA+) and mesenchymal-like keep rising within tumor stages (LMM trend AIS<MIA<IAC: mesenchymal q<1e-5; aSMA+ q 0.04 in G and H). Patient-level trend: mesenchymal q=0.0003, aSMA+ (H) q=0.002.

## Weakened
- "More gradual changes across tumor subtypes (p<=0.03)": ROI MWU supports some pairs (e.g. CD4 AIS->IAC q=0.001 G; CD8 AIS->MIA q=0.019 G) but under LMM only panel H B (AIS->MIA q=0.044, AIS->IAC q=0.027) stays below 0.05. LMM tumor-trend: CD4 T q=0.057, Treg q=0.057 (G); CD8 q=0.65 (G), 0.25 (H). Patient-level Spearman trend: CD4 (G) q=0.018, Treg (G) q=0.027, B (H) q=0.026; CD8 q=0.07/0.09.
- Treg~CD8/CD4 correlation partly stage-driven: stage-adjusted rho 0.44/0.42; patient-mean (tumor) 0.53/0.47; within-patient 0.61/0.61.

## Failed
- Endothelial increase across tumor stages: ROI MWU AIS->IAC q=0.066 (G)/0.13 (H); LMM trend AIS<MIA<IAC q=0.65/0.78. Endothelial rises at initiation only. Manuscript line "CD31+ ... all increased significantly (adjusted p up to 0.046)... trends continued and strengthened" does not hold for endothelial within tumor stages.
- CD8 T as a progression-increasing population (within tumors): not supported at patient level.

## Author input
1. 123 distinct patient IDs appear in the ROI map vs 122 patients in the patient-level file/text; clarify the extra ID (second lesion?).
2. Original `grouped_mwu_test` BH family (per panel? per condition?) is inside imc_analysis (not in repo); the 1.78e-11 value could not be matched exactly (nearest: panel G B 2.2e-11).
3. Fig 2c-h and 3a-b annotations still show ROI-level MWU p-values; consider adding mixed-model q-values or a supplementary table (`roi_mixed_models_all.csv`).
