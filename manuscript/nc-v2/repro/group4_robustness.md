# Group 4 robustness (run 2026-12-06)

Script: `scripts/scratch/group4_robustness.py`. Outputs: `results/robustness/*.csv`, `summary.txt`, `figures/exploratory/group4_robustness.pdf`.

## Findings
- Group 4 -> IAC: OR 3.7 (1.5-9.2) unadjusted; 3.3 (1.2-8.7) +size/age/sex/smoking; MH radiology-stratified 3.5 (1.3-9.7); fully adjusted incl. radiology 3.1 (0.96-10.2, p=0.058, n=106).
- Best-of-4-groups permutation p = 0.017 (nominal 0.006). Size does not differ across groups (KW p=0.64).
- Fib./Mesen. densities higher in G4 within AIS+MIA (p=0.0005 / <0.0001): fibrotic phenotype is not just invasion.
- Continuous fibrotic/immune-poor score: OR 1.85/SD (1.20-2.85); adjusted 1.86 (1.17-2.95); not associated with radiology (p=0.31); within PNS only OR 1.89 (0.91-3.92, p=0.087, n=61). AUC 0.65.
- Radiology: PNS 56.5% G4 vs 51.6% rest (p=0.82); power 0.26 / 0.62 / 0.80 for 15 / 25 / 30-pt differences. "Radiologically indistinguishable" is under-powered for modest differences.
- Cluster structure weak: silhouette 0.07-0.12 for k=2-8, k=4 not optimal. Surrogate Ward re-clustering fibrotic cluster n=36, IAC OR 3.4 (p=0.005), Jaccard 0.65 with published G4; bootstrap OR>1 in 92%, median 2.8, 95% interval 0.74-11.1.
- Patient-level trend vs AIS<MIA<IAC (BH): Mesen.-like q=0.0002, Fib. 0.008, B/Treg/CD4 0.025, Mono. 0.03, Epi.-like (neg) 0.036; CD8 T q=0.07 (not significant at patient level).

## Reproducibility problems found (author action)
1. Published Group labels are NOT regenerable from stored matrices: best of ~600 configs gave ARI 0.49 (z-score, Euclidean, Ward, 16 celltypes). `patient_celltype_broad_density_group.h5ad` (14 celltypes) differs from `patient_celltype_broad_density.h5ad` (16). The R/ComplexHeatmap call is not in the repo. Recover the exact input/params or re-derive and relabel.
2. Count mismatch: stored file has 122 patients (AIS 44, MIA 43, IAC 35; PNS 61/PS 31/S 24/unk 6) vs manuscript 123 lesions (MIA 44, PNS 62). One lesion (second lesion of a patient) is not in the patient-level file. IAC rate 35/122 = 28.7% here vs 28.5% (35/123) in text.
3. Manuscript text previously said CD8 T increases with progression; at patient level CD8 T trend is q=0.07 (Fig 2 uses ROI-level tests).
