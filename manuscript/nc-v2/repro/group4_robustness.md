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

## Cross-panel replication (scripts/scratch/crosspanel_replication.py; results/robustness/crosspanel_*)
- Merge step in `create_patient_density_matrix.py` (`G.X = G.X + H.X/2` on an AnnData slice) is not an average and the stored merged matrix equals neither G, G+H/2 nor (G+H)/2 for shared types (medians lower than either panel). The published grouping's input is therefore not reproducible; this likely explains ARI 0.49 on re-clustering.
- Panels G/H are independent antibody sets on the same 122 patients. Per-panel fibrotic/immune-poor scores: rho=0.62 (p=3.5e-14). IAC OR/SD: G 1.90 (1.24-2.92), H 1.62 (1.08-2.44), combined 1.89 (1.23-2.91; bootstrap 1.28-3.19); +size 1.94 (1.23-3.08). Not significantly related to radiology (Kruskal p 0.51 / 0.09 / 0.13). Within PNS only OR 1.85 (0.93-3.70), p=0.08 (n=61).
- Discrete groups do NOT replicate across panels: Ward k=4 per panel ARI(G,H)=0.09. "Concordant high in both panels" subgroup IAC 35% vs 26%, p=0.36 (not significant).
- Decision: claim moved from "Group 4" to the continuous cross-panel axis. A z-within-panel merged reconstruction gave a larger fibrotic cluster (n=54) with OR 6.1 but 39% vs 59% PNS (CT-visible); NOT adopted (outcome-selected, contradicts CT-blind framing, forking-paths risk). Reported here for transparency.

## Incremental value & confounding (scripts/scratch/incremental_value.py; n=116 with radiology)
- LRT radiology vs radiology+score: chi2=7.55, p=0.006; AIC 127.9 -> 122.3. Repeated 5-fold CV AUC 0.718 -> 0.763 (gain 0.044; split-to-split spread -0.10..0.16, >0 in 74% of splits) - modest, do not overclaim.
- Ordinal AIS<MIA<IAC: score alone OR/SD 1.36 (0.97-1.90) p=0.07; with radiology 2.34 (1.04-5.28) p=0.04 (suppression; not used as a headline).
- Score higher in TP53-mut (p=0.002) and EGFR-mut (p=0.017); not KRAS/RBM10. Full adjustment (radiology, EGFR/KRAS/TP53, smoking, size) OR 1.71 (0.93-3.12), p=0.083, n=95. Disclosed in Results/limitations.

## Group derivation recovered (scripts/scratch/kmeans_reproduction.py)
- R script not found (scripts/exploratory .Rmd is a stub; results/heatmap_data.csv holds exported labels only). Inference: published Groups = k-means (k=4) on z-scored 16-celltype matrix (patient_celltype_broad_density.h5ad), e.g. ComplexHeatmap km=4 (single random start, seed unrecorded).
- Deterministic 200-start k-means: ARI 0.74 vs published; Group 4 Jaccard 0.92 (24/25), Group 1 39/40, Group 3 44/52, Group 2 (n=7) not recovered. Hierarchical best ARI 0.49.
- Fragility: single-start k-means recovers G4 (J>=0.9) in 4% of 500 seeds; seed-to-seed ARI median 0.35. The Group 4 *definition* is seed-dependent; the fibrotic *axis* (continuous score, cross-panel) is not.
- Deterministic fibrotic cluster: n=25, IAC 52% vs 23%, OR 3.69, p=0.0061, PNS 52% vs 49% - same as published.

## Deterministic groups adopted (2026-12-06; scripts/scratch/make_det_groups.py, make_fig5_v2.py)
- New labels: k-means k=4, n_init=200, random_state=0 on z-scored patient_celltype_broad_density (16 cell types); file results/patient_celltype_broad_density_group_det.h5ad (original *_group.h5ad untouched; old labels kept in obs['Group_published']). Agreement with old labels 87.7%.
- Sizes: G1 42 (34.4%), G2 3 (2.5%), G3 52 (42.6%), G4 25 (20.5%) [old: 40/7/50/25].
- G1: 22 AIS/16 MIA/4 IAC; PNS 26/PS 8/S 5/unk 3. G2: 1 AIS/2 MIA; all PNS (PMN-MDSC and NK z~+4.5; outlier cluster). G3: 16/18/18; PNS 19/PS 18/S 14/unk 1. G4 unchanged: 5/7/13; PNS 13/PS 5/S 5/unk 2.
- Group 4 statistics essentially unchanged (RUN_TAG=_det, results/robustness_det/): unadjusted OR 3.69 (1.48-9.24) p=0.0061; +size 3.44 (1.31-9.04); +size/age/sex/smoking 3.31 (1.24-8.81); +radiology 4.07; full 3.17 (0.97-10.3, p=0.056); MH OR 3.52 (1.28-9.65) p=0.011; permutation p=0.0168; size KW p=0.68; fib/mesen in AIS+MIA p=0.0002 / <0.0001; PNS 56.5% vs 51.6%, p=0.82; power unchanged.
- Changed claims: group sizes/percentages and G1-G3 histology/radiology tallies; G2 now a 3-patient outlier (not "macrophage-enriched"); PCA text no longer calls G1+G2 intermediate; seed-sensitivity wording (single-start recovers G4 in ~5%).
- Fig 5 v2 notes: panel b microscopy is reused from the original figure (images chosen under the OLD grouping; G2 image in particular may not belong to the new 3-patient G2 - author to confirm or swap). Panel c scores = mean z-scored density of member cell types (scanpy score_genes control-gene subtraction not estimable with 16 features); original used score_genes. Panel a ordering within group = Ward leaf order (no dendrogram drawn).
