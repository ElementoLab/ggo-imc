# Claims ledger (started 2026-12-06)

| Claim | Where | Evidence | Status |
|---|---|---|---|
| Group 4 IAC 52% vs 28.7% cohort, Fisher p=0.006 | Results, Abstract | repro/group4_robustness.md | Reproduced (p=0.0061). Best-of-4 p=0.016 (one lesion/patient 0.026); adjusted OR 3.3 (1.2-9.5) |
| Group 4 radiologically similar | Results, Abstract | PNS 56.5 vs 51.6%, p=0.82; power 0.62 for 25-pt diff | Supported but under-powered; wording hedged |
| Fibrotic phenotype not just invasion | Discussion | Fib/Mesen higher in G4 AIS+MIA, p<=0.0005 | Supported |
| Groups are discrete | Results | silhouette 0.07-0.12 | Weak; framed as continuum, continuous score added |
| Published grouping regenerable | Methods | ARI 0.49 from stored matrices | NOT verified - author action |
| CD8 T rises across progression (patient-level) | Results/Fig 2 | q=0.07 patient-level | Check Fig 2 ROI-level vs patient-level wording |
| Lymphocytes (B, CD4, CD8) largest rise N->AIS, adj p=1.78e-11 | Results/Fig 2c | repro/roi_mixed_models.md | Holds at ROI level and under patient random-intercept LMM (q<1e-7; panel H B q=0.07) |
| Gradual changes across tumor subtypes p<=0.03 | Results/Fig 2c | same | Weakened: only partly retained in LMM; CD8 not supported; text revised |
| Treg~CD8 rho 0.65, Treg~CD4 rho 0.66 | Results/Fig 2e | same | Reproduced (0.67/0.67); stage-adjusted 0.44/0.42; text revised |
| Endothelial/aSMA+/vimentin+ increase, 'strengthen' with progression, adj p<=0.046 | Results/Fig 3a | same | aSMA+ and vimentin+ hold within tumors; endothelial fails within tumors (q>=0.65); text revised |
| Mast, PMN-MDSC acute early rise, plateau | Results/Fig 2j-k | same | Holds |
| Unit of analysis for density tests | Methods | scripts/celltype_differential_abundance.py | ROI (clustering ignored); LMM sensitivity analysis added |
| Fibroblast density associated with IAC, replicated by two independent panels | Abstract, Results | OR 2.6 (1.6-4.3); panel G 2.0, H 2.7; rho(G,H)=0.68; family-wise p 0.0015 (H), 0.05 (G); adjusted incl. genotype/smoking 3.2 (1.4-7.0); PNS-only 2.2 (1.1-4.4) | Supported; selected post hoc from 24 densities (FW-controlled); needs external cohort |
| Fibroblast density adds to radiology; partly tracks it | Abstract, Results | LRT p=1e-4; CV AUC 0.66->0.77; fib vs radiology Kruskal p=0.063 (PNS -0.33, PS -0.11, S 0.39) | Supported; 'unrelated to CT' claim withdrawn |
| Immune-poor framing | (removed) | CD4/CD8 higher in IAC (OR 1.9/1.7); composite fib-minus-immune OR 1.4 when defined identically on shared types (p=0.10), rank 30/60 of signatures | Not supported; replaced by fibroblast-rich framing |
| Cross-panel classifier | Results | Train G->H out-of-fold AUC 0.71-0.72; permuted p=0.005 | Supported |
| Four discrete groups are reproducible | Results | per-panel Ward ARI(G,H)=0.09 | NOT supported; groups are descriptive only |
| Axis adds to radiology for IAC | Abstract, Results | LRT p=0.006; AIC 127.9->122.3; CV AUC 0.72->0.76 | Supported (modest AUC gain) |
| Axis independent of genotype | Results | OR 1.7 (0.9-3.1) after EGFR/KRAS/TP53+smoking; score higher in TP53/EGFR-mut | Imprecise; disclosed |
| Patient groups: G1 42, G2 3, G3 52, G4 25 (deterministic k-means) | Results, Fig 5 | repro/group4_robustness.md | Updated 2026-12-06; G4 statistics unchanged, G2 is a 3-patient outlier |
| Fibroblast/IAC association externally replicated | (none) | repro/external_replication_results.md | NOT replicated/untested: Altorki primary test not run (no histology labels); GSE282617 bulk fibroblast score IAC vs AIS+MIA AUC 0.54 (0.39-0.69), uninformative at n=60; do not claim replication |
