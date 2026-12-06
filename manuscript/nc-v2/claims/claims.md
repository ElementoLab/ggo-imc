# Claims ledger (started 2026-12-06)

| Claim | Where | Evidence | Status |
|---|---|---|---|
| Group 4 IAC 52% vs 28.5% cohort, Fisher p=0.006 | Results, Abstract | repro/group4_robustness.md | Reproduced (p=0.0061). Best-of-4 p=0.017; adjusted OR 3.3 (1.2-8.7) |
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
| Fibrotic/immune-poor axis associated with IAC, replicated by two independent panels | Abstract, Results | OR 1.9 (1.2-2.9); panel G 1.9, H 1.6; rho(G,H)=0.62 | Supported (headline claim, replaces Group 4 as primary) |
| Axis unrelated to CT class | Abstract, Results | Kruskal p 0.51/0.09/0.13; PNS-only OR 1.9 (0.9-3.7) n.s. | Supported for association; within-PNS added value unproven |
| Four discrete groups are reproducible | Results | per-panel Ward ARI(G,H)=0.09 | NOT supported; groups are descriptive only |
| Axis adds to radiology for IAC | Abstract, Results | LRT p=0.006; AIC 127.9->122.3; CV AUC 0.72->0.76 | Supported (modest AUC gain) |
| Axis independent of genotype | Results | OR 1.7 (0.9-3.1) after EGFR/KRAS/TP53+smoking; score higher in TP53/EGFR-mut | Imprecise; disclosed |
| Patient groups: G1 42, G2 3, G3 52, G4 25 (deterministic k-means) | Results, Fig 5 | repro/group4_robustness.md | Updated 2026-12-06; G4 statistics unchanged, G2 is a 3-patient outlier |
