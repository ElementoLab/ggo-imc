# External replication: results (run 2026-12-13)

Plan: `external_replication_prereg.md`. Script: `scripts/scratch/external_fibroblast_replication.py`. Outputs: `results/external_replication/` (summary.txt + csv).
S1 = mean z-score of log2(FPKM+1) for COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, FAP (z across tumor samples).

## Verdict
**No pre-registered success criterion was cleanly met on the originally planned datasets; the later independent datasets lean in the supportive direction but are inconclusive.** Datasets 1-3 (Altorki primary not runnable; GSE282617 AUC 0.54, 0.39-0.69; GSE308103 sample-level AUC 0.41, 0.25-0.59) were null/uninformative. Of the Addendum C datasets, D4 (GSE166720 bulk) met its pre-registered criterion (AUC 0.71, 0.53-0.86, one-sided p=0.014; ordinal OR/SD 2.2), D5 (GSE164789 scRNA) pointed the same way but did not meet it (AUC 0.67, 0.47-0.86, one-sided p=0.058), and D6 is descriptive only (AUC 0.40, n=11). The random-effects pool of D2/D4/D5 is AUC 0.62 (95% CI 0.51-0.72), a small positive association with a CI that barely excludes 0.5 and a lower bound compatible with a negligible effect. Heterogeneity is low but each study is small, the pooled CI treats pre-registered datasets selected in sequence, and D4's signal rests on COL1A1/COL1A2/COL3A1/FAP while DCN/PDGFRA go the other way (the S1 score is gene-set sensitive). This is weak, direction-consistent support at best; it is not a replication of the IMC effect size (OR 2.6/SD) and the nulls remain uninformative at these n.

_Note (added later): an indirect, supportive-only pattern/grade analysis in invasive tumors (Datasets 7-9, Addendum D) is appended at the end of this file; it does not change the verdict above._

## Dataset 1: GSE193725 (Altorki 2022; same institutional lineage as this cohort, not fully independent)
- Per-sample AIS/MIA/IAC labels are NOT in GEO and the supplement could not be retrieved (bot checks). **Primary test (IAC vs AIS+MIA within pNS) and ordinal model: NOT RUN.** Labels were not inferred.
- Secondary, CT labels from GEO (23 pNS, 19 solid tumors in matrix; GGO_95.1/.2 unmatched): solid vs pNS S1 AUC 0.64 (0.46-0.82), p=0.12; OR/SD 1.41 (0.73-2.70). Direction matches the IMC finding (fibroblast tracks solidity) but is not significant.
- Descriptive per-gene (not tests of the hypothesis): COL1A1/COL1A2/COL3A1/FAP higher in solid; DCN/PDGFRA lower.

## Dataset 2: GSE282617 (Zhu 2022 Exp Mol Med, bulk RNA-seq; IAC 23, MIA 17, AIS 20)
Labels from GEO overall_design (JRX=IAC, WJR=MIA, YWA=AIS); counts match the paper.
| Test | AUC / OR | 95% CI | p |
|---|---|---|---|
| IAC vs AIS+MIA, S1 | AUC 0.54 | 0.39-0.69 | 0.59 |
| same, logistic OR/SD (+purity) | 1.01 (1.01) | 0.60-1.71 | 0.96 |
| ordinal AIS<MIA<IAC, OR/SD (+purity) | 0.79 (0.77) | 0.51-1.25 | 0.32 (0.27) |
| MIA vs AIS (descriptive) | AUC 0.23 | 0.08-0.40 | 0.005 (MIA lower) |
| IAC vs MIA (descriptive) | AUC 0.68 | 0.50-0.84 | 0.056 |
Sensitivity excluding WYA12: IAC vs AIS+MIA AUC 0.56 (0.40-0.71), p=0.43; conclusions unchanged.
Per-gene (descriptive): COL1A1 and FAP higher in IAC; DCN and PDGFRA lower. The score is therefore sensitive to gene choice; the flat trend is driven by MIA < AIS.

## Limits
- Sample IDs are not patient IDs: patient clustering could not be assessed in GSE282617.
- Sample numbering in the matrix does not fully line up with GEO titles (e.g., WJR18 in matrix, not in GEO); column "WYA12" assumed YWA12.
- MCP-counter, EPIC, ESTIMATE not run (R packages unavailable); epithelial-gene purity used instead.
- Bulk fibroblast-gene score mixes fibroblast number, activation state and tumor-cell dilution; it is not the same quantity as IMC αSMA+ fibroblast density.

## Implications for the manuscript
- Do NOT claim external replication. The limitations already state that independent, outcome-annotated cohorts are needed; keep that.
- Optional honest sentence for Supplementary/Discussion: "In public bulk RNA-seq (GSE282617; n=60 tumors) a fibroblast gene score was not associated with IAC (AUC 0.54, 95% CI 0.39-0.69), though the assay and sample size limit inference."
- To close the gap: obtain the Altorki per-sample histology key (primary test; likely from the WES sample sheet).

## Deviations from the pre-registration
- z-scoring across tumor samples only (not all samples).
- MCP-counter/EPIC/ESTIMATE not run (packages unavailable); epithelial gene-mean purity covariate only.
- Altorki primary and ordinal tests not run (no histology labels).
- WYA12 treated as YWA12 with a sensitivity analysis.


## Dataset 3: GSE308103 (Zhu et al., Cancer Cell 2026; snRNA-seq, 10x Fixed RNA, FFPE)
Script: `scripts/scratch/external_gse308103.py`. Outputs: `results/external_replication/gse308103_*.csv`, `summary_gse308103.txt`. Histology and patient taken verbatim from GEO sample titles (sample map: `gse308103_sample_map.csv`); nothing inferred.

**Data.** 75 samples, 23 patients (patients 3-25). Samples: 24 Normal, 9 AAH, 14 AIS, 4 MIA, 24 LUAD (several patients have a "second" AAH/AIS/LUAD/Normal sample). Patients with AIS: 12; MIA: 4 (10, 13, 15, 18); every patient (23/23) has a LUAD sample; 16 patients have both an AIS/MIA and a LUAD sample.
**Pipeline.** Dense count tables; QC >=200 genes, mito <20% (794,860 nuclei kept); per-sample library-size normalisation (1e4) + log1p; 3,000 HVG (batch = patient) plus the fixed marker genes; 30 PCs; Harmony by patient; Leiden (res 1.0, 33 clusters, all nuclei). Cluster class = highest mean of per-gene max-scaled cluster means over the Addendum A marker sets (fibroblast COL1A1/COL1A2/DCN/LUM; epithelial EPCAM/NKX2-1/KRT7/KRT8/KRT18; immune PTPRC; endothelial PECAM1/VWF; pericyte/SMC RGS5/ACTA2); score <0.25 = other; a fibroblast cluster with EPCAM/PTPRC/PECAM1 score >=0.5 relabelled other. Cluster scores: `gse308103_cluster_scores.csv`.
**Nuclei per class (total).** fibroblast 122,616; epithelial 214,104; immune 269,215; endothelial 110,704; pericyte/SMC 34,237; other 43,984. Per-sample and per-patient-by-histology counts: `gse308103_counts_per_sample.csv`, `gse308103_counts_per_patient_histology.csv`.

**Primary test as first registered (Addendum A): NOT COMPUTABLE; amended primary (Addendum B, within-patient paired) was run and is NOT met.** The registered unit is the highest-grade lesion per patient; all 23 patients have a LUAD sample, so the AIS+MIA arm is empty. The primary test was not altered or replaced; the analyses below are the pre-registered sensitivity analysis and secondary tests, run in its place, and are labelled as such.

| Analysis (fibroblast fraction of all nuclei unless stated) | n | Result |
|---|---|---|
| All lesion samples, AIS+MIA vs LUAD, patient-clustered bootstrap (sensitivity) | 18 vs 24 samples | AUC 0.41 (0.25-0.59); one-sided p (IAC higher, naive MWU) 0.84; two-sided 0.34; mixed-model (patient intercept) beta -0.007, p=0.35 |
| Fibroblast / non-epithelial nuclei | 18 vs 24 | AUC 0.43 (0.26-0.60); one-sided p 0.77; mixed p=0.50 |
| Fibroblast + pericyte/SMC ("stromal mesenchymal") | 18 vs 24 | AUC 0.37 (0.24-0.51); one-sided p 0.92; mixed p=0.17 |
| Within-patient paired, LUAD vs AIS/MIA (the amended primary test, prereg Addendum B, fixed before fibroblast values were computed) | 16 patients | LUAD higher in 9/16; median diff +0.0035; Wilcoxon one-sided p=0.75 (non-epithelial: 8/16, p=0.67; stromal: 8/16, p=0.75) |
| Spearman trend AIS<MIA<LUAD (samples; naive) | 42 | rho -0.09 (p=0.57); non-epithelial -0.08; stromal -0.16 (p=0.31) |

Mean fibroblast fraction by histology: Normal 0.161, AAH 0.164, AIS 0.154, MIA 0.177, LUAD 0.152. Success criterion (AUC>0.5, one-sided p<0.05, IAC higher) is not met on any version; the data show no difference.

**Deviations / caveats (Dataset 3).**
- Primary patient-level test degenerate (above); sample-level and within-patient analyses used instead. Naive Wilcoxon p-values treat samples as independent; the clustered bootstrap CI and mixed model account for patient. Mixed models gave boundary-convergence warnings (random-intercept variance near 0).
- Spearman/ordinal trend run on samples, not patients (no Jonckheere); MIA n=4.
- Nuclei isolation under-captures fibroblasts; no CT class; nuclei fractions depend on tissue sampling and cluster resolution; counts in lesion samples vary 1.3k-61k nuclei.
- Cluster annotation is rule-based and unreviewed against UMAP; a few clusters are ambiguous (cluster 9, 15.9k nuclei, endothelial 0.62 vs fibroblast 0.54 scores -> endothelial; cluster 13, 3.4k, fibroblast with immune score 0.47). Fibroblast fraction (~15% of nuclei) is high for nuclei data, so some contamination of the fibroblast class by other stromal types is possible. Annotation was not tuned after seeing group differences.
- Integration used all 794,860 nuclei (no subsampling); Harmony stopped before convergence at 10 iterations.
- Scanpy 1.11.5, Leiden via igraph, random_state 0.
- The null is uninformative at this n (CI 0.25-0.59 includes both modest positive and negative effects); do not claim non-replication, and do not claim support.


## Dataset 4: GSE166720 (Mount Sinai bulk RNA-seq FPKM; NIHAD cohort)
Script: `scripts/scratch/external_datasets_4to6.py d4`. Outputs: `results/external_replication/gse166720_*`. Labels verbatim from GEO `histology` field.
**Counts (verified).** 53 samples: AIS 13, MIA 6, LPA 13, SOL 7, AC 6, MP 5, PAP 2, and one sample (NIHAD63) with NO histology in GEO (excluded, not inferred). The scout's PAP 1 / total 52 differs: real is PAP 2 and 52 labelled + 1 unlabelled. Used: 52 labelled tumors; primary arms: IAC-spectrum (AC+SOL+MP+PAP) n=20 vs AIS+MIA n=19; LPA (13) excluded from the binary test per Addendum C. S1 z-scored across the 52 labelled tumors; MCP-counter/EPIC not run.
| Test | Result |
|---|---|
| PRIMARY IAC-spectrum vs AIS+MIA, S1 | AUC 0.708 (0.534-0.855), one-sided p=0.0137, two-sided 0.027. Criterion MET |
| Logistic invasive vs AIS+MIA, OR/SD (+purity) | 2.52 (1.14-5.59) p=0.023; 2.41 (1.06-5.49) p=0.037 |
| Ordinal AIS<MIA<LPA<invasive (n=52): Spearman | rho 0.349, p=0.011 |
| Ordinal logit OR/SD (+purity) | 2.17 (1.25-3.77) p=0.006; 2.07 (1.18-3.63) p=0.012 |
| Epithelial purity score, invasive vs AIS+MIA (descriptive) | AUC 0.43 (0.23-0.62); not higher in invasive |
Per-gene (descriptive, not tests of the hypothesis): AUC COL1A1 0.89, COL1A2 0.86, COL3A1 0.87, FAP 0.81, LUM 0.54, DCN 0.39, PDGFRA 0.37. Mean S1 by histology: AIS -0.51, MIA 0.01, LPA 0.00, AC 0.39, MP -0.18, PAP -0.72, SOL 0.93 (non-monotone; PAP/MP low).
Caveats: collagen/FAP-driven score; mixes invasive subtypes (SOL/AC high, PAP/MP low); sample = patient not verifiable; no CT class; score is not cell density.

## Dataset 5: GSE164789 (Guangzhou scRNA-seq 10x, tumor and adjacent libraries)
Script: `external_datasets_4to6.py d5`. Outputs: `gse164789_*`. Labels, patient (title prefix; age/sex agree) and tissue from GEO metadata; adjacent ('-A', 'source: neoplasm-adjacent') and 16 TCR libraries excluded.
**Counts (verified).** 31 tumor libraries from 29 patients. Library histology: IAC 15, MIA 11, AIS 5. Patient HYY has discordant libraries (HYY-T1 IAC, HYY-T2 MIA); rule declared before fractions were computed: patient histology = highest-grade tumor library -> HYY = IAC. Resulting patients: AIS 5, MIA 9, IAC 15 (Addendum C stated AIS 5/MIA 10/IAC 14, i.e. HYY as MIA). Primary arms therefore IAC 15 vs AIS+MIA 14 (deviation; sensitivity below).
**Pipeline.** Per library: QC >=200 genes, mito <20%, random subsample to <=3,000 cells (89,245 cells total); per-cell normalisation 1e4 + log1p; 3,000 HVG (batch = patient) plus fixed markers; 30 PCs; Harmony by patient (converged in 7 iterations); Leiden res 1.0 (28 clusters); same marker-score annotation rule as D3 (fibroblast COL1A1/COL1A2/DCN/LUM; epithelial; immune; endothelial; pericyte/SMC; other). Cluster 10 = fibroblast (1,463 cells); cluster 24 = pericyte/SMC (324). Not tuned after seeing group differences. Cluster scores: `gse164789_cluster_scores.csv`. Fraction = per library, averaged over tumor libraries per patient (`gse164789_per_patient.csv`).
| Test (patient level) | Result |
|---|---|
| PRIMARY fibroblast fraction of all cells, IAC (15) vs AIS+MIA (14) | AUC 0.674 (0.467-0.860), one-sided p=0.058, two-sided 0.116. Criterion NOT met |
| Fibroblast / non-epithelial cells | AUC 0.690 (0.476-0.876), one-sided p=0.042 (secondary) |
| Fibroblast + pericyte/SMC (extra) | AUC 0.652 (0.438-0.843), one-sided p=0.085 |
| Spearman AIS<MIA<IAC (fraction; non-epi) | rho 0.24, p=0.21; 0.27, p=0.15 |
| Sensitivity: HYY coded MIA (IAC 14 vs AIS+MIA 15; the Addendum C counts) | AUC 0.712 (0.514-0.886), one-sided p=0.027 (post hoc coding; not the primary) |
Mean fibroblast fraction: AIS 0.010, MIA 0.011, IAC 0.022. Caveats: subsampling to 3,000 cells/library; tissue dissociation under-represents fibroblasts and fractions vary widely (0.1-8%); rule-based annotation not reviewed against UMAP; the primary result depends on how one discordant patient is coded (p 0.058 vs 0.027), which is why the pre-declared highest-grade rule is the reported primary.

## Dataset 6: GSE150938 (Shanghai scRNA-seq, 11 GGN patients; descriptive only)
Script: `external_datasets_4to6.py d6`. Outputs: `gse150938_per_patient.csv`, `gse150938_summary.txt`. Matrix (raw, 52 MB) used only to check the author's labels; cell classes are the authors' (`majorCluster`) rather than re-clustered (deviation; cells are immune-dominated: 25,145 T cells of 46,377, 603 fibroblasts). Authors' fibroblast cluster carries DCN/LUM/COL1A2 and ~zero EPCAM/PTPRC/PECAM1 (raw-count means 0.02/0.18/0.09), consistent with the fixed definition.
Patients (RJLC13-1/-2 = one patient): AIS 1, MIA 4, IAC 6. Fibroblast fraction: AIS 0.0024; MIA 0.0150/0.0105/0.0108/0.0271 (mean 0.0159); IAC 0.0097/0.0098/0.0209/0.0212/0.0060/0.0053 (mean 0.0122). IAC vs AIS+MIA effect size AUC 0.40 (n 6 vs 5; no p-value or CI claimed). Direction is not supportive, but fractions are ~1% from an immune-enriched prep and n is 11.

## Pooled summary (Addendum C): D2 + D4 + D5, random-effects on logit(AUC)
SE of logit(AUC) = (logit(CI_hi)-logit(CI_lo))/3.92 from each bootstrap percentile CI (for D2 only the CI was retained; the same rule is applied to all three for consistency, not the raw bootstrap SE). DerSimonian-Laird.
| Dataset | AUC (95% CI) | n (low vs high) | one-sided p |
|---|---|---|---|
| D2 GSE282617 (bulk) | 0.54 (0.39-0.69) | 37 vs 23 | 0.30 (two-sided 0.59) |
| D4 GSE166720 (bulk) | 0.71 (0.53-0.86) | 19 vs 20 | 0.014 |
| D5 GSE164789 (scRNA) | 0.67 (0.47-0.86) | 14 vs 15 | 0.058 |
Pooled: random-effects AUC **0.62 (0.51-0.72)**, one-sided p=0.018; fixed-effect 0.62 (0.51-0.72). Cochran Q=2.19 (df 2, p=0.33), tau^2=0.016, I^2=9%. D3 (snRNA, sample-level AUC 0.41) and D6 (AUC 0.40, descriptive) are not in the pool as pre-specified (D3 has no patient-level primary; D6 descriptive) and would pull the estimate toward 0.5. With three studies the heterogeneity estimate is unreliable.

## Deviations (Datasets 4-6)
- D4: NIHAD63 has no GEO histology -> excluded (52 analysed); PAP n=2 not 1. S1 z-scored over the 52 labelled tumors. Per-gene and purity AUCs are descriptive extras.
- D5: HYY discordant -> highest-grade rule gave IAC 15 vs AIS+MIA 14 instead of 14 vs 15; coded-MIA sensitivity reported separately. Cells subsampled to <=3,000/library. Same rule-based annotation as D3, unreviewed against UMAP.
- D6: authors' cell labels used (no re-clustering); descriptive only.
- Meta-analysis SEs from CI width, not raw bootstrap SE.
- Pooled dataset selection: D2/D4/D5 were chosen by the pre-registration, but D4/D5 were located by a scout after D1-D3 were null; all outcomes reported.

## Pooled summaries (added by main agent; random-effects on logit AUC, SE from CI width)
| Pool | AUC (95% CI) | one-sided p | I2 |
|---|---|---|---|
| D2 + D4 + D5 (pre-registered pool) | 0.62 (0.51-0.72) | 0.020 | 7% |
| D2 + D3 + D4 + D5 (all labelled independent sets, incl. snRNA GSE308103 null, AUC 0.41) | 0.57 (0.44-0.70) | 0.143 | 49% |
| D4 + D5 only | 0.69 (0.54-0.81) | 0.006 | 0% |
Reading: the evidence is weakly direction-consistent but not robust to including D3; heterogeneity rises to 49% when the snRNA set is added. D3 was a within-patient design (primary test differs), which is why it was outside the pre-registered pool, but a reviewer would include it. Report the all-sets pool as the headline if the pool is ever cited. D6 (n=11) excluded as descriptive. D5 primary depends on coding of one patient (HYY) with discordant libraries.

## Power and attenuation (added 2026-12-13; script output: results/external_replication/power_attenuation.txt)
Binormal simulation (equal variance, 2,000 draws), one-sided alpha 0.05, using the actual group sizes. Simplified; real expression distributions are not binormal.
| Dataset (obs AUC) | power if true AUC 0.76 | 0.65 | 0.60 | P(obs <= observed) if true 0.76 / 0.65 / 0.60 |
|---|---|---|---|---|
| D2 GSE282617 (0.54) | 0.98 | 0.62 | 0.34 | 0.00 / 0.07 / 0.21 |
| D3 GSE308103 (0.41) | 0.93 | 0.51 | 0.28 | 0.00 / 0.00 / 0.02 |
| D4 GSE166720 (0.71) | 0.91 | 0.50 | 0.23 | 0.23 / 0.73 / 0.89 |
| D5 GSE164789 (0.67) | 0.79 | 0.41 | 0.21 | 0.16 / 0.55 / 0.74 |
Interpretation (corrects an earlier statement that the nulls were uninformative at any effect size):
- The RNA-based nulls (D2, D3) ARE informative against an effect as large as the IMC estimate (AUC ~0.76) as measured by these RNA scores: they would have detected it with >90% power and their results are essentially incompatible with it.
- They are NOT informative against a smaller true effect (AUC 0.60-0.65): power is only 0.3-0.6. The IMC AUC was selected post hoc from 24 densities and is likely optimistic (winner's curse), and bulk/nuclear RNA measures fibroblast abundance noisily.
- D4 and D5 are compatible with a true AUC of ~0.60-0.70. D2 is compatible with 0.60 (p=0.21) but borderline at 0.65 (p=0.07). D3 is incompatible even at 0.65 (p<0.01); snRNA-seq under-captures fibroblasts (declared limitation), but this is an explanation, not a demonstration.
- Supportable statement: external RNA data do not support an effect as large as the IMC estimate; they are compatible, in 3 of 4 datasets, with a smaller positive association (AUC ~0.6-0.7). They do not confirm the IMC effect.


## Datasets 7-9: pattern/grade axis (invasive tumors only)
**Indirect / supportive only.** These cohorts (cBioPortal public API: luad_cas_2020, luad_cptac_2020, luad_oncosg_2020) contain no AIS/MIA; they test whether a fibroblast RNA score tracks predominant growth pattern/grade within invasive LUAD, not the AIS/MIA-to-IAC transition. Pre-registered in Addendum D. Script: `scripts/scratch/external_pattern_axis.py`; outputs `results/external_replication/pattern_axis_*.csv`, `summary_pattern_axis.txt`; raw API JSON in the session scratchpad (`ext/cbio/`).

**Score and data.** S1 = mean z of log RNA over available genes; unit = patient (one sample each). CAS: FPKM profile, log2(x+1); only COL1A1, DCN, LUM, FAP are in the portal (COL1A2, PDGFRA absent), and only 51 of 103 tumors have mRNA. CPTAC: log-scale continuous mRNA, all six genes, 110. ONCOSG: only Z-score profiles exist (all-sample median z used; rank-based tests), 169 of 305 tumors have RNA, all six genes.

**Counts.** Clinical (verified against scout): CAS acinar 46, solid 20, papillary 17, lepidic 5, micropapillary 2; CPTAC acinar 76, papillary 9, solid 9, micropapillary 4, lepidic 3; ONCOSG acinar 105, papillary 25, solid 21, lepidic 10, micropapillary 4, grade 17/129/24. Analysed (RNA available, trend-eligible): CAS 47 (acinar 19, solid 17, papillary 9, lepidic 2, micropapillary 0); CPTAC 101 (76/9/9/4/3); ONCOSG pattern 135 (acinar 87, papillary 19, solid 18, lepidic 8, micropapillary 3), grade 143 (well 14, moderate 109, poor 20).

| Test (direction: higher S1 with less-lepidic/higher grade) | CAS | CPTAC | ONCOSG |
|---|---|---|---|
| Pattern Spearman rho (boot 95% CI), one-sided p | 0.15 (-0.15 to 0.42), p=0.155 | -0.21 (-0.39 to 0.005), p=0.98 (two-sided 0.036, opposite direction) | 0.075 (-0.10 to 0.25), p=0.193 |
| AUC solid+micropapillary vs rest (CI), one-sided p | 0.59 (0.41-0.77), p=0.157 | 0.28 (0.16-0.41), p=0.995 | 0.58 (0.44-0.71), p=0.125 |
| Ordinal logit OR/SD S1, adj stage; one-sided p | 0.92 (0.49-1.72), p=0.60 (n 47) | 0.62 (0.32-1.18), p=0.93 (n 71) | 1.33 (0.87-2.03), p=0.091 (n 133) |
| ... adj stage + purity proxy | 1.23 (0.59-2.53), p=0.29 | 0.87 (0.37-2.03), p=0.63 (n 70) | 1.31 (0.81-2.10), p=0.134 |
| Grade Spearman (well<mod<poor) | descriptive only: rho 0.19, p=0.094 (n 51) | n/a | 0.041 (-0.11 to 0.19), p=0.31 (n 143); OR/SD adj stage 1.06, p=0.37 |

**Pooled (random-effects, Fisher z, pattern trend, CAS+CPTAC+ONCOSG, n=283):** rho = -0.007 (95% CI -0.22 to 0.21), one-sided p=0.52; Q=6.10 (p=0.05), I2=67%.

**Non-monotone / group means.** CAS S1 by ordinal level: lepidic -0.23 (n 2), acinar/papillary -0.09, solid 0.00 (monotone, weak). CPTAC: lepidic -0.23, acinar/papillary +0.06, solid/micropapillary -0.44 (inverted U; acinar 0.08, papillary -0.08, solid -0.50, micropapillary -0.32). ONCOSG: lepidic 0.01, acinar/papillary -0.08, solid/micropapillary 0.27 (acinar 0.03, papillary -0.58, solid 0.20, micropapillary 0.69 n=3); grade means well 0.08, moderate -0.07, poor 0.13 (non-monotone). The pre-declared counter-risk (solid/micropapillary tumors less desmoplastic) is observed in CPTAC and not contradicted elsewhere; this is reported, not explained away.

**CPTAC protein (secondary readout, COL1A1/DCN/LUM/FAP TMT mean z):** pattern trend rho=-0.13 (CI -0.31 to 0.07), one-sided p=0.90 (n 101); same shape as RNA (ord means -0.34 / 0.05 / -0.35). RNA-vs-protein score rho=0.74.

**Measurement validity (orthogonal check, not a hypothesis test).** S1 vs pathologist STROMA %, CAS: rho=0.35 (CI 0.05-0.59), p=0.013, n=51 (modest; 4-gene score, one section vs bulk RNA). S1 vs ESTIMATE stromal score, CPTAC: rho=0.87 (CI 0.79-0.92), n=110 (high, partly circular as both are stromal-gene RNA signatures). Descriptive extras (not pre-registered): pathologist STROMA % does not rise with pattern in CAS (rho -0.23, n 47); ESTIMATE stromal falls with pattern in CPTAC (rho -0.23).

**Reading.** None of the three pre-declared primary pattern tests meets the success criterion; the pooled trend is null with high heterogeneity, and CPTAC trends in the opposite direction. Histologic stroma (STROMA %, ESTIMATE) shows the same lack of increase with solid/micropapillary architecture, so the null is not simply RNA measurement error, though the RNA score tracks histologic stroma only modestly in CAS. These data do not bear directly on the AIS/MIA-to-IAC claim; at most they argue that fibroblast abundance does not keep rising along the pattern axis within invasive tumors.

**Deviations (Addendum D).** (1) CAS: only 4 of 6 genes in the portal and 51/103 tumors with RNA; micropapillary n=0 in the analysed set (solid class = solid only). (2) ONCOSG has Z-scores only and 169/305 with RNA; both z-score profiles exist (all-sample and diploid-reference), the all-sample one was used a priori. (3) Purity proxy = each study's own purity field (CAS TUMOR_PURITY, CPTAC ESTIMATE RNA purity, ONCOSG PURITY), not the epithelial-gene z used earlier, because epithelial genes were not pulled. (4) Stage missing for part of CPTAC (n 71 in adjusted models); stage coded as numeric I-IV. (5) CAS mixed labels ("Solid (90%) + Acinar (10%)", etc.), mucinous, NOS, sarcomatoid, intestinal excluded from the trend per the declaration. (6) Spearman CIs by non-parametric bootstrap (2,000); one-sided ordinal-logit p derived from the two-sided Wald p. (7) CAS grade, STROMA-vs-pattern, ESTIMATE-vs-pattern and RNA-vs-protein results are extras, not in the pool.

## Exploratory: activated-CAF-matched score (Addendum E)
**EXPLORATORY, written after all S1 results.** Two scores are tested on the same samples (S1 pre-registered; S_CAF added), so multiplicity is acknowledged. S_CAF is a secondary, not a replacement for S1, and any positive S_CAF result cannot be called a replication. No other gene sets were tried.
Script: `scripts/scratch/external_caf_matched.py`. Outputs: `results/external_replication/caf_matched_tests.csv`, `caf_matched_per_gene.csv`, `caf_matched_scores.csv`, `caf_matched_summary.txt`.
**Scores.** S_CAF = mean over genes of the per-gene z (across the labelled tumors) of log2(FPKM+1) for ACTA2, TAGLN, FAP, POSTN, THBS2, COL11A1, PDPN, MMP11; all 8 present in both datasets, none missing. S1 uses the 7 genes of all prior analyses (COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, FAP). The Addendum E text lists S1 as six genes, omitting COL3A1; the prereg S1 definition (line 14) and every prior run include COL3A1, so S1 was kept as run. S1 recomputed here matches the saved prior scores (max |diff| < 1e-15).
**Tests.** Same as before: Wilcoxon one-sided (IAC higher), AUC with 2,000-bootstrap percentile CI, ordinal Spearman. D2 is IAC vs AIS+MIA (n 23 vs 37; ordinal over 60). D4 is IAC-spectrum vs AIS+MIA (n 20 vs 19; LPA excluded from the binary test; ordinal over 52).

| Dataset | Score | AUC (95% CI) | one-sided p | ordinal Spearman rho (p) |
|---|---|---|---|---|
| D2 GSE282617 | S1 | 0.54 (0.39-0.69) | 0.30 | -0.10 (0.46) |
| D2 GSE282617 | S_CAF | 0.55 (0.40-0.71) | 0.26 | 0.01 (0.95) |
| D4 GSE166720 | S1 | 0.71 (0.53-0.86) | 0.014 | 0.35 (0.011) |
| D4 GSE166720 | S_CAF | 0.78 (0.62-0.92) | 0.0014 | 0.41 (0.003) |
| D2+D4 pooled, random effects on logit AUC (exploratory) | S1 | 0.62 (0.44-0.76) | 0.093 | n/a |
| D2+D4 pooled, random effects on logit AUC (exploratory) | S_CAF | 0.66 (0.41-0.85) | 0.10 | n/a |

**Per-gene AUCs (descriptive, not tests).** D2: FAP 0.66, THBS2 0.67, MMP11 0.68, COL11A1 0.60, ACTA2 0.50, TAGLN 0.48, POSTN 0.47, PDPN 0.31 (CI 0.18-0.46; inverted). D4: POSTN 0.83, THBS2 0.85, COL11A1 0.84, FAP 0.81, MMP11 0.81, TAGLN 0.58, ACTA2 0.57, PDPN 0.43.

**Reading.** In D4 the S_CAF result is stronger than S1, but it is driven by ECM-type genes (POSTN, THBS2, COL11A1, FAP, MMP11) rather than by the α-SMA/TAGLN contractile genes that the IMC measure reflects, and the α-SMA/TAGLN components are weak there (AUC ~0.57). In D2 neither score separates IAC from AIS+MIA (both one-sided p > 0.25), and PDPN points the other way. So S_CAF does not resolve the D2 null, and the D4 gain is a single-dataset, post hoc observation. The pooled D2+D4 estimates are not significant on either score. The pre-registered S1 conclusions above are unchanged.
