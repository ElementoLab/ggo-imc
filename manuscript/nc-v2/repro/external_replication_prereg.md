# External replication of fibroblast density vs invasiveness: pre-registration

Written 2026-12-13, BEFORE any public-data analysis. Do not edit the primary tests after results are seen; append deviations in a "Deviations" section.

## Hypothesis (from this cohort)
Fibroblast abundance is higher in IAC than in AIS/MIA (IMC: OR 2.6/SD), including within pure non-solid (pNS) nodules (OR 2.2).

## Datasets, in order
1. GSE193725 (Altorki 2022, bulk RNA-seq FPKM; pNS vs solid). NOTE: same institution/lineage as this cohort; independent assay and samples? State this overlap in any text.
2. GSE282617 (Zhu 2022 Exp Mol Med; 20 AIS/17 MIA/23 IAC). Only if the matrix is per-sample bulk/pseudo-bulk and samples map to distinct patients.
3. GSE308103 (Zhu 2026 snRNA-seq, 23 patients). Heavier; only after 1-2.

## Fibroblast scores (all reported, none selected post hoc)
- S1: mean z-score (across samples) of log2(FPKM/TPM+1) for COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, FAP.
- S2: MCP-counter fibroblast score (if package/gene-symbol mapping works).
- S3: EPIC CAF fraction (if it runs).
If S2/S3 cannot be run, report that; S1 is the fallback primary.
Purity adjustment: covariate = mean z-score of epithelial genes EPCAM, NKX2-1, NAPSA, KRT7, KRT18 (ESTIMATE only if installable).

## Primary test (fixed)
Within pNS tumors only: IAC vs AIS+MIA on S1. Two-sided Wilcoxon rank-sum; effect = AUC with 2,000-bootstrap 95% CI; direction supporting replication = IAC higher. Success criterion: AUC > 0.5 with one-sided p < 0.05 for direction, reported with the CI regardless.
## Secondary (fixed)
- All tumors: ordinal logit AIS<MIA<IAC on S1, covariates CT class (+ purity in a second model).
- S2, S3 versions of primary test.
- Solid vs pNS fibroblast score (does score track CT solidity, as in IMC Kruskal p=0.06).
- Datasets 2 and 3: AIS+MIA vs IAC (logistic, patient as cluster/random effect), ordinal trend.

## Reporting rules
- Report every pre-specified test, including nulls. n is small (pNS ~22, ~7 IAC): a null is uninformative about effect size; report CI, do not claim non-replication from p alone.
- Per-sample histology must come from the source paper's supplement; if unobtainable, stop and report that rather than infer labels.
- Claims ledger entry updated only with outcome as observed.

## Addendum A (2026-12-13, before any GSE308103 data were opened): Dataset 3 rules
Source: GSE308103 (Zhu et al., Cancer Cell 2026; snRNA-seq 10x Fixed RNA from FFPE; ~75 samples, 23 patients; histology in GEO sample titles). Independent institution; open raw counts; no CT class.
- Unit of analysis: patient. One value per patient = the highest-grade invasive-spectrum lesion sample (AIS < MIA < LUAD/IAC); normal and AAH samples excluded from the primary test. Sensitivity: all lesion samples with patient random intercept.
- Cell typing: standard QC, per-sample normalization, integration by patient, Leiden clustering, annotation by marker genes fixed in advance: fibroblast = COL1A1, COL1A2, DCN, LUM (and not EPCAM/PTPRC/PECAM1); epithelial = EPCAM, NKX2-1, KRT7/KRT8/KRT18; immune = PTPRC; endothelial = PECAM1/VWF. Pericyte/SMC (RGS5, ACTA2) are NOT counted as fibroblasts in the primary analysis; reported separately.
- Primary outcome: fibroblast fraction of all nuclei per patient; primary test AIS+MIA vs LUAD by Wilcoxon rank-sum, AUC with bootstrap CI, one-sided direction IAC > AIS+MIA stated in advance.
- Secondary: fibroblast / non-epithelial nuclei; fibroblast + pericyte/SMC ("stromal mesenchymal"); ordinal trend AIS<MIA<LUAD (Jonckheere or Spearman).
- Known bias to report: nuclei isolation under-captures fibroblasts; MIA n~4; no CT class. A null is uninformative; report counts per patient.
- Any further deviation is appended to results with a reason.

## Addendum B (2026-12-13; written after sample metadata were parsed, BEFORE any fibroblast fractions were computed)
GEO titles show GSE308103 has 75 samples from 23 patients (numbered 3-25); every patient has a LUAD sample, and only 4 patients have MIA. The Addendum A unit (highest-grade lesion per patient) therefore makes the AIS+MIA arm empty, so that primary test is not executable. Amended primary: within-patient paired comparison, LUAD vs AIS/MIA sample from the same patient (Wilcoxon signed-rank on fibroblast fraction, one-sided LUAD > AIS/MIA), restricted to patients with both. Secondary: all lesion samples AIS+MIA vs LUAD with patient-clustered bootstrap AUC; Spearman ordinal trend. This amendment was chosen from metadata only, not from outcome values. [Correction: the patient count in the first draft of this addendum said 19; the sample map shows 23. The design problem is unchanged.]

## Addendum C (2026-12-13, before any of these data were opened): Datasets 4-6, independent groups
Candidates found by a second scout (histology labels read from GEO metadata by the scout; verify on download, do not infer):
- D4 GSE166720 (Mount Sinai bulk RNA-seq FPKM, 52 tumors; AIS 13, MIA 6, LPA 13, SOL 7, AC 6, MP 5, PAP 1).
- D5 GSE164789 (Guangzhou scRNA-seq, 29 tumor patients; AIS 5, MIA 10, IAC 14; use tumor libraries only, exclude adjacent "-A" and TCR libraries).
- D6 GSE150938 (Shanghai scRNA-seq of ground-glass nodules, 11 patients; AIS 1, MIA 4, IAC 6): descriptive only, no p-value claim.
Rules (all tests fixed now):
- Fibroblast definition as in S1 / Addendum A markers (COL1A1, COL1A2, DCN, LUM, PDGFRA, FAP; fibroblast clusters must not carry EPCAM/PTPRC/PECAM1).
- D4 primary: IAC-spectrum (AC+SOL+MP+PAP; LPA pre-declared as the intermediate group, excluded from the binary primary) vs AIS+MIA, S1 z-score, Wilcoxon one-sided IAC > AIS+MIA, AUC + bootstrap CI. Secondary: ordinal AIS<MIA<LPA<invasive Spearman; with epithelial-purity covariate.
- D5 primary: patient-level fibroblast fraction of all nuclei/cells (tumor libraries averaged per patient), IAC (14) vs AIS+MIA (15), one-sided, AUC + bootstrap CI. Secondary: fraction of non-epithelial cells; Spearman AIS<MIA<IAC.
- D6: report per-patient fibroblast fractions and effect size only.
- Success criterion per dataset: AUC > 0.5 with one-sided p < 0.05; a pooled summary across D2, D4, D5 (random-effects meta-analysis of AUC or standardized difference) is reported regardless of direction.
- All outcomes are reported; no dataset is dropped after seeing results.

## Addendum D (2026-12-13, before these data were opened): pattern/grade axis, invasive tumors only
Scout leads (cBioPortal open APIs): luad_cas_2020 (Xu, Cell 2020; n~103; predominant pattern + pathologist STROMA %), luad_cptac_2020 (Gillette, Cell 2020; n~110; dominant histological subtype; RNA + TMT protein), luad_oncosg_2020 (Chen, Nat Genet 2020; n~305; WHO2015 subtype + histological grade). These contain NO AIS/MIA; they test a different axis (pattern/grade gradient within invasive adenocarcinoma) and are labelled "supportive, indirect" regardless of outcome.
Declared hypothesis/direction: fibroblast score increases with less-lepidic / higher-grade architecture. (Counter-risk stated in advance: solid/micropapillary tumors may be less desmoplastic than acinar/papillary; a non-monotone pattern would be reported, not explained away.)
Fixed tests:
- Score S1 = mean z of log RNA for COL1A1, COL1A2, DCN, LUM, PDGFRA, FAP (identical to prior datasets); patient = unit.
- Ordinal pattern (predominant): lepidic (0) < acinar/papillary (1) < solid/micropapillary (2); mucinous, NOS, sarcomatoid, mixed-with-no-predominant excluded from the trend. Primary: one-sided Spearman trend; secondary: ordinal logit adjusted for stage (and purity proxy), AUC solid+micropapillary vs acinar+papillary+lepidic.
- luad_oncosg: grade trend well < moderate < poor (one-sided Spearman), same pattern test.
- Orthogonal measurement-validity check (not a hypothesis test): Spearman of S1 with pathologist STROMA % (cas) and ESTIMATE stromal score (cptac) to show how well the RNA score tracks histologic stroma. This informs the attenuation argument.
- If mRNA values in cBioPortal are z-scores only, rank-based tests are used; state this.
- Pool: report each dataset's rho/AUC separately, plus a random-effects pooled Spearman (Fisher z). Report all regardless of direction; do not add or drop datasets after seeing results.

## Addendum E (2026-12-13; EXPLORATORY, written after seeing all S1 results): activated-CAF-matched score
Rationale (from literature, not from these data): our IMC measure is alpha-SMA+ activated fibroblasts/myofibroblasts. S1 (COL1A1, COL1A2, COL3A1, DCN, LUM, PDGFRA, FAP; 7 genes as in all prior runs; an earlier draft of this line omitted COL3A1 in error) is a pan-fibroblast score that also captures normal alveolar/adventitial fibroblasts, which may fall with invasion (PMID 37848457; 38600426). A score matched to the IMC measure is therefore a pre-declared secondary, NOT a replacement for S1.
Gene set fixed now from prior knowledge of activated CAF/myofibroblast programs: ACTA2, TAGLN, FAP, POSTN, THBS2, COL11A1, PDPN, MMP11 (S_CAF = mean z, same construction as S1).
Datasets: D2 GSE282617, D4 GSE166720 (bulk, same groupings and tests as before). Single-cell sets (D3, D5, D6) are only re-run if the cell-level objects are on disk; otherwise not.
Reporting: S1 and S_CAF results shown side by side for every dataset; multiplicity acknowledged (two scores); no further gene sets will be tried. Any positive S_CAF result is exploratory and cannot be called a replication.

## Deviations
See external_replication_results.md, section 'Deviations from the pre-registration' (z-scoring across tumors; MCP-counter/EPIC/ESTIMATE not run; Altorki primary not run for lack of histology; WYA12 handling).
