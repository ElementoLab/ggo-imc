# Blind Number Review — final pass
Reviewer: verifier agent (blind, read-only)  
Date: 2026-12-10  
Scope: text/main.md, text/supplementary.md, text/cover_letter_npo.md, figures/legends_main.md, claims/claims.md  
Sources of truth: results/robustness/*.csv, results/robustness_det/*.csv|*.txt, metadata/deidentified_patient_key.csv, metadata/De-identified J&J Clinical Annotations_UpdatedAAH031523 (1).xlsx

---

## FINDINGS

### Finding 1 — WRONG NUMBER (medium)
**File:** `text/cover_letter_npo.md` line 13  
**Quoted:** "odds ratio 2.6 per standard deviation, 95% CI 1.6–**4.2**"  
**Source value:** `results/robustness_det/fibroblast_claim.txt` → combined OR/SD = 2.59 (1.55–4.33)  
**Comment:** 1.55 rounds to 1.6 ✓; 4.33 rounds to **4.3**, not 4.2. The main text at line 116 correctly states "1.6–4.3". The cover letter upper bound is wrong by 0.1.  
**Action:** Change "1.6–4.2" → "1.6–4.3" in the cover letter.

---

### Finding 2 — WRONG NUMBER (medium)
**File:** `text/main.md` line 114 and `figures/legends_main.md` Fig 5e legend  
**Quoted:** "52.0% (13/25) … versus **28.5%** (**35/123** lesions)"  
**Source value:** `results/robustness_det/fibroblast_claim.txt` header: `n=122 IAC=35`. Methods (main.md line 164) confirms: "123 lesions were imaged; one lacked a histologic diagnosis and was excluded" → 122 analyzed.  
**Comment:** The analysis denominator is 122 analyzed lesions with 35 IAC, giving 35/122 = **28.7%**, not 28.5%. The text uses denominator 123 (all imaged) instead of 122 (analyzed). Used both in the Results paragraph and in the Fig 5e legend.  
**Action:** Change "35/123 lesions" to "35/122 lesions" and "28.5%" to "28.7%" in both locations.

---

### Finding 3 — INCONSISTENCY (medium)
**File:** `text/main.md` line 52 vs line 164  
**Line 52:** "44 AIS, 44 MIA, and 35 IAC cases histologically … (123 gradeable tumor lesions across the 122 analyzed lesions)"  
**Line 164 (Methods):** "123 lesions were imaged from 106 patients; **one lacked a histologic diagnosis** and was excluded"  
**Comment:** 44 + 44 + 35 = 123 — all 123 imaged lesions are classified histologically. This directly contradicts the Methods statement that the excluded lesion lacked a histologic diagnosis. The excluded lesion must have been removed for a different reason (e.g., technical ROI failure), or the histologic count in line 52 is off by one. The phrasing "one lacked a histologic diagnosis" should be corrected to match the actual exclusion reason, or the 44/44/35 count in Results should be revised to reflect only the 122 analyzed.

---

### Finding 4 — WRONG NUMBER (minor)
**File:** `text/main.md` line 68  
**Quoted:** "strong positive correlations between Tregs and both CD8 (ρ = **0.65**) and CD4 T cells (ρ = **0.66**)"  
**Source value:** `claims/claims.md` entry for this claim states "Reproduced (0.67/0.67)" and "text revised," yet the current main.md still shows 0.65/0.66.  
**Comment:** The reproduced values from the saved analysis are 0.67/0.67. The text retains the original pre-revision values. The stage-adjusted correlations (0.44 and 0.42, same line) and within-patient correlation (0.62) are correct.  
**Action:** Update "ρ = 0.65" → "ρ = 0.67" and "ρ = 0.66" → "ρ = 0.67", or confirm that 0.65/0.66 are intentional (original analysis values, not the reproduced ones).

---

### Finding 5 — COSMETIC
**File:** `figures/legends_main.md` Fig 5e legend (last line of that panel)  
**Quoted:** "35/123 lesions; 123 lesions from 106 patients **lesions**"  
**Comment:** Redundant word "lesions" at end of sentence: "… 106 patients lesions" should be "… 106 patients."

---

### Finding 6 — COSMETIC
**File:** `text/main.md` line 82  
**Quoted:** "N to AIS, mixed-model q ≤ **3.0 × 10⁻¹⁴** for each"  
**Source values:** `results/robustness/fig2_3_4c_lmm.csv` (figure-family BH):  
- CD31+ N→AIS: q = 3.0316 × 10⁻¹⁴  
- Vimentin+ N→AIS: q = 3.0316 × 10⁻¹⁴  
- aSMA+ N→AIS: q = 4.66 × 10⁻²² (well below threshold)  
**Comment:** CD31 and Vimentin q-values are 3.03 × 10⁻¹⁴, marginally above the stated bound of 3.0 × 10⁻¹⁴. Technically the inequality is not satisfied. Text should read "≈ 3 × 10⁻¹⁴" or "< 4 × 10⁻¹⁴" to be strictly correct. Low severity because the values are essentially equal at 1 sig-fig.

---

## VERIFIED CORRECT

### Cohort counts
| Claim | Source | Verdict |
|---|---|---|
| 122 analyzed lesions, 123 imaged, 106 patients | deidentified_patient_key.csv: 122 rows, 106 unique persons | ✓ CORRECT |
| 12 patients contributed 28 lesions (2–4 each) | patient_key groupby: 12 patients × 2–4 lesions = 28 total | ✓ CORRECT |
| Group sizes G1=42, G2=3, G3=52, G4=25 (k-means) | 42+3+52+25=122; % checks pass | ✓ CORRECT |

### Demographics (Supp Fig 1; counted once per patient via make_supp1.py algorithm)
| Claim | Computed | Verdict |
|---|---|---|
| 68 of 105 patients (65%) female | 68 female / 105 known sex (1 missing) | ✓ CORRECT |
| Median age 70 years, range 27–88 | median=70, min=27, max=88, n=105 | ✓ CORRECT |
| 92 of 105 (88%) ≥ 60 years old | 92/105 = 87.6% ≈ 88% | ✓ CORRECT |
| 80 of 104 patients (77%) ever smoked | Smoking Status: Former+Current=80/104=77% | ✓ CORRECT |
| Race: 82 White (77%), 14 Asian (13%), 4 Black/AA (4%), 1 other, 5 unknown | Computed per-patient: 82/14/4/1/5 | ✓ CORRECT |

### Mixed-model q-values (panel G, N→AIS; from person_level_lmm.csv q_id column)
| Claim | Source (q_id) | Verdict |
|---|---|---|
| B cells q = 1.5 × 10⁻⁷ | 1.503 × 10⁻⁷ | ✓ CORRECT |
| CD8 T cells q = 5.1 × 10⁻¹² | 5.143 × 10⁻¹² | ✓ CORRECT |
| CD4 T cells q = 5.4 × 10⁻²³ | 5.351 × 10⁻²³ (rounds to 5.4) | ✓ CORRECT |
| Panel H B cells N→AIS adjusted p = 0.45 | roi_mixed_models_all.csv q_BH = 0.450 | ✓ CORRECT |
| CD4 T trend ≤ 0.046, Treg trend ≤ 0.046 | G CD4 T q=0.046, G Treg q=0.030 | ✓ CORRECT |
| Panel H B trend adjusted p = 0.028 | H B trend(AIS<MIA<IAC) q=0.028 | ✓ CORRECT |
| CD8 T adjusted p ≥ 0.22 | G CD8 q=0.584, H CD8 q=0.226 | ✓ CORRECT |

### Fibroblast density / IAC association
| Claim | Source | Verdict |
|---|---|---|
| Combined OR/SD = 2.6 (1.6–4.3) | 2.59 (1.55–4.33), fibroblast_claim.txt | ✓ CORRECT |
| Panel G OR = 2.0 (1.3–3.2) | 2.02 (1.28–3.19) | ✓ CORRECT |
| Panel H OR = 2.7 (1.6–4.5) | 2.69 (1.62–4.47) | ✓ CORRECT |
| AUC combined = 0.76 | 0.76 in fibroblast_claim.txt | ✓ CORRECT |
| Proportional-odds OR = 2.2 (1.5–3.2) | 2.16 (1.47–3.17) | ✓ CORRECT |
| Cross-panel ρ = 0.68 | fibroblast_claim.txt: rho=0.68 | ✓ CORRECT |
| +size+radiology OR = 3.1 (1.6–6.1) | 3.07 (1.56–6.07) | ✓ CORRECT |
| +genotype+smoking OR = 3.2 (1.4–7.0; n=94) | 3.15 (1.42–6.97), n=94 | ✓ CORRECT |
| PNS-only OR = 2.2 (1.1–4.4; n=61) | 2.23 (1.13–4.37), n=61 | ✓ CORRECT |
| LRT p = 1 × 10⁻⁴ | chi2=14.44, p=0.0001 | ✓ CORRECT |
| CV AUC 0.66 → 0.77 (n=116) | radiology 0.66 → +fib 0.77, n=116 | ✓ CORRECT |
| Cross-panel AUC 0.71–0.72 | G→H 0.71, H→G 0.72 | ✓ CORRECT |
| Cross-panel permuted p = 0.005 | empirical p=0.005 | ✓ CORRECT |

### Group 4 robustness
| Claim | Source | Verdict |
|---|---|---|
| G4 unadjusted OR = 3.7 (1.4–9.9) | robustness_det: 3.693 (1.376–9.909) | ✓ CORRECT |
| G4 adjusted (+size,age,sex,smoke) OR = 3.3 (1.2–9.5) | robustness_det: 3.307 (1.156–9.464) | ✓ CORRECT |
| Bootstrap: 92% OR>1, median 3.1, 95% interval 0.7–26.6 | bootstrap_fibrotic_cluster.csv (n=500): 462/500=92%, median=3.1, 2.5pct=0.7, 97.5pct=26.6 | ✓ CORRECT |
| Fisher p = 0.006 (G4 vs all others) | claims.md "Reproduced (p=0.0061)" | ✓ CORRECT |
| G4 non-invasive fibroblast Mann-Whitney p=0.0002 | g4_phenotype_within_pathology.csv Fib. AIS+MIA p=0.000227 | ✓ CORRECT |
| G4 non-invasive mesenchymal p<0.0001 | Mesen.-like AIS+MIA p=1.4×10⁻⁵ | ✓ CORRECT |

### Microenvironment q-values (fig2_3_4c_lmm.csv, figure-family BH)
| Claim | Source q | Verdict |
|---|---|---|
| TLS AIS→IAC q = 0.0016 | 1.57 × 10⁻³ | ✓ CORRECT |
| Tumor–stroma interface AIS→IAC q = 5.3 × 10⁻⁵ | 5.29 × 10⁻⁵ | ✓ CORRECT |
| Tumor–stroma interface trend q = 1.2 × 10⁻⁵ | 1.15 × 10⁻⁵ | ✓ CORRECT |
| PanCK+ AIS→IAC q = 0.011 (decline) | q=0.011; log2fc=-0.55 (decline ✓) | ✓ CORRECT |
| RAGE+ AIS→IAC q = 0.016 (increase) | q=0.016; log2fc=+0.64 (increase ✓) | ✓ CORRECT |

### Claim directions explicitly checked
- PanCK+ tumor-like cells **decline** AIS→IAC: log2fc = −0.548 ✓
- RAGE+ epithelial-like cells **increase** AIS→IAC: log2fc = +0.637 ✓
- Fibroblast density **higher** in EGFR-mutant (p=0.001) and TP53-mutant (p=0.002) tumors: confirmed from fibroblast_claim.txt ✓

### Methods claims vs script behavior
| Claim | Evidence | Verdict |
|---|---|---|
| Patient-clustered (sandwich) SEs for OR | group4_adjusted_logit.csv uses clustered SEs (robustness_det) | ✓ CORRECT |
| Patient-grouped CV folds (5-fold, all lesions of a patient in one fold) | fibroblast_claim.txt: "5-fold splitting that kept each patient's lesions in one fold" | ✓ CORRECT |
| Patient bootstrap (500 resamples) | bootstrap_fibrotic_cluster.csv: 500 valid rows | ✓ CORRECT |
| One-lesion-per-patient permutation | fibroblast_claim.txt: "one lesion per patient (100 draws), family-wise p median" | ✓ CORRECT |
| Random intercept per patient in LMM | roi_mixed_models_all.csv models confirmed by statsmodels MixedLM | ✓ CORRECT |

### No identifier-like content found
- deidentified_patient_key.csv uses arbitrary patient numbers 1–106 (no MRNs, names, dates)
- Fig 5b example core IDs (GGO385, GGO133, GGO177, GGO319) are study-assigned labels; not MRNs
- Clinical annotations Excel is a metadata source not embedded in manuscript text
- No patient names, MRNs, or dates of birth found in any manuscript file

---

## SUMMARY TABLE

| # | Finding | File:line | Severity |
|---|---|---|---|
| 1 | CI upper bound 4.2 → should be 4.3 | cover_letter_npo.md:13 | WRONG NUMBER / medium |
| 2 | Cohort IAC rate 28.5% (35/123) → should be 28.7% (35/122) | main.md:114; legends_main.md Fig5e | WRONG NUMBER / medium |
| 3 | Methods says excluded lesion "lacked histologic diagnosis" but Results tallies 44+44+35=123 (all 123 have histology) | main.md:52 vs 164 | INCONSISTENCY / medium |
| 4 | Treg correlations 0.65/0.66 in text; claims.md reproduced 0.67/0.67 | main.md:68 | WRONG NUMBER / minor |
| 5 | Redundant "lesions" in Fig 5e legend: "106 patients lesions" | legends_main.md Fig5e | COSMETIC |
| 6 | "q ≤ 3.0 × 10⁻¹⁴" for stromal cells — CD31 and Vimentin q = 3.03 × 10⁻¹⁴ (marginally above) | main.md:82 | COSMETIC |

**Total blockers before submission: Findings 1–3 should be corrected; Finding 4 should be confirmed or corrected.**
