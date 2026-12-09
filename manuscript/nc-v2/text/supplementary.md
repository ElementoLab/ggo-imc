**Supplementary Methods**

**Radiological Phenotype Categorization**

To compare radiological phenotypes at different stages of the LUAD spectrum, we grouped our samples into three distinct stages as often done in the literature<sup>51,52</sup>. Pulmonary nodules were classified into three radiological phenotypes based on the proportion of solid components observed in thin-section CT scans: (1) PNS nodules exhibit no solid components, appearing entirely as GGOs on CT, corresponding to 0% solid content; (2) PS nodules combine ground-glass and solid components, with the solid portion comprising 1–50% of the nodule's volume; and (3) S nodules are predominantly solid, with the solid component exceeding 50% of total nodule volume. This classification aligns with established radiological criteria and has been shown to correlate with differing growth rates and malignancy risks among the subtypes.

**Imaging Mass Cytometry TMA Staining**

Tissue microarrays were constructed for IMC staining. TMA slides were generated with 4–6 ROIs per sample (two tumor and one adjacent-normal ROI per panel), each an approximately 1 mm² field of view. Tumor areas rich in stroma were selected to ensure profiling of the TME. Normal tissue was obtained from separate paraffin blocks taken away from the tumor mass. A manual tissue arrayer (Beecher Instruments, Sun Prairie, WI) was used to generate TMA blocks.

A total of 20 unstained TMA slides were shipped to SironaDx for IMC staining. Two panels with a total of 72 antibodies were stained for this study. Most antibodies used in both panels were custom conjugated using the MaxPar X8 multimetal labeling kit (Standard BioTools) according to the manufacturer's protocol<sup>53</sup>. All antibodies were tested on relevant control tissues such as tonsil, lymph node, invasive squamous cell carcinoma, and DLS lung tissues with TLS and immune cell infiltrates. Staining quality and specificity were verified by in-house pathologists at SironaDx. All TMA slides were stained following the standard protocol prescribed by Standard BioTools. Briefly, freshly cut 5 µm TMA slides were pre-warmed and baked at 65 °C for 2 hours. The slides were deparaffinized by dipping in CitriSolv solution 2× for 15 min each (RT), followed by rehydration in a series of 100%, 100%, 80%, and 75% ethanol, 5 min each at RT. After thorough washing in MilliQ water, the slides were dipped in basic AR solution at 96 °C for 30 min. The slides were then cooled to room temperature and washed with TBS and MilliQ water. The slides were blocked in ThermoFisher Scientific SuperBlock solution (Cat. No. 37515) for an hour while the antibody cocktail was prepped for staining. The slides were incubated with the antibody cocktail overnight at 4 °C and washed with 0.2% Triton X-100 in PBS (2×) followed by 2× TBS wash. Cell nuclei were stained with Intercalator-Iridium diluted in PBS for 30 min at RT. Slides were briefly washed with MilliQ purified water and air dried prior to ablation.

**Preprocessing IMC Data**

We used the IMC package (https://github.com/ElementoLab/imc, version 0.1.4) to preprocess the raw IMC data into a combined AnnData object containing the location and expression profiles of acquired cells. From original MCD files acquired on the Hyperion machine, ROIs were extracted as stacks of images in TIFF format along with associated metadata including channel and epitope information. To identify cellular and non-cellular regions from the images, we used a pretrained ilastik<sup>54</sup> model to predict nuclear, cytoplasm, and background probability. The probability mask was subsequently segmented using DeepCell<sup>55</sup> to capture and identify cellular and nuclear borders.

To quantify cellular expression, we used the cell masks to aggregate the mean intensity of pixels within a cell for each antibody channel through scikit-image. We combined the per-cell expression vector from all cells across all images into a single matrix through scanpy<sup>56</sup> in anndata<sup>57</sup> format to process the data comprehensively and consistently. We then performed log transformation, Z-score normalization truncated at ±3 standard deviations, followed by Harmony<sup>58</sup> (version 0.3.0) data integration to phase out sample-specific biases.

**Cell Type Identification**

To systematically and quantitatively identify the cell phenotypes captured in IMC with all markers combined across all images, we performed PCA, neighborhood calculation using 15 nearest neighbors, and Leiden clustering<sup>59</sup> at resolution 0.5 on the normalized and batch-corrected cell expression. These clusters were broadly annotated into epithelial, stromal, and immune cell groups based on their expression. We repeated the clustering procedure within each broad cell type for more granular subgroups.

Lymphocyte functional states (Fig. 2b,g,h) were defined using panel-specific, marker-aggregation strategies aligned with the available antibody composition. Cells previously annotated as CD4 T, CD8 T, Treg, or B cells were retained for analysis. For each lymphocyte, mean expression scores were computed across curated marker sets representing coordinated pro-inflammatory or immunoregulatory programs. These functional states were defined in an operational manner to capture relative enrichment of immune activation or suppression at the population level, rather than to assign discrete or mutually exclusive cell identities.

Pro-inflammatory lymphocytes were characterized by coordinated expression of markers associated with effector differentiation, activation, and cytotoxic potential, including CCR4, CCR7, GZMB, CD27, CD28, ICOS, Tbet, and 41BB. Immunoregulatory lymphocytes were characterized by expression of canonical regulatory and inhibitory markers, including FoxP3, CTLA4, PD1, LAG3, and TIM3. For each marker set, the mean expression per cell was calculated, and cells with detectable expression across the set were classified as positive for the corresponding functional program. These binary functional labels were used to enable robust estimation of spatial cell densities and comparative analyses across pathological conditions.

Macrophage polarization (Fig. 2m) was assessed using a pragmatic marker-based approach focused on CD163, a well-established marker associated with alternative activation in tissue macrophages. Macrophages expressing CD163 were classified as M2-like, while CD163-negative macrophages were classified as non-M2-like. This terminology reflects an operational distinction based on marker expression rather than a strict recapitulation of classical M1 and M2 polarization states. Polarization patterns were supported by joint CD68 and CD163 expression distributions and were quantified using area-normalized cell densities. Group-wise differences in macrophage polarization across pathological stages were evaluated using the Mann–Whitney U test, enabling comparative assessment of myeloid inflammatory programs during disease progression.

Epithelial cell states (Fig. 3e,g) were characterized using marker-based phenotypic annotations and expression patterns to capture epithelial identity and plasticity across conditions. Cells annotated as epithelial-like or tumor-like were grouped into marker-defined phenotypes based on dominant expression of PanCK, RAGE, or SFTPC. Both epithelial-like and tumor-like annotations were mapped to these phenotypes to enable unified analysis across nonmalignant and malignant epithelial compartments. Relative proportions of epithelial phenotypes were computed across pathological stage and radiologic classification by normalizing cell counts within each condition and were visualized using stacked bar plots to compare epithelial composition across disease states.

Epithelial plasticity (Fig. 3g) was further assessed by evaluating coordinated expression of epithelial and mesenchymal markers. Cells annotated as epithelial-like, proliferative epithelial-like, or mesenchymal-like were retained, and joint expression distributions of PanCK and vimentin were examined within each pathological and radiologic category. Kernel density estimation was used to visualize continuous variation along the epithelial–mesenchymal axis rather than imposing discrete state boundaries. This strategy enabled population-level assessment of epithelial plasticity associated with disease progression and imaging-defined phenotypes while avoiding rigid classification of intermediate EMP states.

**Identification and Comparison of TME**

To capture adjacent normal structures and the TME, we applied UTAG<sup>26</sup> across the full dataset with a min_dist of 20 micrometers and used K-means clustering to create 20 clusters for niche identification (Fig. 4a,c). Functional analysis across GGO conditions was performed using the scanpy rank_genes_groups function, where each condition was statistically compared using the Wilcoxon rank-sum test against all other conditions combined. All resulting comparisons were Benjamini–Hochberg corrected. Resulting differences in marker enrichment were visualized as dotplots (Fig. 4d,e).

**Statistical Comparison of Cellular and Microenvironment Composition**

To quantify the difference in cellular densities across GGOs, each ROI was aggregated by the number of cells normalized by area. We performed a pairwise two-sided Mann–Whitney U test between all conditions using pingouin<sup>60</sup> (version 0.3.12). These p-value significances were Benjamini–Hochberg corrected to adjust for the generated multiple hypotheses (Fig. 2c–d, g–h, j, l–m, 3a–b, 4c, Supplementary Fig. 4). The unit of observation for these tests was the individual ROI (a median of three ROIs per patient per panel); p-values therefore do not account for clustering of ROIs within patients. As a sensitivity analysis, log(1 + density) was modeled with a linear mixed-effects model (statsmodels MixedLM, REML) with stage (normal, AIS, MIA, IAC) as a fixed effect and a random intercept per patient, using Wald tests for pairwise contrasts and for linear trends across all four stages and across the three tumor stages; separately, densities were averaged per patient and stage and tested with a Spearman trend across AIS, MIA and IAC and a paired Wilcoxon test of adjacent-normal versus tumor. Benjamini–Hochberg correction was applied within each family of tests (Supplementary Table 2). The cellular composition of identified microenvironments explains the physiological role of each microenvironment (Supplementary Fig. 6).

**Principal Component Analysis on IMC Panels**

To look at general trends as well as tumor heterogeneity of our samples, we integrated our dataset as a single numerical matrix where each data point was the cellular density of an ROI. For each ROI, the two matrices representing each panel were concatenated column-wise. We standardized the impact of each density by z-score to capture a more diverse cell type portfolio. We performed PCA on the scaled data and plotted the first two principal components overlaid with the histopathology grading in Fig. 1e using seaborn scatterplot. Individual images with RGB colors were generated with the MCD viewer software from Standard BioTools.

**Quantification of Cellular Interactions**

To quantify cellular interactions for each GGO condition without cellular density biases, we calculated interaction frequencies normalized by the expected interaction for a given cellular density. The observed interaction frequency was calculated by counting the pairwise interactions between cell types in a spatial network where cells were defined as connected if within a 100 µm radius. The expected interaction frequency was calculated by randomly shuffling cell identities over 200 iterations. We added one to both the observed and expected interaction frequencies to avoid division by zero. Log-fold change for cell type interaction was then computed by taking differences between the two log-transformed values. Since each of these log-fold changes in interactions was calculated on a per-ROI level, we aggregated these for each GGO condition by taking the mean log-fold change for each condition. Differences in cellular interaction across conditions were measured by subtraction of the means.

**Clustering of Patients**

To stratify patients based on high-information-content IMC cellular characteristics, we combined the cell densities captured from both the tumor and immune panels at the patient level. First, we aggregated the total number of cells per cell phenotype and the total area covered by all tumor ROIs. Then, for each panel, we recalculated the overall density of cells for each cell type. To integrate the two panels, we concatenated the unique cell phenotypes and calculated the mean density for overlapping cell types. Finally, we partitioned patients into four subgroups by k-means clustering (k = 4; 200 random starts, random seed 0) of the z-scored lesion-level densities, displayed with hierarchical ordering within groups using the ComplexHeatmap package (v2.18.0) (Fig. 5a) The code that produced the lesion groups in earlier drafts was not recovered, and none of 6,480 tested combinations of input matrix, scaling, distance and linkage reproduced them (best adjusted Rand index 0.49). This fixed-seed solution reproduces the earlier Group 4 and Group 1 but only partly Group 3.. Because the cluster structure was weak (mean silhouette width 0.07–0.12 for k = 2–8), we assessed robustness in a sensitivity analysis: lesion-level densities were z-scored per cell type and re-clustered with Ward linkage on Euclidean distance; the cluster with the highest mean standardized fibroblast and mesenchymal density was taken as the fibrotic cluster, and 500 bootstrap resamples of patients (with re-clustering and re-identification of the fibrotic cluster) were used to estimate the distribution of its odds ratio for IAC (Supplementary Fig. 7b). Hierarchical re-clustering of the stored density matrices reproduced the earlier groups only partially (adjusted Rand index 0.49), whereas fixed-seed k-means (200 starts) reproduced the earlier Group 4 (Jaccard index 0.92) and Group 1 (39 of 40 lesions) but only partly Group 3, and yielded a three-patient Group 2 (previously seven); single random starts recovered the Group 4 membership (Jaccard index ≥ 0.9) in about 5% of runs.

**Assessment of Risk for Patient Subgroups**

We performed scoring and conditional risk assessment to elucidate the meaning and consequences each lesion subgroup was subject to (Fig. 5c,e). To score the biological processes associated with each lesion subgroup, each lesion was scored for hallmark EMP, epithelial, mesenchymal, fibrosis, angiogenesis, B/T-cell and pan-immune programs as the mean z-scored density of the member cell types of each program (Fig. 5c); the scanpy score_genes control-gene subtraction was not applied because it cannot be estimated from a 16-feature matrix. EMP was defined as the mesenchymal minus the epithelial score, and each score was z-scored across lesions. For the assessment of patient risk, we calculated the observed frequency of histological subtypes for each radiology and lesion subgroup. The subsequent conditional probability was calculated by normalizing the observed frequency for radiology and lesion subgroups jointly. Odds ratios for IAC were estimated by logistic regression (statsmodels) with patient-clustered standard errors, Group 4 versus all other lesions as the exposure and, in successive models, tumor size (clinical, cm), age, sex, smoking status (ever versus never), and radiologic class (PNS, PS, S) as covariates (Supplementary Fig. 7c); radiology-stratified association was summarized with a Mantel–Haenszel common odds ratio. To account for Group 4 being the most enriched of four groups, its Fisher p-value was compared with the minimum p-value across the four groups under 5,000 permutations of histologic labels. A continuous fibrotic/immune-poor score was computed per lesion as the mean z-scored density of fibroblasts and mesenchymal-like cells minus the mean z-scored density of B, CD4 T, CD8 T, regulatory T and NK cells, and entered into logistic regression per standard deviation. Analysis code is provided in the code repository.

**Spatial Transcriptomic Validation**

To corroborate epithelial plasticity findings, we analyzed 10x Visium spatial transcriptomics from a related LUAD cohort with partial sample overlap (Yoffe et al.). Spots were scored for AT1, AT2, proliferative, and EMP programs using curated marker gene sets with the scanpy score_genes function, and program scores were compared across normal alveolar, non-solid, and solid tumor regions (Supplementary Fig. 5).

# **Supplementary Figures**

<img src="manuscript/nc-v2/figures/supp_fig1.png" style="width:6.0in;height:5.131in" />

**Supplementary Fig. 1: Study design, patient demographics, and clinical annotation.**

**a**) Schematic of the study design broken down to blue box representing sample collection and orange box depicting computational analysis. Every patient in the study had their lung surgically resected. We scanned two adjacent stack semi-replicates tissue slides for two sets of representative tumor regions and one adjacent normal, collecting in total up to 6 tissue slides per patient. On the computational side, cells were segmented, phenotyped, and analyzed. **b**) Distribution of tumor size. The cohort came from early-stage LUAD patients, and thus were mostly less than 2cm in size. **c**) Age and sex of the 106 patients, each counted once (age at first resection; one age and one sex missing). 68 of 105 patients (65%) were female; the median age was 70 years (range 27–88) and 92 of 105 (88%) were 60 or older. **d**) Smoking history; 80 of 104 patients with a recorded status (77%) had smoked. **e**) Self-reported race: 82 White (77%), 14 Asian (13%), 4 Black or African American (4%), 1 other and 5 unknown. Panels **b** and **f** are counted per lesion. **f**) Visualization of the four most common mutations detected by whole-exome sequencing (WES).

<img src="manuscript/nc-v2/_media/04_ggo_supplementary_information/media/image2.png" style="width:6.045in;height:7.79133in" alt="A collage of images of brain tumor AI-generated content may be incorrect." />

**Supplementary Fig. 2: Illustration of collected sample IMC data.**

Illustration visualizing the two panels of adjacent z-stack ROI. **a**) Visualization of the tumor panel. **b**) Visualization of the immune panel.

<img src="manuscript/nc-v2/_media/04_ggo_supplementary_information/media/image3.png" style="width:5.16146in;height:7.14892in" alt="A screenshot of a diagram AI-generated content may be incorrect." />

**Supplementary Fig. 3: UMAP and expression profile of captured cells.**

**a)** UMAP of cell types from tumor tailored panel. **b**) UMAP of cell types from immune tailored panel. **c**) Heatmap of mean expression profiles for cell types in immune tailored panel. Min-max scaled on a per column basis. Bar plot with numbers on the right indicates the number of cells within each group. **d**) Heatmap of mean expression profiles for cell types in tumor tailored panel. Min-max scaled on a per column basis. Bar plot with numbers on the right indicates the number of cells within each group.

<img src="manuscript/nc-v2/_media/04_ggo_supplementary_information/media/image4.png" style="width:5.63417in;height:7.78069in" alt="A chart of different types of graphs AI-generated content may be incorrect." />

**Supplementary Fig. 4: Cellular abundance characterized across patients.**

**a–b**) Statistical comparison of cellular densities across cell types. Extent of disease onset and progression for each sample was identified for histopathology. **a)** illustrate cell type density for the tumor-tailored panel and **b)** visualize cell type density for the immune-tailored panel. c–d) The same comparisons as in a–b, stratified by radiologic class (PNS, PS, S). Bars and stars on top of box plots represent statistical significance between pairwise densities across conditions. \* p\<0.05, \*\* p\<0.01, \*\*\* p\<0.001, \*\*\*\* p\<0.0001, two-sided Mann–Whitney U test with Benjamini–Hochberg correction.

<img src="manuscript/nc-v2/_media/04_ggo_supplementary_information/media/image5.png" style="width:4.37693in;height:6.35216in" alt="A close-up of a chart AI-generated content may be incorrect." />

**Supplementary Fig. 5: Spatial transcriptomic validation of epithelial and mesenchymal programs in early-stage LUAD.**

**a)** Spatial feature plots of representative LUAD sample showing the expression of canonical EMT-associated genes, including VIM, ZEB1, ZEB2, SNAI1, SNAI2, TWIST1, FN1, and ITGA5, highlighting spatial enrichment in tumor-dense regions. **b)** Spatial distribution of epithelial programs derived from cell-type signature scores: AT2-like, AT1-like, proliferative, and EMT-like tumor cells, scored per Visium spot using curated gene sets. **c)** Heatmap summarizing mean expression of key epithelial and mesenchymal markers across annotated spatial regions in Visium samples (e.g., AT2 tumor, AT1 tumor, proliferative tumor, solid scar tissue, TLS, bronchi). Tumor regions show strong enrichment for EMT-associated genes and proliferative markers, whereas normal regions retain AT1/AT2 lineage markers. **d)** Violin plots comparing AT2, AT1, proliferative, and EMT program scores across radiologic subgroups: normal (N), non-solid (NS), and solid (S) tumors. EMT scores increase with radiologic solidity and proliferative scores are elevated in tumor regions, whereas AT2 scores peak in non-solid tumors and AT1 scores are lowest in solid tumors. **e)** Joint density plots illustrating the relationship between EMT and tumor scores across spatial spots. Solid tumors show the strongest co-enrichment of EMT and tumor programs, whereas normal alveolar regions cluster in low-score quadrants.

<img src="manuscript/nc-v2/_media/04_ggo_supplementary_information/media/image6.png" style="width:6.5in;height:3.79306in" alt="A group of colorful bars AI-generated content may be incorrect." />

**Supplementary Fig. 6: Cellular characterization of niches and their functions.**

**a**) Cellular composition of detected niches for the immune tailored panel. **b**) Cellular composition of detected niches for the tumor tailored panel.

<img src="manuscript/nc-v2/figures/supp_fig7_robustness.png" style="width:6.5in;height:2.51in" />

**Supplementary Fig. 7: Robustness of the fibrotic lesion subgroup.**

**a**) Mean silhouette width of Ward re-clustering of z-scored lesion-level cell-type densities (sensitivity analysis; the groups themselves were defined by k-means) for k = 2–8; the dashed line marks k = 4, the value used for the groups. Widths are low throughout (0.07–0.12; values below 0.25 indicate weak structure) and k = 4 is not preferred (k = 2 is highest), indicating that lesions form a continuum rather than discrete clusters. **b**) Distribution of the odds ratio for invasive adenocarcinoma (IAC) in the fibrotic cluster across bootstrap resamples of patients, all of a patient's lesions being drawn together (500 attempted, all valid; resamples in which the fibrotic cluster had two or fewer lesions were to be excluded; 0.5 added to each cell of the 2 × 2 table). Each resample was re-clustered with Ward linkage and the fibrotic cluster re-identified as the cluster with the highest mean fibroblast and mesenchymal density, so this panel concerns the Ward fibrotic cluster, not the k-means Group 4. Dashed line, odds ratio of 1; solid line, median (3.1); dotted lines, 95% interval (0.7–26.6); the odds ratio exceeded 1 in 92% of valid resamples. **c**) Odds ratio (95% confidence interval) for IAC in k-means Group 4 versus all other lesions, with patient-clustered intervals, unadjusted and adjusted for the covariates shown (tumor size, age, sex, smoking status, radiologic class); n is the number of lesions with complete data in each model. The open symbol and † mark a confidence interval that includes 1.

<img src="manuscript/nc-v2/figures/supp_fig8_crosspanel.png" style="width:6.5in;height:2.44in" />

**Supplementary Fig. 8: Cross-panel concordance of fibroblast density as a correlate of invasive adenocarcinoma.**

**a**) Lesion-level αSMA⁺ fibroblast density measured independently in IMC panel G and IMC panel H (each z-scored within panel), one point per lesion (n = 122), colored by histology; line, LOWESS smoother; Spearman ρ = 0.68, p = 7 × 10⁻¹⁸. The panels use different antibody sets on the same lesions. **b**) Average fibroblast density of both panels by histologic class (box, median and interquartile range; whiskers, range within 1.5 times the interquartile range; points, lesions; n per class below the axis); Spearman ρ with histologic grade = 0.36, p < 0.001. **c**) Odds ratio (95% confidence interval, patient-clustered) for invasive adenocarcinoma per standard deviation of fibroblast density, by IMC panel, for the two-panel average, after adjustment for tumor size, after adjustment for tumor size and radiologic class, and within pure non-solid (PNS) nodules only; n is the number of lesions in each model. Adjustment for EGFR, KRAS and TP53 status and smoking gave 3.2 (1.4–7.0; n = 94; not shown).

**Supplementary Table**

**Supplementary Table 1. List of antibodies used for Imaging Mass Cytometry data acquisition (tumor and immune panels)**

| **Channel** | **Metal** | **Tumor Panel** | **Immune Panel** |
|-------------|-----------|-----------------|------------------|
| 1           | Pr141     | HLADR           | HLADR            |
| 2           | Nd142     | NKp44           | GranzymeB        |
| 3           | Nd143     | CD31            | Vimentin         |
| 4           | Nd144     | CD14            | CD14             |
| 5           | Nd145     | CD33            | Tbet             |
| 6           | Nd146     | αSMA            | CD16             |
| 7           | Sm147     | CD163           | CD163            |
| 8           | Nd148     | PanCytokeratin  | ICOS             |
| 9           | Sm149     | IL23R           | CCR4             |
| 10          | Nd150     | CD103           | PDL1             |
| 11          | Eu151     | CD16            | CD31             |
| 12          | Sm152     | CD66b           | CD45             |
| 13          | Eu153     | IL1R1           | LAG3             |
| 14          | Sm154     | IL23p19         | CD11c            |
| 15          | Gd155     | RAGE            | FoxP3            |
| 16          | Gd156     | CD4             | CD4              |
| 17          | Gd158     | CD15            | CCR7             |
| 18          | Tb159     | CD68            | CD68             |
| 19          | Gd160     | IFNg            | CD28             |
| 20          | Dy161     | CD20            | CD20             |
| 21          | Dy162     | CD8a            | CD8a             |
| 22          | Dy163     | SLC5A2 (SGLT2)  | CD56             |
| 23          | Dy164     | CD117           | CD11b            |
| 24          | Ho165     | IL12p40         | PD1              |
| 25          | Er166     | IL1beta         | CD45RA           |
| 26          | Er167     | HLAABC          | CD206            |
| 27          | Er168     | SFTPC           | Ki67             |
| 28          | Tm169     | CD56            | CD57             |
| 29          | Er170     | CD3             | CD3              |
| 30          | Yb171     | GLUT5           | CD27             |
| 31          | Yb172     | IL1alpha        | 41BB             |
| 32          | Yb173     | VISTA           | CD45RO           |
| 33          | Yb174     | IL17A           | TIM3             |
| 34          | Lu175     | FOLR1           | CD25             |
| 35          | Yb176     | MMP7            | CTLA4            |
| 36          | BCKG190   | EMPTY           | EMPTY            |
| 37          | Ir191     | DNA1            | DNA1             |
| 38          | Ir193     | DNA2            | DNA2             |
| 39          | Pt196     | EMPTY           | αSMA             |
| 40          | Pt198     | EMPTY           | PanCytokeratin   |

**Supplementary Table 2. Cell-population density changes with and without accounting for patient.** Benjamini–Hochberg-adjusted p-values (q) for ROI-level pairwise Mann–Whitney U tests (as in Figs. 2–3), linear mixed-effects models with a random intercept per patient (some patients contributed more than one lesion), and lesion-level Spearman trend tests, for the immune, stromal and epithelial populations of Figs. 2–3. N, adjacent normal; AIS, adenocarcinoma in situ; MIA, minimally invasive adenocarcinoma; IAC, invasive adenocarcinoma. Panels G and H refer to the tumor-tailored and immune-tailored IMC panels. Trend tests across AIS, MIA and IAC; q < 0.05 is considered significant.

| Panel | Cell population | N→AIS, ROI Mann–Whitney | N→AIS, mixed model | AIS→IAC, ROI Mann–Whitney | AIS→IAC, mixed model | Trend AIS<MIA<IAC, mixed model | Trend AIS<MIA<IAC, lesion-level Spearman |
|---|---|---|---|---|---|---|---|
| G | B | <0.001 | <0.001 | 0.155 | 0.184 | 0.200 | 0.132 |
| G | CD4 T | <0.001 | <0.001 | 0.001 | 0.143 | 0.046 | 0.018 |
| G | CD8 T | <0.001 | <0.001 | 0.026 | 0.499 | 0.584 | 0.069 |
| G | T reg | <0.001 | <0.001 | 0.036 | 0.019 | 0.030 | 0.027 |
| G | NK | <0.001 | <0.001 | 0.844 | 0.604 | 0.598 | 0.803 |
| G | Macrophage | <0.001 | <0.001 | 0.290 | 0.593 | 0.285 | 0.357 |
| G | Endothelial | <0.001 | <0.001 | 0.066 | 0.735 | 0.982 | 0.266 |
| G | Fibroblast (aSMA+) | <0.001 | <0.001 | 0.001 | 0.142 | 0.047 | 0.053 |
| G | Mesenchymal-like | <0.001 | <0.001 | <0.001 | <0.001 | <0.001 | <0.001 |
| G | Epithelial-like | <0.001 | <0.001 | 0.082 | 0.022 | 0.036 | 0.069 |
| H | B | 0.011 | 0.450 | 0.007 | <0.001 | 0.028 | 0.026 |
| H | CD4 T | <0.001 | <0.001 | 0.096 | 0.925 | 0.798 | 0.173 |
| H | CD8 T | <0.001 | <0.001 | 0.068 | 0.138 | 0.226 | 0.093 |
| H | Mast | <0.001 | <0.001 | 0.385 | 0.978 | 0.942 | 0.566 |
| H | Monocyte | 0.008 | 0.008 | 0.004 | 0.082 | 0.161 | 0.036 |
| H | PMN-MDSC | <0.001 | <0.001 | 0.177 | 0.172 | 0.343 | 0.260 |
| H | Macrophage | <0.001 | <0.001 | 0.531 | 0.591 | 0.457 | 0.608 |
| H | Endothelial | <0.001 | <0.001 | 0.134 | 0.855 | 0.942 | 0.266 |
| H | Fibroblast (aSMA+) | <0.001 | <0.001 | <0.001 | 0.076 | 0.025 | 0.002 |
| H | Epi. RAGE+ | <0.001 | <0.001 | 0.027 | 0.011 | 0.050 | 0.128 |
| H | Epi. PanCK+ | <0.001 | <0.001 | 0.025 | 0.006 | 0.025 | 0.069 |
