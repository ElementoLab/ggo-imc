**Spatial single-cell profiling reveals inflamed and fibrotic programs of early lung adenocarcinoma progression**

Authors: Junbum Kim<sup>1-3\*</sup>, Hiranmayi Ravichandran<sup>1-3</sup>, Liron Yoffe<sup>2-4</sup>, Bhavneet Bhinder<sup>1-3</sup>, Kyle Finos<sup>2,3</sup>, Hang Yin<sup>1-2</sup>, Arshdeep Singh<sup>4-6</sup>, Bradley B Pua<sup>9</sup>, Stewart Bates<sup>10</sup>, Bevan Emma Huang<sup>10</sup>, Andre F. Rendeiro<sup>11,12</sup>, Vivek Mittal<sup>4-8</sup>, Nasser K. Altorki<sup>3-6</sup>, Timothy E. McGraw<sup>3-7</sup>, Olivier Elemento<sup>1-3,\$</sup>

<sup>1</sup> Department of Physiology and Biophysics  
<sup>2</sup> Institute for Computational Biomedicine  
<sup>3</sup> Caryl and Israel Englander Institute for Precision Medicine

<sup>4</sup> Neuberger Berman Lung Cancer Center  
<sup>5</sup> Department of Cardiothoracic Surgery

<sup>6</sup> Sandra and Edward Meyer Cancer Center

<sup>7</sup> Department of Biochemistry

<sup>8</sup> Department of Cell and Developmental Biology

<sup>9</sup> Department of Interventional Radiology

Weill Cornell Medicine, 1300 York Avenue, New York, NY, 10065, USA

<sup>10</sup>Interventional Oncology, Johnson and Johnson, High Wycombe, HP12 4DP, UK

<sup>11</sup> CeMM Research Center for Molecular Medicine of the Austrian Academy of Sciences

<sup>12</sup> Ludwig Boltzmann Institute for Network Medicine at the University of Vienna

Lazarettgasse 14 AKH BT 25.3, 1090, Vienna, Austria

\* First Author: juk4007@med.cornell.edu

\$ Correspondence: ole2001@med.cornell.edu

**  
Abstract**

Low-dose CT screening detects many early lung adenocarcinomas (LUADs), but a nodule's appearance does not reliably indicate invasiveness, leaving the choice between surveillance and surgery uncertain. How the tumor microenvironment is reorganized as lesions advance to invasive disease remains poorly defined. Using imaging mass cytometry, we profiled 2.24 million cells from 123 resected stage 0–II lesions from 106 patients across the preinvasive-to-invasive spectrum and related tissue organization to histologic and radiologic classification. Early LUAD progression is associated with two microenvironmental programs. One is inflamed, with tertiary lymphoid structures and concurrent expansion of cytotoxic and regulatory T cells; the other is fibrotic, with αSMA⁺ myofibroblast barriers and reduced immune–tumor contact. Both are accompanied by epithelial–mesenchymal plasticity, which spatial transcriptomics corroborates in a related cohort. Across lesions, αSMA⁺ fibroblast density, measured independently by both IMC panels (ρ = 0.68), was the strongest hypothesis-free correlate of invasive adenocarcinoma (odds ratio 2.6 per s.d.; 95% CI 1.6–4.3), independently of tumor size, driver mutations and smoking, within pure ground-glass nodules (2.2; 1.1–4.4), and additive to CT classification (cross-validated AUC 0.66 to 0.77). Stromal context could therefore complement imaging for nodules.

**  
Introduction**

Lung cancer is among the most prevalent and lethal cancers worldwide, with a five-year survival rate of approximately 20–25%<sup>1–3</sup>. Lung adenocarcinoma (LUAD) is the most common primary lung cancer, representing about one-half of cases<sup>4</sup>. Only about one-quarter of lung cancers are diagnosed while still localized; most have already spread to regional lymph nodes (21%) or distant sites (51%), limiting treatment options<sup>3</sup>. Over the last decade, clinical guidelines<sup>5,6</sup> have called for low-dose CT (LDCT) screening in high-risk individuals, enabling earlier detection and curative surgery<sup>7–9</sup>; however, the cellular evolution and spatial rearrangements underlying oncogenesis and progression of early-stage LUAD remain unclear.

LUAD is thought to arise through a multistep continuum, beginning with histologically normal epithelium that progresses through defined preneoplastic stages<sup>10,11</sup>. Atypical adenomatous hyperplasia (AAH), characterized by localized proliferation of mildly atypical alveolar type 2 (AT2) and club cells, is among the earliest precursors; as lesions enlarge they may evolve into adenocarcinoma in situ (AIS), minimally invasive adenocarcinoma (MIA), and ultimately invasive adenocarcinoma (IAC). Throughout this transition, accumulating somatic mutations, chromosomal instability, and epigenetic dysregulation reshape the epithelial compartment, while concurrent stromal and immune alterations promote malignant progression<sup>12</sup>. Fibrotic remodeling, including extracellular matrix deposition, fibroblast activation, and chronic epithelial injury, may establish a permissive microenvironment for tumor initiation<sup>13–15</sup>, particularly in patients with chronic lung diseases such as idiopathic pulmonary fibrosis (IPF) and chronic obstructive pulmonary disease (COPD) linked to elevated lung cancer risk.

Clinically, detection and management of early LUAD remain heavily reliant on LDCT, where pulmonary nodules are classified as pure non-solid (PNS) ground-glass opacities (GGO), part-solid (PS), or solid (S) nodules as defined in the Methods. These subtypes carry differing probabilities of invasiveness, but imaging alone may not capture the underlying molecular heterogeneity, and discrepancies between radiologic appearance and biologic behavior remain a major clinical challenge. Although multiplexed imaging<sup>16</sup> and spatial transcriptomics<sup>17,18</sup> now resolve cellular phenotypes and interactions within native tissue, systematic single-cell spatial characterization of how the microenvironment is remodeled across the full preinvasive-to-invasive spectrum of early-stage LUAD remains limited<sup>19,20</sup>. In particular, existing spatial studies have focused on established tumors or on individual immune axes, and, to our knowledge, few have related microenvironmental organization to radiologic phenotype and lesion-level subgroups across the full AIS-to-IAC spectrum in a surgical cohort.

In this work, we use imaging mass cytometry (IMC) to profile the spatial and molecular organization of early-stage LUAD across cellular, structural, and patient levels. We show that early LUAD progression is associated with two dominant, spatially resolved microenvironmental programs. One is immune-inflamed, with tertiary lymphoid structures and coordinated expansion of cytotoxic and regulatory T cells; the other is fibrosis-driven, with dense stromal barriers and reduced immune–tumor contact. Both are accompanied by epithelial–mesenchymal plasticity (EMP), which spatial transcriptomics in a related cohort corroborates. We further identify fibroblast density, replicated across two independent antibody panels, as a correlate of invasive histology that adds to radiologic class, and propose, as a hypothesis for future testing, that stromal context could complement imaging in the assessment of screen-detected pulmonary nodules.

**Results**

To dissect the molecular underpinnings of LUAD progression, we collected surgically resected lesions from 106 early-stage patients (Fig. 1a–b, Supplementary Figs. 1–2), focusing on early-stage (stage 0–II) disease to enable systematic comparison across early progression, with a median tumor size of 1.4 cm. Specimens were independently graded by expert pathologists and radiologists into 44 AIS, 44 MIA, and 35 IAC cases histologically, and into 24 S, 31 PS, 62 PNS, and 6 lesions of unknown (indeterminate) radiologic classification radiographically (123 gradeable tumor lesions across the 122 analyzed lesions; Fig. 1b, Table 1).

We sampled up to two tumor regions of interest (ROIs) and one adjacent-normal ROI per specimen with each of the two IMC panels to assess the tumor, immune, and stromal compartments (Supplementary Table 1, Supplementary Fig. 2). We operationally treated the adjacent-normal-to-AIS transition as a proxy for disease initiation and the AIS-to-MIA/IAC transition as a proxy for tumor progression (Fig. 1b), collecting 98 matched adjacent-normal tissues (Fig. 1b).

The dataset comprises 2.24 million spatially resolved cells across two optimized IMC panels (Fig. 1c–d, Supplementary Fig. 3a–d), including 839.5k epithelial-like cells spanning a continuum from normal alveolar epithelium to fully transformed malignant cells. Tumor-infiltrating immune cells included 213.4k macrophages, 75.6k B cells, 117.8k CD8 T cells, 163.0k CD4 T cells, 4.2k Tregs (regulatory T cells), 66.7k NK cells, 42.5k mast cells, 13.3k monocytes, and 8.9k polymorphonuclear myeloid-derived suppressor cells (PMN-MDSCs); stromal populations included 223.4k α-smooth muscle actin (αSMA)+ cells (activated myofibroblasts, smooth muscle cells, pericytes, and mesenchymal cells), 147.9k endothelial cells, and 128.6k mesenchymal cells (Supplementary Fig. 3).

Principal component analysis (PCA) on combined cell-type densities from both panels revealed distinct cellular archetypes spanning adjacent-normal and tumor ROIs (Fig. 1e). The normal ROI (Fig. 1e1) showed a balanced epithelial composition with predominant RAGE+ (an alveolar type 1 \[AT1\] cell marker) and fewer SFTPC+ (an AT2 marker) cells. Adjacent-normal ROIs along the positive PC1 axis displayed alveolar hyperplasia with increased density of SFTPC+ AT2 cells (Fig. 1e2); AIS lesions (Fig. 1e3) were further enriched in SFTPC+ cells, many co-expressing pan-cytokeratin (PanCK), while more advanced lesions (Fig. 1e4) comprised PanCK+ tumor cells lacking both RAGE and SFTPC, consistent with lineage infidelity.

Given these gradual, overlapping shifts, we refer to these cells as epithelial-like or tumor-like, reflecting a continuum without clear thresholds separating normal from transformed epithelium. The PCA also captured immune and stromal variation: the Fig. 1e3 AIS sample contained multiple tertiary lymphoid structures (TLS) and dense lymphocyte clusters, while Fig. 1e5 showed a region dominated by fibrotic remodeling. The PanCK– to PanCK+ shift appeared to parallel increased immune infiltration and fibrosis, motivating systematic investigation of microenvironmental remodeling.

**Coexisting immune stimulation and regulation in LUAD**

We first asked how innate and adaptive immune compartments change across tumor initiation and progression, and whether immune activation and immune regulation rise together.

We subdivided lymphocytes into B and T cells (Fig. 2a–b), T cells into CD4 and CD8 subsets, and defined FoxP3+ CD4 T cells as Tregs (Supplementary Fig. 4). B cells, CD4 T cells, and CD8 T cells increased synchronously (Fig. 2a–h), with the largest rise at tumor initiation (adjacent-normal to AIS; patient-aware mixed-model q = 1.5 × 10⁻⁷ for B cells, 5.1 × 10⁻¹² for CD8 T cells and 5.4 × 10⁻²³ for CD4 T cells, panel G; Fig. 2c), whereas no pairwise difference among AIS, MIA and IAC reached q < 0.05 (Fig. 2c). The initiation effect was confirmed when accounting for ROIs clustering within patients (mixed-effects model with patient random intercept, adjusted p < 10⁻⁶ for B, CD4 and CD8 T cells in panel G and for CD4 and CD8 T cells in panel H; panel H B cells did not change at initiation, adjusted p = 0.45), whereas differences among AIS, MIA and IAC were smaller and only partly retained in that model (for example, a linear trend across AIS–MIA–IAC for CD4 T cells and Tregs in panel G, adjusted p ≤ 0.046, and for B cells in panel H, adjusted p = 0.028; CD8 T cells, adjusted p ≥ 0.22; Supplementary Table 2).

Consistent with prior reports<sup>20</sup>, CD8 T cells and FoxP3+ Tregs expanded in tandem (Fig. 2d), with strong positive correlations between Tregs and both CD8 (ρ = 0.67) and CD4 T cells (ρ = 0.67; Fig. 2e); part of this reflected the shared rise with stage, as the correlations were ρ = 0.44 and 0.42 after removing stage means and ρ = 0.62 within patients. Activated GZMB+ CD8 T cells and FoxP3+CTLA4+ Tregs both increased across stages, indicating that both arms of the adaptive immune system remained functionally engaged (Fig. 2g–h).

In the innate compartment (Fig. 2i–m), CD117⁺ mast cells and CD15⁺CD66b⁺ PMN-MDSCs increased acutely during tumor initiation with little further expansion at later stages (Fig. 2j–k).

Distinguishing tissue-resident alveolar macrophages from monocyte-derived macrophages (MDMs; Fig. 2l), normal lung was dominated by CD68⁺HLA-DR⁺CD206⁺CD163⁺ alveolar macrophages lacking CD14; upon tumor initiation these were acutely replaced by CD33⁺CD14⁺HLA-DR⁺ MDMs<sup>21</sup>, consistent with a shift from local homeostatic sensing to bone marrow-derived infiltration<sup>22</sup> and subsequent polarization into pro-inflammatory M1-like or immunosuppressive M2-like<sup>23</sup> states.

Within the tumor-associated macrophage (TAM) pool, polarization was assessed along a CD163-defined axis (Fig. 2m): non-M2-like (CD163⁻) TAMs expressed high HLA-DR and CD68, while M2-like TAMs expressed CD163, CD206, and VISTA. CD117⁺ mast cells and non-M2-like TAMs may support tumor control, whereas PMN-MDSCs and M2-like TAMs favor immunosuppression and progression (Fig. 2k–m).

Innate adaptation therefore appeared layered rather than binary: monocyte-derived macrophages underwent sustained transitions in abundance and polarization across all stages, whereas mast cells and PMN-MDSCs mounted an early, largely static response after their initial expansion. Tumor initiation was thus associated with coordinated shifts across both innate and adaptive compartments, with progression increasingly shaped by ongoing adaptive and monocyte-derived remodeling rather than further innate change.

***Epithelial and stromal remodeling during LUAD progression***

We next investigated how epithelial and stromal compartments are reshaped during LUAD progression.

Stromal populations expanded markedly across stages: CD31⁺ endothelial cells, αSMA⁺ stromal cells, and vimentin⁺ mesenchymal cells all increased significantly (N to AIS, mixed-model q ≤ 3.1 × 10⁻¹⁴ for each; Fig. 3a), consistent with progressive angiogenesis, fibrotic remodeling, and mesenchymal expansion, respectively. All three populations rose sharply at tumor initiation. Within tumor stages (AIS to IAC), vimentin⁺ mesenchymal cells (adjusted p < 10⁻⁵ in panel G) and αSMA⁺ stromal cells (trend q = 0.047 and 0.025 for panels G and H in Supplementary Table 2 but 0.063 within the Fig. 3 test family) continued to increase in mixed-effects models that account for patient, whereas endothelial density did not (adjusted p ≥ 0.73), so mesenchymal and αSMA⁺ remodeling appears to continue throughout tumor development while angiogenesis is predominantly an early step.

Epithelial cell density did not increase significantly across tumor stages within our ROIs (Fig. 3b), yet PanCK⁻ epithelial-like cells declined at tumor initiation while PanCK⁺ tumor-like cells increased, with a modest rise in Ki67⁺ proliferative cells (Fig. 3b). Within tumors, PanCK⁺ tumor-like cells declined (AIS to IAC q = 0.011) and RAGE⁺ epithelial-like cells increased (q = 0.016), while Ki67⁺ cells did not change after initiation. These states comprised three principal phenotypes: PanCK⁺, RAGE⁺, and PanCK⁺SFTPC⁺ (Fig. 3c–e). Along the progression axis, RAGE expression (AT1 alveolar cells) declined markedly while PanCK⁺ cells increased, consistent with loss of normal alveolar identity, whereas PanCK⁺SFTPC⁺ AT2-like cells, a proposed cell of origin in LUAD, remained relatively stable with only a slight decrease.

This lack of a proportional density increase is consistent with the lepidic growth architecture frequently observed in early-stage LUAD, particularly in AIS and MIA, in which tumor cells proliferate along pre-existing alveolar structures rather than forming dense nests; lesions can therefore enlarge and accumulate more tumor cells overall without increasing local epithelial packing density within a fixed-size ROI. The pronounced rise in overall tissue cellularity during progression is accordingly attributable primarily to non-epithelial populations (stromal and immune cells), which accumulate and increasingly dominate the tissue architecture as tumors become more solid.

We identified morphological and molecular hallmarks of EMP<sup>24</sup>: epithelial cells expressing basal levels of vimentin (Fig. 3f, top row); cells with loss of polarity, detachment from alveolar surfaces, and rounded morphology suggestive of increased motility (Fig. 3f, middle row); and clusters that detached collectively, with peripheral cells expressing vimentin as they floated in the alveolar lumen (Fig. 3f, bottom row).

Quantifying epithelial and mesenchymal markers (Fig. 3a,d), we observed reciprocal PanCK–vimentin expression across disease stages (Fig. 3g). To corroborate these EMP transitions, we analyzed spatial transcriptomics (10x Visium) from a related cohort with partial sample overlap but distinct modality and analysis (Yoffe et al.<sup>25</sup>): canonical EMP markers VIM, ZEB1/2, SNAI1/2, and TWIST1 were enriched in tumor regions, particularly invasive or solid phenotypes, and AT1, AT2, proliferative, and EMP program scores across normal alveolar, non-solid, and solid tumor regions mirrored the molecular gradients seen by IMC (Supplementary Fig. 5).

**Microenvironmental adaptations mirror LUAD progression**

To examine how these populations interact spatially within the LUAD microenvironment, we applied the unsupervised tissue architecture with graphs (UTAG)<sup>26</sup> algorithm to identify and annotate distinct multicellular microenvironments across all samples (Fig. 4a–b, Supplementary Fig. 6).

Epithelial- or tumor-dominant microenvironment area expanded significantly from adjacent-normal tissue to tumor but remained relatively unchanged across tumor subtypes, whereas the tumor–stroma interface area increased progressively with disease stage (AIS to IAC q = 5.3 × 10⁻⁵; trend q = 1.2 × 10⁻⁵; mixed model; Fig. 4c).

A large fraction of lymphocytes were organized within TLS (Fig. 4c)<sup>27–30</sup>, whose area was larger in IACs (AIS to IAC q = 0.0016). Although TLS are traditionally associated with favorable outcomes, in advanced stages they correlated with decreased immune activation (lower GZMB and ICOS; Fig. 4d), while macrophage networks within these niches showed increased expression of the exhaustion marker TIM3 (Fig. 4e), suggesting a transition from active immune priming to immunosuppressive niches.

Comparing cell–cell interactions between adjacent-normal and tumor tissues, epithelial-like cells exhibited increased self-interactions and heightened interactions with αSMA⁺ stromal cells (Fig. 4f, black and green dotted boxes), while epithelial–immune interactions were reduced in tumor relative to adjacent-normal tissue (Fig. 4f, blue dotted box).

Three spatial patterns dominated: aggregation of tumor cells, envelopment of tumor nests by αSMA⁺ stromal cells, and formation of stromal barriers that may hinder immune infiltration. These patterns are consistent with selective pressures associated with tumor progression and reduced immune surveillance.

**Fibroblast density marks invasive LUAD**

We next investigated whether lesions could be stratified at the patient level by cellular composition (Fig. 5a,b). K-means clustering (k = 4) of cell-type densities across both IMC panels identified four lesion groups: Group 1 (34.4%, 42/122), Group 2 (2.5%, 3/122), Group 3 (42.6%, 52/122), and Group 4 (20.5%, 25/122). Group 1, termed in-situ lesions, exhibited the lowest cellularity with reduced epithelial and immune densities, and were half AIS (52.4%) histologically and predominantly PNS (61.9%) radiologically. Group 2 was a three-patient outlier cluster with very high NK and PMN-MDSC densities (1 AIS, 2 MIA; all PNS), too small for inference. Group 3 was defined by high densities of epithelial cells and lymphocytes (inflammatory phenotype), was histologically heterogeneous (16 AIS, 18 MIA, 18 IAC; 34.6% IAC), and radiologically distributed (19 PNS, 18 PS, 14 S, 1 unknown). Group 4 exhibited dense stromal infiltration with high αSMA and vimentin with variable immune abundance (comparable to Group 3 by pan-immune score); these fibrotic lesions were histologically more invasive (5 AIS, 7 MIA, 13 IAC) yet radiologically similar to the rest of the cohort (13 PNS, 5 PS, 5 S, 2 unknown).

Scoring each group for hallmark processes, Group 4 exhibited the highest EMP, mesenchymal, fibrosis, and angiogenesis scores, whereas Group 1 had the lowest immune scores (Fig. 5c).

The divergent biology of Group 3 and Group 4 suggests that lesions may follow distinct programs rather than a single common path; because our design is cross-sectional, we cannot determine whether these correspond to trajectories within individual lesions.

Overlaying groups on the Fig. 1e PCA (Fig. 5d), group-wise mean-covariance ellipses were distinct but partially overlapping: normal tissues, Group 3 (inflammatory), and Group 4 (fibrotic) occupied distinct extremes, while Group 1 lay in an intermediate, potentially transitional region (Group 2, three patients, is too small to characterize).

Finally, Group 4 lesions were IAC in 52.0% of cases (13/25), nearly twice the cohort-wide rate of 28.7% (35/122; two-sided Fisher's exact p = 0.006 versus all other lesions), and conditional probability analysis stratified by radiologic class showed a higher IAC proportion in Group 4 than in the cohort within each radiologic class (Fig. 5e). The association was robust to adjustment (Supplementary Fig. 7): the odds ratio for IAC in Group 4 was 3.7 (95% CI 1.4–9.9, patient-clustered) unadjusted, 3.3 (1.2–9.5) after adjusting for tumor size, age, sex and smoking status, and 3.5 (1.3–9.7; Mantel–Haenszel p = 0.011) when stratified by radiologic class; tumor size did not differ across groups (median 1.5 cm in Group 4 versus 1.4 cm in each of the others; Kruskal–Wallis p = 0.68). Because Group 4 was the most enriched of four groups, we also compared it with the best-of-four enrichment expected by chance under label permutation (p = 0.016; median p = 0.026 when one lesion per patient was sampled). Group 4 lesions were distinguished from the rest by fibroblast and mesenchymal densities in non-invasive (AIS/MIA) lesions as well as in IAC (in AIS/MIA lesions, Mann–Whitney p = 0.0002 for fibroblasts and p < 0.0001 for mesenchymal-like cells), indicating that the fibrotic phenotype is not simply a consequence of invasion. Because the discrete groups are a post hoc partition, we asked which individual cell type carries the association, without choosing it in advance. Across all 24 panel-specific cell-type densities, fibroblast density was among the strongest correlates of histologic grade and, in panel H, survived a family-wise permutation test over all types (p = 0.0015; one lesion per patient, median p = 0.003). It was borderline in panel G (p = 0.05; one lesion per patient, 0.08), where the mesenchymal-like type, measured only in that panel, ranked first (p = 0.0005). Group 4 contained a similar fraction of pure non-solid nodules to the rest of the cohort (56.5% versus 51.6%; Fisher p = 0.82), although with 23 radiologically classified Group 4 lesions our power to detect a 25-percentage-point difference was limited (0.62).

Because the two IMC panels use distinct antibody sets on the same patients, they provide a within-cohort replication test. Fibroblast density in panel G and in panel H was strongly correlated across lesions (Spearman ρ = 0.68), and each was associated with IAC (odds ratio per s.d. 2.0, 95% CI 1.3–3.2, p = 0.002 for panel G; 2.7, 1.6–4.5, p = 1 × 10⁻⁴ for panel H; patient-clustered standard errors). Their average had an odds ratio of 2.6 (1.6–4.3; area under the curve 0.76) and rose across AIS, MIA and IAC (proportional-odds ratio 2.2, 1.5–3.2; Fig. 5 and Supplementary Fig. 8). The association was unchanged after adjustment for tumor size and radiologic class (3.1, 1.6–6.1) and after additionally adjusting for EGFR, KRAS and TP53 status and smoking (3.2, 1.4–7.0; n = 94), although fibroblast density was higher in EGFR-mutant (p = 0.001) and TP53-mutant (p = 0.002) tumors. It was present within pure non-solid nodules (odds ratio 2.2, 1.1–4.4; n = 61). It was not driven by immune depletion: CD4 and CD8 T-cell densities were, if anything, higher in IAC (odds ratios 1.9 and 1.7), and the fibroblast association strengthened when either was included (2.3 and 2.4). We therefore describe the program as fibroblast-rich rather than immune-poor; a composite that subtracted immune densities weakened the signal (odds ratio 1.9, and 1.4 when defined identically across panels), and discrete groupings obtained by clustering each panel separately were poorly concordant (adjusted Rand index 0.09), so single-type fibroblast density, rather than a cluster or composite, is the reproducible feature. Fibroblast density partly tracked radiologic solidity (medians −0.33, −0.11 and 0.39 s.d. in PNS, PS and S; Kruskal–Wallis p = 0.06) but added to it: adding fibroblast density to radiologic class improved the fit of a model for IAC (likelihood-ratio p = 1 × 10⁻⁴) and cross-validated area under the curve (0.66 to 0.77; n = 116). Independently of this choice of cell type, a classifier trained on all shared cell-type densities from one panel and applied to the other in held-out patients discriminated IAC with out-of-fold AUC 0.71–0.72 (permuted-label p = 0.005). Together with Group 4 (20.5% of lesions; radiologically similar to the cohort), these data suggest that stromal context may complement imaging-based criteria in the evaluation of GGOs, which will require validation in independent, outcome-annotated cohorts.

**Discussion**

By profiling 123 resected early-stage LUAD lesions from 106 patients at single-cell resolution with IMC, we found two predominant microenvironmental programs associated with progression: an immune-inflamed program marked by cytotoxic and regulatory T cell expansion, and a fibrosis-driven program characterized by stromal remodeling and immune exclusion. Early LUAD therefore appears to be associated with distinct but converging cellular programs rather than a single path. Changes specific to tumor initiation were largely confined to that step, whereas those accompanying progression, in particular αSMA⁺ and mesenchymal stromal remodeling, continued to intensify through later stages, with more modest changes in adaptive immune populations.

Adaptive immune cells, particularly CD8 T cells and Tregs, expanded concurrently with progression, exhibiting both effector and suppressive features, while innate cells showed an early but limited response (Fig. 2). These patterns align with known functional roles<sup>31–33</sup> and, together with the presence of TLS and increased immune exhaustion, suggest an immune response that is active but restrained and becomes increasingly immunosuppressive.

In our data, fibrosis was strongly associated with immune exclusion and tumor progression: αSMA⁺ myofibroblasts and mesenchymal cells formed barriers spatially associated with reduced immune–epithelial interactions (Fig. 4f), particularly in lesions that were radiologically indistinguishable from the rest of the cohort but histologically more invasive (Fig. 5c, Group 4), suggesting that imaging alone may underestimate invasiveness in such lesions.

Our findings also implicate premalignant fibrotic remodeling in early-stage LUAD development. Myofibroblast activation, extracellular matrix deposition, and architectural distortion may contribute to a permissive context through chronic epithelial injury and aberrant repair. Histologically normal lung from individuals with IPF and COPD harbors clonal somatic mutations associated with impaired lung function and increased susceptibility to lung cancer<sup>13,14</sup>, and in a murine model combining bleomycin-induced fibrosis with Kras-driven lung cancer, Barravecchia et al.15 found that fibrosis accelerated tumor growth, increased tumor-associated macrophages, suppressed cytotoxic T cells, and promoted EMP.

That fibroblast density was recovered independently by two non-identical antibody panels argues against its being an artifact of cell-type assignment or panel merging. Consistent with this, fibrotic lesions in our IMC dataset displayed stromal expansion and EMP features even in histologically non-invasive cases, suggesting early fibrotic remodeling may establish a pro-tumorigenic niche permissive to LUAD progression. Because IMC resolves these alterations, future studies could test whether molecular fibrosis markers and spatial profiling help identify high-risk fibrotic fields in patients with peripheral nodules<sup>34,35</sup>; as IMC requires resected tissue, any such use would depend on translating these signatures to biopsy-compatible or imaging-based readouts.

A complementary study from our group, using a related LUAD cohort that partially overlaps in samples but differs in modality and analysis, supports these findings. Yoffe et al.<sup>25</sup>, using single-cell RNA sequencing and spatial transcriptomics, revealed convergent immune modulation, epithelial plasticity, and stromal remodeling, and our earlier work by Altorki et al.<sup>12</sup>, using bulk RNA sequencing and multiplex immunofluorescence, demonstrated global reprogramming of the tumor microenvironment across the preinvasive-to-invasive transition. Concordance across bulk, single-cell, proteomic, and spatial platforms, despite largely independent analytical pipelines, makes it more likely that these are biological features of the preinvasive-to-invasive transition rather than platform-specific artifacts. Independent spatial-transcriptomic and single-cell studies of non-small cell lung cancer (NSCLC) and LUAD have reported convergent cancer-associated fibroblast and stromal/epithelial remodeling programs<sup>36–38</sup>, supporting the generalizability of these processes beyond our cohort and platform. Histopathologic series point the same way: central fibrosis (scar) in small peripheral adenocarcinomas has been linked to invasiveness and prognosis<sup>41,51</sup>, to the solid component on CT<sup>52</sup>, and microenvironmental changes have been described across the AIS–MIA–IAC transition<sup>53</sup>. These studies concern different measurements and do not test our association, so we cite them as convergent context and not as replication.

Our work is also complementary to recent spatial immune profiling of LUAD precursors: using imaging mass cytometry, Zhu et al. described a progressive shift from innate to adaptive immunity and nominated TIM-3 as a candidate target for precancer interception<sup>39</sup>. Whereas that study centers on a single immunotherapeutic axis, our work analyzes a human surgical cohort annotated by radiologic ground-glass phenotype, stratifies lesions into microenvironment-based groups (Groups 1–4), and also resolves epithelial-state plasticity (AT1–AT2–EMP) as a coordinate axis of progression.

Clinically, our findings suggest that conventional radiologic assessment should be revisited<sup>40–44</sup>. Group 4 tumors (20.5% of lesions) were enriched for invasive histology yet distributed across radiologic classes much like the rest of the cohort, including a similar proportion of pure ground-glass nodules (Fig. 5a, Table 1), so CT appearance alone did not flag their higher risk; at the continuous level, fibroblast density rose with radiologic solidity but still added to it. As radiologic assessment is typically the first diagnostic step before more invasive procedures, better non-invasive detection and management of these fibrotic tumors is needed, particularly when radiologic and stromal-fibrotic signals disagree.

Several limitations warrant note. Survival-based risk assessment was impractical because more than 80% of early-stage localized LUAD patients are disease-free post-surgery; we therefore used histopathologic invasiveness as an anchor for group-level risk (Fig. 5e). Each IMC region of interest sampled only an approximately 1 mm² field of view, which constrains our ability to capture the full extent of GGO nodules that typically span 1–2 cm in diameter, and the tumor-density results above should be interpreted with this fixed-size sampling window in mind.

Our cross-sectional design, lacking serial longitudinal sampling, captures a spectrum of histologic and molecular states but cannot reconstruct the precise sequence of events within individual lesions, and the trends identified should not be interpreted as fixed rules given interpatient heterogeneity and non-linear behavior; some subsolid nodules remain indolent, regress, or stabilize over years.

Nonetheless, with 106 patients spanning AIS to IAC, our cohort is one of the larger IMC-characterized early-stage LUAD datasets to date and complements bulk molecular studies of LUAD progression<sup>45</sup>, allowing population-level trends to be estimated where longitudinal tracking of individual lesions remains technically and logistically challenging. Interpatient heterogeneity, variable biological trajectories, and stochastic events may all contribute to deviations from the population-level patterns described here, and while we present the data to illustrate a general progression axis from adjacent-normal tissue toward more advanced disease, individual early-stage lesions are not guaranteed to progress along this axis to invasive disease.

**What this study adds.** Earlier work has related fibroblast, angiogenic and stromal features to radiologic solidity and invasion in early LUAD, using single-cell RNA sequencing of small series<sup>46,47</sup>, immunohistochemistry in 30 patients<sup>48</sup>, and ecotype analysis in 58 patients<sup>49</sup>; an IMC atlas has charted immune remodeling across precursors<sup>39</sup>; and we previously described inflammatory and fibrotic programs in this cohort in a preprint<sup>50</sup>. The present analysis adds three points that, to our knowledge, have not been shown at protein level and single-cell resolution. First, rather than relying on a post hoc partition, fibroblast density was the feature most robustly associated with invasiveness among 24 cell-type densities after family-wise error control, and it replicated in two non-identical antibody panels measured on the same patients. Second, the association was independent of tumor size, radiologic class, driver mutations and smoking and added to CT classification (cross-validated AUC 0.66 to 0.77); fibroblast density also rose with radiologic solidity, so it complements CT rather than being independent of it. Third, invasion was not simply immune depletion: T-cell densities were higher in IAC, consistent with the adaptive shift reported in precursors<sup>39</sup>, while fibroblast density remained the strongest correlate. We regard these as hypothesis-generating pending independent, outcome-annotated cohorts.

Cluster structure among patients was weak (mean silhouette widths 0.07–0.12 for k = 2–8, without a clear optimum at k = 4), and the discrete groupings were not reproduced when each panel was clustered separately (adjusted Rand index 0.09), so the four groups are best viewed as a partition of a continuum of stromal and immune states rather than discrete entities, which is why we rest the main inference on fibroblast density, which does replicate across panels. The groupings are also sensitive to initialization: with single random starts, k-means recovered the Group 4 membership (Jaccard index ≥ 0.9) in only about 5% of runs, so we report the fixed-seed, best-of-200-starts solution; Group 2 comprises only three lesions and is not interpretable. Fibroblast density also tracked TP53 and EGFR mutation, although its association with IAC persisted after adjustment (sequencing was unavailable for 27 lesions). Fibroblast density was selected after a hypothesis-free scan of 24 cell-type densities; we controlled the family-wise error across that scan, but the odds ratio is likely optimistic and needs an independent cohort. The hand-built fibrotic/immune-poor composite we initially examined did not outperform other cell-type signatures, and we do not rely on it. Within pure non-solid nodules the association was significant but imprecise (n = 61). The lesion groups were defined post hoc by unsupervised clustering of the same cohort in which their histologic associations were tested, Group 4 is small (n = 25), and although adjusted estimates for tumor size, age, sex, smoking and radiologic class are reported, residual confounding (including by pathologic stage) cannot be excluded; the Group 4 enrichment for invasive histology and its radiologic similarity to the cohort should therefore be regarded as hypothesis-generating until reproduced in an independent cohort. Tissue microarray cores were deliberately taken from stroma-rich tumor areas, which may enrich for fibrotic phenotypes relative to unselected sampling.

A related limitation concerns marker coverage for epithelial and stromal plasticity. Our IMC panels captured EMP primarily through PanCK and vimentin co-expression rather than canonical EMT transcriptional regulators such as E-cadherin, ZEB1/ZEB2, SNAI1/SNAI2 (Snail/Slug), and TWIST1, and our stromal panel relied on αSMA and vimentin without fibroblast-activation-protein or PDGFRβ to further resolve cancer-associated fibroblast subpopulations. Incorporating these canonical EMT regulators and additional cancer-associated-fibroblast markers in future panel-based or single-cell studies will help clarify the transcriptional programs underlying the epithelial and stromal phenotypes described here and their contribution to early invasion.

In summary, single-cell IMC profiling of early-stage LUAD identified distinct immune and stromal remodeling patterns, epithelial plasticity, and a group of fibrotic tumors that imaging alone does not distinguish. Combining high-dimensional molecular profiling with conventional histology and radiology could support more precise diagnostic stratification and management, particularly for patients with fibrotic tumors, where targeted therapies might improve outcomes, and could inform early-intervention strategies in LUAD.

**Methods**

Ethics. The samples for this Institutional Review Board-approved study (protocol \#1008011221) were collected at Weill Cornell Medicine under the Thoracic Surgery Biobank Protocol. The requirement for informed consent was waived by the Institutional Review Board.

Radiologic phenotype categorization. Pulmonary nodules were classified from the proportion of solid components on thin-section CT as often done in the literature<sup>51,52</sup>: pure non-solid (PNS) nodules have no solid component (0%, appearing entirely as ground-glass opacities), part-solid (PS) nodules have a solid portion comprising 1–50% of nodule volume, and solid (S) nodules exceed 50% solid content. Lesions that could not be confidently assigned were recorded as radiologically unknown.

Imaging mass cytometry. Tissue microarrays were constructed with a manual tissue arrayer (Beecher Instruments, Sun Prairie, WI), selecting stroma-rich tumor areas to profile the tumor microenvironment (TME); adjacent-normal tissue was taken from separate paraffin blocks away from the tumor mass. For each sample, two tumor ROIs and one adjacent-normal ROI (each an approximately 1 mm² field of view) were acquired with each of the two IMC panels, yielding 4–6 ROIs per sample. A total of 20 unstained TMA slides were shipped to SironaDx for staining. Two panels totaling 72 antibodies, most custom-conjugated with the MaxPar X8 multimetal labeling kit (Standard BioTools) according to the manufacturer’s protocol<sup>53</sup>, were validated on control tissues (tonsil, lymph node, invasive squamous cell carcinoma, and lung tissue containing tertiary lymphoid structures and immune infiltrates), with specificity confirmed by in-house pathologists at SironaDx. Staining followed the standard Standard BioTools protocol: freshly cut 5 µm TMA slides were pre-warmed and baked at 65°C for 2 h, deparaffinized in CitriSolv (2×15 min, room temperature), and rehydrated through a graded ethanol series (100%, 100%, 80%, 75%; 5 min each). Slides underwent antigen retrieval in basic AR solution at 96°C for 30 min, were cooled and washed in TBS and MilliQ water, and were blocked for 1 h (SuperBlock, Thermo Fisher). Antibody cocktails were applied overnight at 4°C, followed by washes in 0.2% Triton X-100/PBS and TBS. Nuclei were counterstained with Intercalator-Iridium in PBS (30 min, room temperature) prior to ablation on a Hyperion system.

Preprocessing and cell typing. Raw MCD data were processed with the IMC package (https://github.com/ElementoLab/imc, v0.1.4) into a combined AnnData object. ROIs acquired on the Hyperion system were exported as TIFF image stacks with channel and epitope metadata; a pretrained ilastik<sup>54</sup> model predicted nuclear, cytoplasmic, and background probabilities, and DeepCell<sup>55</sup> segmented cell and nuclear borders from the resulting probability maps. Per-cell mean intensities were aggregated per antibody channel with scikit-image and combined across all images into a single matrix with scanpy<sup>56</sup>/anndata<sup>57</sup>, then log-transformed and Z-score normalized (truncated at ±3 SD), followed by Harmony<sup>58</sup> (v0.3.0) integration to remove sample-specific batch effects. Phenotypes were identified by PCA on the batch-corrected matrix, 15-nearest-neighbor graph construction, and Leiden clustering<sup>59</sup> (resolution 0.5) across all markers combined; clusters were broadly annotated into epithelial, stromal, and immune groups by expression, and each broad group was iteratively reclustered to resolve granular subtypes.

**Functional and epithelial-state programs.** Lymphocyte functional states (Fig. 2b,g,h) were scored from panel-specific curated marker sets in an operational manner, capturing population-level enrichment rather than discrete identities. Pro-inflammatory programs comprised CCR4, CCR7, GZMB, CD27, CD28, ICOS, Tbet, and 41BB; immunoregulatory programs comprised FoxP3, CTLA4, PD1, LAG3, and TIM3; cells with detectable expression across a set were labeled positive for that program. Cytokine⁺ lymphocytes (Fig. 2b,g) were defined by mean expression above zero across IFNγ, IL1α, IL1β, IL1R1, IL12p40, IL17A, IL23p19, and IL23R. Macrophage polarization (Fig. 2m) was defined operationally by CD163 (M2-like versus non-M2-like), supported by joint CD68/CD163 distributions. Epithelial-like and tumor-like cells were assigned to PanCK, RAGE, or SFTPC marker-defined phenotypes (Fig. 3e), and epithelial plasticity was assessed from joint PanCK–vimentin kernel density distributions along a continuous epithelial–mesenchymal axis (Fig. 3g).

Spatial microenvironments and interactions. Multicellular microenvironments were identified with UTAG<sup>26</sup> (min_dist 20 µm; K-means, 20 clusters) across the full dataset (Fig. 4a,c; Supplementary Fig. 6), and condition-specific marker enrichment was tested with the scanpy rank_genes_groups Wilcoxon rank-sum test with Benjamini–Hochberg correction (Fig. 4d,e). Cell–cell interactions were quantified per ROI as observed-versus-expected interaction frequencies within a 100 µm radius: observed frequencies were counted directly from the spatial neighbor graph, and expected frequencies were derived from 200 label-shuffling permutations, with one pseudocount added to both observed and expected counts to avoid division by zero; per-ROI log-fold changes were averaged within each condition, and differences in cellular interaction across conditions were computed by subtracting condition-level mean log-fold changes.

Global structure and patient stratification. For global trends, per-ROI cell-type densities from both panels were concatenated column-wise, z-scored, and projected by PCA, overlaid with histopathologic grade (Fig. 1e); representative RGB images were generated with MCD Viewer (Standard BioTools). Lesions were stratified by aggregating per-phenotype cell counts and total ROI area across all tumor ROIs per patient, recalculating per-panel densities, merging overlapping phenotypes across the two panels by averaging their densities, and partitioning lesions into four subgroups by k-means clustering (k = 4; 200 random starts, fixed random seed 0) of z-scored 16-cell-type patient densities, displayed with hierarchical ordering within groups (Fig. 5a).

The code that produced our original lesion groups was not recovered, and none of 6,480 tested combinations of input matrix, scaling, distance and linkage reproduced them (best adjusted Rand index 0.49). The groups reported here are therefore the deterministic k-means solution, which reproduces the original Group 4 (24 of 25 lesions; Jaccard index 0.92) and Group 1 (39 of 40) but only partly Group 3; Group 2 is a three-lesion cluster (originally seven). For cell types shared between panels, the stored merged matrix tracks the mean of the two panel densities closely (r ≥ 0.97) but is not reproduced exactly; re-clustering a matrix rebuilt strictly by that rule gave similar groups (adjusted Rand index 0.82; 23 of 25 Group 4 lesions retained; IAC fraction in the fibroblast-high group 44% versus 52%). The unit of clustering was the lesion (n = 122). 123 lesions were imaged from 106 patients (assigned by medical record number); one lacked a histologic diagnosis and was excluded. Twelve patients contributed 28 of the 122 lesions (two to four each). Mixed-effects models therefore use a random intercept per patient. For the lesion-level association of fibroblast density with IAC, the odds ratio was 2.59 (95% CI 1.62–4.15) treating lesions as independent, 2.59 (1.55–4.33) with patient-clustered standard errors, and a median of 2.80 when one lesion per patient was sampled. Each subgroup was scored for hallmark EMP, fibrosis, and angiogenesis programs from curated IMC protein-marker sets as the mean z-scored density of member cell types (Fig. 5c), and conditional histologic risk (Fig. 5e) was computed by jointly normalizing the observed frequency of histologic subtypes across radiology and lesion subgroups.

Statistics and validation. Cellular and microenvironmental densities (cells normalized by ROI area) in Fig. 2c–e,g–h,j,m, 3a–b and 4c were analyzed with the patient-aware linear mixed-effects models described below (unit of observation: ROI; random intercept per patient; Benjamini–Hochberg correction across all tests within each figure). Fig. 2l and Supplementary Fig. 4 retain pairwise two-sided Mann–Whitney U tests on individual ROIs (pingouin<sup>60</sup>, v0.3.12; each patient contributed a median of three ROIs per panel, so these p-values do not account for patient clustering). To corroborate epithelial plasticity, 10x Visium spatial transcriptomics from a related LUAD cohort with partial sample overlap but distinct modality and analysis (Yoffe et al.<sup>25</sup>) were scored with scanpy score_genes for curated AT1, AT2, epithelial proliferation, and EMP marker sets (EMP including VIM, ZEB1, ZEB2, SNAI1, SNAI2, and TWIST1), and spot-level scores were aggregated and compared across annotated normal alveolar, non-solid tumor, and solid tumor regions (Supplementary Fig. 5). As a sensitivity analysis for the clustering of ROIs within patients, log(1 + density) was modeled with a linear mixed-effects model with stage (normal, AIS, MIA, IAC) as a fixed effect and a random intercept per patient (statsmodels), with Wald tests for pairwise contrasts and for linear trends across all four stages and across the three tumor stages, and, separately, with patient-aggregated densities (Spearman trend across AIS, MIA, IAC; paired Wilcoxon test of adjacent-normal versus tumor); Benjamini–Hochberg correction was applied within each family of tests. Enrichment of IAC in patient Group 4 relative to all other lesions was tested with a two-sided Fisher's exact test, and the association between histologic and radiologic classes (Fig. 1b) with a χ² test of independence. Analyses were performed in Python (scanpy 1.9, anndata 0.8) and R (ComplexHeatmap 2.18.0); all statistical tests were two-sided, and a Benjamini–Hochberg-adjusted p \< 0.05 was considered significant unless otherwise noted.

Robustness of lesion subgroups. Lesion-level cell-type densities (z-scored per cell type) were re-clustered with Ward linkage on Euclidean distance (k = 4) as a sensitivity analysis; the fibrotic cluster was defined as the cluster with the highest mean standardized fibroblast and mesenchymal density and was resampled by 500 bootstrap replicates of patients with re-clustering (the IAC odds ratio exceeded 1 in 92% of replicates; median 3.1, 95% interval 0.7–26.6). Group 4 enrichment for IAC was compared with the best of four groups under 5,000 permutations of histologic labels. Odds ratios for IAC were estimated by logistic regression with patient-clustered (sandwich) standard errors and covariates tumor size (clinical, cm), age, sex, smoking status (ever versus never) and radiologic class (PNS, PS, S); radiology-stratified association was summarized with a Mantel–Haenszel common odds ratio. Fibroblast density was defined per panel as the z-scored lesion-level density of αSMA⁺ fibroblasts, averaged across panels G and H and re-standardized, and entered into logistic regression per standard deviation (adjusted models as above, plus EGFR, KRAS and TP53 mutation status). To control for selecting the cell type post hoc, the maximum absolute Spearman correlation with histologic grade (or Mann–Whitney AUC for IAC) across all 24 panel-specific densities was compared with its distribution under 2,000 label permutations. Because 12 patients contributed more than one lesion, permutation tests were repeated on random draws of one lesion per patient. Proportional-odds regression was used for AIS<MIA<IAC. Cross-panel prediction: L2-penalized logistic regression (C = 0.1) on the six shared cell-type densities was trained on one panel and applied to the other with 5-fold splitting that kept each patient's lesions in one fold (50 reshuffles), compared with 200 permuted-label runs. Associations of lesion-level densities with histologic grade (AIS<MIA<IAC) used Spearman correlation with Benjamini–Hochberg correction. Incremental value was assessed by likelihood-ratio test of nested logistic models (radiologic class, with and without the score) and by repeated (50×) stratified 5-fold cross-validated AUC, keeping all lesions of a patient in the same fold; associations with EGFR, KRAS, TP53 and RBM10 mutation status used Mann–Whitney tests. Cross-panel replication: panel-specific scores were computed from panel G and panel H tumor-ROI patient densities, each z-scored within panel, and compared by Spearman correlation and by logistic regression for IAC; discrete groupings were obtained separately for each panel by Ward clustering (k = 4) and compared with the adjusted Rand index. Cell types shared between panels were defined independently in each panel. Analysis code is available in the repository listed under Code availability.

**Data availability**

The raw and processed dataset is publicly available at the following URLs:

Raw data: https://zenodo.org/records/14822106

Processed spatial data: https://zenodo.org/records/14827075

**Code availability**

Source code is publicly available at the following URL: https://github.com/ElementoLab/ggo-imc

**  
References**

1\. World Health Organization. Lung cancer. https://www.who.int/news-room/fact-sheets/detail/lung-cancer (accessed 3 November 2026).

2\. Kratzer, T. B. et al. Lung cancer statistics, 2023. Cancer 130, 1330–1348 (2024).

3\. National Cancer Institute. Cancer stat facts: lung and bronchus cancer. SEER https://seer.cancer.gov/statfacts/html/lungb.html (accessed 3 November 2026).

4\. Myers, D. J. & Wallen, J. M. Lung Adenocarcinoma. (StatPearls Publishing, 2023).

5\. Wolf, A. M. D. et al. Screening for lung cancer: 2023 guideline update from the American Cancer Society. CA Cancer J. Clin. 74, 50–81 (2024).

6\. US Preventive Services Task Force. Screening for lung cancer: US Preventive Services Task Force recommendation statement. JAMA 325, 962–970 (2021).

7\. Ji, Y. et al. The surgical management of early-stage lung adenocarcinoma: is wedge resection effective? J. Thorac. Dis. 13, 2137–2147 (2021).

8\. Asamura, H., Aokage, K. & Yotsukura, M. Wedge Resection Versus Anatomic Resection: Extent of Surgical Resection for Stage I and II Lung Cancer. Am Soc Clin Oncol Educ Book 37, 426–433 (2017).

9\. Liang, W. et al. International expert consensus on immunotherapy for early-stage non-small cell lung cancer. Transl Lung Cancer Res 11, 1742–1762 (2022).

10\. Travis, W. D. et al. International association for the study of lung cancer/American thoracic society/European respiratory society international multidisciplinary classification of lung adenocarcinoma. J. Thorac. Oncol. 6, 244–285 (2011).

11\. Eguchi, T. et al. The new IASLC-ATS-ERS lung adenocarcinoma classification: what the surgeon should know. Semin. Thorac. Cardiovasc. Surg. 26, 210–222 (2014).

12\. Altorki, N. K. et al. Global evolution of the tumor microenvironment associated with progression from preinvasive invasive to invasive human lung adenocarcinoma. Cell Rep. 39, 110639 (2022).

13\. Yun, J. H. et al. Clonal somatic mutations in chronic lung diseases are associated with reduced lung function. Am. J. Respir. Crit. Care Med. 208, 1196–1205 (2023).

14\. Yan, X. & Kaminski, N. Somatic mutations: The next frontier in demystifying chronic obstructive pulmonary disease and idiopathic pulmonary fibrosis? Am. J. Respir. Crit. Care Med. 208, 1150–1151 (2023).

15\. Barravecchia, I. et al. Modeling molecular pathogenesis of idiopathic pulmonary fibrosis-associated lung cancer in mice. Mol. Cancer Res. 22, 295–307 (2024).

16\. Giesen, C. et al. Highly multiplexed imaging of tumor tissues with subcellular resolution by mass cytometry. Nat. Methods 11, 417–422 (2014).

17\. Chen, K. H., Boettiger, A. N., Moffitt, J. R., Wang, S. & Zhuang, X. RNA imaging. Spatially resolved, highly multiplexed RNA profiling in single cells. Science 348, aaa6090 (2015).

18\. Janesick, A. et al. High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis. Nat. Commun. 14, 8353 (2023).

19\. Sorin, M. et al. Single-cell spatial landscapes of the lung tumour immune microenvironment. Nature 614, 548–554 (2023).

20\. Li, R. et al. Characterization of the tumor immune microenvironment in lung squamous cell carcinoma using imaging mass cytometry. Front. Oncol. 11, 620989 (2021).

21\. Wang, J. et al. Dynamic changes in macrophage subtypes during lung cancer progression and metastasis at single-cell resolution. J. Thorac. Dis. 15, 4456–4471 (2023).

22\. Shang, X. et al. Monocyte-derived macrophages support alveolar regeneration via oncostatin M post-H1N1 infection during the recovery phase. Respir. Res. 26, 285 (2025).

23\. Deng, L. et al. Macrophage polarization: An important candidate regulator for lung diseases. Molecules 28, 2379 (2023).

24\. Fontana, R., Mestre-Farrera, A. & Yang, J. Update on epithelial-mesenchymal plasticity in cancer progression. Annu. Rev. Pathol. 19, 133–156 (2024).

25\. Yoffe, L. et al. Acquisition of discrete immune suppressive barriers contributes to the initiation and progression of preinvasive to invasive human lung cancer. Preprint at bioRxiv https://doi.org/10.1101/2024.12.31.630523 (2025).

26\. Kim, J. et al. Unsupervised discovery of tissue architecture in multiplexed imaging. Nat. Methods 19, 1653–1661 (2022).

27\. Ren, F. et al. Tertiary lymphoid structures in lung adenocarcinoma: characteristics and related factors. Cancer Med. 11, 2969–2977 (2022).

28\. Zhao, H., Wang, H., Zhao, Y., Sun, Q. & Ren, X. Tumor-resident T cells, associated with tertiary lymphoid structure maturity, improve survival in patients with stage III lung adenocarcinoma. Front. Immunol. 13, 877689 (2022).

29\. Obeng, R. et al. Mature tertiary lymphoid structures in lung adenocarcinoma are associated with better progression free survival. Am. J. Clin. Pathol. 156, S149–S149 (2021).

30\. Deng, S. et al. Tertiary lymphoid structures in cancer: spatiotemporal heterogeneity, immune orchestration, and translational opportunities​​. J. Hematol. Oncol. 18, 97 (2025).

31\. Bischoff, P. et al. Single-cell RNA sequencing reveals distinct tumor microenvironmental patterns in lung adenocarcinoma. Oncogene 40, 6748–6758 (2021).

32\. O’Callaghan, D. S., O’Donnell, D., O’Connell, F. & O’Byrne, K. J. The role of inflammation in the pathogenesis of non-small cell lung cancer. J. Thorac. Oncol. 5, 2024–2036 (2010).

33\. Cho, W. C. et al. The role of inflammation in the pathogenesis of lung cancer. Expert Opin. Ther. Targets 15, 1127–1137 (2011).

34\. Karasaki, T. et al. Evolutionary characterization of lung adenocarcinoma morphology in TRACERx. Nat. Med. 29, 833–845 (2023).

35\. Han, G. et al. An atlas of epithelial cell states and plasticity in lung adenocarcinoma. Nature 627, 656–663 (2024).

36\. Cords, L. et al. Cancer-associated fibroblast phenotypes are associated with patient outcome in non-small cell lung cancer. Cancer Cell 42, 396–412.e5 (2024).

37\. Wang, Y. et al. Spatial transcriptomics delineates molecular features and cellular plasticity in lung adenocarcinoma progression. Cell Discov. 9, 96 (2023).

38\. De Zuani, M. et al. Single-cell and spatial transcriptomics analysis of non-small cell lung cancer. Nat. Commun. 15, 4388 (2024).

39\. Zhu, B. et al. Spatial and multiomics analysis of human and mouse lung adenocarcinoma precursors reveals TIM-3 as a putative target for precancer interception. Cancer Cell 43, 1125–1140.e10 (2025).

40\. Vasiukov, G. et al. Cancer-associated fibroblasts in early-stage lung adenocarcinoma correlate with tumor aggressiveness. Sci. Rep. 13, 17604 (2023).

41\. Suzuki, K. et al. Prognostic significance of the size of central fibrosis in peripheral adenocarcinoma of the lung. Ann. Thorac. Surg. 69, 893–897 (2000).

42\. Song, M. J. et al. Impact of idiopathic pulmonary fibrosis on recurrence after surgical treatment for stage I-III non-small cell lung cancer. PLoS One 15, e0235126 (2020).

43\. Frakulli, R. et al. Radiological differential diagnosis between fibrosis and recurrence after stereotactic body radiation therapy (SBRT) in early stage non-small cell lung cancer (NSCLC). Transl. Lung Cancer Res. 6, S1–S7 (2017).

44\. Rizzo, S. et al. CT radiogenomic characterization of EGFR, K-RAS, and ALK mutations in non-small cell lung cancer. Eur. Radiol. 26, 32–42 (2016).

45\. Zhao, Y. et al. Increased tumor intrinsic growth potential and decreased immune function orchestrate the progression of lung adenocarcinoma. Front. Immunol. 13, 921761 (2022).

46\. Lu, T. et al. Single-cell transcriptome atlas of lung adenocarcinoma featured with ground glass nodules. Cell Discov. 6, 69 (2020) doi:10.1038/s41421-020-00200-x

47\. Xing, X. et al. Decoding the multicellular ecosystem of lung adenocarcinoma manifested as pulmonary subsolid nodules by single-cell RNA sequencing. Sci. Adv. 7, eabd9738 (2021) doi:10.1126/sciadv.abd9738

48\. Qu, R. et al. Differences in tumor angiogenesis and related factors between lung adenocarcinomas manifesting as pure ground glass opacity and solid nodules. Discov. Oncol. 16, 180 (2025) doi:10.1007/s12672-025-01898-5

49\. Deng, Y. et al. Multicellular ecotypes shape progression of lung adenocarcinoma from ground-glass opacity toward advanced stages. Cell Rep. Med. 5, 101489 (2024) doi:10.1016/j.xcrm.2024.101489

50\. Kim, J. et al. Simultaneous immunomodulation and epithelial-to-mesenchymal transition drives lung adenocarcinoma progression. bioRxiv (2025) doi:10.1101/2025.02.19.637138

51\. Maeshima, A. M. et al. Modified scar grade: a prognostic indicator in small peripheral lung adenocarcinoma. Cancer 95, 2546–2554 (2002) doi:10.1002/cncr.11006

52\. Yamada, N., Kusumoto, M., Maeshima, A., Suzuki, K. & Matsuno, Y. Correlation of the solid part on high-resolution computed tomography with pathological scar in small lung adenocarcinoma. Jpn. J. Clin. Oncol. 37, 913–917 (2007) doi:10.1093/jjco/hym133

53\. Naito, M. et al. Microenvironmental changes in the progression from adenocarcinoma in situ to minimally invasive adenocarcinoma and invasive lepidic predominant adenocarcinoma of the lung. Lung Cancer 100, 53–62 (2016) doi:10.1016/j.lungcan.2016.07.024

51\. Hasegawa, M. et al. Growth rate of small lung cancers detected on mass CT screening. Br. J. Radiol. 73, 1252–1259 (2000).

52\. Hasegawa, M. et al. CT features of epidermal growth factor receptor-mutated adenocarcinoma of the lung: Comparison with nonmutated adenocarcinoma. J. Thorac. Oncol. 11, 819–826 (2016).

53\. Han, G., Spitzer, M. H., Bendall, S. C., Fantl, W. J. & Nolan, G. P. Metal-isotope-tagged monoclonal antibodies for high-dimensional mass cytometry. Nat. Protoc. 13, 2121–2148 (2018).

54\. Berg, S. et al. ilastik: interactive machine learning for (bio)image analysis. Nat. Methods 16, 1226–1232 (2019).

55\. Van Valen, D. A. et al. Deep Learning Automates the Quantitative Analysis of Individual Cells in Live-Cell Imaging Experiments. PLoS Comput. Biol. 12, e1005177 (2016).

56\. Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 19, 15 (2018).

57\. Virshup, I., Rybakov, S., Theis, F. J., Angerer, P. & Alexander Wolf, F. anndata: Annotated data. bioRxiv 2021.12.16.473007 (2021) doi:10.1101/2021.12.16.473007.

58\. Korsunsky, I. et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat. Methods 16, 1289–1296 (2019).

59\. Traag, V. A., Waltman, L. & van Eck, N. J. From Louvain to Leiden: guaranteeing well-connected communities. Sci. Rep. 9, 5233 (2019).

60\. Vallat, R. Pingouin: statistics in Python. J. Open Source Softw. 3, 1026 (2018).

**Acknowledgements**

The project has been funded by Johnson and Johnson. O.E. is supported by NIH grants UL1TR002384, R01CA194547, and Leukemia and Lymphoma Society SCOR 7012-16, SCOR 7021-20 and SCOR 180078-02 grants. This work was also supported in part by NIH grant UH3CA244697, and funds from The Neuberger Berman Foundation Lung Cancer Research Center. A.F.R. is supported by Angelini Ventures S.p.A. Rome, Italy.

**Author contributions**

Conceptualization: J.K., H.R., B.B., L.Y., A.S., S.B., B.E.H., V.M., T.E.M., A.F.R., O.E. Investigation: H.R., A.S. Formal analysis: J.K. Resources: A.S. Supervision: T.E.M., A.F.R., O.E. Writing – original draft: J.K., K.F. Writing – review & editing: B.B., L.Y., T.E.M., A.F.R., O.E., J.K., H.Y., B.B.P., N.K.A. All authors approved the final version for submission.

**Competing Interests**

O.E. is supported by Janssen, J&J, AstraZeneca, Volastra, and Eli Lilly research grants. He is a scientific advisor and equity holder in Freenome, Owkin, Volastra Therapeutics, and One Three Biotech and a paid scientific advisor to Champions Oncology and Pionyr Immunotherapeutics. The remaining authors declare no competing interests.
