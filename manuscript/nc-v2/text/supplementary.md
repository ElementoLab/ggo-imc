**Supplementary Methods**

**Radiological Phenotype Categorization**

To compare radiological phenotypes at different stages of the LUAD spectrum, we grouped our samples into three distinct stages as often done in the literature<sup>46,47</sup>. Pulmonary nodules were classified into three radiological phenotypes based on the proportion of solid components observed in thin-section CT scans: (1) PNS nodules exhibit no solid components, appearing entirely as GGOs on CT, corresponding to 0% solid content; (2) PS nodules combine ground-glass and solid components, with the solid portion comprising 1–50% of the nodule's volume; and (3) S nodules are predominantly solid, with the solid component exceeding 50% of total nodule volume. This classification aligns with established radiological criteria and has been shown to correlate with differing growth rates and malignancy risks among the subtypes.

**Imaging Mass Cytometry TMA Staining**

Tissue microarrays were constructed for IMC staining. TMA slides were generated with 4–6 ROIs per sample (two tumor and one adjacent-normal ROI per panel), each an approximately 1 mm² field of view. Tumor areas rich in stroma were selected to ensure profiling of the TME. Normal tissue was obtained from separate paraffin blocks taken away from the tumor mass. A manual tissue arrayer (Beecher Instruments, Sun Prairie, WI) was used to generate TMA blocks.

A total of 20 unstained TMA slides were shipped to SironaDx for IMC staining. Two panels with a total of 72 antibodies were stained for this study. Most antibodies used in both panels were custom conjugated using the MaxPar X8 multimetal labeling kit (Standard BioTools) according to the manufacturer's protocol<sup>48</sup>. All antibodies were tested on relevant control tissues such as tonsil, lymph node, invasive squamous cell carcinoma, and DLS lung tissues with TLS and immune cell infiltrates. Staining quality and specificity were verified by in-house pathologists at SironaDx. All TMA slides were stained following the standard protocol prescribed by Standard BioTools. Briefly, freshly cut 5 µm TMA slides were pre-warmed and baked at 65 °C for 2 hours. The slides were deparaffinized by dipping in CitriSolv solution 2× for 15 min each (RT), followed by rehydration in a series of 100%, 100%, 80%, and 75% ethanol, 5 min each at RT. After thorough washing in MilliQ water, the slides were dipped in basic AR solution at 96 °C for 30 min. The slides were then cooled to room temperature and washed with TBS and MilliQ water. The slides were blocked in ThermoFisher Scientific SuperBlock solution (Cat. No. 37515) for an hour while the antibody cocktail was prepped for staining. The slides were incubated with the antibody cocktail overnight at 4 °C and washed with 0.2% Triton X-100 in PBS (2×) followed by 2× TBS wash. Cell nuclei were stained with Intercalator-Iridium diluted in PBS for 30 min at RT. Slides were briefly washed with MilliQ purified water and air dried prior to ablation.

**Preprocessing IMC Data**

We used the IMC package (https://github.com/ElementoLab/imc, version 0.1.4) to preprocess the raw IMC data into a combined AnnData object containing the location and expression profiles of acquired cells. From original MCD files acquired on the Hyperion machine, ROIs were extracted as stacks of images in TIFF format along with associated metadata including channel and epitope information. To identify cellular and non-cellular regions from the images, we used a pretrained ilastik<sup>49</sup> model to predict nuclear, cytoplasm, and background probability. The probability mask was subsequently segmented using DeepCell<sup>50</sup> to capture and identify cellular and nuclear borders.

To quantify cellular expression, we used the cell masks to aggregate the mean intensity of pixels within a cell for each antibody channel through scikit-image. We combined the per-cell expression vector from all cells across all images into a single matrix through scanpy<sup>51</sup> in anndata<sup>52</sup> format to process the data comprehensively and consistently. We then performed log transformation, Z-score normalization truncated at ±3 standard deviations, followed by Harmony<sup>53</sup> (version 0.3.0) data integration to phase out sample-specific biases.

**Cell Type Identification**

To systematically and quantitatively identify the cell phenotypes captured in IMC with all markers combined across all images, we performed PCA, neighborhood calculation using 15 nearest neighbors, and Leiden clustering<sup>54</sup> at resolution 0.5 on the normalized and batch-corrected cell expression. These clusters were broadly annotated into epithelial, stromal, and immune cell groups based on their expression. We repeated the clustering procedure within each broad cell type for more granular subgroups.

Lymphocyte functional states (Fig. 2b,g,h) were defined using panel-specific, marker-aggregation strategies aligned with the available antibody composition. Cells previously annotated as CD4 T, CD8 T, Treg, or B cells were retained for analysis. For each lymphocyte, mean expression scores were computed across curated marker sets representing coordinated pro-inflammatory or immunoregulatory programs. These functional states were defined in an operational manner to capture relative enrichment of immune activation or suppression at the population level, rather than to assign discrete or mutually exclusive cell identities.

Pro-inflammatory lymphocytes were characterized by coordinated expression of markers associated with effector differentiation, activation, and cytotoxic potential, including CCR4, CCR7, GZMB, CD27, CD28, ICOS, Tbet, and 41BB. Immunoregulatory lymphocytes were characterized by expression of canonical regulatory and inhibitory markers, including FoxP3, CTLA4, PD1, LAG3, and TIM3. For each marker set, the mean expression per cell was calculated, and cells with detectable expression across the set were classified as positive for the corresponding functional program. These binary functional labels were used to enable robust estimation of spatial cell densities and comparative analyses across pathological conditions.

Macrophage polarization (Fig. 2m) was assessed using a pragmatic marker-based approach focused on CD163, a well-established marker associated with alternative activation in tissue macrophages. Macrophages expressing CD163 were classified as M2-like, while CD163-negative macrophages were classified as non-M2-like. This terminology reflects an operational distinction based on marker expression rather than a strict recapitulation of classical M1 and M2 polarization states. Polarization patterns were supported by joint CD68 and CD163 expression distributions and were quantified using area-normalized cell densities. Group-wise differences in macrophage polarization across pathological stages were evaluated using the Mann–Whitney U test, enabling comparative assessment of myeloid inflammatory programs during disease progression.

Epithelial cell states (Fig. 3e,g) were characterized using marker-based phenotypic annotations and expression patterns to capture epithelial identity and plasticity across conditions. Cells annotated as epithelial-like or tumor-like were grouped into marker-defined phenotypes based on dominant expression of PanCK, RAGE, or SFTPC. Both epithelial-like and tumor-like annotations were mapped to these phenotypes to enable unified analysis across nonmalignant and malignant epithelial compartments. Relative proportions of epithelial phenotypes were computed across pathological stage and radiologic classification by normalizing cell counts within each condition and were visualized using stacked bar plots to compare epithelial composition across disease states.

Epithelial plasticity (Fig. 3g) was further assessed by evaluating coordinated expression of epithelial and mesenchymal markers. Cells annotated as epithelial-like, proliferative epithelial-like, or mesenchymal-like were retained, and joint expression distributions of PanCK and vimentin were examined within each pathological and radiologic category. Kernel density estimation was used to visualize continuous variation along the epithelial–mesenchymal axis rather than imposing discrete state boundaries. This strategy enabled population-level assessment of epithelial plasticity associated with disease progression and imaging-defined phenotypes while avoiding rigid classification of intermediate EMP states.

**Identification and Comparison of TME**

To capture adjacent normal structures and the TME, we applied UTAG<sup>26</sup> across the full dataset with a min_dist of 20 micrometers and used K-means clustering to create 20 clusters for niche identification (Fig. 4a,c). Functional analysis across GGO conditions was performed using the scanpy rank_genes_groups function, where each condition was statistically compared using the Wilcoxon rank-sum test against all other conditions combined. All resulting comparisons were Benjamini–Hochberg corrected. Resulting differences in marker enrichment were visualized as dotplots (Fig. 4d,e).

**Statistical Comparison of Cellular and Microenvironment Composition**

To quantify the difference in cellular densities across GGOs, each ROI was aggregated by the number of cells normalized by area. We performed a pairwise two-sided Mann–Whitney U test between all conditions using pingouin<sup>55</sup> (version 0.3.12). These p-value significances were Benjamini–Hochberg corrected to adjust for the generated multiple hypotheses (Fig. 2c–d, g–h, j, l–m, 3a–b, 4c, Supplementary Fig. 4). The cellular composition of identified microenvironments explains the physiological role of each microenvironment (Supplementary Fig. 6).

**Principal Component Analysis on IMC Panels**

To look at general trends as well as tumor heterogeneity of our samples, we integrated our dataset as a single numerical matrix where each data point was the cellular density of an ROI. For each ROI, the two matrices representing each panel were concatenated column-wise. We standardized the impact of each density by z-score to capture a more diverse cell type portfolio. We performed PCA on the scaled data and plotted the first two principal components overlaid with the histopathology grading in Fig. 1e using seaborn scatterplot. Individual images with RGB colors were generated with the MCD viewer software from Standard BioTools.

**Quantification of Cellular Interactions**

To quantify cellular interactions for each GGO condition without cellular density biases, we calculated interaction frequencies normalized by the expected interaction for a given cellular density. The observed interaction frequency was calculated by counting the pairwise interactions between cell types in a spatial network where cells were defined as connected if within a 100 µm radius. The expected interaction frequency was calculated by randomly shuffling cell identities over 200 iterations. We added one to both the observed and expected interaction frequencies to avoid division by zero. Log-fold change for cell type interaction was then computed by taking differences between the two log-transformed values. Since each of these log-fold changes in interactions was calculated on a per-ROI level, we aggregated these for each GGO condition by taking the mean log-fold change for each condition. Differences in cellular interaction across conditions were measured by subtraction of the means.

**Hierarchical Clustering of Patients**

To stratify patients based on high-information-content IMC cellular characteristics, we combined the cell densities captured from both the tumor and immune panels at the patient level. First, we aggregated the total number of cells per cell phenotype and the total area covered by all tumor ROIs. Then, for each panel, we recalculated the overall density of cells for each cell type. To integrate the two panels, we concatenated the unique cell phenotypes and calculated the mean density for overlapping cell types. Finally, we performed hierarchical clustering through the hclust function provided by the ComplexHeatmap package (v2.18.0) to robustly generate four patient subgroups (Fig. 5a).

**Assessment of Risk for Patient Subgroups**

We performed scoring and conditional risk assessment to elucidate the meaning and consequences each patient subgroup was subject to (Fig. 5c,e). To score the biological processes associated with each patient subgroup, we used the score_genes function from scanpy applied to curated protein-marker sets derived from the IMC panels (rather than transcriptomic data), scoring each patient for hallmark EMP, fibrosis, and angiogenesis programs (Fig. 5c). For the assessment of patient risk, we calculated the observed frequency of histological subtypes for each radiology and patient subgroup. The subsequent conditional probability was calculated by normalizing the observed frequency for radiology and patient subgroups jointly.

**Spatial Transcriptomic Validation**

To corroborate epithelial plasticity findings, we analyzed 10x Visium spatial transcriptomics from a related LUAD cohort with partial sample overlap (Yoffe et al.). Spots were scored for AT1, AT2, proliferative, and EMP programs using curated marker gene sets with the scanpy score_genes function, and program scores were compared across normal alveolar, non-solid, and solid tumor regions (Supplementary Fig. 5).

# **Supplementary Figures**

<img src="manuscript/nc-v2/_media/04_ggo_supplementary_information/media/image8.png" style="width:5.6in;height:5.99138in" />

**Supplementary Fig. 1: Study design, patient demographics, and clinical annotation.**

**a**) Schematic of the study design broken down to blue box representing sample collection and orange box depicting computational analysis. Every patient in the study had their lung surgically resected. We scanned two adjacent stack semi-replicates tissue slides for two sets of representative tumor regions and one adjacent normal, collecting in total up to 6 tissue slides per patient. On the computational side, cells were segmented, phenotyped, and analyzed. **b**) Distribution of tumor size. The cohort came from early-stage LUAD patients, and thus were mostly less than 2cm in size. **c**) Patient gender and age distribution. 66% of patients were female. 90% of patients were of age greater than 59. **d**) Patient smoking history visualized through a pie chart. 77.3% of patients had a history of smoking. **e**) Patient race distribution. While majority of patients were white, the cohort also captures a considerable amount of Asian and African American population. **f**) Visualization of the four most common mutations detected by whole-exome sequencing (WES).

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
