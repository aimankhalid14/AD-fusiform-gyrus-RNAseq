# Transcriptomic Analysis of Alzheimer's Disease in the Human Fusiform Gyrus

Differential gene expression and pathway analysis of bulk RNA-seq data from the human fusiform gyrus, comparing **5 Alzheimer's disease (AD)** samples with **5 age- and sex-matched controls**, plus an exploratory machine-learning classifier.

> Final year project: [Your names], School of Biochemistry and Biotechnology, University of the Punjab, 2026
> Supervisor: [Supervisor's name]

**Main finding:** a 92-gene AD signature in the fusiform gyrus, showing loss of neuropeptide and synaptic signalling genes (SST, VGF, CRH) and gain of extracellular matrix, vascular and complement-immune genes.

---

## Research questions

1. **RQ1.** Which genes are differentially expressed between Alzheimer's disease and control samples?
2. **RQ2.** Which biological processes and molecular pathways are significantly altered in Alzheimer's disease?
3. **RQ3.** Are the differentially expressed genes associated with neuronal function, inflammation, synaptic signaling, mitochondrial function, or other Alzheimer's-related processes?

## Hypotheses

- **H0:** There is no significant difference in gene expression between Alzheimer's disease and control samples.
- **H1:** Alzheimer's disease samples show significant differential expression of genes involved in biological processes and pathways associated with neurodegeneration.

| Level | Test |
|---|---|
| Whole transcriptome | PERMANOVA on VST expression |
| Each gene (RQ1) | DESeq2 Wald test, Benjamini–Hochberg FDR |
| GO terms / KEGG pathways (RQ2) | Hypergeometric test (clusterProfiler), BH FDR |
| AD-related processes (RQ3) | One-sided Fisher's exact test, BH FDR |
| Classifier | Permutation test (1,000 label permutations) |

## Dataset

Public data from NCBI BioProject [PRJNA516886](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA516886) (GEO [GSE125583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125583)): post-mortem human fusiform gyrus, single-end Illumina RNA-seq. Each AD sample is matched to one control of the same sex and age.

| Pair | Control (SRA run) | AD (SRA run) | Sex | Age |
|---|---|---|---|---|
| P01 | C01 (SRR8482628) | AD01 (SRR8482708) | Male | 76 |
| P02 | C02 (SRR8482631) | AD02 (SRR8482776) | Female | 78 |
| P03 | C03 (SRR8482632) | AD03 (SRR8482768) | Male | 80 |
| P04 | C04 (SRR8482670) | AD04 (SRR8482629) | Male | 89 |
| P05 | C05 (SRR8482637) | AD05 (SRR8482872) | Female | 83 |

Raw sequencing files are **not** stored in this repository (they are tens of gigabytes); Part 1 downloads them directly from NCBI.

## Workflow

```
PRJNA516886 (5 AD + 5 matched controls)
        │
        ▼
Part 1 · Google Colab
  prefetch → fasterq-dump → FastQC → Trimmomatic → FastQC
  → HISAT2 (GRCh38) → samtools → featureCounts (Ensembl 106)
  → count matrix + metadata
        │
        ▼
Part 2 · RStudio (DESeq2)
  filtering → VST → PCA / heatmaps / PERMANOVA
  → DESeq2 Wald test → apeglm shrinkage → MA & volcano plots
  → up / down-regulated genes → top-gene heatmap
  → GO & KEGG enrichment → AD-related process tests (RQ3)
        │
        ▼
Part 3 · Google Colab (scikit-learn)
  log-CPM → leave-one-pair-out cross-validation
  (logistic regression, random forest, linear SVM)
  → permutation test → top predictor genes
        │
        ▼
Alzheimer's-related biological interpretation
```

## Repository structure

```
├── README.md
├── LICENSE
├── .gitignore
├── notebooks/
│   ├── Part1_RNAseq_Preprocessing_Colab.ipynb   # SRA → count matrix (Google Colab)
│   └── Part3_ML_AD_Prediction_Colab.ipynb       # machine learning (Google Colab)
├── scripts/
│   └── Part2_DESeq2_AD_FusiformGyrus.R          # DESeq2, GO, KEGG, hypothesis tests (RStudio)
├── data/
│   ├── sample_metadata.csv                      # condition, sex, age, pair for each sample
│   ├── counts_matrix.csv                        # raw gene counts (output of Part 1)
│   └── qc_summary.csv                           # read, trimming and alignment statistics
├── results/
│   ├── tables/                                  # DEG lists, GO/KEGG tables, RQ3 and PCA tests, sessionInfo.txt
│   └── figures/                                 # workflow, QC, PCA, volcano, heatmap, GO/KEGG, ROC
└── docs/
    ├── Beginners_Guide_Every_Line_Explained.pdf # line-by-line explanation of all code
    └── Final_Report.pdf                         # final report (optional)
```

## How to reproduce the analysis

### Part 1 — Preprocessing (Google Colab)
1. Open `notebooks/Part1_RNAseq_Preprocessing_Colab.ipynb` in [Google Colab](https://colab.research.google.com) (*File → Upload notebook*).
2. Run the cells from top to bottom with **Shift + Enter**. Results are saved to Google Drive in `MyDrive/AD_RNAseq_10samples`.
3. Processing takes about 1–1.5 hours per sample. If Colab disconnects, re-run Setup Cells 1–8 and continue with the next unfinished sample (Cell 9 lists finished samples).
4. Output: `counts_matrix.csv`, `sample_metadata.csv`, `qc_summary.csv`, Figures 1–3.

### Part 2 — Differential expression (RStudio)
1. Create an RStudio project and copy `scripts/Part2_DESeq2_AD_FusiformGyrus.R` into it.
2. Make a folder called `input` inside the project and put the three CSV files from Part 1 in it.
3. Run Section 0 once to install the packages, then run the script section by section (**Ctrl + Enter**).
4. Output: folder `RNAseq_results/` with DEG lists, GO/KEGG tables, hypothesis tests and Figures 4–10.

### Part 3 — Machine learning (Google Colab)
1. Upload `RNAseq_results/human_deseq2_annotated_all_results.csv` from Part 2 to the Google Drive folder `AD_RNAseq_10samples`.
2. Open `notebooks/Part3_ML_AD_Prediction_Colab.ipynb` in Colab and run all cells.
3. Output: Table 3, Figure 11, permutation test and top predictor genes.

Every line of code is explained for beginners in [`docs/Beginners_Guide_Every_Line_Explained.pdf`](docs/Beginners_Guide_Every_Line_Explained.pdf).

## Software

| Step | Tools |
|---|---|
| Download | SRA Toolkit (prefetch, fasterq-dump) |
| Quality control | FastQC, MultiQC |
| Trimming | Trimmomatic 0.39 |
| Alignment | HISAT2 (GRCh38 index), samtools |
| Counting | featureCounts (Subread), Ensembl GRCh38 release 106 |
| Statistics | R: DESeq2, apeglm, vegan, ComplexHeatmap, EnhancedVolcano, pheatmap, tidyverse |
| Enrichment | clusterProfiler, enrichplot, org.Hs.eg.db (GO, KEGG) |
| Machine learning | Python: pandas, scikit-learn, SciPy, matplotlib |

Exact R package versions are in `results/tables/sessionInfo.txt`.

## Key results

**Data quality.** 365.6 M reads in total (28.7–48.3 M per sample); mean Phred > 30 along the whole read; 95.0% aligned to GRCh38 (92.3–96.8%); 61.5% assigned to genes. The library was reverse-stranded. Read depth and alignment rate did not differ between AD and controls.

**Global structure.** PC1 explained 53.4% of variance. AD01, AD02 and AD05 separated from controls, while AD03 and AD04 clustered near them (AD heterogeneity). Diagnosis explained 19% of transcriptome-wide variance (PERMANOVA p = 0.066, not significant), so AD changes are gene-specific rather than a global shift.

**RQ1: differential expression.** 20,231 genes passed filtering; **92 DEGs** (FDR < 0.05, |log₂FC| > 1): **40 up** and **52 down** in AD.

| Direction | Key genes | Theme |
|---|---|---|
| Down in AD | SST, VGF, CRH, ADCYAP1, CARTPT, GAP43, NEFL | Neuropeptide and synaptic signalling |
| Up in AD | COL3A1, LAMA5, PRELP, ANGPT2, C5AR1, C7, PLIN4, SEMA3F | Extracellular matrix, vascular remodelling, complement immunity |

Two unannotated up-regulated DEGs were characterised with Ensembl and BLASTn:
- **ENSG00000228408**: a lncRNA on chromosome 6, well expressed and higher in AD in all five pairs.
- **ENSG00000278212**: a MAIP pseudogene on chromosome Y with low counts; reads in female samples suggest multi-mapping from related MAIP copies.

**RQ2: pathways.** GO Biological Process: 14 significant terms for up-regulated genes (elastic fibre and collagen assembly, cell adhesion, wound healing, angiogenesis) and 30 for down-regulated genes (hormone/peptide secretion, cAMP/PKA signalling). KEGG: down-regulated genes enriched in **neuroactive ligand–receptor interaction** (FDR = 7.6 × 10⁻⁴).

**RQ3: AD processes.** Of 8 predefined AD-related processes, only **synaptic signalling (down)** was significant (FDR = 9.6 × 10⁻⁵).

**Machine learning (exploratory).** With leave-one-pair-out cross-validation, logistic regression and random forest reached **80% accuracy** (AUC 0.84; specificity 1.00, sensitivity 0.60); linear SVM reached 70% (AUC 0.88). Misclassified: AD01 and AD04. Permutation test: p = 0.063 (shuffled-label mean accuracy 0.44), so this is a promising trend, not significant. 11 of the classifier's top 100 genes were DESeq2 DEGs (0.5 expected by chance; hypergeometric p = 2.6 × 10⁻¹²).

**In short:** the AD fusiform gyrus shows a loss of neuropeptide and synaptic signalling alongside gains in extracellular matrix, vascular and complement-immune genes.

| PCA | Volcano plot |
|---|---|
| ![PCA](results/figures/PCA.png) | ![Volcano](results/figures/volcano_plot.png) |

| Top DEG heatmap | ROC curves |
|---|---|
| ![Heatmap](results/figures/DEG_heatmap.png) | ![ROC](results/figures/ROC_curve.png) |

## Limitations

- **Small sample size:** with 5 pairs, statistical power is limited. This explains the non-significant PERMANOVA and permutation tests, and why the machine-learning results are a proof of concept.
- **Bulk tissue:** changes in cell composition (neuron loss, glial increase) cannot be separated from changes in gene regulation.
- **Missing metadata:** Braak stage, post-mortem interval, RNA integrity and APOE genotype were not available or not modelled.
- **No independent validation:** findings have not been tested in another cohort or by RT-qPCR.

## Future work

Single-nucleus RNA-seq to identify which cell types drive these changes; validation in a larger, independent cohort; RT-qPCR of candidate genes (SST, VGF, PLIN4, the chromosome 6 lncRNA).

## Acknowledgements

- Data: Srinivasan K, et al. *Alzheimer's patient microglia exhibit enhanced aging and unique transcriptional activation.* Cell Reports 2020;31:107843 (GSE125583).
- Part 1 follows the BIOINFOQUANT RNA-seq course notebook; Part 2 is adapted from the annotated teaching script *complete_bulk_rnaseq_airway_annotated_by-HMH.R* by Hafiz Muhammad Hammad (BIOINFOQUANT).

## License

Code is released under the [MIT License](LICENSE). The RNA-seq data belong to their original authors and are available from NCBI under their terms.
