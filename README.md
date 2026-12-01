# SOX2-Promoter-Methylation-Breast-Cancer
Computational analysis of SOX2 promoter DNA methylation, CpG signature selection, machine-learning classification and external validation in breast cancer.
# SOX2-Promoter-Methylation-Breast-Cancer
Code and computational analysis outputs for the study of SOX2 promoter-associated CpG methylation in breast cancer

# Integrated Methylation and Machine-Learning Analysis of SOX2-Associated CpG Sites in Breast Cancer

## Overview

This repository contains the computational R scripts, intermediate analysis objects, result tables, prediction files, and figures associated with the study of **SOX2 promoter-associated DNA methylation in breast cancer**.

The computational workflow integrates TCGA-BRCA DNA methylation and gene-expression data with external validation using the GEO dataset GSE69914. The analysis evaluates 22 selected CpG probes, derives four-CpG and five-CpG signatures from nested LASSO feature-selection results, compares machine-learning classifiers, and assesses model performance using patient-level internal validation and an independent external cohort.

The workflow includes TCGA data preprocessing, tumour-versus-normal CpG methylation analysis, SOX2 expression analysis, patient-level data partitioning, nested feature selection, LASSO modelling, multi-algorithm comparison, threshold calibration, locked-test evaluation, GSE69914 external validation, and cohort-level PCA quality control.

---

## Study Objectives

The main objectives of the computational study were:

1. To characterize the methylation profiles of 22 selected SOX2-associated CpG probes in TCGA-BRCA tumour and normal samples.
2. To compare SOX2 gene expression between TCGA-BRCA tumour and normal samples.
3. To establish patient-level training and locked test partitions for model development and evaluation.
4. To identify reproducibly selected CpG probes using patient-grouped nested feature selection and LASSO modelling.
5. To derive and evaluate corrected four-CpG and five-CpG methylation signatures.
6. To compare the performance of LASSO logistic regression, Random Forest, radial support vector machine, and gradient boosting models.
7. To calibrate a classification threshold using out-of-fold predictions from the TCGA training data.
8. To evaluate the selected model using an independent TCGA test partition.
9. To assess the generalizability of the frozen TCGA-trained model in the independent GSE69914 cohort.
10. To characterize the distribution of the selected CpG panel across TCGA and GSE69914 samples using PCA.

---

## Datasets

### TCGA-BRCA DNA methylation dataset

The TCGA-BRCA Illumina HumanMethylation450K data were used for the CpG methylation analyses and machine-learning model development.

The analysis uses 22 selected CpG probes associated with the SOX2 genomic region.

### TCGA-BRCA gene-expression dataset

TCGA-BRCA STAR FPKM-UQ gene-expression data were used to retrieve SOX2 expression.

The SOX2 gene was identified using the Ensembl gene identifier:

* **ENSG00000181449**

SOX2 expression was compared between tumour and normal samples following log2 transformation of FPKM-UQ values.

### GEO external validation dataset

* **GSE69914**

GSE69914 was used as an independent external cohort for evaluating the frozen TCGA-trained CpG classification models.

The methylation value scale and tumour/normal sample-status coding must be verified against the original GEO Series Matrix metadata before interpreting or reporting external-validation results.

---

## Analysis Workflow

The computational workflow comprised the following major steps:

```text
TCGA-BRCA methylation and expression data
                 │
                 ▼
          Data preprocessing
                 │
                 ▼
     TCGA tumour/normal annotation
                 │
        ┌────────┴─────────┐
        ▼                  ▼
  22-CpG methylation   SOX2 expression
      analysis             analysis
        │
        ▼
 Patient-level train/test partition
        │
        ▼
 Exploratory 22-CpG model benchmark
        │
        ▼
 Patient-grouped nested feature selection
        │
        ▼
       LASSO analysis
        │
        ▼
  Four-CpG and five-CpG signatures
        │
        ▼
 Multi-algorithm model comparison
        │
        ▼
  Final TCGA model development
        │
        ▼
 OOF-based threshold calibration
        │
        ├──────────────────────┐
        ▼                      ▼
 TCGA locked test         Frozen-model
 evaluation              GSE69914 validation
        │                      │
        └──────────┬───────────┘
                   ▼
       Performance metrics and figures
                   │
                   ▼
       Cohort comparison and PCA QC
```

---

## TCGA Data Preprocessing

TCGA-BRCA methylation and expression matrices are imported and processed using the corresponding sample barcodes.

The analysis identifies:

* Primary tumour samples using TCGA sample-type code **01**.
* Solid-tissue normal samples using TCGA sample-type code **11**.

For patient-level analyses, at most one tumour and one normal sample are retained per patient.

Methylation values are checked to ensure that they fall within the beta-value range of 0 to 1.

---

## Differential CpG Methylation Analysis

The methylation profiles of the 22 selected CpG probes are compared between TCGA-BRCA tumour and normal samples.

The analysis includes:

* sample counts for tumour and normal groups;
* mean beta values;
* median beta values;
* mean beta-value differences;
* Wilcoxon rank-sum testing;
* Benjamini-Hochberg false-discovery-rate adjustment.

The results are exported as a CpG-level differential methylation table.

A faceted boxplot is generated to visualize beta-value distributions across the 22 CpG probes.

---

## SOX2 Expression Analysis

SOX2 expression was extracted from the TCGA-BRCA STAR FPKM-UQ expression matrix using Ensembl identifier **ENSG00000181449**.

Expression values were transformed using:

```r
log2(FPKM-UQ + 1)
```

SOX2 expression was compared between tumour and normal samples using the Wilcoxon rank-sum test.

The analysis generates a summary table and a tumour-versus-normal expression plot.

Methylation-expression correlation analysis is not included in the current computational manuscript pipeline.

---

## Patient-Level Training and Test Partition

TCGA samples were partitioned at the patient level into:

* **Training cohort**
* **Locked test cohort**

The configured test fraction is 20%.

The random seed used for reproducibility is `20261124`.

Patient-level partitioning prevents samples from the same patient from being distributed across the training and locked test partitions.

The script checks for patient overlap and verifies that both tumour and normal classes are represented in the respective partitions.

---

## Exploratory 22-CpG Model Benchmark

An exploratory model comparison was performed using the full 22-CpG candidate set.

The algorithms evaluated were:

* LASSO logistic regression (`glmnet`)
* Random Forest (`ranger`)
* Radial support vector machine (`svmRadial`)
* Gradient boosting machine (`gbm`)

The models were evaluated using patient-grouped cross-validation within the TCGA training partition.

This exploratory benchmark is reported separately from the fixed four-CpG and five-CpG signature analyses.

---

## Nested Feature Selection and LASSO Analysis

Patient-grouped nested cross-validation was used for feature screening and LASSO modelling.

The outer folds were used to estimate out-of-fold predictions, while feature screening and model tuning were performed within the corresponding outer training data.

Paired tumour-normal CpG screening was performed using the Wilcoxon signed-rank test for matched patient samples.

The screening procedure applies the configured minimum number of matched pairs, FDR threshold, and absolute mean paired beta-difference criterion.

When fewer than two CpG probes pass the screening criteria, the script retains the two probes with the lowest available FDR values, as specified in the analysis code.

The nested analysis exports:

* outer-fold paired-screening results;
* fold-wise selected CpG probes;
* LASSO-selected features;
* feature-selection frequencies;
* nested out-of-fold predictions;
* fitted nested model objects.

---

## Four-CpG and Five-CpG Signatures

The corrected four-CpG panel comprises:

```text
cg00666105
cg05664581
cg15106134
cg02573703
```

The five-CpG panel comprises the same four core probes with the addition of:

```text
cg19258425
```

The script checks the expected nested-LASSO selection pattern before proceeding:

* The four core CpG probes are expected to be selected in all five outer folds.
* **cg19258425** is expected to be selected in three of the five outer folds.

The panel membership and observed selection frequencies are exported as result tables.

The four-CpG and five-CpG panels are subsequently evaluated using patient-grouped nested cross-validation.

---

## Multi-Algorithm Model Comparison

The four-CpG and five-CpG panels were compared using the following algorithms:

* **LASSO logistic regression**
* **Random Forest**
* **Radial support vector machine**
* **Gradient boosting machine**

The same panel definitions and patient-grouped evaluation strategy are used for the model comparisons.

Out-of-fold predictions are generated within the TCGA training partition. Final models are also fitted using the complete TCGA training partition and evaluated on the independent locked test partition.

The model-comparison outputs include ROC-AUC and classification performance metrics, together with prediction-level files and saved model objects.

---

## Classification Threshold Calibration

The primary classification threshold is selected using out-of-fold predictions from the five-CpG model in the TCGA training partition.

Candidate thresholds are evaluated from **0.30 to 0.95**, in increments of **0.01**.

The threshold-selection rule is:

* retain thresholds with out-of-fold sensitivity of at least **90%**;
* select the eligible threshold with the highest specificity;
* if specificity is tied, select the higher threshold.

If no candidate threshold satisfies the prespecified sensitivity requirement, the script stops and reports that threshold calibration has failed. It does not silently substitute 0.50.

The selected TCGA training-derived threshold is applied unchanged to the locked TCGA test partition and the GSE69914 external cohort.

The conventional **0.50 threshold** is retained as a secondary comparator.

---

## TCGA Locked Test Evaluation

The final five-CpG model is trained using the TCGA training partition and evaluated on the independent patient-level locked test partition.

The locked test data are not used for feature selection, model tuning, or threshold calibration.

The evaluation includes:

* ROC-AUC;
* accuracy;
* sensitivity;
* specificity;
* precision;
* F1-score;
* balanced accuracy;
* confusion matrix;
* sample-level predicted probabilities.

The calibrated threshold is used for the primary operating-point evaluation. The fixed 0.50 result is retained as a secondary comparison.

---

## GSE69914 External Validation

External validation is performed using the frozen TCGA-trained models and the selected CpG panels.

The external cohort is not used for:

* model fitting;
* feature selection;
* hyperparameter tuning;
* threshold optimization.

The selected TCGA training-derived threshold is applied unchanged to GSE69914.

The analysis generates:

* external-validation ROC curves;
* confusion matrices;
* accuracy;
* sensitivity;
* specificity;
* precision;
* F1-score;
* balanced accuracy;
* ROC-AUC and confidence interval;
* sample-level predicted probabilities.

The external-validation analysis depends on correct interpretation of the GSE69914 methylation value scale and sample-status annotations. These must be checked against the original GEO metadata before publication.

---

## Cohort Comparison and Principal Component Analysis

The selected five-CpG panel is used to compare methylation patterns between the TCGA training cohort and GSE69914.

The analysis calculates:

* mean beta values in TCGA tumour samples;
* mean beta values in TCGA normal samples;
* mean beta values in GSE69914 tumour samples;
* mean beta values in GSE69914 normal samples;
* tumour-normal beta differences in each cohort;
* differences between cohort-specific tumour-normal effects.

PCA is performed using the TCGA training cohort as the reference.

Missing values are imputed using medians estimated from TCGA training samples. The same imputation values and centring/scaling parameters are applied to GSE69914 before projecting the external samples into the TCGA PCA space.

PCA is used as a descriptive cohort quality-control analysis. No batch correction is performed.

---

## Model Evaluation Metrics

The classification models are evaluated using:

* **ROC-AUC**
* **Accuracy**
* **Sensitivity**
* **Specificity**
* **Precision**
* **F1-score**
* **Balanced accuracy**
* **True positives (TP)**
* **True negatives (TN)**
* **False positives (FP)**
* **False negatives (FN)**

ROC curves and confusion matrices are generated for the relevant training out-of-fold, locked test, and external-validation evaluations.

---

## Repository Structure

The repository is organized into the following main directories:

```text
SOX2-Promoter-Methylation-Breast-Cancer/
│
├── Data/
│   └── Input data instructions and supporting information
│
├── Scripts/
│   └── SOX2_CpG_Methylation_Corrected_Analysis.R
│
├── Results/
│   ├── Main_Manuscript/
│   │   ├── Tables/
│   │   └── Figures/
│   │
│   ├── Supplementary/
│   │   ├── Tables/
│   │   └── Figures/
│   │
│   ├── Quality_Control/
│   │   └── Figures/
│   │
│   ├── Models/
│   ├── Predictions/
│   └── Reports/
│
└── README.md
```

The R analysis script automatically creates the following output directory within the configured project folder:

```text
results/MANUSCRIPT_MASTER_ANALYSIS/
```

The generated output folders include:

* `00_scripts/`
* `01_main_manuscript/tables/`
* `01_main_manuscript/figures/`
* `02_supplementary/tables/`
* `02_supplementary/figures/`
* `03_quality_control/figures/`
* `04_models/`
* `05_predictions/`
* `06_logs/`
* `07_reports/`

The script also generates a machine-readable output inventory after a successful run.

---

## Software and R Packages

The computational analyses were performed using R and established CRAN packages.

The major packages used include:

* `data.table`
* `dplyr`
* `tidyr`
* `ggplot2`
* `tibble`
* `caret`
* `glmnet`
* `pROC`
* `ranger`
* `kernlab`
* `gbm`

The specific packages required for each analysis are loaded within the R script. Missing listed CRAN packages are checked and installed by the script when required.

---

## Reproducibility

The repository provides the computational R script and the analysis outputs generated from the TCGA-BRCA and GSE69914 datasets.

The workflow covers:

* TCGA methylation data preprocessing;
* SOX2 expression analysis;
* 22-CpG differential methylation analysis;
* patient-level data partitioning;
* exploratory 22-CpG model benchmarking;
* nested patient-grouped feature selection;
* LASSO-derived four-CpG and five-CpG panels;
* multi-algorithm model comparison;
* classification threshold calibration;
* TCGA locked test evaluation;
* GSE69914 external validation;
* cohort comparison and PCA quality control;
* export of manuscript tables, figures, model objects, and prediction files.

The random seed is specified in the R script to support reproducibility. The R session information is saved in the generated output directory.

The exact numerical results should be taken from the output files generated by a successful run of the current script.

---

## Results

The computational pipeline generates analysis outputs including:

* TCGA sample metadata;
* 22-CpG differential methylation statistics;
* SOX2 expression comparison;
* patient-level training/test allocation;
* exploratory model-comparison results;
* nested LASSO feature-selection results;
* four-CpG and five-CpG panel membership;
* fold-wise feature-selection frequencies;
* nested out-of-fold predictions;
* multi-algorithm model-performance tables;
* locked TCGA test metrics and predictions;
* training-derived threshold calibration results;
* GSE69914 external-validation metrics and predictions;
* TCGA/GSE69914 CpG-panel effect comparison;
* PCA missing-value imputation quality-control table;
* generated manuscript and supplementary figures;
* saved model objects and R session information.

The script also produces an output-file inventory to identify the files generated during the analysis.

---

## Experimental and Clinical Validation

The computational workflow described in this repository covers TCGA-BRCA and GSE69914 analyses.

Laboratory and clinical analyses, including DNA extraction, bisulphite conversion, methylation-specific PCR (MSP-PCR), immunohistochemistry (IHC), and clinicopathological association analyses, are separate from this computational R pipeline.

Those experimental results require their corresponding laboratory data, clinical datasets, and analysis files. They are not generated by the present script.

---

## Data Availability

The TCGA-BRCA data used in this study are available through The Cancer Genome Atlas (TCGA) data resources.

The external validation dataset **GSE69914** is available through the **NCBI Gene Expression Omnibus (GEO)**.

The repository provides the computational analysis code and does not require redistribution of the original public datasets. Users should obtain the source datasets from the respective repositories and follow applicable data-use requirements.

The exact data release/version and download details used for the final manuscript should be documented in the manuscript's Data Availability statement.

---


## Contact

**Bushra Khan**  
Department of Biosciences  
Jamia Millia Islamia  
New Delhi, India
