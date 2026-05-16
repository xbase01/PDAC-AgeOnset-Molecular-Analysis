# TCGA-PAAD: Young-Onset vs Average-Onset Pancreatic Cancer Analysis

## Study Overview
Comparative epidemiological and molecular analysis of somatic mutations,
survival outcomes, and differential gene expression between young-onset
(YOPDAC, ≤55 years) and average-onset (AOPDAC, ≥70 years) pancreatic
ductal adenocarcinoma using TCGA-PAAD data.

## Authors
- Jude Aneke
- Johnson [Collaborator]

## Data Source
The Cancer Genome Atlas (TCGA) - PAAD Project
https://portal.gdc.cancer.gov/

## Analysis Pipeline

| Script | Description |
|--------|-------------|
| `01_TCGA_PAAD_clinical_prep.R` | Clinical data download and cohort stratification |
| `02_TCGA_PAAD_mutation_analysis.R` | Somatic mutation frequency analysis (Fisher's Exact Test) |
| `03_TCGA_PAAD_survival_analysis.R` | Kaplan-Meier and Cox Proportional Hazards survival analysis |
| `04_TCGA_PAAD_differential_expression.R` | DESeq2 differential expression and pathway enrichment |

## Key Findings
- No statistically significant difference in KRAS, TP53, SMAD4, CDKN2A
  mutation frequencies between YOPDAC and AOPDAC
- 171 significantly differentially expressed genes identified
- Pathway enrichment analysis reveals distinct molecular signatures
  between age groups

## Requirements
- R version 4.3.3
- Bioconductor 3.18
- Key packages: TCGAbiolinks, DESeq2, maftools, survival, clusterProfiler

## Reproducibility
All data can be re-downloaded from GDC portal by running scripts
in sequential order (01 → 02 → 03 → 04).
