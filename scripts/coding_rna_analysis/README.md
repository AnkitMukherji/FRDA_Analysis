# Coding-RNA analysis in Friedreich ataxia

This folder contains modular R scripts for the protein-coding RNA analysis. The overall workflow combines samples from mRNA libraries (batches 1–7) and total-RNA libraries (batches 8–9), with cohort assembly and QC decisions defined in the analysis code. The corresponding notebook-style analysis is [`../frda_analysis.qmd`](../frda_analysis.qmd).

## Workflow at a glance

| Stage | Script | Main purpose and outputs |
| --- | --- | --- |
| Shared helpers | [`00_helper_scripts.R`](00_helper_scripts.R) | Metadata normalization/scaling, design-rank checks, PCA and volcano-plot helpers, DESeq2 wrapper, and GSEA/GSVA utilities. |
| Prepare cohort | [`01_data_preprocessing.R`](01_data_preprocessing.R) | Combines Salmon-derived RDS objects with sample and severity metadata; applies sample exclusions and expression/QC filters; saves cleaned count and metadata objects. |
| Batch evaluation | [`02_batch_correction_pca.R`](02_batch_correction_pca.R) | Builds a DESeq2 object, variance-stabilizes counts, visualizes PCA before/after batch adjustment, and saves the adjusted expression object. |
| Differential expression | [`03_dge_all_batches.R`](03_dge_all_batches.R) | Fits patient/control and patient-only HCM comparisons, plus an FXN expression summary. |
| Pathways | [`04_pathway_enrichment.R`](04_pathway_enrichment.R) | Runs GO over-representation, GSEA, and GSVA on the prepared analysis object. |
| Co-expression | [`05_wgcna.R`](05_wgcna.R) | Filters variable genes, selects a soft-thresholding power, builds WGCNA modules, relates modules to traits, and exports gene/module summaries. |
| Classification | [`06_predictive_modeling.R`](06_predictive_modeling.R) | Explores gene-level ROC and cross-validated centroid scoring and saves a candidate expression classifier. |
| Patient groups | [`07_patient_stratification.R`](07_patient_stratification.R) | Builds an exploratory composite severity index among patients with sufficient clinical measurements and saves stratified metadata. |
| Severity trends | [`08_severity_trends.R`](08_severity_trends.R) | Models expression trends against selected clinical traits and saves regression summaries/plots. |
| Figure assembly | [`paper_plots.R`](paper_plots.R) | Produces selected paper-oriented plots from previously generated results and expression objects. |

Run stages in numerical order where their inputs depend on earlier outputs. `paper_plots.R` is a separate downstream plotting script, not a numbered pipeline stage.

## Cohort assembly and QC

The preprocessing code combines Salmon-derived expression objects with metadata and severity scoring. It removes specified samples, including topped-up Batch 3 samples and designated Batch 8 samples, then combines the retained data. It filters low-expression/unannotated features and applies additional sequencing-QC criteria to batches 8–9. Consult the script and the supplied QC workbook for the exact sample IDs and thresholds used in a specific analysis version.

Batch is evaluated using PCA on variance-stabilized expression. The modular batch-correction script uses `limma::removeBatchEffect` while preserving a design matrix containing condition, sex, and scaled age. This adjusted matrix is for visualization and selected exploratory downstream analyses. Differential expression should be fit from raw counts with DESeq2, with relevant technical/clinical covariates in the design; do not feed batch-adjusted expression values to DESeq2 as counts.

## Dependencies and setup

The project uses R and a root `renv` activation file. The current `renv.lock` records the R and `renv` versions but not the full set of analysis packages. Scripts load packages such as DESeq2, limma, sva, WGCNA, clusterProfiler, GSVA, msigdbr, ggplot2, and supporting tidyverse packages; exact requirements vary by stage.

**The modular scripts currently reference setup files that are absent from this repository.** In particular, several scripts source `analysis_scripts/00_init.R` and `analysis_scripts/utils.R`, while the preprocessing script refers to `analysis_scripts/coding_rna_analysis/helper_scripts.R`. The committed helper file is `00_helper_scripts.R`. Before running the pipeline, reconcile these source paths and supply the configuration objects (including input/output directory definitions) expected by the scripts.

## Inputs and outputs

The code expects files that are not committed here, including:

- Salmon-derived RDS files under a local `salmon/` directory.
- Sample metadata and severity workbooks under `metadata/`.
- Batch 8–9 QC information under `QC/`.
- Intermediate RDS objects used by later stages, including cleaned counts/metadata, corrected expression, and differential-expression summaries.

Outputs are written to configured result, plot, WGCNA, pathway, and classification folders. Exact file names and object structures are defined in each script. Run from the project root unless you have deliberately updated the relative paths.

## Interpretation

Pathway enrichment, WGCNA modules, severity associations, and the classifier are exploratory research outputs. In particular, the classification script's feature-selection and cross-validation procedure should be reviewed for information leakage and validated on an independent cohort before reporting performance as generalizable. These analyses are not clinical diagnostic or prognostic tools.

[Repository overview](../../README.md) · [Scripts overview](../README.md)
