# FRDA transcriptomic analysis

This repository contains R and Quarto workflows for exploring transcriptomic changes associated with Friedreich ataxia (FRDA). The analyses cover protein-coding RNA, non-coding RNA, clinical severity, co-expression, pathway activity, and exploratory expression-based classification.

> **Data availability:** This repository contains analysis code and project configuration, not the patient-level expression data, clinical metadata, or intermediate analysis objects. The workflows require study files that are stored separately and are not downloadable from this repository.

## Analysis overview

The project has three related parts:

1. **Integrated mRNA analysis** in [`scripts/frda_analysis.qmd`](scripts/frda_analysis.qmd). This is the broad, notebook-style analysis, covering sample and metadata preparation, quality control, differential expression, pathway analyses, weighted gene co-expression network analysis (WGCNA), expression signatures, and clinical severity.
2. **Modular coding-RNA workflow** in [`scripts/coding_rna_analysis/`](scripts/coding_rna_analysis/README.md). Numbered R scripts break selected preprocessing, differential expression, enrichment, WGCNA, classification, and severity analyses into stages.
3. **Non-coding RNA workflow** in [`scripts/non_coding_rna_analysis/`](scripts/non_coding_rna_analysis/README.md). Numbered scripts prepare ncRNA counts and annotations, test differential expression, examine clinical associations and co-expression, and prioritize candidate regulatory relationships.

The Quarto document is the most complete record of the analysis narrative. The modular scripts are a developing, script-based workflow; check their input paths and setup files before running them.

## Main questions and methods

### Sample processing and quality control

The workflows combine Salmon-derived expression objects with sample metadata and clinical severity measurements. They harmonize sample identifiers, remove specified samples or technical subsets, filter low-expression or unannotated features, and evaluate sequencing batch and condition structure with principal component analysis (PCA).

The source analysis distinguishes mRNA libraries in batches 1–7 from total-RNA libraries in batches 8–9. Batch 8/9 analyses also use sequencing QC metrics; inspect the relevant code and QC workbook for the exact inclusion criteria used in a particular run.

### Differential expression and pathways

The integrated coding-RNA analysis compares FRDA patients with controls and includes analyses focused on batches 8–9, hypertrophic cardiomyopathy (HCM), and patient severity groups. Where specified, the DESeq2 design includes batch, sex, age, and condition (for example, `~ Batch + Sex + Age_scaled + Condition`). Differential expression is estimated from count data. Variance-stabilized expression with batch adjustment is used for visualization and selected downstream analyses; batch-adjusted values should not be treated as input counts for DESeq2.

Downstream functional analyses include Gene Ontology over-representation, ranked gene-set enrichment (GSEA), and gene-set variation analysis (GSVA). WGCNA is used to identify co-expression modules and relate module eigengenes to clinical or disease traits.

### Clinical severity and expression signatures

Clinical analyses use available measures such as mFARS, mFARS-Upper-Limb Subscore, FSA, and GAA repeat measurements. The code explores expression–severity relationships, patient stratification, and expression-based case/control classification with ROC/AUC summaries.

These classification and stratification analyses are exploratory. They do not constitute a clinically validated diagnostic or prognostic model; performance should be interpreted in light of cohort size, feature-selection strategy, and the validation design.

### Non-coding RNA

The ncRNA workflow maps feature identifiers to RNAcentral annotations, harmonizes samples with the mRNA dataset, filters counts, and tests patient–control differences. Separate WGCNA analyses examine case/control and patient-only clinical traits. Correlation, miRNA target prediction, enrichment, and network visualization prioritize candidate relationships; these analyses are hypothesis-generating and do not establish regulatory causality.

## Repository map

| Path | Contents |
| --- | --- |
| [`scripts/frda_analysis.qmd`](scripts/frda_analysis.qmd) | Integrated, notebook-style FRDA RNA-seq analysis. |
| [`scripts/README.md`](scripts/README.md) | Guide to the Quarto document and the overall scripts layout. |
| [`scripts/coding_rna_analysis/`](scripts/coding_rna_analysis/README.md) | Coding-RNA analysis scripts and stage-by-stage guide. |
| [`scripts/non_coding_rna_analysis/`](scripts/non_coding_rna_analysis/README.md) | Non-coding RNA scripts and stage-by-stage guide. |
| [`renv.lock`](renv.lock) | R environment lockfile currently recording the `renv` package. |
| [`.Rprofile`](.Rprofile) | Activates the project-local `renv` setup when R starts in the project. |

## Running the analyses

1. Clone the repository and open [`frda_project.Rproj`](frda_project.Rproj) in RStudio.
2. Obtain the required study inputs from the authorized project storage. Do not place identifiable patient data in this public repository.
3. Review the input paths, sample exclusions, metadata columns, and design formulas in the workflow you intend to run.
4. Restore or install the required R packages, then execute the relevant Quarto document or R scripts in their documented order.
5. Keep generated files and patient-level data in approved local or institutional storage.

Several scripts use project-relative inputs such as `metadata/`, `QC/`, `salmon/`, `ncrna_analysis/`, `res/`, and `wgcna/`. These directories are not present in this repository. Paths and expected intermediate objects are described in the workflow READMEs and in the scripts themselves.

## Reproducibility notes and current limitations

- **R version:** `renv.lock` records R 4.6.2 and `renv` 1.3.1, but it does not currently lock the analysis packages used by the scripts. A successful `renv::restore()` alone therefore does not guarantee that all analysis dependencies are installed.
- **Script setup paths:** several coding-RNA scripts source `analysis_scripts/00_init.R` and `analysis_scripts/utils.R`; those files are not present in the current repository tree. The data-preprocessing script also refers to `analysis_scripts/coding_rna_analysis/helper_scripts.R`, while the committed shared helper file is `scripts/coding_rna_analysis/00_helper_scripts.R`. Resolve these paths or provide the corresponding setup files before running the modular pipeline.
- **External resources:** some steps query or depend on external annotation and pathway resources. Versions and database updates can affect results.
- **Notebook history:** the Quarto file contains exploratory code and references to local input/output paths. Read and adapt the relevant sections rather than assuming the document can render from a fresh clone.
- **Versioned inputs:** for a reproducible rerun, record the source data version, QC decisions, package versions, and any locally supplied files alongside the analysis output in approved storage.

## Scope and interpretation

This is a research analysis workflow. Differential expression, enrichment, co-expression, correlation, and prediction results are dependent on the cohort and analytical choices. Associations and computational target predictions should be followed up with independent data or experiments before being interpreted as mechanisms.
