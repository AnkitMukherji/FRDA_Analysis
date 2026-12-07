# Scripts and analysis entry points

This folder contains the integrated Quarto analysis and two script-based workflows. The scripts expect study data and intermediate objects that are stored outside this repository.

## Entry points

| Entry point | Use |
| --- | --- |
| [`frda_analysis.qmd`](frda_analysis.qmd) | Full notebook-style analysis narrative, including coding-RNA and clinical analyses. Use this to follow the analysis history and reproduce selected results after supplying the original inputs. |
| [`coding_rna_analysis/`](coding_rna_analysis/README.md) | Modular coding-RNA workflow for preprocessing, batch evaluation, differential expression, pathways, WGCNA, classification, and severity trends. |
| [`non_coding_rna_analysis/`](non_coding_rna_analysis/README.md) | Modular ncRNA workflow for feature mapping, differential expression, clinical associations, WGCNA, and candidate interaction analyses. |

## Integrated Quarto analysis

The document [`frda_analysis.qmd`](frda_analysis.qmd) is organized as a sequence of analysis sections. In broad order, it:

1. Loads R packages, Salmon-derived expression objects, sample metadata, and severity scores.
2. Harmonizes feature and sample identifiers, removes defined sample subsets, and applies expression and sequencing-QC filters.
3. Evaluates sample structure and technical effects with PCA and sample-level comparisons.
4. Tests patient/control differences with DESeq2, including analyses by library/batch group and HCM status.
5. Performs GO enrichment, GSEA, GSVA, and WGCNA.
6. Explores clinical severity with patient stratification, gene-level models, correlations, and module-trait associations.
7. Evaluates expression-based signatures with ROC/AUC and related classification summaries.

The Quarto file is a research notebook rather than a turnkey workflow: it contains exploratory and commented code, assumes objects and folders created in earlier sections, and uses project-local input/output paths. Run from the project root, follow chunk order, and check each section's inputs before execution.

## Shared setup and dependencies

The project uses R and activates `renv` through the root `.Rprofile`. The current `renv.lock` does not capture the complete analysis dependency set. Packages are loaded in the relevant scripts; install and record the versions required for the workflow you run.

Several coding-RNA scripts source `analysis_scripts/00_init.R` and `analysis_scripts/utils.R`, and the preprocessing script sources `analysis_scripts/coding_rna_analysis/helper_scripts.R`. These files are not present in the current repository tree. The committed helper file is `coding_rna_analysis/00_helper_scripts.R`; review and reconcile source paths and configuration definitions before running the modular coding workflow.

## Data and output conventions

Inputs are external and may include:

- Salmon expression RDS files and sample metadata/severity workbooks for the coding-RNA analysis.
- A count table for ncRNAs, an RNAcentral identifier mapping, and the mRNA DESeq2 object for the ncRNA analysis.
- Batch-specific sequencing QC workbooks and previously generated intermediate objects.

Scripts write intermediate RDS objects, result tables, and plots to workflow-specific folders such as `res/`, `wgcna/`, `pathway_enrichment/`, `ncrna_analysis/`, and `patient_stratification_prediction/`. These folders may need to be created locally, and output names are defined in the scripts.

Patient-level data and generated files should remain in approved local or institutional storage. Do not commit identifiable or restricted study data to the public repository.
