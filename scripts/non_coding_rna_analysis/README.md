# Non-coding RNA analysis in Friedreich ataxia

This folder contains a staged workflow for analyzing ncRNA expression and prioritizing possible relationships with coding genes. The analyses use the same cohort context as the coding-RNA workflow, but require a separate ncRNA count table and identifier mapping. The broader project overview is in [`../../README.md`](../../README.md).

## Workflow and hand-offs

| Stage | Script | Inputs and outputs |
| --- | --- | --- |
| Prepare features | [`01_data_preparation.R`](01_data_preparation.R) | Reads the mRNA DESeq2 object, ncRNA counts, and RNAcentral mapping; harmonizes sample/feature identifiers; filters expression; saves `feature_ncrna.rds`, `counts_ncrna.rds`, and `meta_ncrna.rds`. |
| Differential expression | [`02_differential_expression.R`](02_differential_expression.R) | Compares patients with controls using DESeq2; saves the filtered ncRNA DESeq2 object, result table, and volcano plot. |
| Clinical models | [`03_linear_modeling.R`](03_linear_modeling.R) | Restricts to patients, selects variable ncRNAs, and models expression against clinical severity traits. |
| Case/control network | [`04a_wgcna_analysis.R`](04a_wgcna_analysis.R) | Builds a WGCNA network from ncRNA expression and correlates modules with disease/clinical traits. |
| Patient-only network | [`04b_wgcna_analysis.R`](04b_wgcna_analysis.R) | Builds a separate patient-only WGCNA network for available clinical traits. |
| Cross-biotype correlation | [`05_mrna_lncrna_correlation.R`](05_mrna_lncrna_correlation.R) | Correlates significant ncRNAs with filtered mRNAs; exports candidate ncRNA–mRNA pairs and an RDS results object. |
| miRNA targets | [`06_mirna_target_prediction.R`](06_mirna_target_prediction.R) | Intersects negatively correlated miRNA–mRNA pairs with predictions queried through multiMiR. |
| Candidate enrichment | [`07_functional_enrichment.R`](07_functional_enrichment.R) | Tests GO and KEGG enrichment for predicted miRNA targets and selected lncRNA-associated genes. |
| Network export | [`08_network_visualization.R`](08_network_visualization.R) | Draws a selected ncRNA–mRNA network and exports node/edge tables. |
| Module enrichment | [`09_wgcna_functional_enrichment.R`](09_wgcna_functional_enrichment.R) | Uses mRNA expression correlated with ncRNA module eigengenes to conduct module-level GO enrichment. |

Run the numbered stages in order where inputs depend on earlier outputs. The WGCNA analyses (04a and 04b) are separate designs, and their module assignments and trait tables should not be interchanged.

## Analysis logic

### Feature preparation and differential expression

Feature IDs are mapped with the supplied RNAcentral cross-reference, harmonized with the mRNA object, and restricted to shared samples. The preparation script applies edgeR's `filterByExpr` by condition before saving the analysis inputs. The DESeq2 stage tests the Patient-versus-Control contrast and writes the results for later filtering and visualization.

### Clinical associations and co-expression

The patient-only linear-modeling and WGCNA stages relate ncRNA expression or modules to the clinical traits configured in their code, including scaled mFARS, mFARS Upper-Limb Subscore, and FSA. Sample and feature filters are implemented separately in each script; review the exact settings before comparing network results.

### Candidate regulatory relationships

The correlation stage uses Spearman associations between transformed expression matrices. It filters significant pairs using FDR and effect-size thresholds, then the miRNA stage retains anti-correlated pairs that also appear in multiMiR predictions. Enrichment and network scripts summarize these prioritized genes and relationships.

These are computational prioritization steps: correlation and target database support do not demonstrate direct binding, regulatory direction, or causal effects. Treat outputs as hypotheses for validation.

## Inputs, outputs, and execution

The scripts assume execution from the project root and use paths such as `ncrna_analysis/`. Required data and intermediate objects are not committed to this repository. Inputs include:

- An mRNA DESeq2 object (for example, `dds_frda_all_ensg_removed.rds`).
- A ncRNA count table and RNAcentral mapping RDS.
- Metadata embedded in or derived from the mRNA object.
- Results from earlier stages, including DESeq2 and WGCNA outputs.

The scripts write RDS objects, CSV tables, and PNG figures under `ncrna_analysis/`. Create the directory and provide the required inputs before starting. Some steps use external resources (for example, multiMiR, GO/KEGG annotation databases); database and package versions can affect results.

The repository's `renv.lock` does not currently specify all packages used here. Dependencies include DESeq2, edgeR, WGCNA, multiMiR, clusterProfiler, org.Hs.eg.db, ggplot2, and tidyverse packages, among others.

## Notes for interpreting results

The `05_mrna_lncrna_correlation.R` script calculates Student-approximation p-values from a correlation matrix and applies BH correction across the pairwise results. With many tested pairs, check the multiple-testing strategy and consider an appropriate correlation inference method. The `06_mirna_target_prediction.R` output is limited by target-database coverage and identifier matching. Module enrichment depends on module selection and gene identifier conventions. These choices should be documented for any report or publication.

[Repository overview](../../README.md) · [Scripts overview](../README.md)
