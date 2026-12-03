# Supplemental Note 1: Methodological Boundary Audit of Central Spinal Cord Datasets

To keep the primary manuscript anchored to Shaoyao-Gancao extraction chemistry, skeletal muscle transcriptomics, and clinical safety while preserving analytical transparency, seven public central spinal cord datasets that did not involve Shaoyao-Gancao administration were audited separately as methodological boundary controls:

1. **PRJNA886048 (Bulk spinal cord RNA-seq):** Evaluated statistical-space separation across single-gene differential expression (0 genes at FDR < 0.05), undirected competitive gene-set testing (`CAMERA`), and directed footprint scoring (`decoupleR::ULM`).
2. **GSE205906 (Bulk spinal cord RNA-seq):** Verified TPM normalization and cross-aligner rank concordance between `HISAT2` and `STAR` pipelines (`Spearman rho = 0.954-0.965`).
3. **GSE16710 (Microarray spinal cord injury):** Evaluated dual estimator sensitivity comparing primary (`n = 26`) versus all-sample (`n = 27`) specifications.
4. **GSE277064 vs. GSE128623 (Post-stroke RiboTag vs. bulk spinal cord):** Quantified cell-type translation versus bulk-tissue boundary divergence.
5. **GSE190442 (`n = 7` human lumbar donors) and GSE222322 (`n = 4` patients, `20` Visium sections):** Performed donor-level steady-state lumbar target anchoring (applying the `Donor45 -> Patient_ID 15` metadata erratum).

Derived boundary summary tables and R/Python audit scripts are provided under `source_data/phase1c/` and `scripts/04_spinal_boundary_audit_supplement/`.
