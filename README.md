# Shaoyao-Gancao Extraction Chemistry, Paired Skeletal Muscle Transcription, and Translational Safety Boundaries

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24788498.svg)](https://doi.org/10.5281/zenodo.24788498)
[![Release](https://img.shields.io/badge/release-v1.0.5-blue)](https://github.com/fangaojun89-commits/shaoyao-gancao-reproducibility/releases/tag/v1.0.5)


Reproducible R and Python analysis code, derived verification tables, publication figures, and reporting checklists accompanying the manuscript:

> **Extraction protocol non-additivity, paired skeletal muscle transcription, and translational safety boundaries of Shaoyao–Gancao**  
> Gaojun Fan, Yan Ma, and Xiaoyun Wang*  
> *Wuhan No.1 Hospital, Wuhan 430300, China* (`*Correspondence: 527068584@qq.com`)

## Repository Structure

```text
.
├── README.md
├── LICENSE                                  # MIT License
├── CITATION.cff                             # Standard citation metadata (with author ORCIDs)
├── requirements.txt                         # Python package requirements (verified on Python 3.13.5)
├── environment_R.txt                        # R / Bioconductor package list (verified on R 4.6.1)
├── scripts/
│   ├── 01_chemistry_and_cells/              # Triplicate HPLC log(Gly/Pae) non-additivity, 429-library plate audit, 4D-5D chemical-load regressions
│   ├── 02_mouse_and_human_muscle/           # Dual-model GSE227495 interaction (paired voom & mouse-diff limma-trend) + unified 19-gene ECM score (GSE227495, GSE31243, GSE21497)
│   ├── 03_translational_safety_and_genetics/# Segregated CDC NHANES (2011-March 2020), OpenFDA FAERS, Sadakane 2015 PK, and cis-QTL / coloc / SuSiE analyses
│   ├── 04_spinal_boundary_audit_supplement/ # Archival exploratory boundary audit across 7 public spinal cord datasets (repository-only)
│   └── 05_figures_and_tables/               # Publication Figures 1-5, Figure S1, and Tables 1-2 generator
├── source_data/
│   ├── verification_data/                   # Primary verified quantitative tables & JSON summaries backing Figures 1-5 & S1
│   ├── phase1a/                             # HPLC 63-test contrasts, plate audit, and chemical-load regression summaries
│   ├── phase1b/                             # GSE227495 gene-set families, GSE31243 RMA/GCRMA outputs, McKenzie 2008 mapping
│   ├── phase1c/                             # Archival exploratory spinal cord boundary audit outputs (repository-only)
│   └── phase2_probes/                       # NHANES PSU-clustered regressions, OpenFDA FAERS tables, cis-QTL/coloc outputs, GSE21497 outputs
├── figures_and_tables/                      # Vector PDFs (Figures 1-5 & S1) and Tables 1-2 (TSV/Markdown)
└── supplement/
    ├── Supplemental_Note_1.md               # Archival central spinal cord boundary audit summary (repository-only)
    └── Reporting_Checklists_ConPhyMP_STROBE_STROBE_MR.md
```

## Public Primary Data Sources

This study performed secondary analyses exclusively on publicly available, de-identified datasets:

- **HPLC workbooks (11 markers, 3 analytical repeats):** Figshare `10.6084/m9.figshare.30962618.v4` (Baek et al., *Sci Data* 2026;13:367)
- **Multi-lineage cell RNA-seq (513 catalogue / 429 extract-exposed libraries):** NCBI GEO `GSE298414`, `GSE289929` (PC12); `GSE297726`, `GSE295069`, `GSE227494` (C2C12); `GSE299063` (HepG2)
- **Paired mouse skeletal muscle RNA-seq (`n = 43` mice, `86` libraries):** NCBI GEO `GSE227495` (Kim et al., *Phytomedicine* 2024;123:155057)
- **Pediatric cerebral palsy hamstring microarrays (`n = 20`):** NCBI GEO `GSE31243` (Smith et al., *PLoS One* 2012)
- **Adult acute spinal cord injury muscle microarrays (`n = 10` paired):** NCBI GEO `GSE21497` (Urso et al., *J Physiol* 2007; Reich et al., *J Appl Physiol* 2010)
- **US clinical survey (`N = 23,216`):** CDC NHANES four pre-pandemic survey cycles (2011–2012, 2013–2014, 2015–2016, and 2017–March 2020)
- **Spontaneous adverse event reports (`n = 1,209` Shakuyakukanzoto records):** US FDA OpenFDA FAERS Public API
- **Human *cis*-QTL & GWAS:** NephQTL2, Susztak Kidney eQTL, GTEx v10, FUSION (via OpenTargets Genetics v4), and Million Veteran Program GWAS (`GCST90476307`, `GCST90480654`, `GCST90476403`)

## Reproducing Key Analyses and Figures

1. Install Python (`pip install -r requirements.txt`) and R/Bioconductor dependencies (`environment_R.txt`).
2. Set `SHAOYAO_DATA_ROOT` to your local directory containing downloaded primary datasets (if re-running raw data fetching scripts) or inspect the pre-computed verification tables directly in `source_data/verification_data/`.
3. Run the verification scripts in `scripts/01_chemistry_and_cells/` through `scripts/03_translational_safety_and_genetics/` and regenerate publication tables and figures with `scripts/05_figures_and_tables/build_submission_v2_figures_and_tables.py`.

## License

Code and documentation are released under the MIT License (`LICENSE`). Derived summary tables follow the open-access terms of their respective source public repositories.
