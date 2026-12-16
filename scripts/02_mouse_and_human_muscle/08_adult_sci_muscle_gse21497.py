#!/usr/bin/env python3
"""
08_adult_sci_muscle_gse21497.py
Supplementary Adult Human Upper-Motor-Neuron / Spinal Cord Injury Paralyzed Skeletal Muscle
External Validation (GSE21497; Reich et al. 2010; n=10 paired adult SCI subjects, 20 GPL570
vastus lateralis biopsies at Day 2 vs Day 5 post-SCI).
Tests the exact same 4 predefined skeletal muscle axes used in Phase 1B (ECM_Fibrosis,
Atrophy_Ubiquitin [including TRIM63 and FBXO32, present on GPL570], Mito_OXPHOS, GR_Targets)
via paired subject-blocked limma + fry (in R), and contrasts acute adult SCI muscle remodeling
against chronic pediatric spastic CP muscle (GSE31243) and oral JGT Soleus (GSE227495).
Outputs:
  - phase2_probes/outputs/gse21497_adult_sci_muscle_axes.tsv
  - phase2_probes/outputs/gse21497_adult_sci_muscle_summary.json
"""
from __future__ import annotations

import os

import argparse
import gzip
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
import requests

BASE_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase2_probes"))
DATA_DIR = BASE_DIR / "data" / "adult_sci_muscle"
OUT_DIR = BASE_DIR / "outputs"
RSCRIPT = os.environ.get("RSCRIPT_BIN", "Rscript")
H = {"User-Agent": "Mozilla/5.0"}

AXES = {
    "ECM_Fibrosis": [
        "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL5A2", "COL6A1",
        "COL6A2", "COL6A3", "FN1", "POSTN", "LOX", "LOXL1", "LOXL2", "TGFB1", "TGFBI",
        "SPARC", "TIMP1", "CTGF", "CCN2", "ACTA2", "FBN1", "LAMA2", "LAMB1", "LAMC1",
    ],
    "Atrophy_Ubiquitin": [
        "TRIM63", "FBXO32", "FOXO1", "FOXO3", "UBB", "UBC", "PSMA1", "PSMA2", "PSMB5",
        "PSMC2", "PSMD4", "CAPN1", "CAPN2", "CAPN3", "CTSL", "BNIP3", "GABARAPL1", "SQSTM1",
    ],
    "Mito_OXPHOS": [
        "NDUFS1", "NDUFA9", "NDUFB8", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1",
        "COX5A", "ATP5F1A", "ATP5F1B", "PPARGC1A", "TFAM", "CS", "CKMT2", "CPT1B", "ESRRA",
    ],
    "GR_Targets": ["FKBP5", "TSC22D3", "DDIT4", "SGK1", "PER1", "ZBTB16", "KLF15"],
}


def ensure_downloads(skip_download: bool) -> tuple[Path, Path]:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    mat_p = DATA_DIR / "GSE21497_series_matrix.txt.gz"
    gpl_p = DATA_DIR / "GPL570.annot.gz"
    for path, url in [
        (mat_p, "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21497/matrix/GSE21497_series_matrix.txt.gz"),
        (gpl_p, "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"),
    ]:
        if not path.is_file() or path.stat().st_size < 10000:
            if skip_download:
                raise FileNotFoundError(f"Missing cached file: {path}")
            r = requests.get(url, headers=H, timeout=60)
            r.raise_for_status()
            path.write_bytes(r.content)
    return mat_p, gpl_p


def parse_gpl570(gpl_p: Path) -> dict[str, str]:
    probe2sym: dict[str, str] = {}
    in_tab = False
    hdr = []
    with gzip.open(gpl_p, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("!platform_table_begin"):
                in_tab = True
                continue
            if ln.startswith("!platform_table_end"):
                break
            if not in_tab:
                continue
            parts = ln.rstrip("\r\n").split("\t")
            if not hdr:
                hdr = parts
                id_i = hdr.index("ID")
                sym_i = hdr.index("Gene symbol")
                continue
            if len(parts) <= max(id_i, sym_i):
                continue
            pid = parts[id_i].strip()
            sym_raw = parts[sym_i].strip()
            # Keep strictly unambiguous single-gene probes (no '///')
            if sym_raw and "///" not in sym_raw:
                probe2sym[pid] = sym_raw.upper()
    return probe2sym


def parse_gse21497(mat_p: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    titles, gsms, days = [], [], []
    rows = []
    in_tab = False
    cols = []
    with gzip.open(mat_p, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("!Sample_title"):
                titles = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            elif ln.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in ln.strip().split("\t")[1:]]
            elif ln.startswith("!Sample_characteristics_ch1") and "human sci:" in ln:
                days = [x.strip('"').split(":")[-1].strip() for x in ln.strip().split("\t")[1:]]
            elif ln.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            elif ln.startswith("!series_matrix_table_end"):
                break
            elif in_tab:
                parts = ln.strip().split("\t")
                if not cols:
                    cols = [x.strip('"') for x in parts]
                    continue
                rows.append([parts[0].strip('"')] + [float(v) for v in parts[1:]])
    expr = pd.DataFrame(rows, columns=cols).set_index("ID_REF")
    meta = pd.DataFrame({
        "gsm": gsms,
        "title": titles,
        "subject": [t.split("-")[0] for t in titles],
        "day": [d.replace(" ", "") for d in days],
    })
    return meta, expr


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-download", action="store_true")
    args = parser.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    mat_p, gpl_p = ensure_downloads(args.skip_download)
    probe2sym = parse_gpl570(gpl_p)
    meta, expr_raw = parse_gse21497(mat_p)

    # MAS5 linear values -> log2(x + 1) and collapse unambiguous single-gene probes to max-mean probe per symbol
    expr_log2 = np.log2(np.clip(expr_raw.to_numpy(dtype=float), a_min=0.0, a_max=None) + 1.0)
    df_log2 = pd.DataFrame(expr_log2, index=expr_raw.index, columns=expr_raw.columns)
    df_log2["symbol"] = df_log2.index.map(probe2sym)
    df_log2 = df_log2[df_log2["symbol"].notna()].copy()
    df_log2["mean_expr"] = df_log2.drop(columns=["symbol"]).mean(axis=1)
    df_gene = df_log2.sort_values("mean_expr", ascending=False).drop_duplicates("symbol").set_index("symbol").drop(columns=["mean_expr"])

    gene_mat_p = DATA_DIR / "gse21497_gene_log2.tsv"
    meta_p = DATA_DIR / "gse21497_meta.tsv"
    axes_p = DATA_DIR / "gse21497_axes.json"
    df_gene.to_csv(gene_mat_p, sep="\t")
    meta.to_csv(meta_p, sep="\t", index=False)
    axes_p.write_text(json.dumps(AXES), encoding="utf-8")

    # Run exact paired subject-blocked limma + quantile normalization + fry in R
    r_code = f"""
suppressPackageStartupMessages({{ library(limma); library(jsonlite) }})
mat <- as.matrix(read.delim("{gene_mat_p.as_posix()}", row.names=1, check.names=FALSE))
meta <- read.delim("{meta_p.as_posix()}", stringsAsFactors=FALSE)
mat <- mat[, meta$gsm]
mat_q <- normalizeBetweenArrays(mat, method="quantile")

subj <- factor(meta$subject)
day <- factor(meta$day, levels=c("Day2", "Day5"))
design <- model.matrix(~ subj + day)
fit <- lmFit(mat_q, design)
fit <- eBayes(fit, trend=TRUE, robust=TRUE)
tt <- topTable(fit, coef="dayDay5", number=Inf, sort.by="none")
tt$gene_symbol <- rownames(tt)
write.table(tt[, c("gene_symbol","AveExpr","logFC","t","P.Value","adj.P.Val")],
            file="{(OUT_DIR / 'gse21497_all_genes_limma.tsv').as_posix()}",
            sep="\\t", quote=FALSE, row.names=FALSE)

axes_list <- fromJSON("{axes_p.as_posix()}")
idx <- lapply(axes_list, function(gs) which(rownames(mat_q) %in% gs))
fr <- fry(mat_q, index=idx, design=design, contrast="dayDay5", sort="none")
fr$axis <- rownames(fr)
fr$mean_logFC <- sapply(rownames(fr), function(ax) mean(tt[axes_list[[ax]][axes_list[[ax]] %in% rownames(tt)], "logFC"]))
write.table(fr[, c("axis","NGenes","Direction","mean_logFC","PValue","FDR","PValue.Mixed","FDR.Mixed")],
            file="{(OUT_DIR / 'gse21497_adult_sci_muscle_axes.tsv').as_posix()}",
            sep="\\t", quote=FALSE, row.names=FALSE)
"""
    r_script_p = DATA_DIR / "run_gse21497_limma.R"
    r_script_p.write_text(r_code, encoding="utf-8")
    subprocess.run([RSCRIPT, str(r_script_p)], check=True)

    ax_df = pd.read_csv(OUT_DIR / "gse21497_adult_sci_muscle_axes.tsv", sep="\t")
    all_df = pd.read_csv(OUT_DIR / "gse21497_all_genes_limma.tsv", sep="\t").set_index("gene_symbol")

    key_genes = ["COL4A1", "COL4A2", "COL1A1", "COL3A1", "TRIM63", "FBXO32", "FOXO1", "FOXO3", "FKBP5", "TSC22D3", "DDIT4", "PPARGC1A", "COX4I1", "NDUFS1"]
    gene_recs = {}
    for g in key_genes:
        if g in all_df.index:
            r = all_df.loc[g]
            gene_recs[g] = {
                "logFC_Day5_vs_Day2": round(float(r["logFC"]), 4),
                "t_stat": round(float(r["t"]), 3),
                "p_val": float(r["P.Value"]),
                "bh_fdr": float(r["adj.P.Val"]),
            }

    summary = {
        "dataset": "GSE21497 (Reich et al. 2010; adult human acute SCI paralyzed vastus lateralis muscle)",
        "platform": "GPL570 (Affymetrix HG-U133 Plus 2.0)",
        "n_subjects_paired": int(meta["subject"].nunique()),
        "n_biopsies": int(len(meta)),
        "contrast": "SCI_Day5_vs_SCI_Day2 (paired subject-blocked limma-trend robust + fry)",
        "n_unique_genes": int(len(all_df)),
        "n_deg_fdr05": int((all_df["adj.P.Val"] < 0.05).sum()),
        "axes_fry": ax_df.to_dict(orient="records"),
        "key_genes": gene_recs,
    }
    (OUT_DIR / "gse21497_adult_sci_muscle_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"[08_adult_sci_muscle] GSE21497 paired n=10 (20 biopsies), {len(all_df)} genes, {(all_df['adj.P.Val'] < 0.05).sum()} DEGs (FDR<0.05)")
    print(ax_df.to_string(index=False))
    for g in ("COL4A1", "COL4A2", "TRIM63", "FBXO32", "FKBP5", "TSC22D3", "PPARGC1A"):
        if g in gene_recs:
            print(f"  {g}: logFC={gene_recs[g]['logFC_Day5_vs_Day2']:+.3f}, t={gene_recs[g]['t_stat']:+.2f}, FDR={gene_recs[g]['bh_fdr']:.3g}")


if __name__ == "__main__":
    main()
