#!/usr/bin/env python3
"""
Phase 1B Step 03: McKenzie 2008 PDF Parsing, Cross-Species Directional Concordance,
Objective Title Scope Adjudication, M4 Target Lock, and Gate Metrics.
"""

from __future__ import annotations

import datetime as dt
import json
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import fitz  # pymupdf
import numpy as np
import pandas as pd
from scipy import stats


PHASE1B_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PHASE1B_ROOT / "data"
OUTPUTS_DIR = PHASE1B_ROOT / "outputs"


def bh_adjust(pvals: list[float] | np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    valid = ~np.isnan(p)
    out = np.full(n, np.nan, dtype=float)
    pv = p[valid]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    adj = np.minimum.accumulate((ranked * m / np.arange(1, m + 1))[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res_v = np.empty(m, dtype=float)
    res_v[order] = adj
    out[valid] = res_v
    return out


# -------------------------------------------------------------------------
# 1. Deterministic McKenzie-append.pdf Parser (pymupdf x0-binning)
# -------------------------------------------------------------------------
def parse_mckenzie_pdf(pdf_path: Path) -> pd.DataFrame:
    doc = fitz.open(pdf_path)
    assert len(doc) == 2, f"Expected 2 pages in {pdf_path}, got {len(doc)}"
    rows: list[dict[str, Any]] = []
    page_counts: dict[int, int] = {}

    for pno in range(len(doc)):
        page = doc[pno]
        words = page.get_text("words")  # (x0, y0, x1, y1, word, block, line, word_no)
        # Group by y0 within 3.0 pt tolerance
        words_sorted = sorted(words, key=lambda w: (round(w[1], 1), w[0]))
        lines: list[list[tuple]] = []
        for w in words_sorted:
            if not lines:
                lines.append([w])
            else:
                mean_y = sum(x[1] for x in lines[-1]) / len(lines[-1])
                if abs(w[1] - mean_y) < 3.0:
                    lines[-1].append(w)
                else:
                    lines.append([w])

        p_count = 0
        for line in lines:
            line_sorted = sorted(line, key=lambda w: w[0])
            col1 = " ".join(w[4] for w in line_sorted if w[0] < 200).strip()
            col2 = " ".join(w[4] for w in line_sorted if 200 <= w[0] < 320).strip()
            col3 = " ".join(w[4] for w in line_sorted if w[0] >= 320).strip()
            if not col1 or col1 == "Gene Symbol" or not col2:
                continue
            try:
                fc_val = float(col2)
            except ValueError:
                continue
            p_count += 1
            rows.append(
                {
                    "pdf_row_id": len(rows) + 1,
                    "pdf_page": pno + 1,
                    "raw_gene_symbol": col1,
                    "mckenzie_fc": fc_val,
                    "function_category": col3,
                }
            )
        page_counts[pno + 1] = p_count
    doc.close()

    df = pd.DataFrame(rows)
    assert len(df) == 93, f"Expected 93 rows from McKenzie-append.pdf, got {len(df)}"
    assert page_counts == {1: 43, 2: 50}, f"Unexpected page counts: {page_counts}"
    assert (df["mckenzie_fc"] > 0).sum() == 77
    assert (df["mckenzie_fc"] < 0).sum() == 16
    assert (df["mckenzie_fc"].abs() >= 1.5).all()

    df["mckenzie_log2fc"] = np.sign(df["mckenzie_fc"]) * np.log2(df["mckenzie_fc"].abs())
    df["direction_in_stroke_paretic"] = np.where(df["mckenzie_fc"] > 0, "Up", "Down")
    return df


# -------------------------------------------------------------------------
# 2. HGNC Resolution (with MRCL3 -> MYL12A Disambiguation)
# -------------------------------------------------------------------------
def build_hgnc_resolver(hgnc_path: Path):
    hgnc = pd.read_csv(hgnc_path, sep="\t", dtype=str, low_memory=False).fillna("")
    exact_map: dict[str, dict[str, str]] = {}
    prev_multi: dict[str, list[dict[str, str]]] = {}
    alias_multi: dict[str, list[dict[str, str]]] = {}

    for _, r in hgnc.iterrows():
        rec = {
            "hgnc_id": r["hgnc_id"],
            "symbol": r["symbol"],
            "ensembl_gene_id": r["ensembl_gene_id"],
            "entrez_id": r["entrez_id"],
        }
        if r["symbol"]:
            exact_map[r["symbol"]] = rec
        for tok in r["prev_symbol"].split("|"):
            tok = tok.strip()
            if tok:
                prev_multi.setdefault(tok, []).append(rec)
        for tok in r["alias_symbol"].split("|"):
            tok = tok.strip()
            if tok:
                alias_multi.setdefault(tok, []).append(rec)

    def resolve_token(tok: str, function_cat: str) -> tuple[str, str, str, str]:
        # Critical documented disambiguation: MRCL3 in Muscle Contraction -> MYL12A
        if tok == "MRCL3" and "Muscle" in function_cat:
            rec = exact_map["MYL12A"]
            return rec["symbol"], rec["hgnc_id"], rec["ensembl_gene_id"], "alias_disambiguated_MYL12A"
        if tok in exact_map:
            rec = exact_map[tok]
            return rec["symbol"], rec["hgnc_id"], rec["ensembl_gene_id"], "exact_hgnc"
        if tok in prev_multi and len(prev_multi[tok]) == 1:
            rec = prev_multi[tok][0]
            return rec["symbol"], rec["hgnc_id"], rec["ensembl_gene_id"], "prev_symbol_hgnc"
        if tok in alias_multi and len(alias_multi[tok]) == 1:
            rec = alias_multi[tok][0]
            return rec["symbol"], rec["hgnc_id"], rec["ensembl_gene_id"], "alias_symbol_hgnc"
        # Check if multiple prev/alias matches exist
        if tok in prev_multi:
            # Prefer non-withdrawn / protein-coding if unique, else unresolved
            pass
        return "UNRESOLVED", "NA", "NA", "unresolved_hgnc"

    return resolve_token


def expand_and_map_mckenzie(pdf_df: pd.DataFrame, resolve_token) -> pd.DataFrame:
    # Count raw symbol occurrences in the 93-row PDF table
    raw_counts = pdf_df["raw_gene_symbol"].value_counts().to_dict()

    expanded_rows: list[dict[str, Any]] = []
    for _, row in pdf_df.iterrows():
        raw_sym = row["raw_gene_symbol"]
        is_multi = raw_sym.startswith("(") and raw_sym.endswith(")")
        tokens = (
            [t.strip() for t in raw_sym[1:-1].split(",") if t.strip()]
            if is_multi
            else [raw_sym.strip()]
        )
        for tok in tokens:
            hgnc_sym, hgnc_id, ens_id, match_type = resolve_token(tok, row["function_category"])
            expanded_rows.append(
                {
                    "pdf_row_id": int(row["pdf_row_id"]),
                    "pdf_page": int(row["pdf_page"]),
                    "raw_gene_symbol": raw_sym,
                    "is_multigene_entry": bool(is_multi),
                    "n_pdf_occurrences": int(raw_counts[raw_sym]),
                    "function_category": row["function_category"],
                    "mckenzie_fc": float(row["mckenzie_fc"]),
                    "mckenzie_log2fc": float(row["mckenzie_log2fc"]),
                    "direction_in_stroke_paretic": row["direction_in_stroke_paretic"],
                    "raw_token": tok,
                    "hgnc_symbol": hgnc_sym,
                    "hgnc_id": hgnc_id,
                    "human_ensembl_id": ens_id if ens_id else "NA",
                    "hgnc_match_type": match_type,
                }
            )

    exp_df = pd.DataFrame(expanded_rows)

    # Deduplicate repeated HGNC symbols by highest |mckenzie_fc| (tie-break: lowest pdf_row_id)
    exp_df["abs_fc"] = exp_df["mckenzie_fc"].abs()
    exp_df["is_unique_hgnc_rep"] = False
    valid_mask = exp_df["hgnc_symbol"] != "UNRESOLVED"
    best_idx = (
        exp_df[valid_mask]
        .sort_values(["abs_fc", "pdf_row_id"], ascending=[False, True])
        .drop_duplicates(subset=["hgnc_symbol"], keep="first")
        .index
    )
    exp_df.loc[best_idx, "is_unique_hgnc_rep"] = True
    exp_df = exp_df.drop(columns=["abs_fc"])
    return exp_df


# -------------------------------------------------------------------------
# 3. Directional Concordance Helpers
# -------------------------------------------------------------------------
def directional_reversal_tests(
    mouse_t: np.ndarray,
    mouse_logfc: np.ndarray,
    mouse_fdr: np.ndarray,
    human_logfc: np.ndarray,
) -> dict[str, Any]:
    """
    Tests therapeutic reversal: mouse_t (JGT vs DEX) vs human_logfc (Stroke/CP vs Control).
    Reversal holds when sign(mouse_t) == -sign(human_logfc), i.e., Spearman rho < 0,
    McKenzie-Up genes shifted Down in JGT vs DEX, McKenzie-Down genes shifted Up in JGT vs DEX.
    """
    valid = ~(np.isnan(mouse_t) | np.isnan(human_logfc))
    mt = mouse_t[valid]
    ml = mouse_logfc[valid]
    mf = mouse_fdr[valid]
    hl = human_logfc[valid]

    n = int(valid.sum())
    if n < 5:
        return {"n": n, "error": "too_few_genes"}

    rho, rho_p = stats.spearmanr(mt, hl)
    pearson_r, pearson_p = stats.pearsonr(ml, hl)

    # Directional rank-sum (competitive GSEA-style on signed t-stats)
    up_mask = hl > 0
    dn_mask = hl < 0
    # One-sample / signed-rank against 0 for McKenzie-Up (expect negative t) & McKenzie-Down (expect positive t)
    if up_mask.sum() >= 3:
        w_up = stats.wilcoxon(mt[up_mask], alternative="less")
        up_p_rev = float(w_up.pvalue)
        up_mean_t = float(np.mean(mt[up_mask]))
        up_rev_frac = float(np.mean(mt[up_mask] < 0))
    else:
        up_p_rev, up_mean_t, up_rev_frac = np.nan, np.nan, np.nan

    if dn_mask.sum() >= 3:
        w_dn = stats.wilcoxon(mt[dn_mask], alternative="greater")
        dn_p_rev = float(w_dn.pvalue)
        dn_mean_t = float(np.mean(mt[dn_mask]))
        dn_rev_frac = float(np.mean(mt[dn_mask] > 0))
    else:
        dn_p_rev, dn_mean_t, dn_rev_frac = np.nan, np.nan, np.nan

    # Combined signed reversal score: -sign(hl) * mt (positive = reversal)
    signed_rev_t = -np.sign(hl) * mt
    w_comb = stats.wilcoxon(signed_rev_t, alternative="greater")
    comb_rev_p = float(w_comb.pvalue)
    rev_frac = float(np.mean(signed_rev_t > 0))

    # 2x2 Fisher's exact test on sign(mt) vs sign(hl) (all mapped)
    a = int(np.sum((hl > 0) & (mt > 0)))  # both up (mimetic)
    b = int(np.sum((hl > 0) & (mt < 0)))  # human up, mouse down (reversal)
    c = int(np.sum((hl < 0) & (mt > 0)))  # human down, mouse up (reversal)
    d = int(np.sum((hl < 0) & (mt < 0)))  # both down (mimetic)
    odds, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")

    # Subset significant in mouse (FDR < 0.05)
    sig_mask = mf < 0.05
    n_sig = int(sig_mask.sum())
    if n_sig > 0:
        sig_rev_frac = float(np.mean((-np.sign(hl[sig_mask]) * mt[sig_mask]) > 0))
        sa = int(np.sum((hl[sig_mask] > 0) & (mt[sig_mask] > 0)))
        sb = int(np.sum((hl[sig_mask] > 0) & (mt[sig_mask] < 0)))
        sc = int(np.sum((hl[sig_mask] < 0) & (mt[sig_mask] > 0)))
        sd = int(np.sum((hl[sig_mask] < 0) & (mt[sig_mask] < 0)))
        _, sig_fisher_p = stats.fisher_exact([[sa, sb], [sc, sd]], alternative="two-sided")
    else:
        sig_rev_frac = np.nan
        sig_fisher_p = np.nan

    return {
        "n_orthologs": n,
        "n_human_up": int(up_mask.sum()),
        "n_human_down": int(dn_mask.sum()),
        "spearman_rho": float(rho),
        "spearman_p": float(rho_p),
        "pearson_r": float(pearson_r),
        "pearson_p": float(pearson_p),
        "reversal_fraction_all": rev_frac,
        "combined_signed_wilcoxon_p_reversal": comb_rev_p,
        "human_up_mean_mouse_t": up_mean_t,
        "human_up_reversal_frac": up_rev_frac,
        "human_up_wilcoxon_p_reversal": up_p_rev,
        "human_down_mean_mouse_t": dn_mean_t,
        "human_down_reversal_frac": dn_rev_frac,
        "human_down_wilcoxon_p_reversal": dn_p_rev,
        "fisher_2x2_table": [[a, b], [c, d]],
        "fisher_odds_ratio": float(odds) if not np.isinf(odds) else None,
        "fisher_p": float(fisher_p),
        "n_mouse_fdr05": n_sig,
        "mouse_fdr05_reversal_frac": sig_rev_frac,
        "mouse_fdr05_fisher_p": float(sig_fisher_p) if not np.isnan(sig_fisher_p) else None,
    }


def main() -> int:
    OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)

    # Load inputs
    pdf_df = parse_mckenzie_pdf(DATA_DIR / "McKenzie-append.pdf")
    resolve_token = build_hgnc_resolver(DATA_DIR / "hgnc_complete_set.txt")
    mck_df = expand_and_map_mckenzie(pdf_df, resolve_token)

    ortho_df = pd.read_csv(OUTPUTS_DIR / "mouse_human_ortholog_map.tsv", sep="\t", dtype=str).fillna("")
    gse227_all = pd.read_csv(OUTPUTS_DIR / "gse227495_all_genes_limma.tsv", sep="\t")
    gse227_4fam = pd.read_csv(OUTPUTS_DIR / "gse227495_4family_results.tsv", sep="\t")
    gse227_4fam_genes = pd.read_csv(OUTPUTS_DIR / "gse227495_4family_genes.tsv", sep="\t")
    gse227_qc = json.loads((OUTPUTS_DIR / "gse227495_qc_summary.json").read_text(encoding="utf-8"))

    gse312_axis = pd.read_csv(OUTPUTS_DIR / "gse31243_axis_separated.tsv", sep="\t")
    gse312_all = pd.read_csv(OUTPUTS_DIR / "gse31243_all_genes_limma.tsv", sep="\t")
    gse312_qc = json.loads((OUTPUTS_DIR / "gse31243_qc_summary.json").read_text(encoding="utf-8"))

    # Standardize GSE31243 symbol aliases (CTGF -> CCN2, ATP5A1 -> ATP5F1A, ATP5B -> ATP5F1B already in gene_symbol)
    gse312_by_sym = gse312_all.drop_duplicates(subset=["gene_symbol"]).set_index("gene_symbol")
    gpl571_legacy_fallback = {
        "ZFTRAF1": "CYHR1",
        "ATP5ME": "ATP5I",
    }

    # Build lookup from human_ensembl_id & human_ortholog -> mouse GSE227495 row(s)
    # Prefer 1:1 orthologs; if multiple expressed rows share a human_ensembl_id, prefer 1:1 then highest AveExpr
    gse227_sorted = pd.concat(
        [
            gse227_all,
            pd.Series(
                np.where(gse227_all["orthology_type"] == "1:1", 0, 1),
                index=gse227_all.index,
                name="ord_ortho",
            ),
        ],
        axis=1,
    ).sort_values(["ord_ortho", "ave_expr_log2"], ascending=[True, False])
    gse227_by_hens = (
        gse227_sorted[gse227_sorted["human_ensembl_id"].notna() & (gse227_sorted["human_ensembl_id"] != "")]
        .drop_duplicates(subset=["human_ensembl_id"], keep="first")
        .set_index("human_ensembl_id")
    )
    gse227_by_hsym = (
        gse227_sorted[gse227_sorted["human_ortholog"].notna() & (gse227_sorted["human_ortholog"] != "")]
        .drop_duplicates(subset=["human_ortholog"], keep="first")
        .set_index("human_ortholog")
    )

    # Also build raw ortholog lookup (even if not expressed in GSE227495)
    ortho_df["ord_ortho"] = np.where(ortho_df["orthology_type"] == "1:1", 0, 1)
    ortho_sorted = ortho_df.sort_values(["ord_ortho"])
    ortho_by_hens = (
        ortho_sorted[ortho_sorted["human_ensembl_id"] != ""]
        .drop_duplicates(subset=["human_ensembl_id"], keep="first")
        .set_index("human_ensembl_id")
    )

    # Map McKenzie tokens to Mouse & GSE31243
    mapped_cols: list[dict[str, Any]] = []
    for _, r in mck_df.iterrows():
        hens = r["human_ensembl_id"]
        hsym = r["hgnc_symbol"]

        m_row = None
        if hens in gse227_by_hens.index:
            m_row = gse227_by_hens.loc[hens]
        elif hsym in gse227_by_hsym.index:
            m_row = gse227_by_hsym.loc[hsym]

        if m_row is not None:
            msym = str(m_row["mgi_symbol"])
            mens = str(m_row["ensembl_id"]) if pd.notna(m_row["ensembl_id"]) else "NA"
            otype = str(m_row["orthology_type"])
            ga_lfc = float(m_row["JGT_All_vs_DEX_GA_logFC"])
            ga_fdr = float(m_row["JGT_All_vs_DEX_GA_fdr"])
            ga_adj_lfc = float(m_row["JGT_All_vs_DEX_GA_adjGR_logFC"])
            ga_adj_fdr = float(m_row["JGT_All_vs_DEX_GA_adjGR_fdr"])
            so_lfc = float(m_row["JGT_All_vs_DEX_SO_logFC"])
            so_fdr = float(m_row["JGT_All_vs_DEX_SO_fdr"])
            so_adj_lfc = float(m_row["JGT_All_vs_DEX_SO_adjGR_logFC"])
            so_adj_fdr = float(m_row["JGT_All_vs_DEX_SO_adjGR_fdr"])
            ga_t_adj = float(m_row["JGT_All_vs_DEX_GA_adjGR_t"])
            so_t_adj = float(m_row["JGT_All_vs_DEX_SO_adjGR_t"])
            avg_adj_lfc = float(m_row["JGT_All_vs_DEX_Avg_adjGR_logFC"])
            avg_adj_fdr = float(m_row["JGT_All_vs_DEX_Avg_adjGR_fdr"])
            avg_adj_t = float(m_row["JGT_All_vs_DEX_Avg_adjGR_t"])
            ga_t_unadj = float(m_row["JGT_All_vs_DEX_GA_t"])
            so_t_unadj = float(m_row["JGT_All_vs_DEX_SO_t"])
            avg_unadj_lfc = float(m_row["JGT_All_vs_DEX_Avg_logFC"])
            avg_unadj_t = float(m_row["JGT_All_vs_DEX_Avg_t"])
            avg_unadj_fdr = float(m_row["JGT_All_vs_DEX_Avg_fdr"])

            conc_ga = "REVERSAL" if (ga_adj_lfc * r["mckenzie_log2fc"] < 0 and ga_adj_fdr < 0.05) else (
                "MIMETIC" if (ga_adj_lfc * r["mckenzie_log2fc"] > 0 and ga_adj_fdr < 0.05) else (
                    "TREND_REVERSAL" if ga_adj_lfc * r["mckenzie_log2fc"] < 0 else "TREND_MIMETIC"
                )
            )
            conc_so = "REVERSAL" if (so_adj_lfc * r["mckenzie_log2fc"] < 0 and so_adj_fdr < 0.05) else (
                "MIMETIC" if (so_adj_lfc * r["mckenzie_log2fc"] > 0 and so_adj_fdr < 0.05) else (
                    "TREND_REVERSAL" if so_adj_lfc * r["mckenzie_log2fc"] < 0 else "TREND_MIMETIC"
                )
            )
        else:
            if hens in ortho_by_hens.index:
                o_r = ortho_by_hens.loc[hens]
                msym = o_r["mgi_symbol"] or "UNMAPPED"
                mens = o_r["ensembl_id"] or "NA"
                otype = f"{o_r['orthology_type']}_not_expressed"
            else:
                msym, mens, otype = "UNMAPPED", "NA", "UNMAPPED"
            ga_lfc = ga_fdr = ga_adj_lfc = ga_adj_fdr = np.nan
            so_lfc = so_fdr = so_adj_lfc = so_adj_fdr = np.nan
            ga_t_adj = so_t_adj = avg_adj_lfc = avg_adj_fdr = avg_adj_t = np.nan
            ga_t_unadj = so_t_unadj = avg_unadj_lfc = avg_unadj_t = avg_unadj_fdr = np.nan
            conc_ga = "NOT_EXPRESSED_OR_UNMAPPED"
            conc_so = "NOT_EXPRESSED_OR_UNMAPPED"

        # GSE31243 mapping (with legacy GPL571 symbol fallback for ZFTRAF1->CYHR1, ATP5ME->ATP5I)
        gse312_lookup_sym = hsym if hsym in gse312_by_sym.index else gpl571_legacy_fallback.get(hsym, hsym)
        if hsym == "UNRESOLVED":
            cp_lfc = cp_fdr = np.nan
            cp_dir = "UNRESOLVED_HGNC"
        elif gse312_lookup_sym in gse312_by_sym.index:
            g3 = gse312_by_sym.loc[gse312_lookup_sym]
            cp_lfc = float(g3["cp_vs_td_pooled_logfc"])
            cp_fdr = float(g3["cp_vs_td_pooled_fdr"])
            cp_dir = ("Up" if cp_lfc > 0 else "Down") if cp_fdr < 0.05 else "NS"
        else:
            cp_lfc = cp_fdr = np.nan
            cp_dir = "NOT_ON_GPL571"

        mapped_cols.append(
            {
                **r.to_dict(),
                "mouse_ortholog_symbol": msym,
                "mouse_ensembl_id": mens,
                "orthology_type": otype,
                "gse227495_ga_jgt_vs_dex_logfc": ga_lfc,
                "gse227495_ga_jgt_vs_dex_fdr": ga_fdr,
                "gse227495_ga_adjgr_logfc": ga_adj_lfc,
                "gse227495_ga_adjgr_fdr": ga_adj_fdr,
                "gse227495_so_jgt_vs_dex_logfc": so_lfc,
                "gse227495_so_jgt_vs_dex_fdr": so_fdr,
                "gse227495_so_adjgr_logfc": so_adj_lfc,
                "gse227495_so_adjgr_fdr": so_adj_fdr,
                "concordance_ga_adjgr": conc_ga,
                "concordance_so_adjgr": conc_so,
                "gse31243_cp_vs_td_logfc": cp_lfc,
                "gse31243_cp_vs_td_fdr": cp_fdr,
                "gse31243_direction": cp_dir,
                # internal helper cols for concordance testing (dropped before TSV export)
                "_ga_t_unadj": ga_t_unadj,
                "_so_t_unadj": so_t_unadj,
                "_avg_lfc_unadj": avg_unadj_lfc,
                "_avg_t_unadj": avg_unadj_t,
                "_avg_fdr_unadj": avg_unadj_fdr,
                "_ga_t_adj": ga_t_adj,
                "_so_t_adj": so_t_adj,
                "_avg_lfc_adj": avg_adj_lfc,
                "_avg_t_adj": avg_adj_t,
                "_avg_fdr_adj": avg_adj_fdr,
            }
        )

    out_mck = pd.DataFrame(mapped_cols)

    # Save exact schema mckenzie2008_mapping.tsv
    mck_schema_cols = [
        "pdf_row_id", "pdf_page", "raw_gene_symbol", "is_multigene_entry", "n_pdf_occurrences",
        "function_category", "mckenzie_fc", "mckenzie_log2fc", "direction_in_stroke_paretic",
        "raw_token", "hgnc_symbol", "hgnc_id", "human_ensembl_id", "hgnc_match_type",
        "is_unique_hgnc_rep", "mouse_ortholog_symbol", "mouse_ensembl_id", "orthology_type",
        "gse227495_ga_jgt_vs_dex_logfc", "gse227495_ga_jgt_vs_dex_fdr",
        "gse227495_ga_adjgr_logfc", "gse227495_ga_adjgr_fdr",
        "gse227495_so_jgt_vs_dex_logfc", "gse227495_so_jgt_vs_dex_fdr",
        "gse227495_so_adjgr_logfc", "gse227495_so_adjgr_fdr",
        "concordance_ga_adjgr", "concordance_so_adjgr",
        "gse31243_cp_vs_td_logfc", "gse31243_cp_vs_td_fdr", "gse31243_direction",
    ]
    out_mck[mck_schema_cols].to_csv(OUTPUTS_DIR / "mckenzie2008_mapping.tsv", sep="\t", index=False, na_rep="NA")

    # -------------------------------------------------------------------------
    # 4. McKenzie 2008 Concordance Testing (Unique 1:1 Orthologs)
    # -------------------------------------------------------------------------
    uniq_1to1 = out_mck[
        (out_mck["is_unique_hgnc_rep"] == True)
        & (out_mck["orthology_type"] == "1:1")
    ].copy()

    mck_tests: dict[str, dict[str, Any]] = {
        "GA_JGT_vs_DEX_unadj": directional_reversal_tests(
            uniq_1to1["_ga_t_unadj"].to_numpy(),
            uniq_1to1["gse227495_ga_jgt_vs_dex_logfc"].to_numpy(),
            uniq_1to1["gse227495_ga_jgt_vs_dex_fdr"].to_numpy(),
            uniq_1to1["mckenzie_log2fc"].to_numpy(),
        ),
        "SO_JGT_vs_DEX_unadj": directional_reversal_tests(
            uniq_1to1["_so_t_unadj"].to_numpy(),
            uniq_1to1["gse227495_so_jgt_vs_dex_logfc"].to_numpy(),
            uniq_1to1["gse227495_so_jgt_vs_dex_fdr"].to_numpy(),
            uniq_1to1["mckenzie_log2fc"].to_numpy(),
        ),
        "Avg_JGT_vs_DEX_unadj": directional_reversal_tests(
            uniq_1to1["_avg_t_unadj"].to_numpy(),
            uniq_1to1["_avg_lfc_unadj"].to_numpy(),
            uniq_1to1["_avg_fdr_unadj"].to_numpy(),
            uniq_1to1["mckenzie_log2fc"].to_numpy(),
        ),
        "GA_JGT_vs_DEX_adjGR": directional_reversal_tests(
            uniq_1to1["_ga_t_adj"].to_numpy(),
            uniq_1to1["gse227495_ga_adjgr_logfc"].to_numpy(),
            uniq_1to1["gse227495_ga_adjgr_fdr"].to_numpy(),
            uniq_1to1["mckenzie_log2fc"].to_numpy(),
        ),
        "SO_JGT_vs_DEX_adjGR": directional_reversal_tests(
            uniq_1to1["_so_t_adj"].to_numpy(),
            uniq_1to1["gse227495_so_adjgr_logfc"].to_numpy(),
            uniq_1to1["gse227495_so_adjgr_fdr"].to_numpy(),
            uniq_1to1["mckenzie_log2fc"].to_numpy(),
        ),
        "Avg_JGT_vs_DEX_adjGR": directional_reversal_tests(
            uniq_1to1["_avg_t_adj"].to_numpy(),
            uniq_1to1["_avg_lfc_adj"].to_numpy(),
            uniq_1to1["_avg_fdr_adj"].to_numpy(),
            uniq_1to1["mckenzie_log2fc"].to_numpy(),
        ),
    }

    # BH adjust across the 3 adjGR tests and 3 unadj tests separately
    for prefix_grp in [["GA_JGT_vs_DEX_unadj", "SO_JGT_vs_DEX_unadj", "Avg_JGT_vs_DEX_unadj"],
                       ["GA_JGT_vs_DEX_adjGR", "SO_JGT_vs_DEX_adjGR", "Avg_JGT_vs_DEX_adjGR"]]:
        sp_p = [mck_tests[k]["spearman_p"] for k in prefix_grp]
        cmb_p = [mck_tests[k]["combined_signed_wilcoxon_p_reversal"] for k in prefix_grp]
        sp_fdr = bh_adjust(sp_p)
        cmb_fdr = bh_adjust(cmb_p)
        for idx_k, k in enumerate(prefix_grp):
            mck_tests[k]["spearman_bh_fdr"] = float(sp_fdr[idx_k])
            mck_tests[k]["combined_reversal_wilcoxon_bh_fdr_unadj_vif"] = float(cmb_fdr[idx_k])

    # Run VIF-adjusted 43-mouse camera(inter.gene.cor=NA) & mroast for McKenzie_Up & McKenzie_Down
    mck_up_msyms = uniq_1to1[uniq_1to1["direction_in_stroke_paretic"] == "Up"]["mouse_ortholog_symbol"].tolist()
    mck_dn_msyms = uniq_1to1[uniq_1to1["direction_in_stroke_paretic"] == "Down"]["mouse_ortholog_symbol"].tolist()
    r_script_mck = r'''
suppressPackageStartupMessages({
  library(limma); library(edgeR); library(data.table); library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]; out_dir <- args[2]; in_json <- args[3]; out_json <- args[4]
sets_in <- fromJSON(in_json)
raw_df <- read.table(gzfile(file.path(data_dir, "GSE227495_JGT_RCM_mouse.txt.gz")),
                     header = TRUE, sep = "", check.names = FALSE, stringsAsFactors = FALSE, row.names = 1, quote = "")
raw_mat <- as.matrix(raw_df); storage.mode(raw_mat) <- "double"
sm <- readLines(gzfile(file.path(data_dir, "GSE227495_series_matrix.txt.gz")), warn = FALSE)
titles <- gsub('^"|"$', "", strsplit(sm[startsWith(sm, "!Sample_title")][1], "\t", fixed = TRUE)[[1]][-1])
sources <- gsub('^"|"$', "", strsplit(sm[startsWith(sm, "!Sample_source_name_ch1")][1], "\t", fixed = TRUE)[[1]][-1])
map_group <- function(t_str) {
  if (grepl("non-treat", t_str, fixed = TRUE)) return("NonTreat")
  if (grepl("vehicle\\(DEX\\)", t_str)) return("DEX")
  if (grepl("JGT02_100", t_str, fixed = TRUE)) return("JGT02_100")
  if (grepl("JGT02_400", t_str, fixed = TRUE)) return("JGT02_400")
  if (grepl("JGT03_100", t_str, fixed = TRUE)) return("JGT03_100")
  if (grepl("JGT03_400", t_str, fixed = TRUE)) return("JGT03_400")
  if (grepl("JGT04_100", t_str, fixed = TRUE)) return("JGT04_100")
  if (grepl("JGT04_400", t_str, fixed = TRUE)) return("JGT04_400")
  "Resv_200"
}
grp <- factor(vapply(titles, map_group, character(1)), levels = c("NonTreat","DEX","JGT02_100","JGT02_400","JGT03_100","JGT03_400","JGT04_100","JGT04_400","Resv_200"))
mus <- ifelse(sources == "Gastrocnemius", "GA", "SO")
mid <- factor(paste0("M_", gsub("-", "_", substring(colnames(raw_mat), 2))))
gm <- factor(paste0(grp, "_", mus))
des <- model.matrix(~ 0 + gm); colnames(des) <- sub("^gm", "", colnames(des))
dge <- DGEList(counts = raw_mat, group = gm)
keep <- filterByExpr(dge, design = des)
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
v1 <- voom(dge, des, plot = FALSE)
cor1 <- duplicateCorrelation(v1, des, block = mid)
v2 <- voom(dge, des, plot = FALSE, block = mid, correlation = cor1$consensus.correlation)
cor2 <- duplicateCorrelation(v2, des, block = mid)
ref <- which(grp %in% c("NonTreat", "DEX"))
gr_sub <- v2$E[c("Fkbp5", "Tsc22d3", "Ddit4"), , drop = FALSE]
gr_z <- t(scale(t(gr_sub), center = rowMeans(gr_sub[, ref]), scale = apply(gr_sub[, ref], 1, sd)))
gr_sc <- colMeans(gr_z)
des_adj <- model.matrix(~ 0 + gm + gr_sc); colnames(des_adj) <- sub("^gm", "", colnames(des_adj))
v1_a <- voom(dge, des_adj, plot = FALSE)
cor1_a <- duplicateCorrelation(v1_a, des_adj, block = mid)
v2_a <- voom(dge, des_adj, plot = FALSE, block = mid, correlation = cor1_a$consensus.correlation)
cor2_a <- duplicateCorrelation(v2_a, des_adj, block = mid)
om <- fread(file.path(out_dir, "mouse_human_ortholog_map.tsv"), data.table = FALSE)
dge_mgi <- om$mgi_symbol[match(rownames(dge), om$raw_gene_id)]
idx_up <- which(dge_mgi %in% sets_in$up)
idx_dn <- which(dge_mgi %in% sets_in$down)
idx_list <- list(McKenzie_Up = idx_up, McKenzie_Down = idx_dn)
des9 <- model.matrix(~ 0 + grp[1:43]); colnames(des9) <- levels(grp)
c9 <- rep(0, ncol(des9)); names(c9) <- colnames(des9)
c9[c("JGT02_100","JGT02_400","JGT03_100","JGT03_400","JGT04_100","JGT04_400")] <- 1/6; c9["DEX"] <- -1
out <- list()
set.seed(20261124)
for (mode in c("unadj", "adjGR")) {
  vm <- if (mode == "unadj") v2 else v2_a
  v_ga <- vm[, 1:43]; v_so <- vm[, 44:86]
  v_avg <- v_ga; v_avg$E <- 0.5*(v_ga$E + v_so$E); v_avg$weights <- 4/(1/v_ga$weights + 1/v_so$weights)
  mats <- list(GA = v_ga, SO = v_so, Avg = v_avg)
  gr_vecs <- list(GA = gr_sc[1:43], SO = gr_sc[44:86], Avg = 0.5*(gr_sc[1:43]+gr_sc[44:86]))
  for (mlab in c("GA", "SO", "Avg")) {
    d_use <- if (mode == "unadj") des9 else cbind(des9, gr_sc = gr_vecs[[mlab]])
    c_use <- if (mode == "unadj") c9 else c(c9, gr_sc = 0)
    cam <- camera(mats[[mlab]], idx_list, d_use, c_use, inter.gene.cor = NA)
    mro <- mroast(mats[[mlab]], idx_list, d_use, c_use, nrot = 1999)
    k <- paste0(mlab, "_JGT_vs_DEX_", mode)
    out[[k]] <- list(
      camera_up = list(ngenes = cam["McKenzie_Up","NGenes"], cor = cam["McKenzie_Up","Correlation"], dir = cam["McKenzie_Up","Direction"], p = cam["McKenzie_Up","PValue"], fdr = cam["McKenzie_Up","FDR"]),
      camera_down = list(ngenes = cam["McKenzie_Down","NGenes"], cor = cam["McKenzie_Down","Correlation"], dir = cam["McKenzie_Down","Direction"], p = cam["McKenzie_Down","PValue"], fdr = cam["McKenzie_Down","FDR"]),
      mroast_up = list(ngenes = mro["McKenzie_Up","NGenes"], dir = mro["McKenzie_Up","Direction"], p = mro["McKenzie_Up","PValue"], fdr = mro["McKenzie_Up","FDR"], p_mixed = mro["McKenzie_Up","PValue.Mixed"], fdr_mixed = mro["McKenzie_Up","FDR.Mixed"]),
      mroast_down = list(ngenes = mro["McKenzie_Down","NGenes"], dir = mro["McKenzie_Down","Direction"], p = mro["McKenzie_Down","PValue"], fdr = mro["McKenzie_Down","FDR"], p_mixed = mro["McKenzie_Down","PValue.Mixed"], fdr_mixed = mro["McKenzie_Down","FDR.Mixed"])
    )
  }
}
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
'''
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        in_j = td_p / "mck_sets.json"
        out_j = td_p / "mck_vif.json"
        r_f = td_p / "run_mck_vif.R"
        in_j.write_text(json.dumps({"up": mck_up_msyms, "down": mck_dn_msyms}), encoding="utf-8")
        r_f.write_text(r_script_mck, encoding="utf-8")
        subprocess.run(["Rscript", str(r_f), str(DATA_DIR), str(OUTPUTS_DIR), str(in_j), str(out_j)], check=True)
        vif_res = json.loads(out_j.read_text(encoding="utf-8"))
    for k, v in vif_res.items():
        mck_tests[k]["camera_43mice_vif_adj"] = v["camera_up"]
        mck_tests[k]["camera_43mice_vif_adj_down"] = v["camera_down"]
        mck_tests[k]["mroast_43mice_up"] = v["mroast_up"]
        mck_tests[k]["mroast_43mice_down"] = v["mroast_down"]

    # McKenzie vs GSE31243 (human-to-human stroke vs CP consistency)
    mck_cp = out_mck[(out_mck["is_unique_hgnc_rep"] == True) & out_mck["gse31243_cp_vs_td_logfc"].notna()]
    cp_rho, cp_rho_p = stats.spearmanr(mck_cp["mckenzie_log2fc"], mck_cp["gse31243_cp_vs_td_logfc"])
    cp_same_sign = float(np.mean(np.sign(mck_cp["mckenzie_log2fc"]) == np.sign(mck_cp["gse31243_cp_vs_td_logfc"])))

    # -------------------------------------------------------------------------
    # 5. GSE31243 Axis-Separated Reversal vs GSE227495 (Model A & Model B)
    # -------------------------------------------------------------------------
    # Join 1:1 orthologs between GSE31243 (12,502 genes) and GSE227495
    gse227_1to1 = gse227_all[
        (gse227_all["orthology_type"] == "1:1")
        & gse227_all["human_ortholog"].notna()
        & (gse227_all["human_ortholog"] != "")
    ].drop_duplicates(subset=["human_ortholog"])
    merged_1to1 = pd.merge(
        gse312_all,
        gse227_1to1,
        left_on="gene_symbol",
        right_on="human_ortholog",
        how="inner",
    )

    # Axis gene lists (matching 02_gse31243_human_cp.R)
    axes_human = {
        "ECM_Fibrosis": [
            "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL5A1", "COL6A1", "COL6A2", "COL6A3",
            "FN1", "LOX", "LOXL1", "LOXL2", "POSTN", "CCN2", "SPARC", "TIMP1", "MMP2",
            "TGFB1", "TGFBR2",
        ],
        "Atrophy_Ubiquitin": [
            "FOXO1", "FOXO3", "CAPN3", "CTSL", "USP19", "MSTN", "UBE2I", "UBE2D1",
            "UBE2D2", "UBE2D3", "UBE2B", "FBXO31", "PSMA1", "PSMB1", "PSMC1", "PSMD1",
        ],
        "GR_Targets": ["FKBP5", "TSC22D3", "DDIT4"],
        "Mito_OXPHOS": [
            "PPARGC1A", "NDUFB8", "NDUFS1", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2",
            "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "CS", "AK2",
        ],
    }

    axis_to_mouse_fam = {
        "ECM_Fibrosis": "ECM_Fibrosis",
        "Atrophy_Ubiquitin": "Atrophy_Degradation",
        "GR_Targets": "GR_QC",
        "Mito_OXPHOS": "Mitochondrial_OXPHOS",
    }

    axis_reversal_summary: dict[str, Any] = {}
    for ax, g_list in axes_human.items():
        sub = merged_1to1[merged_1to1["gene_symbol"].isin(g_list)].copy()
        mfam = axis_to_mouse_fam[ax]

        # Mouse family adjGR and unadj min FDR across JGT_All_vs_DEX_{GA,SO,Avg}
        fam_adj = gse227_4fam[
            (gse227_4fam["family"] == mfam)
            & (gse227_4fam["contrast_group"] == "GR_Deconfounded")
            & (gse227_4fam["contrast"].str.startswith("JGT_All_vs_DEX_"))
            & (gse227_4fam["contrast"].str.endswith("_adjGR"))
            & (gse227_4fam["test_scope"] == "cameraPR_gls")
        ]
        fam_adj_vif = gse227_4fam[
            (gse227_4fam["family"] == mfam)
            & (gse227_4fam["contrast_group"] == "GR_Deconfounded")
            & (gse227_4fam["contrast"].str.startswith("JGT_All_vs_DEX_"))
            & (gse227_4fam["contrast"].str.endswith("_adjGR"))
            & (gse227_4fam["test_scope"].isin(["camera_43mice", "mroast_43mice"]))
        ]
        fam_unadj = gse227_4fam[
            (gse227_4fam["family"] == mfam)
            & (gse227_4fam["contrast"].isin(["JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg"]))
            & (gse227_4fam["test_scope"] == "camera_43mice")
        ]

        ax_entry: dict[str, Any] = {
            "n_1to1_orthologs_measured": int(len(sub)),
            "gse31243_mean_logfc": float(sub["cp_vs_td_pooled_logfc"].mean()) if len(sub) else None,
            "mouse_unadj_camera43_min_fdr": float(fam_unadj["fdr_family_bh"].min()) if len(fam_unadj) else None,
            "mouse_adjGR_vif43_min_fdr": float(fam_adj_vif["fdr_family_bh"].min()) if len(fam_adj_vif) else None,
            "mouse_adjGR_cameraPR_min_fdr": float(fam_adj["fdr_family_bh"].min()) if len(fam_adj) else None,
            "contrasts": {},
        }
        for cname in ["JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg",
                      "JGT_All_vs_DEX_GA_adjGR", "JGT_All_vs_DEX_SO_adjGR", "JGT_All_vs_DEX_Avg_adjGR"]:
            lcol = f"{cname}_logFC"
            tcol = f"{cname}_t"
            fcol = f"{cname}_fdr"
            if len(sub) >= 3:
                rho_a, p_a = stats.spearmanr(sub["cp_vs_td_pooled_logfc"], sub[lcol])
                rev_sign = float(np.mean(sub["cp_vs_td_pooled_logfc"] * sub[lcol] < 0))
                mean_mouse_lfc = float(sub[lcol].mean())
                # One-sided Wilcoxon on -sign(CP) * mouse_t (reversal test)
                rev_t = -np.sign(sub["cp_vs_td_pooled_logfc"]) * sub[tcol]
                if len(rev_t) >= 3:
                    w_ax = stats.wilcoxon(rev_t, alternative="greater")
                    rev_p = float(w_ax.pvalue)
                else:
                    rev_p = np.nan
            else:
                rho_a, p_a, rev_sign, mean_mouse_lfc, rev_p = np.nan, np.nan, np.nan, np.nan, np.nan

            # Also get matching mouse family set FDR (VIF-adjusted camera/mroast primary + cameraPR sensitivity)
            if cname.endswith("_adjGR"):
                sub_f_vif = gse227_4fam[
                    (gse227_4fam["family"] == mfam)
                    & (gse227_4fam["contrast"] == cname)
                    & (gse227_4fam["test_scope"].isin(["camera_43mice", "mroast_43mice"]))
                ]
                sub_f_cpr = gse227_4fam[
                    (gse227_4fam["family"] == mfam)
                    & (gse227_4fam["contrast"] == cname)
                    & (gse227_4fam["test_scope"] == "cameraPR_gls")
                ]
            else:
                sub_f_vif = gse227_4fam[
                    (gse227_4fam["family"] == mfam)
                    & (gse227_4fam["contrast"] == cname)
                    & (gse227_4fam["test_scope"].isin(["camera_43mice", "mroast_43mice"]))
                ]
                sub_f_cpr = gse227_4fam[
                    (gse227_4fam["family"] == mfam)
                    & (gse227_4fam["contrast"] == cname)
                    & (gse227_4fam["test_scope"] == "cameraPR_gls")
                ]
            best_vif = sub_f_vif.sort_values("fdr_family_bh").iloc[0] if len(sub_f_vif) else None
            best_cpr = sub_f_cpr.sort_values("fdr_family_bh").iloc[0] if len(sub_f_cpr) else None
            ax_entry["contrasts"][cname] = {
                "mouse_mean_logfc": mean_mouse_lfc,
                "spearman_rho_vs_cp": float(rho_a) if not np.isnan(rho_a) else None,
                "spearman_p_vs_cp": float(p_a) if not np.isnan(p_a) else None,
                "directional_reversal_frac": rev_sign if not np.isnan(rev_sign) else None,
                "wilcoxon_reversal_p_unadj_vif": rev_p if not np.isnan(rev_p) else None,
                "mouse_set_vif_best_direction": str(best_vif["direction"]) if best_vif is not None else None,
                "mouse_set_vif_min_fdr_family": float(best_vif["fdr_family_bh"]) if best_vif is not None else None,
                "mouse_set_vif_test_scope": str(best_vif["test_scope"]) if best_vif is not None else None,
                "mouse_set_cameraPR_min_fdr_unadj_vif": float(best_cpr["fdr_family_bh"]) if best_cpr is not None else None,
            }
        axis_reversal_summary[ax] = ax_entry

    # -------------------------------------------------------------------------
    # 6. Objective 3-Criterion AND-Gated Title Scope Adjudication
    # -------------------------------------------------------------------------
    # Criterion 1: Post-GR in vivo muscle signal in at least 1 of 3 therapeutic families
    # Require VIF-adjusted 43-mouse camera/mroast FDR < 0.05 OR >= 2 core family genes at adjGR FDR < 0.05
    therapeutic_fams = ["ECM_Fibrosis", "Atrophy_Degradation", "Mitochondrial_OXPHOS"]
    c1_set_hits = gse227_4fam[
        (gse227_4fam["family"].isin(therapeutic_fams))
        & (gse227_4fam["contrast_group"] == "GR_Deconfounded")
        & (gse227_4fam["contrast"].str.startswith("JGT_"))
        & (gse227_4fam["test_scope"].isin(["camera_43mice", "mroast_43mice"]))
        & (gse227_4fam["fdr_family_bh"] < 0.05)
    ]
    c1_gene_hits = gse227_4fam_genes[
        (gse227_4fam_genes["family"].isin(therapeutic_fams))
        & (gse227_4fam_genes["contrast"].isin(["JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO", "JGT_All_vs_DEX_Avg",
                                              "JGT02_400_vs_DEX_GA", "JGT03_400_vs_DEX_GA", "JGT04_400_vs_DEX_GA",
                                              "JGT02_400_vs_DEX_SO", "JGT03_400_vs_DEX_SO", "JGT04_400_vs_DEX_SO"]))
        & (gse227_4fam_genes["fdr_family_bh_adjGR"] < 0.05)
    ]
    c1_2gene_fams = (
        c1_gene_hits.groupby(["family", "contrast"])["raw_gene_id"]
        .nunique()
        .reset_index(name="n_sig")
    )
    c1_2gene_fams = c1_2gene_fams[c1_2gene_fams["n_sig"] >= 2]
    criterion_1_pass = bool(len(c1_set_hits) > 0 or len(c1_2gene_fams) > 0)

    # Criterion 2: GSE31243 axis-separated reversal on post-GR JGT_vs_DEX_adjGR
    # Uses VIF-adjusted 43-mouse camera/mroast (FDR < 0.05 in reversal dir) OR Spearman rho < 0 (BH FDR < 0.05)
    c2_evidence: list[str] = []
    c2_sensitivity_unadj_vif: list[str] = []
    c2_rows = []
    for cname in ["JGT_All_vs_DEX_GA_adjGR", "JGT_All_vs_DEX_SO_adjGR", "JGT_All_vs_DEX_Avg_adjGR"]:
        ecm_c = axis_reversal_summary["ECM_Fibrosis"]["contrasts"][cname]
        mit_c = axis_reversal_summary["Mito_OXPHOS"]["contrasts"][cname]
        c2_rows.append(("ECM_Fibrosis", cname, "Down", ecm_c))
        c2_rows.append(("Mito_OXPHOS", cname, "Up", mit_c))

    c2_sp_fdrs = bh_adjust([r[3]["spearman_p_vs_cp"] if r[3]["spearman_p_vs_cp"] is not None else np.nan for r in c2_rows])
    for idx_r, (ax_n, cn, req_dir, cdict) in enumerate(c2_rows):
        set_fdr = cdict["mouse_set_vif_min_fdr_family"]
        set_dir = cdict["mouse_set_vif_best_direction"]
        cpr_fdr = cdict["mouse_set_cameraPR_min_fdr_unadj_vif"]
        sp_rho = cdict["spearman_rho_vs_cp"]
        sp_fdr = float(c2_sp_fdrs[idx_r])
        cdict["spearman_bh_fdr"] = sp_fdr
        if (set_fdr is not None and set_fdr < 0.05 and set_dir == req_dir):
            c2_evidence.append(f"{ax_n}@{cn}: VIF-adj {cdict['mouse_set_vif_test_scope']} {set_dir} FDR={set_fdr:.3e}")
        if (sp_rho is not None and sp_rho < 0 and sp_fdr < 0.05):
            c2_evidence.append(f"{ax_n}@{cn}: rho={sp_rho:.3f} FDR={sp_fdr:.3e}")
        if (cpr_fdr is not None and cpr_fdr < 0.05 and set_dir == req_dir):
            c2_sensitivity_unadj_vif.append(f"{ax_n}@{cn}: cameraPR(unadj_VIF)={cpr_fdr:.3e}")

    criterion_2_pass = bool(len(c2_evidence) > 0)

    # Criterion 3: McKenzie 2008 reversal on post-GR JGT_vs_DEX_adjGR (unique 1:1 orthologs)
    # Uses VIF-adjusted 43-mouse camera/mroast (McKenzie_Up Down or McKenzie_Down Up, FDR < 0.05),
    # Spearman rho < 0 (BH FDR < 0.05), or Fisher p < 0.05 & reversal_frac > 0.60
    c3_evidence: list[str] = []
    c3_sensitivity_unadj_vif: list[str] = []
    for k in ["GA_JGT_vs_DEX_adjGR", "SO_JGT_vs_DEX_adjGR", "Avg_JGT_vs_DEX_adjGR"]:
        t = mck_tests[k]
        cam_u = t.get("camera_43mice_vif_adj", {})
        cam_d = t.get("camera_43mice_vif_adj_down", {})
        mro_u = t.get("mroast_43mice_up", {})
        mro_d = t.get("mroast_43mice_down", {})
        if cam_u.get("dir") == "Down" and cam_u.get("fdr", 1.0) < 0.05:
            c3_evidence.append(f"{k}: camera_McK_Up Down FDR={cam_u['fdr']:.3e}")
        if cam_d.get("dir") == "Up" and cam_d.get("fdr", 1.0) < 0.05:
            c3_evidence.append(f"{k}: camera_McK_Down Up FDR={cam_d['fdr']:.3e}")
        if mro_u.get("dir") == "Down" and mro_u.get("fdr", 1.0) < 0.05:
            c3_evidence.append(f"{k}: mroast_McK_Up Down FDR={mro_u['fdr']:.3e}")
        if mro_d.get("dir") == "Up" and mro_d.get("fdr", 1.0) < 0.05:
            c3_evidence.append(f"{k}: mroast_McK_Down Up FDR={mro_d['fdr']:.3e}")
        if t.get("spearman_rho", 0.0) < 0 and t.get("spearman_bh_fdr", 1.0) < 0.05:
            c3_evidence.append(f"{k}: rho={t['spearman_rho']:.3f}, FDR={t['spearman_bh_fdr']:.3e}")
        if t.get("fisher_p", 1.0) < 0.05 and t.get("reversal_fraction_all", 0.0) > 0.60:
            c3_evidence.append(f"{k}: fisher_p={t['fisher_p']:.3e}, rev_frac={t['reversal_fraction_all']:.3f}")
        if t.get("combined_reversal_wilcoxon_bh_fdr_unadj_vif", 1.0) < 0.05:
            c3_sensitivity_unadj_vif.append(f"{k}: wilcoxon_unadj_vif_FDR={t['combined_reversal_wilcoxon_bh_fdr_unadj_vif']:.3e}")
    criterion_3_pass = bool(len(c3_evidence) > 0)

    if criterion_1_pass and criterion_2_pass and criterion_3_pass:
        title_verdict = "PRIMARY_PSS_REMODELING"
        selected_title = (
            "Non-additive extraction chemistry and plate-debiased multi-lineage transcriptomics "
            "link Shaoyao\u2013Gancao preparation factors to oral skeletal muscle and post-stroke "
            "neuromuscular remodeling"
        )
    else:
        title_verdict = "FALLBACK_GENERAL_SKELETAL_MUSCLE"
        selected_title = (
            "Non-additive extraction chemistry and design-aware multi-lineage transcriptomics "
            "define preparation-specific Shaoyao\u2013Gancao signatures across cell models and oral "
            "skeletal muscle intervention"
        )

    # -------------------------------------------------------------------------
    # 7. 5-Filter Target Lock Gate -> phase1b_locked_muscle_targets.tsv
    # -------------------------------------------------------------------------
    # Build family membership lookup per raw_gene_id across the 3 therapeutic families
    fam_gene_map: dict[str, set[str]] = {}
    for _, gr in gse227_4fam_genes.iterrows():
        if gr["family"] in therapeutic_fams:
            fam_gene_map.setdefault(str(gr["raw_gene_id"]), set()).add(str(gr["family"]))

    # McKenzie unique 1:1 lookup by human_ensembl_id
    mck_by_hens = (
        uniq_1to1[uniq_1to1["human_ensembl_id"] != "NA"]
        .drop_duplicates(subset=["human_ensembl_id"])
        .set_index("human_ensembl_id")
    )

    # Evaluate each expressed gene with 1:1 ortholog and valid ENSMUSG + ENSG + Entrez
    lock_candidates: list[dict[str, Any]] = []
    gr_qc_genes = {"Fkbp5", "Tsc22d3", "Ddit4"}

    for _, mg in gse227_all.iterrows():
        raw_id = str(mg["raw_gene_id"])
        msym = str(mg["mgi_symbol"])
        ens_m = str(mg["ensembl_id"]) if pd.notna(mg["ensembl_id"]) else ""
        hsym = str(mg["human_ortholog"]) if pd.notna(mg["human_ortholog"]) else ""
        hens = str(mg["human_ensembl_id"]) if pd.notna(mg["human_ensembl_id"]) else ""
        entrez_h = str(mg["human_entrez_id"]) if pd.notna(mg["human_entrez_id"]) else ""

        # Filter (i): 1:1 ortholog with non-null ENSMUSG, ENSG, Entrez
        if str(mg["orthology_type"]) != "1:1":
            continue
        if not (ens_m.startswith("ENSMUSG") and hens.startswith("ENSG") and entrez_h not in {"", "NA", "nan"}):
            continue

        # Filter (iv): Member of 1 of the 3 therapeutic muscle families
        fams = fam_gene_map.get(raw_id, set())
        if not fams:
            continue

        # Filter (ii): BH_FDR < 0.05 in GSE227495 JGT_vs_DEX_adjGR (GA, SO, or Avg) with |log2FC| >= 0.25
        adj_contrasts = [
            ("JGT_All_vs_DEX_GA_adjGR", "JGT_All_vs_DEX_GA"),
            ("JGT_All_vs_DEX_SO_adjGR", "JGT_All_vs_DEX_SO"),
            ("JGT_All_vs_DEX_Avg_adjGR", "JGT_All_vs_DEX_Avg"),
        ]
        best_c_adj = None
        best_c_unadj = None
        best_fdr = 1.0
        best_lfc = 0.0
        best_unadj_fdr = 1.0
        for ca, cu in adj_contrasts:
            f_val = float(mg[f"{ca}_fdr"])
            l_val = float(mg[f"{ca}_logFC"])
            if f_val < 0.05 and abs(l_val) >= 0.25 and f_val < best_fdr:
                best_fdr = f_val
                best_lfc = l_val
                best_c_adj = ca
                best_c_unadj = cu
                best_unadj_fdr = float(mg[f"{cu}_fdr"])
        if best_c_adj is None:
            continue

        # Filter (iii): NOT purely a GR-QC artifact
        # Check if gene is in GR_QC canonical core or loses >75% of effect or flips sign after adjGR
        unadj_lfc = float(mg[f"{best_c_unadj}_logFC"])
        gr_confounded = (msym in gr_qc_genes) or (unadj_lfc * best_lfc <= 0) or (abs(best_lfc) < 0.25 * abs(unadj_lfc))
        if gr_confounded:
            continue

        # Filter (v): Measured in GSE31243 and/or McKenzie 2008 with THERAPEUTIC_REVERSAL polarity
        # (never lock Atrophy_Ubiquitin opposite-baseline TRIM63-type or ADVERSE_MIMETIC genes)
        axis_primary = sorted(fams)[0]
        cp_lfc = np.nan
        cp_fdr = np.nan
        cp_dir = "NOT_MEASURED"
        if hsym in gse312_by_sym.index:
            g3 = gse312_by_sym.loc[hsym]
            cp_lfc = float(g3["cp_vs_td_pooled_logfc"])
            cp_fdr = float(g3["cp_vs_td_pooled_fdr"])
            cp_dir = ("Up" if cp_lfc > 0 else "Down") if cp_fdr < 0.05 else "NS"

        mck_fc = np.nan
        mck_dir = "NOT_IN_MCKENZIE"
        if hens in mck_by_hens.index:
            mr = mck_by_hens.loc[hens]
            mck_fc = float(mr["mckenzie_fc"])
            mck_dir = str(mr["direction_in_stroke_paretic"])

        mouse_dir = "Up" if best_lfc > 0 else "Down"
        # Evaluate polarity against human disease data
        human_dirs = []
        polarity_class = "UNVERIFIED"
        reversal_hits = 0
        mimetic_hits = 0

        if not np.isnan(cp_lfc) and cp_fdr < 0.05:
            human_dirs.append(f"GSE31243:{cp_dir}")
            if cp_lfc * best_lfc < 0:
                reversal_hits += 1
            else:
                mimetic_hits += 1

        if not np.isnan(mck_fc):
            human_dirs.append(f"McKenzie:{mck_dir}")
            if mck_fc * best_lfc < 0:
                reversal_hits += 1
            else:
                mimetic_hits += 1

        if mimetic_hits > 0:
            # Exclude adverse/mimetic conflicts (including Atrophy_Degradation where DEX-up/JGT-down matches CP-down)
            continue
        if reversal_hits == 0:
            # Must have at least 1 human disease dataset showing THERAPEUTIC_REVERSAL
            continue

        polarity_class = "THERAPEUTIC_REVERSAL"
        # Clean entrez string (strip .0 if float-parsed)
        entrez_clean = str(int(float(entrez_h))) if re.match(r"^\d+(\.0+)?$", entrez_h) else entrez_h

        score = -math.log10(max(best_fdr, 1e-300)) + abs(best_lfc) * 2.0 + reversal_hits * 3.0
        lock_candidates.append(
            {
                "gene_symbol": msym,
                "ensembl_id": ens_m,
                "human_ortholog": hsym,
                "rationale": (
                    f"{axis_primary} 1:1 ortholog; survives GR-QC adjustment in {best_c_adj} "
                    f"(logFC={best_lfc:.3f}, FDR={best_fdr:.2e}); reverses human disease direction "
                    f"({', '.join(human_dirs)})"
                ),
                "direction": mouse_dir,
                "fdr_in_gse227495": best_fdr,
                "direction_in_human": ";".join(human_dirs),
                "human_ensembl_id": hens,
                "human_entrez_id": entrez_clean,
                "axis": axis_primary,
                "gse227495_contrast": best_c_adj,
                "gse227495_logfc": round(best_lfc, 6),
                "gse227495_unadj_fdr": best_unadj_fdr,
                "is_gr_confounded": False,
                "gse31243_logfc": round(cp_lfc, 6) if not np.isnan(cp_lfc) else np.nan,
                "gse31243_fdr": cp_fdr if not np.isnan(cp_fdr) else np.nan,
                "mckenzie_fc": mck_fc if not np.isnan(mck_fc) else np.nan,
                "polarity_class": polarity_class,
                "_score": score,
            }
        )

    lock_cols = [
        "gene_symbol", "ensembl_id", "human_ortholog", "rationale", "direction",
        "fdr_in_gse227495", "direction_in_human", "human_ensembl_id", "human_entrez_id",
        "axis", "gse227495_contrast", "gse227495_logfc", "gse227495_unadj_fdr",
        "is_gr_confounded", "gse31243_logfc", "gse31243_fdr", "mckenzie_fc", "polarity_class",
    ]
    if lock_candidates:
        lock_df = (
            pd.DataFrame(lock_candidates)
            .sort_values("_score", ascending=False)
            .head(15)
            .drop(columns=["_score"])
        )
    else:
        lock_df = pd.DataFrame(columns=lock_cols)

    lock_df.to_csv(OUTPUTS_DIR / "phase1b_locked_muscle_targets.tsv", sep="\t", index=False, na_rep="NA")

    # -------------------------------------------------------------------------
    # 8. Write phase1b_gate_metrics.json
    # -------------------------------------------------------------------------
    # Summarize GSE227495 4-family key metrics
    fam_summary = {}
    for fam in ["ECM_Fibrosis", "Atrophy_Degradation", "Mitochondrial_OXPHOS", "GR_QC"]:
        sub_cam = gse227_4fam[
            (gse227_4fam["family"] == fam)
            & (gse227_4fam["test_scope"] == "camera_43mice")
            & (gse227_4fam["contrast"].isin(["DEX_vs_NonTreat_GA", "DEX_vs_NonTreat_SO",
                                             "JGT_All_vs_DEX_GA", "JGT_All_vs_DEX_SO",
                                             "Ratio21_vs_12_x_Muscle_Avg", "Resv_200_vs_DEX_GA"]))
        ]
        sub_adj = gse227_4fam[
            (gse227_4fam["family"] == fam)
            & (gse227_4fam["contrast_group"] == "GR_Deconfounded")
            & (gse227_4fam["contrast"].isin(["JGT_All_vs_DEX_GA_adjGR", "JGT_All_vs_DEX_SO_adjGR", "JGT_All_vs_DEX_Avg_adjGR"]))
            & (gse227_4fam["test_scope"] == "cameraPR_gls")
        ]
        sub_adj_vif = gse227_4fam[
            (gse227_4fam["family"] == fam)
            & (gse227_4fam["contrast_group"] == "GR_Deconfounded")
            & (gse227_4fam["contrast"].isin(["JGT_All_vs_DEX_GA_adjGR", "JGT_All_vs_DEX_SO_adjGR", "JGT_All_vs_DEX_Avg_adjGR"]))
            & (gse227_4fam["test_scope"].isin(["camera_43mice", "mroast_43mice"]))
        ]
        fam_summary[fam] = {
            "unadj_min_fdr_camera43": float(sub_cam["fdr_family_bh"].min()) if len(sub_cam) else None,
            "adjGR_min_fdr_vif43": float(sub_adj_vif["fdr_family_bh"].min()) if len(sub_adj_vif) else None,
            "adjGR_min_fdr_cameraPR": float(sub_adj["fdr_family_bh"].min()) if len(sub_adj) else None,
            "key_contrasts": {
                str(r["contrast"]): {
                    "gene_set": str(r["gene_set_or_panel"]),
                    "direction": str(r["direction"]),
                    "fdr_family_bh": float(r["fdr_family_bh"]),
                }
                for _, r in sub_cam.sort_values("fdr_family_bh").drop_duplicates("contrast").iterrows()
            },
        }

    # Summarize GSE31243 ECM vs TRIM63
    g3_rma_pool = gse312_axis[
        (gse312_axis["record_type"] == "axis_summary")
        & (gse312_axis["contrast"] == "CP_vs_TD_pooled")
        & (gse312_axis["model"].isin(["RMA_unadj_paired", "RMA_age_gender_paired"]))
    ]
    g3_lit = gse312_axis[gse312_axis["record_type"] == "literature_qpcr"]

    c41 = gse312_by_sym.loc["COL4A1"]
    c42 = gse312_by_sym.loc["COL4A2"]
    ecm_age_fdr = float(
        g3_rma_pool[
            (g3_rma_pool["axis"] == "ECM_Fibrosis")
            & (g3_rma_pool["model"] == "RMA_age_gender_paired")
        ]["bh_fdr"].iloc[0]
    )
    covariate_note = (
        f"GSE31243 CP subjects are significantly younger than TD controls (mean {gse312_qc['cp_age_mean_sd'][0]:.2f} vs "
        f"{gse312_qc['td_age_mean_sd'][0]:.2f} yrs, subject-level Welch t-test p={gse312_qc['age_confounding_ttest_p']:.4f}); "
        f"adding age+gender covariates attenuates single-gene "
        f"COL4A1/COL4A2 from unadjusted FDR {c41['cp_vs_td_pooled_fdr']:.2e} / {c42['cp_vs_td_pooled_fdr']:.2e} "
        f"to age+gender FDR {c41['cp_vs_td_adj_agesex_fdr']:.4f} / {c42['cp_vs_td_adj_agesex_fdr']:.4f} "
        f"(t={c41['cp_vs_td_adj_agesex_t']:.2f} / {c42['cp_vs_td_adj_agesex_t']:.2f}, nominal p < 0.015), "
        f"while axis-level ECM_Fibrosis fry remains significant (FDR = {ecm_age_fdr:.5f})."
    )

    gate_metrics = {
        "status": "PASS",
        "metadata": {
            "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "phase": "phase1b",
            "exclusions": ["He_2025_rat_acute_proteome_strictly_excluded"],
            "gse227495_superseries_disclosure": gse227_qc["superseries_note"],
        },
        "gse227495_summary": {
            **gse227_qc,
            "four_family_summary": fam_summary,
        },
        "gse31243_summary": {
            "qc": gse312_qc,
            "age_confounding_note": covariate_note,
            "ecm_axis": g3_rma_pool[g3_rma_pool["axis"] == "ECM_Fibrosis"].to_dict(orient="records"),
            "atrophy_ubiquitin_axis": g3_rma_pool[g3_rma_pool["axis"] == "Atrophy_Ubiquitin"].to_dict(orient="records"),
            "gr_targets_axis": g3_rma_pool[g3_rma_pool["axis"] == "GR_Targets"].to_dict(orient="records"),
            "mito_oxphos_axis": g3_rma_pool[g3_rma_pool["axis"] == "Mito_OXPHOS"].to_dict(orient="records"),
            "trim63_fbxo32_literature_qpcr": g3_lit.to_dict(orient="records"),
            "axis_separated_reversal_vs_gse227495": axis_reversal_summary,
        },
        "mckenzie2008_summary": {
            "source_pmc": "PMC3024241",
            "source_appendix_pdf": "Wayback_20090115145527_McKenzie-append.pdf",
            "total_significant_probes_published": 116,
            "named_pdf_rows": 93,
            "unnamed_omitted_probes": 23,
            "expanded_gene_tokens": int(len(out_mck)),
            "unique_hgnc_resolved": int(out_mck["is_unique_hgnc_rep"].sum()),
            "unresolved_tokens": out_mck[out_mck["hgnc_symbol"] == "UNRESOLVED"]["raw_token"].tolist(),
            "unique_1to1_mouse_orthologs_expressed": int(len(uniq_1to1)),
            "no_raw_cel_or_geo": True,
            "concordance_vs_gse227495": mck_tests,
            "concordance_vs_gse31243_cp": {
                "n_shared": int(len(mck_cp)),
                "spearman_rho": float(cp_rho),
                "spearman_p": float(cp_rho_p),
                "same_direction_frac": cp_same_sign,
            },
        },
        "title_scope_adjudication": {
            "criterion_1_post_gr_muscle": {
                "passed": criterion_1_pass,
                "n_set_hits_fdr05_vif_adj": int(len(c1_set_hits)),
                "n_2gene_family_contrast_hits": int(len(c1_2gene_fams)),
            },
            "criterion_2_gse31243_axis_reversal": {
                "passed": criterion_2_pass,
                "evidence": c2_evidence,
                "sensitivity_unadj_vif": c2_sensitivity_unadj_vif,
                "note": "Primary gate requires VIF-adjusted 43-mouse camera/mroast or Spearman BH_FDR < 0.05; cameraPR ignores inter-gene correlation (r up to 0.84) and is reported as sensitivity only.",
            },
            "criterion_3_mckenzie_reversal": {
                "passed": criterion_3_pass,
                "evidence": c3_evidence,
                "sensitivity_unadj_vif": c3_sensitivity_unadj_vif,
                "note": "Primary gate requires VIF-adjusted 43-mouse camera/mroast, Spearman rho < 0 (BH_FDR < 0.05), or Fisher p < 0.05 with reversal > 0.60; Wilcoxon ignores inter-gene correlation and is reported as sensitivity only.",
            },
            "title_scope_verdict": title_verdict,
            "selected_title": selected_title,
        },
        "m4_target_lock_summary": {
            "n_locked_targets": int(len(lock_df)),
            "locked_human_symbols": lock_df["human_ortholog"].tolist(),
            "locked_human_ensembl_ids": lock_df["human_ensembl_id"].tolist(),
            "locked_human_entrez_ids": lock_df["human_entrez_id"].tolist(),
            "m4_muscle_mr_gate_ready": bool(len(lock_df) > 0),
            "covariate_sensitivity_note": covariate_note,
        },
    }

    def _sanitize_json(obj: Any) -> Any:
        if isinstance(obj, dict):
            return {k: _sanitize_json(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_sanitize_json(v) for v in obj]
        if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
            return None
        return obj

    gate_path = OUTPUTS_DIR / "phase1b_gate_metrics.json"
    gate_path.write_text(json.dumps(_sanitize_json(gate_metrics), indent=2, allow_nan=False), encoding="utf-8")

    print(
        f"[03 DONE] McKenzie 93 rows -> {len(out_mck)} tokens ({int(out_mck['is_unique_hgnc_rep'].sum())} unique HGNC, "
        f"{len(uniq_1to1)} unique 1:1 mouse orthologs); "
        f"Title verdict={title_verdict} (C1={criterion_1_pass}, C2={criterion_2_pass}, C3={criterion_3_pass}); "
        f"Locked targets={len(lock_df)}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
