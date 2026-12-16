#!/usr/bin/env python3
r"""
04_plate_l2_audit.py
Comprehensive 7-module Plate / Edge / Batch Audit across PC12 (162), C2C12 (192/183), and HepG2 (168):
  1. N_eff (effective independent dimension of 14 PROGENy residuals)
  2. Nested ANOVA variance decomposition (F_rep, F_pwr) with batch-adjusted sensitivity
  3. Out-of-sample Tech_Plate_PC1 projection (trained on non-Layout-9 plates -> Layout-9 L1 Welch t/p)
  4. L2 quadratic edge contrast: L2 - (L1 + L3)/2 across preparations and within-plate-prep units
  5. Seven same-layout zero-confounding gold-standard contrasts
  6. Exact-df plate-level DiD (explicitly using L3-L2 for HepG2 JGE08 due to JGE08_L1 n=1) + plate mixed-effects ICC + whole-plate LOO
  7. Within-treated L1 -> L2 -> L3 RIN>=7 monotonic check (with/without RIN<7 exclusion sensitivity)

Outputs:
  ./phase1a\outputs\plate_l2_audit_summary.tsv
"""
from __future__ import annotations

import os

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

PHASE1A_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase1a"))
PROC_DIR = PHASE1A_DIR / "data" / "processed"
SCORES_DIR = PROC_DIR / "transcriptome_scores"
RES_DIR = PHASE1A_DIR / "data" / "resources"
OUT_DIR = PHASE1A_DIR / "outputs"


def load_lineage(lineage: str):
    led = pd.read_csv(PROC_DIR / f"{lineage}_sample_ledger.tsv", sep="\t")
    pro = pd.read_csv(SCORES_DIR / f"{lineage}_PROGENy_scores.tsv", sep="\t").set_index("term_id")
    mkr = pd.read_csv(SCORES_DIR / f"{lineage}_marker_genes_logCPM.tsv", sep="\t").set_index("human_symbol")
    return led, pro, mkr


def compute_neff(pro: pd.DataFrame, led_sub: pd.DataFrame) -> float:
    Y = pro[led_sub["gsm"].tolist()].values  # P x N
    # Within-condition residuals
    groups = led_sub["group"].values
    R = np.zeros_like(Y)
    for g in np.unique(groups):
        idx = groups == g
        R[:, idx] = Y[:, idx] - Y[:, idx].mean(axis=1, keepdims=True)
    C = np.corrcoef(R)
    eigs = np.linalg.eigvalsh(C)
    eigs = np.maximum(eigs, 0.0)
    return float((eigs.sum() ** 2) / (eigs ** 2).sum())


def nested_f_decomp(pro: pd.DataFrame, led_sub: pd.DataFrame, lineage: str, scope: str,
                    use_batch: bool = False) -> list[dict]:
    df = led_sub.copy().reset_index(drop=True)
    gsms = df["gsm"].tolist()
    N = len(df)

    # Design matrices
    X_cond = pd.get_dummies(df["group"], drop_first=False, dtype=float).values
    if use_batch and df["batch"].nunique() > 1:
        X_b = pd.get_dummies(df["batch"], drop_first=True, dtype=float).values
        X0 = np.hstack([X_cond, X_b])
        if "is_rerun" in df.columns and df["is_rerun"].astype(bool).any():
            X0 = np.hstack([X0, df["is_rerun"].astype(float).values[:, None]])
        b_adj = "batch_fixed_A_D" if lineage == "C2C12" else "batch_fixed_A_C_plus_rerun"
    else:
        X0 = X_cond
        b_adj = "none_single_batch" if df["batch"].nunique() == 1 else "unadjusted_cross_batch"

    X_rep = pd.get_dummies(df["replicate_index"], drop_first=True, dtype=float).values
    X_plt = pd.get_dummies(df["candidate_physical_plate"], drop_first=True, dtype=float).values

    X1 = np.hstack([X0, X_rep])
    X2 = np.hstack([X1, X_plt])

    r0 = int(np.linalg.matrix_rank(X0))
    r1 = int(np.linalg.matrix_rank(X1))
    r2 = int(np.linalg.matrix_rank(X2))
    df_rep = r1 - r0
    df_pwr = r2 - r1
    df_err = N - r2

    def rss(X, y):
        coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ coef
        return float(np.dot(res, res))

    rows = []
    for pw in pro.index:
        y = pro.loc[pw, gsms].values.astype(float)
        rss0 = rss(X0, y)
        rss1 = rss(X1, y)
        rss2 = rss(X2, y)
        ms_err = rss2 / df_err
        f_rep = ((rss0 - rss1) / df_rep) / ms_err if df_rep > 0 else np.nan
        f_pwr = ((rss1 - rss2) / df_pwr) / ms_err if df_pwr > 0 else np.nan
        p_rep = float(stats.f.sf(f_rep, df_rep, df_err)) if df_rep > 0 else np.nan
        p_pwr = float(stats.f.sf(f_pwr, df_pwr, df_err)) if df_pwr > 0 else np.nan
        rows.append({
            "lineage": lineage, "dataset_scope": scope, "analysis_family": "ANOVA_F_rep_pwr",
            "target_id": "treated_layouts_2_to_9", "contrast_definition": "M1(rep)_vs_M0(cond)",
            "pathway_or_feature": pw, "batch_adjustment": b_adj,
            "n_units": N, "unit_type": "library",
            "estimate": (rss0 - rss1) / rss0 if rss0 > 0 else np.nan, "se": np.nan,
            "stat_type": "F_rep", "stat_value": f_rep, "df1": float(df_rep), "df2": float(df_err),
            "p_val": p_rep, "bh_q": np.nan, "n_pos_or_pass": pd.NA, "n_total": pd.NA,
            "boundary_flag": "JGE08_L1_n1_in_HepG2" if (lineage == "HepG2") else "OK",
            "notes": f"r0={r0},r1={r1},r2={r2}",
        })
        rows.append({
            "lineage": lineage, "dataset_scope": scope, "analysis_family": "ANOVA_F_rep_pwr",
            "target_id": "treated_layouts_2_to_9", "contrast_definition": "M2(plate)_vs_M1(rep)",
            "pathway_or_feature": pw, "batch_adjustment": b_adj,
            "n_units": N, "unit_type": "library",
            "estimate": (rss1 - rss2) / rss0 if rss0 > 0 else np.nan, "se": np.nan,
            "stat_type": "F_pwr", "stat_value": f_pwr, "df1": float(df_pwr), "df2": float(df_err),
            "p_val": p_pwr, "bh_q": np.nan, "n_pos_or_pass": pd.NA, "n_total": pd.NA,
            "boundary_flag": "JGE08_L1_n1_in_HepG2" if (lineage == "HepG2") else "OK",
            "notes": f"r0={r0},r1={r1},r2={r2}",
        })
    return rows


def tech_plate_pc1_oos(pro: pd.DataFrame, led_sub: pd.DataFrame, lineage: str, scope: str,
                        adjust_batch: bool = False) -> list[dict]:
    df = led_sub.copy().reset_index(drop=True)
    gsms = df["gsm"].tolist()
    Y = pro[gsms].values.copy()  # P x N

    # Optionally residualize batch before computing condition residuals
    if adjust_batch and df["batch"].nunique() > 1:
        # Residualize batch within (group) or simple batch additive effect across shared plates?
        # Fit y ~ C(group) + C(batch) and remove only batch effect from Y, and take residuals from full model
        X_g = pd.get_dummies(df["group"], drop_first=False, dtype=float).values
        X_b = pd.get_dummies(df["batch"], drop_first=True, dtype=float).values
        X = np.hstack([X_g, X_b])
        R = np.zeros_like(Y)
        Y_debatch = Y.copy()
        nb = X_b.shape[1]
        for p in range(Y.shape[0]):
            coef, _, _, _ = np.linalg.lstsq(X, Y[p], rcond=None)
            R[p] = Y[p] - X @ coef
            Y_debatch[p] = Y[p] - X_b @ coef[-nb:]
        Y_use = Y_debatch
        b_adj = "batch_residualized"
    else:
        groups = df["group"].values
        R = np.zeros_like(Y)
        for g in np.unique(groups):
            idx = groups == g
            R[:, idx] = Y[:, idx] - Y[:, idx].mean(axis=1, keepdims=True)
        Y_use = Y
        b_adj = "none_single_batch" if df["batch"].nunique() == 1 else "unadjusted"

    # Plate-averaged residuals on non-Layout-9 plates
    train_plates = sorted(df.loc[df["layout_index"] != 9, "candidate_physical_plate"].unique())
    R_plate = np.array([R[:, (df["candidate_physical_plate"] == k).values].mean(axis=1) for k in train_plates])
    R_plate_c = R_plate - R_plate.mean(axis=0, keepdims=True)
    _, S, Vt = np.linalg.svd(R_plate_c, full_matrices=False)
    var_exp = float((S[0] ** 2) / (S ** 2).sum())
    w1 = Vt[0]  # P-vector

    # Project raw (or debatched) L1 plate means onto w1
    l1_df = df[df["ordinal_level"] == "L1"]
    all_plates = sorted(df["candidate_physical_plate"].unique())
    plate_scores = {}
    plate_layout = {}
    plate_solvent = {}
    for k in all_plates:
        sub_k = l1_df[l1_df["candidate_physical_plate"] == k]
        if len(sub_k) == 0:
            continue
        idxs = [gsms.index(g) for g in sub_k["gsm"]]
        y_l1 = Y_use[:, idxs].mean(axis=1)
        plate_scores[k] = float(np.dot(y_l1, w1))
        plate_layout[k] = int(sub_k["layout_index"].iloc[0])
        plate_solvent[k] = sub_k["solvent"].iloc[0]

    l9_scores = np.array([v for k, v in plate_scores.items() if plate_layout[k] == 9])
    non9_scores = np.array([v for k, v in plate_scores.items() if plate_layout[k] != 9])
    eth_non9_scores = np.array([v for k, v in plate_scores.items() if plate_layout[k] in (6, 7, 8)])

    if l9_scores.mean() < non9_scores.mean():
        w1 = -w1
        plate_scores = {k: -v for k, v in plate_scores.items()}
        l9_scores = -l9_scores
        non9_scores = -non9_scores
        eth_non9_scores = -eth_non9_scores

    # Also compute L2 quad edge 14D vector correlation with w1
    l2_vec = []
    preps = sorted(df["preparation"].unique())
    for pw in pro.index:
        diffs = []
        for m in preps:
            sub_m = df[df["preparation"] == m]
            y1 = Y_use[list(pro.index).index(pw), [gsms.index(g) for g in sub_m.loc[sub_m["ordinal_level"] == "L1", "gsm"]]]
            y2 = Y_use[list(pro.index).index(pw), [gsms.index(g) for g in sub_m.loc[sub_m["ordinal_level"] == "L2", "gsm"]]]
            y3 = Y_use[list(pro.index).index(pw), [gsms.index(g) for g in sub_m.loc[sub_m["ordinal_level"] == "L3", "gsm"]]]
            if len(y1) > 0 and len(y2) > 0 and len(y3) > 0:
                diffs.append(y2.mean() - 0.5 * (y1.mean() + y3.mean()))
        l2_vec.append(np.mean(diffs))
    l2_vec = np.array(l2_vec)
    r_l2 = float(np.corrcoef(w1, l2_vec)[0, 1])
    cos_l2 = float(np.dot(w1, l2_vec) / (np.linalg.norm(w1) * np.linalg.norm(l2_vec)))

    def welch_row(target_id, grp_a, grp_b, cdef):
        t_res = stats.ttest_ind(grp_a, grp_b, equal_var=False)
        va, vb = np.var(grp_a, ddof=1), np.var(grp_b, ddof=1)
        na, nb = len(grp_a), len(grp_b)
        se = np.sqrt(va / na + vb / nb)
        df_w = ((va / na + vb / nb) ** 2) / (((va / na) ** 2) / (na - 1) + ((vb / nb) ** 2) / (nb - 1))
        return {
            "lineage": lineage, "dataset_scope": scope, "analysis_family": "Tech_Plate_PC1_OOS",
            "target_id": target_id, "contrast_definition": cdef,
            "pathway_or_feature": "Tech_Plate_PC1", "batch_adjustment": b_adj,
            "n_units": na + nb, "unit_type": "physical_plate",
            "estimate": float(grp_a.mean() - grp_b.mean()), "se": float(se),
            "stat_type": "welch_t", "stat_value": float(t_res.statistic), "df1": float(df_w), "df2": np.nan,
            "p_val": float(t_res.pvalue), "bh_q": np.nan,
            "n_pos_or_pass": na, "n_total": na + nb,
            "boundary_flag": "JGE08_L1_n1_in_HepG2" if lineage == "HepG2" else "OK",
            "notes": f"PC1_var={var_exp:.3f};r_L2={r_l2:.3f};cos_L2={cos_l2:.3f};L9_vals={np.round(l9_scores,3).tolist()}",
        }

    rows = [
        welch_row("Layout9_vs_eth", l9_scores, eth_non9_scores, "OOS_PC1_L1_Layout9_vs_Layouts6_8"),
        welch_row("Layout9_vs_all", l9_scores, non9_scores, "OOS_PC1_L1_Layout9_vs_all_non9"),
    ]
    return rows


def l2_quad_edge(pro: pd.DataFrame, led_sub: pd.DataFrame, lineage: str, scope: str,
                 unit_mode: str = "preparation", exclude_preps: tuple[str, ...] = ()) -> list[dict]:
    df = led_sub[~led_sub["preparation"].isin(exclude_preps)].copy()
    gsms = df["gsm"].tolist()
    deltas = []  # list of (unit_id, pathway -> val)
    if unit_mode == "preparation":
        units = sorted(df["preparation"].unique())
        for m in units:
            sub = df[df["preparation"] == m]
            g1 = sub.loc[sub["ordinal_level"] == "L1", "gsm"].tolist()
            g2 = sub.loc[sub["ordinal_level"] == "L2", "gsm"].tolist()
            g3 = sub.loc[sub["ordinal_level"] == "L3", "gsm"].tolist()
            if len(g1) == 0 or len(g2) == 0 or len(g3) == 0:
                continue
            d = pro[g2].mean(axis=1) - 0.5 * (pro[g1].mean(axis=1) + pro[g3].mean(axis=1))
            deltas.append(d)
        utype = "preparation"
        b_adj = "within_prep_contrast"
    else:
        # plate_prep: all 3 levels (L1, L2, L3) present on the SAME physical plate & batch!
        units = []
        for (plt, prep), sub in df.groupby(["candidate_physical_plate", "preparation"]):
            if sub["batch"].nunique() > 1:
                continue
            g1 = sub.loc[sub["ordinal_level"] == "L1", "gsm"].tolist()
            g2 = sub.loc[sub["ordinal_level"] == "L2", "gsm"].tolist()
            g3 = sub.loc[sub["ordinal_level"] == "L3", "gsm"].tolist()
            if len(g1) == 1 and len(g2) == 1 and len(g3) == 1:
                d = pro[g2[0]] - 0.5 * (pro[g1[0]] + pro[g3[0]])
                deltas.append(d)
                units.append(f"{plt}_{prep}")
        utype = "physical_plate"
        b_adj = "within_plate_diff"

    D = pd.DataFrame(deltas)
    M = len(D)
    rows = []
    for pw in pro.index:
        vals = D[pw].values
        t_res = stats.ttest_1samp(vals, 0.0)
        mean_v = float(vals.mean())
        se_v = float(vals.std(ddof=1) / np.sqrt(M))
        n_pos = int((vals > 0).sum())
        n_neg = int((vals < 0).sum())
        n_maj = n_pos if mean_v >= 0 else n_neg
        rows.append({
            "lineage": lineage, "dataset_scope": scope, "analysis_family": "L2_quad_edge",
            "target_id": f"{M}_{utype}s" + (f"_excl_{'_'.join(exclude_preps)}" if exclude_preps else ""),
            "contrast_definition": "L2-(L1+L3)/2",
            "pathway_or_feature": pw, "batch_adjustment": b_adj,
            "n_units": M, "unit_type": utype,
            "estimate": mean_v, "se": se_v,
            "stat_type": "t", "stat_value": float(t_res.statistic), "df1": float(M - 1), "df2": np.nan,
            "p_val": float(t_res.pvalue), "bh_q": np.nan,
            "n_pos_or_pass": n_maj, "n_total": M,
            "boundary_flag": "JGE08_L1_n1_excluded" if ("JGE08" in exclude_preps) else ("JGE08_L1_n1_in_HepG2" if lineage == "HepG2" else "OK"),
            "notes": f"n_pos={n_pos},n_neg={n_neg}",
        })
    return rows


def same_layout_contrasts(pro: pd.DataFrame, led: pd.DataFrame, lineage: str, scope: str) -> list[dict]:
    pairs = [
        (2, "JGW02", "JGW01"),
        (3, "JGW03", "JGW04"),
        (4, "JGW06", "JGW05"),
        (6, "JGE02", "JGE01"),
        (7, "JGE03", "JGE04"),
        (8, "JGE06", "JGE05"),
        (9, "JGE08", "JGE07"),
    ]
    rows = []
    for lay, pA, pB in pairs:
        sub = led[led["layout_index"] == lay]
        merged_flag = "merged_GSE227494_or_295069" if (lineage == "C2C12" and lay in (3, 7)) else "OK"
        if lineage == "HepG2" and lay == 9:
            merged_flag = "JGE08_L1_n1_use_L3_minus_L2"
        # Evaluate at L3, L2, L1 (paired by replicate_index on same physical plate & batch)
        for lvl in ("L3", "L2", "L1"):
            a_sub = sub[(sub["preparation"] == pA) & (sub["ordinal_level"] == lvl)]
            b_sub = sub[(sub["preparation"] == pB) & (sub["ordinal_level"] == lvl)]
            m_df = a_sub.merge(b_sub, on=["replicate_index", "batch"], suffixes=("_A", "_B"))
            if len(m_df) < 2:
                continue
            for pw in ("MAPK", "p53", "PI3K", "NFkB", "TGFb"):
                diffs = pro.loc[pw, m_df["gsm_A"]].values - pro.loc[pw, m_df["gsm_B"]].values
                t_res = stats.ttest_1samp(diffs, 0.0)
                n_u = len(diffs)
                rows.append({
                    "lineage": lineage, "dataset_scope": scope, "analysis_family": "same_layout_contrast",
                    "target_id": f"{pA}_vs_{pB}_{lvl}",
                    "contrast_definition": f"paired_within_plate_{pA}_{lvl}_minus_{pB}_{lvl}",
                    "pathway_or_feature": pw, "batch_adjustment": "within_plate_diff",
                    "n_units": n_u, "unit_type": "physical_plate",
                    "estimate": float(diffs.mean()), "se": float(diffs.std(ddof=1) / np.sqrt(n_u)),
                    "stat_type": "t", "stat_value": float(t_res.statistic), "df1": float(n_u - 1), "df2": np.nan,
                    "p_val": float(t_res.pvalue), "bh_q": np.nan,
                    "n_pos_or_pass": int((diffs > 0).sum() if diffs.mean() >= 0 else (diffs < 0).sum()),
                    "n_total": n_u, "boundary_flag": merged_flag,
                    "notes": f"Layout={lay}",
                })
    return rows


def plate_did_and_mixed(pro: pd.DataFrame, led_treated: pd.DataFrame, lineage: str, scope: str) -> list[dict]:
    rows = []

    def get_slope_vec(prep: str, pw: str, high_lvl: str, low_lvl: str, same_batch_only: bool = True) -> np.ndarray:
        sub = led_treated[led_treated["preparation"] == prep]
        hi = sub[sub["ordinal_level"] == high_lvl]
        lo = sub[sub["ordinal_level"] == low_lvl]
        keys = ["replicate_index", "batch"] if same_batch_only else ["replicate_index"]
        m = hi.merge(lo, on=keys, suffixes=("_hi", "_lo"))
        return pro.loc[pw, m["gsm_hi"]].values - pro.loc[pw, m["gsm_lo"]].values

    def two_prep_did(p1: str, p2: str, pw: str, hi: str, lo: str, bflag: str, note: str = ""):
        d1 = get_slope_vec(p1, pw, hi, lo)
        d2 = get_slope_vec(p2, pw, hi, lo)
        if len(d1) < 2 or len(d2) < 2:
            return
        n1, n2 = len(d1), len(d2)
        df_t = n1 + n2 - 2
        s_pool = np.sqrt(((n1 - 1) * np.var(d1, ddof=1) + (n2 - 1) * np.var(d2, ddof=1)) / df_t)
        se = s_pool * np.sqrt(1.0 / n1 + 1.0 / n2)
        est = float(d1.mean() - d2.mean())
        t_val = est / se if se > 0 else np.nan
        p_val = float(2.0 * stats.t.sf(abs(t_val), df_t))
        rows.append({
            "lineage": lineage, "dataset_scope": scope, "analysis_family": "plate_DiD",
            "target_id": f"{p1}_vs_{p2}",
            "contrast_definition": f"({p1}_{hi}-{lo})-({p2}_{hi}-{lo})",
            "pathway_or_feature": pw, "batch_adjustment": "within_plate_diff",
            "n_units": n1 + n2, "unit_type": "physical_plate",
            "estimate": est, "se": float(se), "stat_type": "t", "stat_value": float(t_val),
            "df1": float(df_t), "df2": np.nan, "p_val": p_val, "bh_q": np.nan,
            "n_pos_or_pass": pd.NA, "n_total": n1 + n2, "boundary_flag": bflag,
            "notes": note or f"n1={n1},n2={n2}",
        })

    def four_prep_int_did(cid: str, p_ec: str, p_ei: str, p_wc: str, p_wi: str,
                          pw: str, hi: str, lo: str, bflag: str):
        # (p_ei - p_ec) - (p_wi - p_wc), e.g., (JGE08 - JGE04) - (JGW08 - JGW04)
        vecs = [get_slope_vec(p, pw, hi, lo) for p in (p_ei, p_ec, p_wi, p_wc)]
        if any(len(v) < 2 for v in vecs):
            return
        ns = [len(v) for v in vecs]
        df_t = sum(ns) - 4
        ss = sum((n - 1) * np.var(v, ddof=1) for n, v in zip(ns, vecs))
        s2_pool = ss / df_t
        se = np.sqrt(s2_pool * sum(1.0 / n for n in ns))
        est = float((vecs[0].mean() - vecs[1].mean()) - (vecs[2].mean() - vecs[3].mean()))
        t_val = est / se if se > 0 else np.nan
        p_val = float(2.0 * stats.t.sf(abs(t_val), df_t))
        rows.append({
            "lineage": lineage, "dataset_scope": scope, "analysis_family": "plate_DiD",
            "target_id": cid,
            "contrast_definition": f"[({p_ei}-{p_ec})-({p_wi}-{p_wc})]_{hi}_minus_{lo}",
            "pathway_or_feature": pw, "batch_adjustment": "within_plate_diff",
            "n_units": sum(ns), "unit_type": "physical_plate",
            "estimate": est, "se": float(se), "stat_type": "t", "stat_value": float(t_val),
            "df1": float(df_t), "df2": np.nan, "p_val": p_val, "bh_q": np.nan,
            "n_pos_or_pass": pd.NA, "n_total": sum(ns), "boundary_flag": bflag,
            "notes": f"ns={ns}",
        })

    for pw in ("MAPK", "p53", "PI3K", "NFkB", "TGFb"):
        # For HepG2 JGE08, JGE08_L1 n=1 -> MUST use L3 - L2!
        hi_j8, lo_j8, bf_j8 = ("L3", "L2", "JGE08_L1_n1_use_L3_minus_L2") if lineage == "HepG2" else ("L3", "L1", "OK")
        two_prep_did("JGE08", "JGE04", pw, hi_j8, lo_j8, bf_j8)
        two_prep_did("JGE08", "JGE01", pw, hi_j8, lo_j8, bf_j8)
        two_prep_did("JGE08", "JGE05", pw, hi_j8, lo_j8, bf_j8)
        two_prep_did("JGE08", "JGW08", pw, hi_j8, lo_j8, bf_j8)
        two_prep_did("JGE04", "JGE01", pw, "L3", "L1", "OK")
        two_prep_did("JGW08", "JGW04", pw, "L3", "L1", "OK")
        two_prep_did("JGW03", "JGW04", pw, "L3", "L1", "merged_GSE227494_or_295069" if lineage == "C2C12" else "OK")
        two_prep_did("JGE03", "JGE04", pw, "L3", "L1", "merged_GSE227494_or_295069" if lineage == "C2C12" else "OK")

        # 4-prep interaction DiDs
        four_prep_int_did("interaction_1_2", "JGE04", "JGE08", "JGW04", "JGW08", pw, hi_j8, lo_j8, bf_j8)
        four_prep_int_did("interaction_1_1", "JGE03", "JGE07", "JGW03", "JGW07", pw, "L3", "L1",
                          "merged_GSE227494_or_295069" if lineage == "C2C12" else "OK")
        four_prep_int_did("interaction_2_1", "JGE02", "JGE06", "JGW02", "JGW06", pw, "L3", "L1", "OK")

    # Physical-plate Mixed-Effects ICC & Whole-Plate LOO for MAPK & p53
    import warnings
    from statsmodels.tools.sm_exceptions import ConvergenceWarning
    for pw in ("MAPK", "p53", "TGFb", "NFkB"):
        df_m = led_treated[["gsm", "group", "batch", "candidate_physical_plate"]].copy()
        df_m["y"] = pro.loc[pw, df_m["gsm"]].values
        df_m["gb"] = df_m["group"].astype(str) + "__B" + df_m["batch"].astype(str)
        formula = "y ~ C(gb)" if df_m["batch"].nunique() > 1 else "y ~ C(group)"
        icc = np.nan
        var_plate, var_resid = np.nan, np.nan
        for meth in ("powell", "lbfgs", "bfgs"):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", ConvergenceWarning)
                    md = smf.mixedlm(formula, df_m, groups=df_m["candidate_physical_plate"])
                    mdf = md.fit(reml=True, method=meth)
                if mdf.converged:
                    var_plate = max(0.0, float(mdf.cov_re.iloc[0, 0]))
                    var_resid = float(mdf.scale)
                    icc = var_plate / (var_plate + var_resid) if (var_plate + var_resid) > 0 else 0.0
                    break
            except Exception:
                continue

        # Whole-plate LOO on JGE08 vs JGE04 L3-L1 (or L3-L2 in HepG2) DiD
        hi_j8, lo_j8 = ("L3", "L2") if lineage == "HepG2" else ("L3", "L1")
        plates = sorted(df_m["candidate_physical_plate"].unique())
        loo_ests = []
        for plt_drop in plates:
            sub_loo = led_treated[led_treated["candidate_physical_plate"] != plt_drop]
            def slp(pr):
                s = sub_loo[sub_loo["preparation"] == pr]
                m = s[s["ordinal_level"] == hi_j8].merge(s[s["ordinal_level"] == lo_j8], on=["replicate_index", "batch"], suffixes=("_hi", "_lo"))
                return pro.loc[pw, m["gsm_hi"]].values - pro.loc[pw, m["gsm_lo"]].values
            d_a, d_b = slp("JGE08"), slp("JGE04")
            if len(d_a) >= 1 and len(d_b) >= 1:
                loo_ests.append(float(d_a.mean() - d_b.mean()))
        same_sign = int(sum((e < 0) == (np.mean(loo_ests) < 0) for e in loo_ests)) if loo_ests else 0
        rows.append({
            "lineage": lineage, "dataset_scope": scope, "analysis_family": "mixed_model_plate_ICC",
            "target_id": "plate_random_intercept_and_LOO",
            "contrast_definition": f"REML_plate_ICC_and_LOO_JGE08_vs_JGE04_{hi_j8}-{lo_j8}",
            "pathway_or_feature": pw,
            "batch_adjustment": "batch_fixed" if df_m["batch"].nunique() > 1 else "none_single_batch",
            "n_units": len(plates), "unit_type": "physical_plate",
            "estimate": icc, "se": np.nan, "stat_type": "ICC", "stat_value": icc,
            "df1": float(len(plates) - 1), "df2": np.nan, "p_val": np.nan, "bh_q": np.nan,
            "n_pos_or_pass": same_sign, "n_total": len(loo_ests),
            "boundary_flag": "JGE08_L1_n1_use_L3_minus_L2" if lineage == "HepG2" else "OK",
            "notes": f"var_plate={var_plate:.4f},var_resid={var_resid:.4f},LOO_range=[{min(loo_ests):.3f},{max(loo_ests):.3f}]" if loo_ests else "",
        })
    return rows


def rin7_monotonic_checks(pro: pd.DataFrame, mkr: pd.DataFrame, led_treated: pd.DataFrame,
                          lineage: str, scope: str) -> list[dict]:
    rows = []
    # Restrict to treated samples with RIN >= 7.0 in Table S4 (and sensitivity with all treated)
    # Note: for HepG2, reruns (is_rerun==True) do not have post-rerun RIN in S4; exclude them in strict RIN>=7 check
    df = led_treated.copy()
    if "rin_is_original_pre_rerun" in df.columns:
        rin_pass = (df["rin"] >= 7.0) & (~df["is_rerun"].astype(bool))
    else:
        rin_pass = df["rin"] >= 7.0
    df_rin7 = df[rin_pass].copy()
    lvl_num = {"L1": 1.0, "L2": 2.0, "L3": 3.0}
    df_rin7["dose_ord"] = df_rin7["ordinal_level"].map(lvl_num)
    df["dose_ord"] = df["ordinal_level"].map(lvl_num)

    # Pooled within-prep ordinal dose trend (adjusting for preparation and batch)
    features = [("PROGENy", pw, pro.loc[pw]) for pw in ("MAPK", "p53", "TGFb", "NFkB")]
    for g in ("CHAC1", "TRIB3", "TSC22D3", "KCNQ2", "KCNQ3", "KCNQ5", "KCNA3", "CDKN1A", "NFE2L2"):
        if g in mkr.index:
            features.append(("Gene", g, mkr.loc[g]))

    for ftype, fname, ser in features:
        for mode, sub_df, bflag in [
            ("RIN>=7_strict", df_rin7, "RIN_lt_7_excluded"),
            ("all_treated_incl_RIN<7", df, "OK"),
        ]:
            sub = sub_df.copy()
            sub["y"] = ser[sub["gsm"]].values
            # OLS with preparation + batch fixed effects
            formula = "y ~ dose_ord + C(preparation) + C(batch)" if sub["batch"].nunique() > 1 else "y ~ dose_ord + C(preparation)"
            fit = smf.ols(formula, data=sub).fit()
            est = float(fit.params["dose_ord"])
            se = float(fit.bse["dose_ord"])
            t_v = float(fit.tvalues["dose_ord"])
            p_v = float(fit.pvalues["dose_ord"])
            # Also count prep-level monotonic direction concordance (L3_mean > L1_mean)
            pm = sub.groupby(["preparation", "ordinal_level"])["y"].mean().unstack()
            valid_p = pm.dropna(subset=["L1", "L3"])
            n_conc = int(((valid_p["L3"] - valid_p["L1"]) * np.sign(est) > 0).sum())
            rows.append({
                "lineage": lineage, "dataset_scope": scope, "analysis_family": "rin7_monotonic",
                "target_id": f"{mode}_pooled_trend",
                "contrast_definition": "L1->L2->L3_ordinal_trend",
                "pathway_or_feature": fname,
                "batch_adjustment": "batch_fixed" if sub["batch"].nunique() > 1 else "none_single_batch",
                "n_units": len(sub), "unit_type": "library",
                "estimate": est, "se": se, "stat_type": "t", "stat_value": t_v,
                "df1": float(fit.df_resid), "df2": np.nan, "p_val": p_v, "bh_q": np.nan,
                "n_pos_or_pass": n_conc, "n_total": len(valid_p),
                "boundary_flag": bflag,
                "notes": f"ftype={ftype};n_libs={len(sub)};preps={len(valid_p)}",
            })
    return rows


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    all_rows = []

    # --------------------------------------------------------------------------
    # 1. PC12 (v50_126 treated & full_144 treated)
    # --------------------------------------------------------------------------
    pc_led, pc_pro, pc_mkr = load_lineage("PC12")
    pc_144 = pc_led[pc_led["is_jgt_treated"]].copy()
    pc_126 = pc_144[pc_144["series"] == "GSE298414"].copy()

    for scope, sub in [("PC12_v50_126", pc_126), ("PC12_full_144", pc_144)]:
        neff = compute_neff(pc_pro, sub)
        all_rows.append({
            "lineage": "PC12", "dataset_scope": scope, "analysis_family": "N_eff",
            "target_id": "all_14_pathways", "contrast_definition": "(sum_eig)^2/sum(eig^2)",
            "pathway_or_feature": "all_14", "batch_adjustment": "none_single_batch",
            "n_units": len(sub), "unit_type": "pathway_eigen",
            "estimate": neff, "se": np.nan, "stat_type": "N_eff", "stat_value": neff,
            "df1": 14.0, "df2": np.nan, "p_val": np.nan, "bh_q": np.nan,
            "n_pos_or_pass": pd.NA, "n_total": 14, "boundary_flag": "OK",
            "notes": f"Verified effective dim across {len(sub)} treated PC12 libraries",
        })
        all_rows.extend(nested_f_decomp(pc_pro, sub, "PC12", scope, use_batch=False))
        all_rows.extend(tech_plate_pc1_oos(pc_pro, sub, "PC12", scope, adjust_batch=False))
        all_rows.extend(l2_quad_edge(pc_pro, sub, "PC12", scope, unit_mode="preparation"))
        all_rows.extend(l2_quad_edge(pc_pro, sub, "PC12", scope, unit_mode="plate_prep"))

    all_rows.extend(same_layout_contrasts(pc_pro, pc_144, "PC12", "PC12_full_162"))
    all_rows.extend(plate_did_and_mixed(pc_pro, pc_144, "PC12", "PC12_full_144"))
    all_rows.extend(rin7_monotonic_checks(pc_pro, pc_mkr, pc_144, "PC12", "PC12_full_144"))

    # --------------------------------------------------------------------------
    # 2. C2C12 (144 treated across Batches A-D)
    # --------------------------------------------------------------------------
    c2_led, c2_pro, c2_mkr = load_lineage("C2C12")
    c2_144 = c2_led[c2_led["is_jgt_treated"]].copy()
    neff_c2 = compute_neff(c2_pro, c2_144)
    all_rows.append({
        "lineage": "C2C12", "dataset_scope": "C2C12_treated_144", "analysis_family": "N_eff",
        "target_id": "all_14_pathways", "contrast_definition": "(sum_eig)^2/sum(eig^2)",
        "pathway_or_feature": "all_14", "batch_adjustment": "none_single_batch",
        "n_units": len(c2_144), "unit_type": "pathway_eigen",
        "estimate": neff_c2, "se": np.nan, "stat_type": "N_eff", "stat_value": neff_c2,
        "df1": 14.0, "df2": np.nan, "p_val": np.nan, "bh_q": np.nan,
        "n_pos_or_pass": pd.NA, "n_total": 14, "boundary_flag": "merged_GSE227494_or_295069",
        "notes": "144 treated C2C12 libraries across Batches A-D",
    })
    all_rows.extend(nested_f_decomp(c2_pro, c2_144, "C2C12", "C2C12_treated_144", use_batch=True))
    all_rows.extend(tech_plate_pc1_oos(c2_pro, c2_144, "C2C12", "C2C12_treated_144", adjust_batch=True))
    all_rows.extend(l2_quad_edge(c2_pro, c2_144, "C2C12", "C2C12_treated_144", unit_mode="preparation"))
    all_rows.extend(l2_quad_edge(c2_pro, c2_144, "C2C12", "C2C12_treated_144", unit_mode="plate_prep"))
    all_rows.extend(same_layout_contrasts(c2_pro, c2_144, "C2C12", "C2C12_treated_144"))
    all_rows.extend(plate_did_and_mixed(c2_pro, c2_144, "C2C12", "C2C12_treated_144"))
    all_rows.extend(rin7_monotonic_checks(c2_pro, c2_mkr, c2_144, "C2C12", "C2C12_treated_144"))

    # --------------------------------------------------------------------------
    # 3. HepG2 (141 treated across Batches A-C + reruns, missing 9-2-6, 9-3-2, 9-3-6)
    # --------------------------------------------------------------------------
    hp_led, hp_pro, hp_mkr = load_lineage("HepG2")
    hp_141 = hp_led[hp_led["is_jgt_treated"]].copy()
    neff_hp = compute_neff(hp_pro, hp_141)
    all_rows.append({
        "lineage": "HepG2", "dataset_scope": "HepG2_treated_141", "analysis_family": "N_eff",
        "target_id": "all_14_pathways", "contrast_definition": "(sum_eig)^2/sum(eig^2)",
        "pathway_or_feature": "all_14", "batch_adjustment": "none_single_batch",
        "n_units": len(hp_141), "unit_type": "pathway_eigen",
        "estimate": neff_hp, "se": np.nan, "stat_type": "N_eff", "stat_value": neff_hp,
        "df1": 14.0, "df2": np.nan, "p_val": np.nan, "bh_q": np.nan,
        "n_pos_or_pass": pd.NA, "n_total": 14, "boundary_flag": "JGE08_L1_n1_in_HepG2",
        "notes": "141 treated HepG2 libraries (missing 9-2-6, 9-3-2, 9-3-6)",
    })
    all_rows.extend(nested_f_decomp(hp_pro, hp_141, "HepG2", "HepG2_treated_141", use_batch=True))
    all_rows.extend(tech_plate_pc1_oos(hp_pro, hp_141, "HepG2", "HepG2_treated_141", adjust_batch=True))
    all_rows.extend(l2_quad_edge(hp_pro, hp_141, "HepG2", "HepG2_treated_141", unit_mode="preparation"))
    all_rows.extend(l2_quad_edge(hp_pro, hp_141, "HepG2", "HepG2_treated_141", unit_mode="preparation", exclude_preps=("JGE08",)))
    all_rows.extend(l2_quad_edge(hp_pro, hp_141, "HepG2", "HepG2_treated_141", unit_mode="plate_prep"))
    all_rows.extend(same_layout_contrasts(hp_pro, hp_141, "HepG2", "HepG2_treated_141"))
    all_rows.extend(plate_did_and_mixed(hp_pro, hp_141, "HepG2", "HepG2_treated_141"))
    all_rows.extend(rin7_monotonic_checks(hp_pro, hp_mkr, hp_141, "HepG2", "HepG2_treated_141"))

    out_df = pd.DataFrame(all_rows)
    # Apply BH-FDR within (lineage, dataset_scope, analysis_family)
    out_df["bh_q"] = np.nan
    for (_, _, _), idx in out_df.groupby(["lineage", "dataset_scope", "analysis_family"]).groups.items():
        sub_p = out_df.loc[idx, "p_val"]
        valid = sub_p.notna()
        if valid.sum() > 0:
            _, qv, _, _ = multipletests(sub_p[valid].values, method="fdr_bh")
            out_df.loc[sub_p[valid].index, "bh_q"] = qv

    out_path = OUT_DIR / "plate_l2_audit_summary.tsv"
    out_df.to_csv(out_path, sep="\t", index=False, na_rep="NA")
    print(f"[04_plate_l2_audit] Wrote {len(out_df)} rows to {out_path}")

    # Print key benchmark cross-checks
    pc_v50 = out_df[out_df["dataset_scope"] == "PC12_v50_126"]
    print("  PC12_v50 N_eff:", round(float(pc_v50.loc[pc_v50["analysis_family"] == "N_eff", "estimate"].iloc[0]), 4))
    for tid in ("Layout9_vs_eth", "Layout9_vs_all"):
        r = pc_v50[(pc_v50["analysis_family"] == "Tech_Plate_PC1_OOS") & (pc_v50["target_id"] == tid)].iloc[0]
        print(f"  PC12_v50 {tid}: t={r['stat_value']:.3f}, p={r['p_val']:.4g}")
    for pw in ("MAPK", "p53", "PI3K"):
        r = pc_v50[(pc_v50["analysis_family"] == "L2_quad_edge") & (pc_v50["unit_type"] == "preparation") & (pc_v50["pathway_or_feature"] == pw)].iloc[0]
        print(f"  PC12_v50 L2 {pw}: est={r['estimate']:+.4f}, t={r['stat_value']:+.2f}, p={r['p_val']:.3e}, {r['n_pos_or_pass']}/{r['n_total']}")
    pc_did = out_df[(out_df["lineage"] == "PC12") & (out_df["analysis_family"] == "plate_DiD") & (out_df["pathway_or_feature"] == "MAPK")]
    for tid in ("JGE08_vs_JGE04", "JGE08_vs_JGE01", "JGE08_vs_JGE05", "interaction_1_2"):
        r = pc_did[pc_did["target_id"] == tid].iloc[0]
        print(f"  PC12 MAPK DiD {tid}: est={r['estimate']:+.4f}, t({r['df1']:.0f})={r['stat_value']:+.2f}, p={r['p_val']:.4f}")


if __name__ == "__main__":
    main()
