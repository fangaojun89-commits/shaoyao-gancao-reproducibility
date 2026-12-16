#!/usr/bin/env python3
r"""
02_hplc_nonadditivity.py
Formal 3-replicate HPLC chemical non-additivity analysis from Figshare 30962618.v4:
  - Parses rep_1/rep_2/rep_3 rows directly from 7.Quantitative Analysis(JGE).xlsx & 8.Quantitative Analysis(JGW).xlsx
  - Recomputes JGE Oxypaeoniflorin from Area / 2688.0441 / Con * 1000 (fixing rep_2 PR typo 53.4 -> 55.70)
  - Translates Figshare inverted GR:PR labels -> canonical PR:GR
  - Computes 3-replicate IEM_expected, Welch t-test, BH-FDR (63 compound tests + 12 TOTAL_PR/TOTAL_GR + 6 log(Gly/Pae))
  - Computes independent-herb propagated log(Gly/Pae) Welch t-tests and Table 2 yield-weight sensitivity
  - Exports:
      1) ./phase1a\outputs\hplc_nonadditivity_3rep.tsv
      2) ./phase1a\data\processed\hplc_chem_covariates.tsv
      3) ./phase1a\data\processed\hplc_3rep_long.tsv
"""
from __future__ import annotations

import os

from pathlib import Path
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

PHASE1A_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase1a"))
FIGSHARE_DIR = PHASE1A_DIR / "data" / "figshare"
PROCESSED_DIR = PHASE1A_DIR / "data" / "processed"
OUT_DIR = PHASE1A_DIR / "outputs"

PR_MARKERS = [
    "Oxypaeoniflorin",
    "Catechin",
    "Methyl gallate",
    "Paeoniflorin",
    "Albiflorin",
    "Pentagalloylglucose",
    "Benzoylpaeoniflorin",
]
GR_MARKERS = [
    "Glycyrrhizin",
    "Isoliquiritin apioside",
    "Isoliquiritin",
    "Liquiritigenin",
]
ALL_MARKERS = PR_MARKERS + GR_MARKERS

# PMC12988177 Table 3 mass-weighted extract mixture proportions (10.0 g total crude herb basis)
TABLE3_WEIGHTS = {
    ("JGW", "2:1"): (0.67, 0.33),
    ("JGW", "1:1"): (0.51, 0.49),
    ("JGW", "1:2"): (0.34, 0.66),
    ("JGE", "2:1"): (0.67, 0.33),
    ("JGE", "1:1"): (0.50, 0.50),
    ("JGE", "1:2"): (0.33, 0.67),
}

# Sensitivity: unrounded Table 2 yields (g/kg): PR_W=191.3, GR_W=185.6, PR_E=196.2, GR_E=195.4
def _table2_weights():
    def w(m_pr, y_pr, m_gr, y_gr):
        a, b = m_pr * y_pr, m_gr * y_gr
        return a / (a + b), b / (a + b)
    return {
        ("JGW", "2:1"): w(2, 191.3, 1, 185.6),
        ("JGW", "1:1"): w(1, 191.3, 1, 185.6),
        ("JGW", "1:2"): w(1, 191.3, 2, 185.6),
        ("JGE", "2:1"): w(2, 196.2, 1, 195.4),
        ("JGE", "1:1"): w(1, 196.2, 1, 195.4),
        ("JGE", "1:2"): w(1, 196.2, 2, 195.4),
    }

TABLE2_WEIGHTS = _table2_weights()

# PMC12988177 Table 7 PC12 IC20 (ug/mL; '>500' capped at 500.0, censored=True)
PC12_IC20 = {
    "JGW01": (155.5, False),
    "JGW02": (182.8, False),
    "JGW03": (264.0, False),
    "JGW04": (500.0, True),
    "JGW05": (500.0, True),
    "JGW06": (363.7, False),
    "JGW07": (500.0, True),
    "JGW08": (500.0, True),
    "JGE01": (207.7, False),
    "JGE02": (180.9, False),
    "JGE03": (174.3, False),
    "JGE04": (158.3, False),
    "JGE05": (140.3, False),
    "JGE06": (267.2, False),
    "JGE07": (228.3, False),
    "JGE08": (181.1, False),
}


def map_sample_label(solvent: str, raw_name: str) -> tuple[str, str]:
    """Translate Figshare GR:PR strings to canonical PR:GR ratio and extract code."""
    s = str(raw_name).strip()
    if s.startswith("PR("):
        ratio = "3:0"
        idx = "01"
    elif "GR:PR=1:2" in s:
        ratio = "2:1"
        idx = "02"
    elif "GR:PR=1:1" in s:
        ratio = "1:1"
        idx = "03"
    elif "GR:PR=2:1" in s:
        ratio = "1:2"
        idx = "04"
    elif s.startswith("GR"):
        ratio = "0:3"
        idx = "05"
    else:
        raise ValueError(f"Unrecognized sample label: {s!r}")
    return f"{solvent}{idx}", ratio


def parse_quant_workbook(xlsx_path: Path, sheet_name: str, solvent: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb[sheet_name]
    rows = []
    cur_compound = None
    cur_slope_oxy = 2688.0441  # origin slope from JGE R5:R10
    r = 1
    while r <= ws.max_row:
        v2 = ws.cell(r, 2).value
        if v2 == "Sample name":
            cur_compound = str(ws.cell(r + 1, 2).value).strip()
            r += 1
            continue
        if v2 in ("rep_1", "rep_2", "rep_3"):
            rep_num = int(v2.split("_")[1])
            for k in range(1, 6):
                rr = r + k
                sname = ws.cell(rr, 2).value
                if sname is None:
                    continue
                extract, ratio = map_sample_label(solvent, str(sname))
                con = ws.cell(rr, 7).value
                area = ws.cell(rr, 8).value
                content = ws.cell(rr, 10).value

                if cur_compound == "Oxypaeoniflorin" and solvent == "JGE":
                    if isinstance(area, (int, float)) and isinstance(con, (int, float)) and con > 0:
                        val = float(area) / cur_slope_oxy / float(con) * 1000.0
                    else:
                        val = 0.0
                else:
                    if isinstance(content, (int, float)):
                        val = float(content)
                    else:
                        val = 0.0

                rows.append({
                    "solvent": solvent,
                    "extract": extract,
                    "ratio": ratio,
                    "compound": cur_compound,
                    "rep": rep_num,
                    "con_ug_ml": float(con) if isinstance(con, (int, float)) else np.nan,
                    "area": float(area) if isinstance(area, (int, float)) else np.nan,
                    "value_mg_g": val,
                })
            r += 6
            continue
        r += 1

    df = pd.DataFrame(rows)
    # Add Oxypaeoniflorin = 0.0 for JGW (absent / ND)
    if solvent == "JGW" and "Oxypaeoniflorin" not in df["compound"].unique():
        extra = []
        for extract, ratio in [("JGW01", "3:0"), ("JGW02", "2:1"), ("JGW03", "1:1"), ("JGW04", "1:2"), ("JGW05", "0:3")]:
            for rep_num in (1, 2, 3):
                extra.append({
                    "solvent": "JGW",
                    "extract": extract,
                    "ratio": ratio,
                    "compound": "Oxypaeoniflorin",
                    "rep": rep_num,
                    "con_ug_ml": np.nan,
                    "area": np.nan,
                    "value_mg_g": 0.0,
                })
        df = pd.concat([df, pd.DataFrame(extra)], ignore_index=True)
    return df


def welch_satterthwaite_3term(m_cem, v_cem, n_cem, m_g, v_g, n_g, m_p, v_p, n_p):
    diff = m_cem - (m_g - m_p)
    se2 = v_cem / n_cem + v_g / n_g + v_p / n_p
    se = np.sqrt(se2)
    t_stat = diff / se
    denom = ((v_cem / n_cem) ** 2) / (n_cem - 1) + ((v_g / n_g) ** 2) / (n_g - 1) + ((v_p / n_p) ** 2) / (n_p - 1)
    df = (se2 ** 2) / denom
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df)
    return diff, t_stat, df, p_val


def welch_df(a: np.ndarray, b: np.ndarray) -> float:
    va = np.var(a, ddof=1)
    vb = np.var(b, ddof=1)
    na, nb = len(a), len(b)
    num = (va / na + vb / nb) ** 2
    den = ((va / na) ** 2) / (na - 1) + ((vb / nb) ** 2) / (nb - 1)
    return float(num / den) if den > 0 else float(na + nb - 2)


def run_nonadditivity(df_long: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    # Build pivot per (solvent, extract, ratio, rep) -> compound
    piv = df_long.pivot_table(index=["solvent", "extract", "ratio", "rep"], columns="compound", values="value_mg_g")
    piv["TOTAL_PR"] = piv[PR_MARKERS].sum(axis=1)
    piv["TOTAL_GR"] = piv[GR_MARKERS].sum(axis=1)

    # Verify JGW 3:0 paeoniflorin 81.96 +/- 14.22 & JGE Oxypaeoniflorin 54.60 +/- 1.13
    jgw_pae = piv.loc[("JGW", "JGW01", "3:0"), "Paeoniflorin"].values
    assert abs(jgw_pae.mean() - 81.9612) < 0.05 and abs(jgw_pae.std(ddof=1) - 14.2229) < 0.05, f"JGW 3:0 Pae mismatch: {jgw_pae}"
    jge_oxy = piv.loc[("JGE", "JGE01", "3:0"), "Oxypaeoniflorin"].values
    assert abs(jge_oxy.mean() - 54.5993) < 0.05 and abs(jge_oxy.std(ddof=1) - 1.1347) < 0.05, f"JGE 3:0 Oxy mismatch: {jge_oxy}"

    records = []
    # Precompute Gly/Pae ratios & log(Gly/Pae) tests per CEM extract
    gly_pae_info = {}
    for solv in ("JGW", "JGE"):
        pr_code = f"{solv}01"
        gr_code = f"{solv}05"
        for idx, ratio in [("02", "2:1"), ("03", "1:1"), ("04", "1:2")]:
            cem_code = f"{solv}{idx}"
            w_pr, w_gr = TABLE3_WEIGHTS[(solv, ratio)]
            gly_cem = piv.loc[(solv, cem_code, ratio), "Glycyrrhizin"].values
            pae_cem = piv.loc[(solv, cem_code, ratio), "Paeoniflorin"].values
            gly_03 = piv.loc[(solv, gr_code, "0:3"), "Glycyrrhizin"].values
            pae_30 = piv.loc[(solv, pr_code, "3:0"), "Paeoniflorin"].values

            ratio_cem = float(gly_cem.mean() / pae_cem.mean())
            ratio_iem = float((w_gr * gly_03.mean()) / (w_pr * pae_30.mean()))

            log_cem = np.log(gly_cem / pae_cem)
            log_g = np.log(w_gr * gly_03)
            log_p = np.log(w_pr * pae_30)
            diff_log, t_log, df_log, p_log = welch_satterthwaite_3term(
                log_cem.mean(), np.var(log_cem, ddof=1), len(log_cem),
                log_g.mean(), np.var(log_g, ddof=1), len(log_g),
                log_p.mean(), np.var(log_p, ddof=1), len(log_p),
            )
            gly_pae_info[(solv, cem_code)] = {
                "ratio": ratio,
                "Gly_Pae_ratio": ratio_cem,
                "Gly_Pae_ratio_iem": ratio_iem,
                "log_Gly_Pae_cem_mean": float(log_cem.mean()),
                "log_Gly_Pae_cem_sd": float(np.std(log_cem, ddof=1)),
                "log_Gly_Pae_iem_mean": float(log_g.mean() - log_p.mean()),
                "log_Gly_Pae_iem_sd": float(np.sqrt(np.var(log_g, ddof=1) + np.var(log_p, ddof=1))),
                "log_Gly_Pae_diff": float(diff_log),
                "log_Gly_Pae_t": float(t_log),
                "log_Gly_Pae_df": float(df_log),
                "log_Gly_Pae_p": float(p_log),
            }

            # Individual compounds + TOTAL_PR + TOTAL_GR
            for comp in ALL_MARKERS + ["TOTAL_PR", "TOTAL_GR"]:
                if solv == "JGW" and comp == "Oxypaeoniflorin":
                    continue  # 10 quantified compounds in JGW vs 11 in JGE
                cem_vals = piv.loc[(solv, cem_code, ratio), comp].values
                if comp in PR_MARKERS or comp == "TOTAL_PR":
                    iem_vals = w_pr * piv.loc[(solv, pr_code, "3:0"), comp].values
                    w_pr2, w_gr2 = TABLE2_WEIGHTS[(solv, ratio)]
                    iem_vals_t2 = w_pr2 * piv.loc[(solv, pr_code, "3:0"), comp].values
                else:
                    iem_vals = w_gr * piv.loc[(solv, gr_code, "0:3"), comp].values
                    w_pr2, w_gr2 = TABLE2_WEIGHTS[(solv, ratio)]
                    iem_vals_t2 = w_gr2 * piv.loc[(solv, gr_code, "0:3"), comp].values

                t_res = stats.ttest_ind(cem_vals, iem_vals, equal_var=False)
                df_w = welch_df(cem_vals, iem_vals)
                t_res2 = stats.ttest_ind(cem_vals, iem_vals_t2, equal_var=False)

                cem_m, cem_s = float(cem_vals.mean()), float(cem_vals.std(ddof=1))
                iem_m, iem_s = float(iem_vals.mean()), float(iem_vals.std(ddof=1))
                d_abs = cem_m - iem_m
                d_pct = (d_abs / iem_m * 100.0) if iem_m > 0 else np.nan
                d_pct2 = ((cem_m - float(iem_vals_t2.mean())) / float(iem_vals_t2.mean()) * 100.0) if iem_vals_t2.mean() > 0 else np.nan

                test_family = "compound_63" if comp in ALL_MARKERS else "total_12"
                records.append({
                    "extract": cem_code,
                    "solvent": solv,
                    "ratio": ratio,
                    "compound": comp,
                    "unit": "mg/g_dry_extract",
                    "test_family": test_family,
                    "CEM_mean": cem_m,
                    "CEM_sd": cem_s,
                    "IEM_expected": iem_m,
                    "IEM_sd": iem_s,
                    "diff_abs": d_abs,
                    "diff_pct": d_pct,
                    "t_stat": float(t_res.statistic),
                    "df_welch": df_w,
                    "p_val": float(t_res.pvalue),
                    "bh_q": np.nan,
                    "Gly_Pae_ratio": ratio_cem,
                    "Gly_Pae_ratio_iem": ratio_iem,
                    "log_Gly_Pae_diff": float(diff_log),
                    "log_Gly_Pae_p": float(p_log),
                    "diff_pct_table2_sens": d_pct2,
                    "p_val_table2_sens": float(t_res2.pvalue),
                })

            # Add LOG_GLY_PAE row
            ginfo = gly_pae_info[(solv, cem_code)]
            records.append({
                "extract": cem_code,
                "solvent": solv,
                "ratio": ratio,
                "compound": "LOG_GLY_PAE",
                "unit": "ln(Gly/Pae)",
                "test_family": "log_gly_pae_6",
                "CEM_mean": ginfo["log_Gly_Pae_cem_mean"],
                "CEM_sd": ginfo["log_Gly_Pae_cem_sd"],
                "IEM_expected": ginfo["log_Gly_Pae_iem_mean"],
                "IEM_sd": ginfo["log_Gly_Pae_iem_sd"],
                "diff_abs": ginfo["log_Gly_Pae_diff"],
                "diff_pct": (ginfo["Gly_Pae_ratio"] - ginfo["Gly_Pae_ratio_iem"]) / ginfo["Gly_Pae_ratio_iem"] * 100.0,
                "t_stat": ginfo["log_Gly_Pae_t"],
                "df_welch": ginfo["log_Gly_Pae_df"],
                "p_val": ginfo["log_Gly_Pae_p"],
                "bh_q": np.nan,
                "Gly_Pae_ratio": ginfo["Gly_Pae_ratio"],
                "Gly_Pae_ratio_iem": ginfo["Gly_Pae_ratio_iem"],
                "log_Gly_Pae_diff": ginfo["log_Gly_Pae_diff"],
                "log_Gly_Pae_p": ginfo["log_Gly_Pae_p"],
                "diff_pct_table2_sens": np.nan,
                "p_val_table2_sens": np.nan,
            })

    res_df = pd.DataFrame(records)
    # Apply BH-FDR separately within each test_family (compound_63, total_12, log_gly_pae_6)
    for fam in res_df["test_family"].unique():
        mask = res_df["test_family"] == fam
        _, qvals, _, _ = multipletests(res_df.loc[mask, "p_val"].values, method="fdr_bh")
        res_df.loc[mask, "bh_q"] = qvals

    # Build 16-preparation composition table (mg/g) for downstream 3-5D chemical covariates
    prep_rows = []
    mean_piv = piv.groupby(level=[0, 1, 2]).mean()
    for solv in ("JGW", "JGE"):
        pr_means = mean_piv.loc[(solv, f"{solv}01", "3:0")]
        gr_means = mean_piv.loc[(solv, f"{solv}05", "0:3")]
        # 01-05 directly assayed
        for idx, ratio, ext_method in [("01", "3:0", "PR"), ("02", "2:1", "CEM"), ("03", "1:1", "CEM"), ("04", "1:2", "CEM"), ("05", "0:3", "GR")]:
            prep = f"{solv}{idx}"
            row = {"preparation": prep, "solvent": solv, "extraction": ext_method, "ratio_PR_GR": ratio, "assayed_hplc": True}
            for m in ALL_MARKERS:
                row[m] = float(mean_piv.loc[(solv, prep, ratio), m])
            prep_rows.append(row)
        # 06-08 IEM from Table 3 weights
        for idx, ratio in [("06", "2:1"), ("07", "1:1"), ("08", "1:2")]:
            prep = f"{solv}{idx}"
            w_pr, w_gr = TABLE3_WEIGHTS[(solv, ratio)]
            row = {"preparation": prep, "solvent": solv, "extraction": "IEM", "ratio_PR_GR": ratio, "assayed_hplc": False}
            for m in ALL_MARKERS:
                row[m] = float(w_pr * pr_means[m] if m in PR_MARKERS else w_gr * gr_means[m])
            prep_rows.append(row)

    comp_df = pd.DataFrame(prep_rows)
    comp_df["TOTAL_PR_mg_g"] = comp_df[PR_MARKERS].sum(axis=1)
    comp_df["TOTAL_GR_mg_g"] = comp_df[GR_MARKERS].sum(axis=1)
    comp_df["TOTAL_11_mg_g"] = comp_df[ALL_MARKERS].sum(axis=1)
    comp_df["log_Gly_Pae_mg"] = np.log((comp_df["Glycyrrhizin"] + 1.0) / (comp_df["Paeoniflorin"] + 1.0))
    lipo_cols = ["Oxypaeoniflorin", "Pentagalloylglucose", "Benzoylpaeoniflorin",
                 "Isoliquiritin apioside", "Isoliquiritin", "Liquiritigenin"]
    comp_df["etoh_lipo_frac"] = comp_df[lipo_cols].sum(axis=1) / comp_df["TOTAL_11_mg_g"]
    comp_df["IC20_PC12_capped500"] = comp_df["preparation"].map(lambda p: PC12_IC20[p][0])
    comp_df["IC20_PC12_censored"] = comp_df["preparation"].map(lambda p: PC12_IC20[p][1])

    # Expand across PC12 (4/20/100) and C2C12/HepG2 (20/100/500) to verify SVD & VIF
    cov_rows = []
    for lineage, doses in [("PC12", [4.0, 20.0, 100.0]), ("C2C12", [20.0, 100.0, 500.0]), ("HepG2", [20.0, 100.0, 500.0])]:
        for _, r in comp_df.iterrows():
            for lvl, dose in zip(["L1", "L2", "L3"], doses):
                cov_rows.append({
                    "lineage": lineage,
                    "preparation": r["preparation"],
                    "solvent": r["solvent"],
                    "extraction": r["extraction"],
                    "ratio_PR_GR": r["ratio_PR_GR"],
                    "ordinal_level": lvl,
                    "dose_ug_ml": dose,
                    "PR_load_ug_mL": r["TOTAL_PR_mg_g"] * (dose / 1000.0),
                    "GR_load_ug_mL": r["TOTAL_GR_mg_g"] * (dose / 1000.0),
                    "log_Gly_Pae_mg": r["log_Gly_Pae_mg"],
                    "etoh_lipo_frac": r["etoh_lipo_frac"],
                    "dose_over_IC20": (dose / r["IC20_PC12_capped500"]) if lineage == "PC12" else np.nan,
                    "IC20_PC12_capped500": r["IC20_PC12_capped500"],
                    "IC20_PC12_censored": r["IC20_PC12_censored"],
                })
    cov_df = pd.DataFrame(cov_rows)
    return res_df, cov_df


def verify_identifiability(cov_df: pd.DataFrame, df_16: pd.DataFrame) -> dict:
    # Check 11-compound collinearity rank & cond
    X11 = df_16[ALL_MARKERS].values
    X11_std = (X11 - X11.mean(axis=0)) / X11.std(axis=0)
    sv11 = np.linalg.svd(X11_std, compute_uv=False)
    rank11 = int(np.sum(sv11 > 1e-10))
    cond11 = float(sv11[0] / sv11[-1]) if sv11[-1] > 0 else float("inf")

    def svd_vif(sub, cols):
        X = sub[cols].values
        Xs = (X - X.mean(axis=0)) / X.std(axis=0, ddof=0)
        sv = np.linalg.svd(Xs, compute_uv=False)
        cond = float(sv[0] / sv[-1])
        vifs = dict(zip(cols, np.diag(np.linalg.inv(np.corrcoef(Xs, rowvar=False))).tolist()))
        return cond, vifs

    pc12_cond, pc12_vifs = svd_vif(
        cov_df[cov_df["lineage"] == "PC12"],
        ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac", "dose_over_IC20"],
    )
    c4d_cond, c4d_vifs = svd_vif(
        cov_df[cov_df["lineage"] == "C2C12"],
        ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac"],
    )
    return {
        "rank_11_compounds": rank11,
        "cond_11_compounds": cond11,
        "pc12_5d_cond": pc12_cond,
        "pc12_5d_max_vif": max(pc12_vifs.values()),
        "c2c12_hepg2_4d_cond": c4d_cond,
        "c2c12_hepg2_4d_max_vif": max(c4d_vifs.values()),
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    df_jge = parse_quant_workbook(FIGSHARE_DIR / "7.Quantitative Analysis(JGE).xlsx", "JGE", "JGE")
    df_jgw = parse_quant_workbook(FIGSHARE_DIR / "8.Quantitative Analysis(JGW).xlsx", "JGW", "JGW")
    df_long = pd.concat([df_jgw, df_jge], ignore_index=True)
    df_long.to_csv(PROCESSED_DIR / "hplc_3rep_long.tsv", sep="\t", index=False)

    res_df, cov_df = run_nonadditivity(df_long)
    res_df.to_csv(OUT_DIR / "hplc_nonadditivity_3rep.tsv", sep="\t", index=False)
    cov_df.to_csv(PROCESSED_DIR / "hplc_chem_covariates.tsv", sep="\t", index=False)

    # Also build 16-prep mean table for identifiability check
    piv16 = df_long.pivot_table(index=["solvent", "extract", "ratio"], columns="compound", values="value_mg_g").reset_index()
    # Add 06-08 for 16-row rank check
    rows16 = []
    for solv in ("JGW", "JGE"):
        pr = piv16[(piv16["solvent"] == solv) & (piv16["extract"] == f"{solv}01")].iloc[0]
        gr = piv16[(piv16["solvent"] == solv) & (piv16["extract"] == f"{solv}05")].iloc[0]
        for idx in ("01", "02", "03", "04", "05"):
            rows16.append(piv16[(piv16["solvent"] == solv) & (piv16["extract"] == f"{solv}{idx}")].iloc[0][ALL_MARKERS].to_dict())
        for ratio in ("2:1", "1:1", "1:2"):
            w_pr, w_gr = TABLE3_WEIGHTS[(solv, ratio)]
            rows16.append({m: (w_pr * pr[m] if m in PR_MARKERS else w_gr * gr[m]) for m in ALL_MARKERS})
    ident = verify_identifiability(cov_df, pd.DataFrame(rows16))

    c63 = res_df[res_df["test_family"] == "compound_63"]
    n_sig05 = int((c63["bh_q"] < 0.05).sum())
    n_sig10 = int((c63["bh_q"] < 0.10).sum())
    print(f"[02_hplc_nonadditivity] 63 compound tests: {n_sig05}/63 BH_q<0.05, {n_sig10}/63 BH_q<0.10")
    print(f"[02_hplc_nonadditivity] Identifiability: 11-comp rank={ident['rank_11_compounds']}, "
          f"PC12 5D cond={ident['pc12_5d_cond']:.2f} (max VIF={ident['pc12_5d_max_vif']:.2f}), "
          f"C2C12/HepG2 4D cond={ident['c2c12_hepg2_4d_cond']:.2f} (max VIF={ident['c2c12_hepg2_4d_max_vif']:.2f})")
    assert n_sig05 == 32, f"Expected 32/63 at BH_q<0.05, got {n_sig05}"


if __name__ == "__main__":
    main()
