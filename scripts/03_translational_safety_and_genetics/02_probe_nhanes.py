import os
#!/usr/bin/env python3
"""
02_probe_nhanes.py
Phase 2 Probe 2 (Module A - US Population Epidemiology Arm):
Downloads and analyzes 4 strictly non-overlapping CDC NHANES cycles (2011-March 2020):
  - 2011-2012 (_G, 2.0 yr weight)
  - 2013-2014 (_H, 2.0 yr weight)
  - 2015-2016 (_I, 2.0 yr weight)
  - 2017-March 2020 Pre-Pandemic (P_, 3.2 yr weight)
Explicit exclusions:
  - Excluded 2017-2018 (_J) to avoid unadjusted overlap with 2017-March 2020 (P_).
  - Excluded 2021-2023 (_L) due to uncalibrated post-pandemic survey weights and missing RXQ_RX.
  - CHARLS is strictly excluded (not used); uses authentic laboratory serum potassium (LBXSKSI, mmol/L).
Computes:
  1. Unweighted N and Kish weighted effective N across adults aged >=20 with valid MCQ160F, LBXSKSI, WTMEC > 0.
  2. Survey-weighted Stroke (MCQ160F) x K-depleting Diuretic (thiazide/loop) x Serum K (LBXSKSI) crosstabs
     (hypokalemia <3.5 mmol/L, low-normal <3.8 mmol/L, mean K, age>=65, eGFR<60).
  3. Survey-weighted multivariable logistic (hypokalemia) and linear (serum K) regressions with
     PSU-clustered robust SEs (SDMVSTRA x SDMVPSU), adjusting for age, sex, race/ethnicity, eGFR,
     K-sparing diuretics, and ACEi/ARB use.
Outputs:
  - phase2_probes/outputs/probe_nhanes.json
  - phase2_probes/outputs/nhanes_stroke_diuretic_k_summary.tsv
  - phase2_probes/outputs/nhanes_regression_models.tsv
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm

BASE_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase2_probes"))
DATA_DIR = BASE_DIR / "data" / "nhanes"
OUT_DIR = BASE_DIR / "outputs"
TIMEOUT = 45
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; AcademicEpidemiologyAudit/1.0)"}

CYCLES = [
    {
        "label": "2011-2012 (_G)",
        "year_dir": "2011",
        "years": 2.0,
        "wt_col": "WTMEC2YR",
        "files": {"DEMO": "DEMO_G.xpt", "BIOPRO": "BIOPRO_G.xpt", "MCQ": "MCQ_G.xpt", "RXQ": "RXQ_RX_G.xpt"},
    },
    {
        "label": "2013-2014 (_H)",
        "year_dir": "2013",
        "years": 2.0,
        "wt_col": "WTMEC2YR",
        "files": {"DEMO": "DEMO_H.xpt", "BIOPRO": "BIOPRO_H.xpt", "MCQ": "MCQ_H.xpt", "RXQ": "RXQ_RX_H.xpt"},
    },
    {
        "label": "2015-2016 (_I)",
        "year_dir": "2015",
        "years": 2.0,
        "wt_col": "WTMEC2YR",
        "files": {"DEMO": "DEMO_I.xpt", "BIOPRO": "BIOPRO_I.xpt", "MCQ": "MCQ_I.xpt", "RXQ": "RXQ_RX_I.xpt"},
    },
    {
        "label": "2017-March 2020 (P_)",
        "year_dir": "2017",
        "years": 3.2,
        "wt_col": "WTMECPRP",
        "files": {"DEMO": "P_DEMO.xpt", "BIOPRO": "P_BIOPRO.xpt", "MCQ": "P_MCQ.xpt", "RXQ": "P_RXQ_RX.xpt"},
    },
]
TOTAL_YEARS = sum(c["years"] for c in CYCLES)  # 9.2 years

# Standardized generic drug token lists (case-insensitive substring matching on RXDDRUG)
K_DEPLETING_THIAZIDE = (
    "HYDROCHLOROTHIAZIDE", "CHLORTHALIDONE", "INDAPAMIDE", "METOLAZONE",
    "CHLOROTHIAZIDE", "BENDROFLUMETHIAZIDE", "METHYCLOTHIAZIDE", "POLYTHIAZIDE",
)
K_DEPLETING_LOOP = ("FUROSEMIDE", "TORSEMIDE", "BUMETANIDE", "ETHACRYNIC")
K_SPARING_DIURETIC = ("SPIRONOLACTONE", "TRIAMTERENE", "AMILORIDE", "EPLERENONE")
ACEI_ARB = (
    "LISINOPRIL", "ENALAPRIL", "RAMIPRIL", "BENAZEPRIL", "QUINAPRIL", "FOSINOPRIL",
    "CAPTOPRIL", "PERINDOPRIL", "TRANDOLAPRIL", "MOEXIPRIL",
    "LOSARTAN", "VALSARTAN", "IRBESARTAN", "OLMESARTAN", "CANDESARTAN", "TELMISARTAN", "AZILSARTAN", "EPROSARTAN",
)
K_SUPPLEMENT = ("POTASSIUM CHLORIDE", "POTASSIUM CITRATE", "POTASSIUM BICARBONATE", "POTASSIUM GLUCONATE")


def download_xpt(year_dir: str, fname: str, skip_download: bool) -> Path:
    dest = DATA_DIR / fname
    if dest.is_file() and dest.stat().st_size > 1024:
        return dest
    if skip_download:
        raise FileNotFoundError(f"--skip-download specified but missing cached file: {dest}")
    url = f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year_dir}/DataFiles/{fname}"
    r = requests.get(url, timeout=TIMEOUT, headers=HEADERS, stream=True)
    r.raise_for_status()
    tmp = dest.with_suffix(".xpt.part")
    with tmp.open("wb") as fh:
        for chunk in r.iter_content(chunk_size=131072):
            if chunk:
                fh.write(chunk)
    head = tmp.read_bytes()[:40]
    if b"HEADER RECORD" not in head:
        tmp.unlink(missing_ok=True)
        raise ValueError(f"Downloaded file from {url} is not a valid SAS XPT transport file")
    tmp.replace(dest)
    return dest


def decode_str_series(s: pd.Series) -> pd.Series:
    def _conv(x):
        if isinstance(x, bytes):
            return x.decode("latin1", errors="ignore").strip().upper()
        if pd.isna(x):
            return ""
        return str(x).strip().upper()
    return s.map(_conv)


def ckd_epi_2021_egfr(scr_mg_dl: np.ndarray, age: np.ndarray, is_female: np.ndarray) -> np.ndarray:
    """2021 race-free CKD-EPI creatinine eGFR (mL/min/1.73m^2)."""
    kappa = np.where(is_female, 0.7, 0.9)
    alpha = np.where(is_female, -0.241, -0.302)
    ratio = scr_mg_dl / kappa
    min_r = np.minimum(ratio, 1.0)
    max_r = np.maximum(ratio, 1.0)
    sex_mult = np.where(is_female, 1.012, 1.0)
    return 142.0 * (min_r ** alpha) * (max_r ** -1.200) * (0.9938 ** age) * sex_mult


def load_cycle(cyc: dict, skip_download: bool) -> pd.DataFrame:
    paths = {k: download_xpt(cyc["year_dir"], fn, skip_download) for k, fn in cyc["files"].items()}
    demo = pd.read_sas(paths["DEMO"], format="xport")
    biopro = pd.read_sas(paths["BIOPRO"], format="xport")
    mcq = pd.read_sas(paths["MCQ"], format="xport")
    rxq = pd.read_sas(paths["RXQ"], format="xport")

    wt_col = cyc["wt_col"]
    keep_demo = [c for c in ["SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH3", "SDMVPSU", "SDMVSTRA", wt_col] if c in demo.columns]
    d = demo[keep_demo].copy()
    d["wt_rescaled"] = pd.to_numeric(d[wt_col], errors="coerce") * (cyc["years"] / TOTAL_YEARS)
    d["cycle"] = cyc["label"]
    # Make stratum unique across cycles for cluster-robust SEs
    d["psu_cluster"] = cyc["year_dir"] + "_" + d["SDMVSTRA"].astype("Int64").astype(str) + "_" + d["SDMVPSU"].astype("Int64").astype(str)

    # Biochemistry: LBXSKSI (Serum Potassium, mmol/L) and LBXSCR (Serum Creatinine, mg/dL)
    bio_cols = [c for c in ["SEQN", "LBXSKSI", "LBXSCR"] if c in biopro.columns]
    b = biopro[bio_cols].copy()

    # Medical Conditions: MCQ160F (Ever told you had a stroke: 1=Yes, 2=No)
    m = mcq[["SEQN", "MCQ160F"]].copy()

    # Prescription Medications: classify K-depleting diuretics (thiazide / loop) vs K-sparing / ACEi-ARB
    rx_seqn = rxq[["SEQN"]].copy()
    drug_str = decode_str_series(rxq["RXDDRUG"]) if "RXDDRUG" in rxq.columns else pd.Series([""] * len(rxq))
    pat_thz = re.compile("|".join(K_DEPLETING_THIAZIDE))
    pat_loop = re.compile("|".join(K_DEPLETING_LOOP))
    pat_kspar = re.compile("|".join(K_SPARING_DIURETIC))
    pat_raas = re.compile("|".join(ACEI_ARB))
    pat_ksup = re.compile("|".join(K_SUPPLEMENT))

    rx_seqn["is_thiazide"] = drug_str.str.contains(pat_thz, regex=True).astype(int)
    rx_seqn["is_loop"] = drug_str.str.contains(pat_loop, regex=True).astype(int)
    rx_seqn["is_ksparing"] = drug_str.str.contains(pat_kspar, regex=True).astype(int)
    rx_seqn["is_raas"] = drug_str.str.contains(pat_raas, regex=True).astype(int)
    rx_seqn["is_ksup"] = drug_str.str.contains(pat_ksup, regex=True).astype(int)
    rx_agg = rx_seqn.groupby("SEQN", as_index=False).max()

    df = d.merge(b, on="SEQN", how="left").merge(m, on="SEQN", how="left").merge(rx_agg, on="SEQN", how="left")
    for col in ("is_thiazide", "is_loop", "is_ksparing", "is_raas", "is_ksup"):
        df[col] = df[col].fillna(0).astype(int)
    df["k_depleting_diuretic"] = ((df["is_thiazide"] == 1) | (df["is_loop"] == 1)).astype(int)
    return df


def w_mean(x: np.ndarray, w: np.ndarray) -> float:
    return float(np.sum(x * w) / np.sum(w))


def w_sd(x: np.ndarray, w: np.ndarray) -> float:
    mu = w_mean(x, w)
    return float(math.sqrt(np.sum(w * (x - mu) ** 2) / np.sum(w)))


def kish_neff(w: np.ndarray) -> float:
    s1 = float(np.sum(w))
    s2 = float(np.sum(w ** 2))
    return (s1 * s1) / s2 if s2 > 0 else 0.0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-download", action="store_true")
    args = parser.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    frames = [load_cycle(cyc, args.skip_download) for cyc in CYCLES]
    raw = pd.concat(frames, ignore_index=True)

    # Analytic adult cohort: age >= 20, valid stroke status (1=Yes, 2=No), valid serum K (LBXSKSI), positive MEC weight
    df = raw[
        (raw["RIDAGEYR"] >= 20)
        & (raw["MCQ160F"].isin([1.0, 2.0]))
        & (raw["LBXSKSI"].notna())
        & (raw["wt_rescaled"] > 0)
    ].copy()

    df["stroke"] = (df["MCQ160F"] == 1.0).astype(int)
    df["female"] = (df["RIAGENDR"] == 2.0).astype(int)
    df["age65"] = (df["RIDAGEYR"] >= 65).astype(int)
    df["hypok_35"] = (df["LBXSKSI"] < 3.5).astype(int)
    df["low_k_38"] = (df["LBXSKSI"] < 3.8).astype(int)
    df["egfr"] = ckd_epi_2021_egfr(
        df["LBXSCR"].to_numpy(dtype=float),
        df["RIDAGEYR"].to_numpy(dtype=float),
        (df["female"] == 1).to_numpy(),
    )
    df["ckd_egfr60"] = ((df["egfr"] < 60.0) & np.isfinite(df["egfr"])).astype(int)

    unweighted_n = int(len(df))
    weighted_eff_n = round(kish_neff(df["wt_rescaled"].to_numpy()), 2)
    pop_sum = float(df["wt_rescaled"].sum())

    # 4-cell Stroke x K-depleting Diuretic crosstab
    strata_defs = [
        ("NoStroke_NoKDeplDiuretic", (df["stroke"] == 0) & (df["k_depleting_diuretic"] == 0)),
        ("NoStroke_KDeplDiuretic", (df["stroke"] == 0) & (df["k_depleting_diuretic"] == 1)),
        ("Stroke_NoKDeplDiuretic", (df["stroke"] == 1) & (df["k_depleting_diuretic"] == 0)),
        ("Stroke_KDeplDiuretic", (df["stroke"] == 1) & (df["k_depleting_diuretic"] == 1)),
    ]

    crosstabs = {}
    crosstab_rows = []
    for name, mask in strata_defs:
        sub = df[mask]
        w = sub["wt_rescaled"].to_numpy()
        k = sub["LBXSKSI"].to_numpy()
        rec = {
            "unweighted_n": int(len(sub)),
            "weighted_effective_n": round(kish_neff(w), 2),
            "weighted_pop_share_pct": round(100.0 * float(w.sum()) / pop_sum, 3),
            "weighted_mean_serum_k_mmol_l": round(w_mean(k, w), 4),
            "weighted_sd_serum_k_mmol_l": round(w_sd(k, w), 4),
            "unweighted_hypok_lt35_n": int(sub["hypok_35"].sum()),
            "weighted_hypok_lt35_pct": round(100.0 * w_mean(sub["hypok_35"].to_numpy(), w), 3),
            "unweighted_lowk_lt38_n": int(sub["low_k_38"].sum()),
            "weighted_lowk_lt38_pct": round(100.0 * w_mean(sub["low_k_38"].to_numpy(), w), 3),
            "weighted_age65_pct": round(100.0 * w_mean(sub["age65"].to_numpy(), w), 2),
            "weighted_ckd_egfr60_pct": round(100.0 * w_mean(sub["ckd_egfr60"].to_numpy(), w), 2),
            "weighted_ksparing_pct": round(100.0 * w_mean(sub["is_ksparing"].to_numpy(), w), 2),
            "weighted_raas_pct": round(100.0 * w_mean(sub["is_raas"].to_numpy(), w), 2),
        }
        crosstabs[name] = rec
        crosstab_rows.append({"stratum": name, **rec})

    # Stroke vs Non-Stroke marginal prevalence of K-depleting diuretic use
    st_df = df[df["stroke"] == 1]
    nst_df = df[df["stroke"] == 0]
    stroke_diur_pct = round(100.0 * w_mean(st_df["k_depleting_diuretic"].to_numpy(), st_df["wt_rescaled"].to_numpy()), 2)
    nonstroke_diur_pct = round(100.0 * w_mean(nst_df["k_depleting_diuretic"].to_numpy(), nst_df["wt_rescaled"].to_numpy()), 2)
    stroke_loop_pct = round(100.0 * w_mean(st_df["is_loop"].to_numpy(), st_df["wt_rescaled"].to_numpy()), 2)
    nonstroke_loop_pct = round(100.0 * w_mean(nst_df["is_loop"].to_numpy(), nst_df["wt_rescaled"].to_numpy()), 2)
    stroke_thz_pct = round(100.0 * w_mean(st_df["is_thiazide"].to_numpy(), st_df["wt_rescaled"].to_numpy()), 2)
    nonstroke_thz_pct = round(100.0 * w_mean(nst_df["is_thiazide"].to_numpy(), nst_df["wt_rescaled"].to_numpy()), 2)

    # Survey-weighted multivariable regressions with PSU-clustered robust SEs
    reg_df = df[df["egfr"].notna() & np.isfinite(df["egfr"])].copy()
    reg_df["w_norm"] = reg_df["wt_rescaled"] / reg_df["wt_rescaled"].mean()
    reg_df["age_per10"] = (reg_df["RIDAGEYR"] - 50.0) / 10.0
    reg_df["egfr_per10"] = (reg_df["egfr"] - 90.0) / 10.0
    reg_df["stroke_x_diur"] = reg_df["stroke"] * reg_df["k_depleting_diuretic"]

    # Race/ethnicity indicators (RIDRETH3: ref=3 Non-Hispanic White)
    for code, colname in [(1, "race_mex"), (2, "race_ohisp"), (4, "race_nhb"), (6, "race_nha"), (7, "race_other")]:
        reg_df[colname] = (reg_df["RIDRETH3"] == code).astype(int)

    covs = [
        "stroke", "k_depleting_diuretic", "stroke_x_diur",
        "age_per10", "female", "egfr_per10",
        "is_ksparing", "is_raas", "is_ksup",
        "race_mex", "race_ohisp", "race_nhb", "race_nha", "race_other",
    ]
    X = sm.add_constant(reg_df[covs].astype(float))
    groups = reg_df["psu_cluster"].astype("category").cat.codes.to_numpy()
    w_norm = reg_df["w_norm"].to_numpy(dtype=float)

    reg_rows = []
    # Model 1: Survey-weighted Binomial GLM (Logit, probability var_weights + PSU cluster sandwich SEs) for hypokalemia < 3.5 mmol/L
    glm_35 = sm.GLM(
        reg_df["hypok_35"].to_numpy(dtype=float), X,
        family=sm.families.Binomial(), var_weights=w_norm,
    ).fit(cov_type="cluster", cov_kwds={"groups": groups})
    # Model 2: Survey-weighted Binomial GLM (Logit) for low-normal K < 3.8 mmol/L
    glm_38 = sm.GLM(
        reg_df["low_k_38"].to_numpy(dtype=float), X,
        family=sm.families.Binomial(), var_weights=w_norm,
    ).fit(cov_type="cluster", cov_kwds={"groups": groups})
    # Model 3: Weighted OLS (WLS) for continuous serum K (LBXSKSI, mmol/L)
    wls_k = sm.WLS(reg_df["LBXSKSI"].to_numpy(dtype=float), X, weights=w_norm).fit(
        cov_type="cluster", cov_kwds={"groups": groups}
    )

    # Also fit 4-level joint exposure model (Stroke x Diuretic vs NoStroke_NoDiuretic)
    reg_df["grp_nostroke_diur"] = ((reg_df["stroke"] == 0) & (reg_df["k_depleting_diuretic"] == 1)).astype(int)
    reg_df["grp_stroke_nodiur"] = ((reg_df["stroke"] == 1) & (reg_df["k_depleting_diuretic"] == 0)).astype(int)
    reg_df["grp_stroke_diur"] = ((reg_df["stroke"] == 1) & (reg_df["k_depleting_diuretic"] == 1)).astype(int)
    covs_joint = [
        "grp_nostroke_diur", "grp_stroke_nodiur", "grp_stroke_diur",
        "age_per10", "female", "egfr_per10",
        "is_ksparing", "is_raas", "is_ksup",
        "race_mex", "race_ohisp", "race_nhb", "race_nha", "race_other",
    ]
    Xj = sm.add_constant(reg_df[covs_joint].astype(float))
    glm_35_j = sm.GLM(
        reg_df["hypok_35"].to_numpy(dtype=float), Xj,
        family=sm.families.Binomial(), var_weights=w_norm,
    ).fit(cov_type="cluster", cov_kwds={"groups": groups})
    glm_38_j = sm.GLM(
        reg_df["low_k_38"].to_numpy(dtype=float), Xj,
        family=sm.families.Binomial(), var_weights=w_norm,
    ).fit(cov_type="cluster", cov_kwds={"groups": groups})
    wls_k_j = sm.WLS(reg_df["LBXSKSI"].to_numpy(dtype=float), Xj, weights=w_norm).fit(
        cov_type="cluster", cov_kwds={"groups": groups}
    )

    for mname, fit, is_logit in [
        ("Logit_Hypok_lt3.5_interaction", glm_35, True),
        ("Logit_LowK_lt3.8_interaction", glm_38, True),
        ("WLS_SerumK_mmolL_interaction", wls_k, False),
        ("Logit_Hypok_lt3.5_joint4", glm_35_j, True),
        ("Logit_LowK_lt3.8_joint4", glm_38_j, True),
        ("WLS_SerumK_mmolL_joint4", wls_k_j, False),
    ]:
        ci = fit.conf_int()
        for term in fit.params.index:
            est = float(fit.params[term])
            se = float(fit.bse[term])
            p = float(fit.pvalues[term])
            lo, hi = float(ci.loc[term, 0]), float(ci.loc[term, 1])
            reg_rows.append({
                "model": mname,
                "term": term,
                "n_obs": int(len(reg_df)),
                "n_psu_clusters": int(len(np.unique(groups))),
                "estimate": round(est, 5),
                "se_psu_cluster": round(se, 5),
                "or_or_beta": round(math.exp(est), 4) if is_logit else round(est, 5),
                "ci95_lo": round(math.exp(lo), 4) if is_logit else round(lo, 5),
                "ci95_hi": round(math.exp(hi), 4) if is_logit else round(hi, 5),
                "p_val": max(p, 1e-300),
            })

    reg_out = pd.DataFrame(reg_rows)
    reg_out.to_csv(OUT_DIR / "nhanes_regression_models.tsv", sep="\t", index=False)
    pd.DataFrame(crosstab_rows).to_csv(OUT_DIR / "nhanes_stroke_diuretic_k_summary.tsv", sep="\t", index=False)

    # Extract headline joint Stroke+Diuretic adjusted effects
    j35 = reg_out[(reg_out["model"] == "Logit_Hypok_lt3.5_joint4") & (reg_out["term"] == "grp_stroke_diur")].iloc[0]
    j38 = reg_out[(reg_out["model"] == "Logit_LowK_lt3.8_joint4") & (reg_out["term"] == "grp_stroke_diur")].iloc[0]
    jk = reg_out[(reg_out["model"] == "WLS_SerumK_mmolL_joint4") & (reg_out["term"] == "grp_stroke_diur")].iloc[0]
    diur_main_35 = reg_out[(reg_out["model"] == "Logit_Hypok_lt3.5_interaction") & (reg_out["term"] == "k_depleting_diuretic")].iloc[0]

    payload = {
        "status": "PASS",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "endpoint_or_accession": "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/ (2011-March 2020)",
        "cycles_included": [c["label"] for c in CYCLES],
        "cycles_excluded": [
            "2017-2018 (_J) excluded to avoid unadjusted overlap with 2017-March 2020 (P_)",
            "2021-2023 (_L) excluded due to post-pandemic weight discontinuity and unavailable RXQ_RX",
        ],
        "no_overlap_j_p": True,
        "serum_k_variable": "LBXSKSI",
        "stroke_variable": "MCQ160F",
        "total_years_pooled": TOTAL_YEARS,
        "unweighted_n": unweighted_n,
        "weighted_effective_n": weighted_eff_n,
        "n_stroke_unweighted": int(len(st_df)),
        "n_stroke_k_depleting_diuretic_unweighted": int(crosstabs["Stroke_KDeplDiuretic"]["unweighted_n"]),
        "stroke_vs_nonstroke_diuretic_prevalence_pct": {
            "stroke_any_k_depleting_diuretic_pct": stroke_diur_pct,
            "nonstroke_any_k_depleting_diuretic_pct": nonstroke_diur_pct,
            "stroke_loop_diuretic_pct": stroke_loop_pct,
            "nonstroke_loop_diuretic_pct": nonstroke_loop_pct,
            "stroke_thiazide_diuretic_pct": stroke_thz_pct,
            "nonstroke_thiazide_diuretic_pct": nonstroke_thz_pct,
        },
        "stroke_diuretic_k_crosstabs": crosstabs,
        "adjusted_regression_highlights": {
            "n_complete_case_with_egfr": int(len(reg_df)),
            "n_psu_clusters": int(len(np.unique(groups))),
            "stroke_plus_k_depleting_diuretic_vs_ref": {
                "hypok_lt35_aOR": float(j35["or_or_beta"]),
                "hypok_lt35_ci95": [float(j35["ci95_lo"]), float(j35["ci95_hi"])],
                "hypok_lt35_p": float(j35["p_val"]),
                "lowk_lt38_aOR": float(j38["or_or_beta"]),
                "lowk_lt38_ci95": [float(j38["ci95_lo"]), float(j38["ci95_hi"])],
                "lowk_lt38_p": float(j38["p_val"]),
                "serum_k_delta_mmol_l": float(jk["or_or_beta"]),
                "serum_k_delta_ci95": [float(jk["ci95_lo"]), float(jk["ci95_hi"])],
                "serum_k_delta_p": float(jk["p_val"]),
            },
            "k_depleting_diuretic_main_hypok_lt35_aOR": float(diur_main_35["or_or_beta"]),
            "k_depleting_diuretic_main_hypok_lt35_p": float(diur_main_35["p_val"]),
        },
        "gate_decision": "PASS",
        "clinical_interpretation": (
            "Quantifies real-world US stroke-survivor background vulnerability to hypokalemia and K-depleting diuretic "
            "co-exposure prior to any glycyrrhizin/11beta-HSD2 exposure; does not measure Kampo exposure directly."
        ),
        "banned_proxies_excluded": ["CHARLS", "NHANES 2021-2023 (_L)"],
    }

    with (OUT_DIR / "probe_nhanes.json").open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, allow_nan=False)

    print(f"[02_probe_nhanes] PASS | unweighted_n={unweighted_n}, kish_weighted_eff_n={weighted_eff_n}")
    print(f"  Stroke K-depleting diuretic use: {stroke_diur_pct}% vs non-stroke {nonstroke_diur_pct}% (loop: {stroke_loop_pct}% vs {nonstroke_loop_pct}%)")
    print(f"  Stroke+Diuretic hypokalemia (<3.5): {crosstabs['Stroke_KDeplDiuretic']['weighted_hypok_lt35_pct']}% (aOR={j35['or_or_beta']}, p={j35['p_val']:.2e})")
    print(f"  Stroke+Diuretic low-normal K (<3.8): {crosstabs['Stroke_KDeplDiuretic']['weighted_lowk_lt38_pct']}% (aOR={j38['or_or_beta']}, p={j38['p_val']:.2e})")
    print(f"  Stroke+Diuretic delta serum K: {jk['or_or_beta']} mmol/L (p={jk['p_val']:.2e})")


if __name__ == "__main__":
    main()
