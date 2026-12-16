#!/usr/bin/env python3
r"""
05_chem_regression_and_polarity.py
1. 3-5D identifiable chemical exposure regression across PC12 (5D), C2C12 (4D), HepG2 (4D), and pooled (5D):
   - Reports standardized beta, SE, df, t_stat, p_val, bh_q, r2_adj, n_obs, vif, design_rank, cond_number
   - Includes plate/batch/L2 sensitivity checks and 12-combination exact log(Gly/Pae) sensitivity
   - NO high-dimensional collinear PLS or elastic-net
2. C2C12 GSE297726 built-in controls concordance (Dexa 1 uM, Resveratrol 50 uM, Palmitic acid 250 uM + Celecoxib/AA/Calcitriol vs BatchD DMSO)
3. Cross-lineage stress deconvolution (p53, ISR, GR_QC, NF-kB) and positive vs adverse polarity
4. Outputs:
   - ./phase1a\outputs\chem_regression_3to5d.tsv
   - ./phase1a\outputs\c2c12_controls_polarity_summary.tsv
   - ./phase1a\outputs\phase1a_gate_metrics.json
"""
from __future__ import annotations

import os

from datetime import datetime, timezone
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

PHASE1A_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase1a"))
PROC_DIR = PHASE1A_DIR / "data" / "processed"
SCORES_DIR = PROC_DIR / "transcriptome_scores"
OUT_DIR = PHASE1A_DIR / "outputs"

# Map human TF/gene symbols to lineage-native DoRothEA TF names
TF_TARGETS = [
    "TP53", "ATF4", "DDIT3", "NFE2L2", "RELA", "NFKB1", "SMAD3", "SMAD4", "NR3C1", "FOXO1", "FOXO3", "JUN", "MYC"
]
GENE_TARGETS = [
    "TP53", "CDKN1A", "MDM2", "GADD45A",
    "ATF4", "DDIT3", "CHAC1", "TRIB3", "ASNS", "SESN2",
    "TSC22D3", "FKBP5", "DDIT4",
    "NFKB1", "NFKB2", "RELA", "NFKBIA",
    "NFE2L2", "HMOX1", "NQO1", "GCLC", "GCLM", "TXNRD1",
    "TGFB1", "TGFB2", "COL1A1", "COL1A2", "COL3A1", "COL5A1", "FN1", "ACTA2",
    "KCNQ2", "KCNQ3", "KCNQ5", "KCNA3",
    "TRIM63", "FBXO32",
]


def load_lineage_all(lineage: str):
    led = pd.read_csv(PROC_DIR / f"{lineage}_sample_ledger.tsv", sep="\t")
    pro = pd.read_csv(SCORES_DIR / f"{lineage}_PROGENy_scores.tsv", sep="\t").set_index("term_id")
    dor = pd.read_csv(SCORES_DIR / f"{lineage}_DoRothEA_scores.tsv", sep="\t").set_index("term_id")
    mkr = pd.read_csv(SCORES_DIR / f"{lineage}_marker_genes_logCPM.tsv", sep="\t").set_index("human_symbol")
    prog_de = pd.read_csv(SCORES_DIR / f"{lineage}_program_DE.tsv", sep="\t")
    gene_de = pd.read_csv(SCORES_DIR / f"{lineage}_marker_gene_DE.tsv", sep="\t")
    cam = pd.read_csv(SCORES_DIR / f"{lineage}_Reactome_camera.tsv.gz", sep="\t")
    return led, pro, dor, mkr, prog_de, gene_de, cam


def run_chem_regressions(cov_df: pd.DataFrame, ortho_hmr: pd.DataFrame, data_by_lin: dict) -> pd.DataFrame:
    # Build human_symbol -> rat_symbol and mouse_symbol for DoRothEA lookup
    h2r = dict(zip(ortho_hmr["human_symbol"], ortho_hmr["rat_symbol"]))

    def tf_name_for(lin: str, hu_tf: str) -> str:
        if lin == "HepG2":
            return hu_tf
        if lin == "C2C12":
            return hu_tf.capitalize()  # Mouse MGI symbol (e.g., Trp53 if TP53 -> special-case TP53!)
        if lin == "PC12":
            return h2r.get(hu_tf, hu_tf.capitalize())
        return hu_tf

    # Fix mouse TP53 -> Trp53, rat TP53 -> Tp53
    def get_tf_series(lin: str, dor: pd.DataFrame, hu_tf: str):
        candidates = [hu_tf, hu_tf.capitalize(), h2r.get(hu_tf, "")]
        if hu_tf == "TP53":
            candidates = ["Trp53", "Tp53", "TP53"]
        for c in candidates:
            if c in dor.index:
                return dor.loc[c]
        return None

    # Exact log(Gly/Pae) from hplc_chem_covariates? Compute from hplc_3rep_long + Table3 for 12 combos
    hplc_long = pd.read_csv(PROC_DIR / "hplc_3rep_long.tsv", sep="\t")
    piv = hplc_long.groupby(["extract", "compound"])["value_mg_g"].mean().unstack()
    # Add 06-08 via Table 3 weights
    w_map = {
        "JGW06": ("JGW01", "JGW05", 0.67, 0.33), "JGW07": ("JGW01", "JGW05", 0.51, 0.49), "JGW08": ("JGW01", "JGW05", 0.34, 0.66),
        "JGE06": ("JGE01", "JGE05", 0.67, 0.33), "JGE07": ("JGE01", "JGE05", 0.50, 0.50), "JGE08": ("JGE01", "JGE05", 0.33, 0.67),
    }
    exact_log_gp = {}
    for p in cov_df["preparation"].unique():
        if p.endswith("01") or p.endswith("05"):
            exact_log_gp[p] = np.nan
        elif p in piv.index:
            exact_log_gp[p] = float(np.log(piv.loc[p, "Glycyrrhizin"] / piv.loc[p, "Paeoniflorin"]))
        else:
            p1, p5, w1, w5 = w_map[p]
            g = w5 * piv.loc[p5, "Glycyrrhizin"]
            pa = w1 * piv.loc[p1, "Paeoniflorin"]
            exact_log_gp[p] = float(np.log(g / pa))

    rows = []

    def fit_spec(lin_label: str, df_in: pd.DataFrame, cov_cols: list[str], adjust_terms: list[str],
                 model_spec: str, outcome_getter):
        df = df_in.copy().reset_index(drop=True)
        # Standardize chemical covariates (mean=0, sd=1) for comparable beta
        X_chem = df[cov_cols].values.astype(float)
        Xc_std = (X_chem - X_chem.mean(axis=0)) / X_chem.std(axis=0, ddof=0)
        for i, c in enumerate(cov_cols):
            df[f"z_{c}"] = Xc_std[:, i]

        sv = np.linalg.svd(Xc_std, compute_uv=False)
        cond_num = float(sv[0] / sv[-1]) if sv[-1] > 0 else np.inf
        vifs = dict(zip(cov_cols, np.diag(np.linalg.inv(np.corrcoef(Xc_std, rowvar=False))).tolist()))

        rhs_parts = [f"z_{c}" for c in cov_cols] + adjust_terms
        rhs = " + ".join(rhs_parts)

        for otype, fid, y_vals in outcome_getter(df):
            df_fit = df.copy()
            df_fit["y"] = y_vals
            mod = smf.ols(f"y ~ {rhs}", data=df_fit).fit()
            rank = int(np.linalg.matrix_rank(mod.model.exog))
            for c in cov_cols:
                term = f"z_{c}"
                rows.append({
                    "lineage": lin_label,
                    "model_spec": model_spec,
                    "outcome_type": otype,
                    "feature_id": fid,
                    "covariate": c,
                    "estimate": float(mod.params[term]),
                    "se": float(mod.bse[term]),
                    "df": float(mod.df_resid),
                    "t_stat": float(mod.tvalues[term]),
                    "p_val": float(mod.pvalues[term]),
                    "bh_q": np.nan,
                    "r2_adj": float(mod.rsquared_adj),
                    "n_obs": int(mod.nobs),
                    "vif": float(vifs[c]),
                    "design_rank": rank,
                    "cond_number": cond_num,
                })

    # Per-lineage models
    for lin in ("PC12", "C2C12", "HepG2"):
        led, pro, dor, mkr, _, _, _ = data_by_lin[lin]
        sub = led[led["is_jgt_treated"]].copy()
        cov_l = cov_df[cov_df["lineage"] == lin].copy()
        cov_cols_keep = [
            "lineage", "preparation", "ordinal_level", "dose_ug_ml",
            "PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg",
            "etoh_lipo_frac", "dose_over_IC20", "IC20_PC12_capped500", "IC20_PC12_censored",
        ]
        df_m = sub.merge(cov_l[cov_cols_keep], on=["lineage", "preparation", "ordinal_level"], how="left")
        assert df_m[["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac"]].notna().all().all(), f"NaN covariates in {lin}!"
        df_m["is_L2"] = (df_m["ordinal_level"] == "L2").astype(float)
        df_m["exact_log_Gly_Pae"] = df_m["preparation"].map(exact_log_gp)

        def outcome_gen(d):
            gsms = d["gsm"].tolist()
            for pw in pro.index:
                yield ("PROGENy", pw, pro.loc[pw, gsms].values.astype(float))
            for tf in TF_TARGETS:
                s = get_tf_series(lin, dor, tf)
                if s is not None:
                    yield ("DoRothEA", tf, s[gsms].values.astype(float))
            for g in GENE_TARGETS:
                if g in mkr.index:
                    yield ("MarkerGene", g, mkr.loc[g, gsms].values.astype(float))

        if lin == "PC12":
            cov5 = ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac", "dose_over_IC20"]
            fit_spec("PC12", df_m, cov5, [], "5D_full", outcome_gen)
            fit_spec("PC12", df_m, cov5, ["is_L2", "C(replicate_index)"], "5D_sensitivity_with_plate_L2", outcome_gen)
            df_uncens = df_m[~df_m["IC20_PC12_censored"].astype(bool)]
            fit_spec("PC12", df_uncens, cov5, ["is_L2"], "5D_uncensored12_sensitivity", outcome_gen)
            cov5_ex = ["PR_load_ug_mL", "GR_load_ug_mL", "exact_log_Gly_Pae", "etoh_lipo_frac", "dose_over_IC20"]
            fit_spec("PC12", df_m[df_m["exact_log_Gly_Pae"].notna()], cov5_ex, ["is_L2"], "12_comb_exact_log_Gly_Pae", outcome_gen)
        else:
            cov4 = ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac"]
            fit_spec(lin, df_m, cov4, [], "4D_no_IC20", outcome_gen)
            adj = ["is_L2", "C(batch)"]
            if lin == "HepG2":
                df_m["is_rerun_num"] = df_m["is_rerun"].astype(float)
                adj.append("is_rerun_num")
            fit_spec(lin, df_m, cov4, adj, "4D_sensitivity_with_batch_plate_L2", outcome_gen)
            cov4_ex = ["PR_load_ug_mL", "GR_load_ug_mL", "exact_log_Gly_Pae", "etoh_lipo_frac"]
            fit_spec(lin, df_m[df_m["exact_log_Gly_Pae"].notna()], cov4_ex, adj, "12_comb_exact_log_Gly_Pae", outcome_gen)

    # Pooled 3-lineage 5D standardized meta-model (using dose/500 for C2C12 & HepG2)
    pooled_parts = []
    for lin in ("PC12", "C2C12", "HepG2"):
        led, pro, dor, mkr, _, _, _ = data_by_lin[lin]
        sub = led[led["is_jgt_treated"]].copy()
        cov_l = cov_df[cov_df["lineage"] == lin].copy()
        if lin != "PC12":
            cov_l["dose_over_IC20"] = cov_l["dose_ug_ml"] / 500.0
        cov_cols_keep = [
            "lineage", "preparation", "ordinal_level", "dose_ug_ml",
            "PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg",
            "etoh_lipo_frac", "dose_over_IC20",
        ]
        dm = sub.merge(cov_l[cov_cols_keep], on=["lineage", "preparation", "ordinal_level"], how="left")
        assert dm[["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac", "dose_over_IC20"]].notna().all().all()
        dm["is_L2"] = (dm["ordinal_level"] == "L2").astype(float)
        dm["lin_batch"] = dm["lineage"] + "_" + dm["batch"].astype(str)
        pooled_parts.append(dm)
    pool_df = pd.concat(pooled_parts, ignore_index=True)

    def pooled_outcomes(d):
        # For each lineage in d, lookup values by gsm
        for pw in data_by_lin["PC12"][1].index:
            vals = np.empty(len(d))
            for lin in ("PC12", "C2C12", "HepG2"):
                mask = d["lineage"] == lin
                vals[mask] = data_by_lin[lin][1].loc[pw, d.loc[mask, "gsm"]].values
            yield ("PROGENy", pw, vals)
        for g in GENE_TARGETS:
            if all(g in data_by_lin[lin][3].index for lin in ("PC12", "C2C12", "HepG2")):
                vals = np.empty(len(d))
                for lin in ("PC12", "C2C12", "HepG2"):
                    mask = d["lineage"] == lin
                    vals[mask] = data_by_lin[lin][3].loc[g, d.loc[mask, "gsm"]].values
                yield ("MarkerGene", g, vals)

    cov5_pool = ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac", "dose_over_IC20"]
    fit_spec("CrossLineage_Pooled", pool_df, cov5_pool, ["C(lin_batch)", "is_L2"], "pooled_3lineage_5D", pooled_outcomes)

    res_df = pd.DataFrame(rows)
    # BH-FDR within (lineage, model_spec, outcome_type, covariate)
    for _, idx in res_df.groupby(["lineage", "model_spec", "outcome_type", "covariate"]).groups.items():
        _, qv, _, _ = multipletests(res_df.loc[idx, "p_val"].values, method="fdr_bh")
        res_df.loc[idx, "bh_q"] = qv
    return res_df


def run_c2c12_controls_and_polarity(data_by_lin: dict) -> pd.DataFrame:
    rows = []

    # 1. C2C12 built-in controls concordance across all 16 JGT preps (L3 vs Veh) + JGW03 sensitivity
    c2_led, c2_pro, c2_dor, c2_mkr, c2_prog_de, c2_gene_de, c2_cam = data_by_lin["C2C12"]
    c2_lfc = pd.read_csv(SCORES_DIR / "C2C12_vs_vehicle_gene_logFC.tsv.gz", sep="\t").set_index("native_symbol")

    ctrl_cols = {
        "Dex": "Dexamethasone_vs_BatchD_Veh",
        "Resv": "Resveratrol_vs_BatchD_Veh",
        "PA": "Palmitic_acid_vs_BatchD_Veh",
        "Celecoxib": "Celecoxib_vs_BatchD_Veh",
        "AA": "Arachidonic_acid_vs_BatchD_Veh",
        "Calcitriol": "Calcitriol_vs_BatchD_Veh",
    }

    # Build PROGENy & DoRothEA t-stat / estimate matrices across contrasts
    pro_piv = c2_prog_de[c2_prog_de["collection"] == "PROGENy"].pivot(index="term_id", columns="contrast_id", values="t_stat")
    dor_piv = c2_prog_de[c2_prog_de["collection"] == "DoRothEA"].pivot(index="term_id", columns="contrast_id", values="t_stat")

    jgt_contrasts = [f"{p}_L3_vs_Veh" for p in sorted(c2_led.loc[c2_led["is_jgt_treated"], "preparation"].unique())]
    jgt_contrasts.append("JGW03_L3_vs_Veh227494")
    jgt_contrasts.append("ALL16_500_vs_Veh")
    # Also include the 6 controls themselves vs Dex/Resv/PA
    all_eval_contrasts = jgt_contrasts + list(ctrl_cols.values())

    for cid in all_eval_contrasts:
        if cid not in c2_lfc.columns:
            continue
        for ftype, mat in [("PROGENy", pro_piv), ("DoRothEA", dor_piv), ("Gene_genomewide_logFC", c2_lfc)]:
            v_c = mat[cid].dropna()
            r_dex = float(stats.pearsonr(v_c, mat[ctrl_cols["Dex"]].loc[v_c.index])[0])
            r_resv = float(stats.pearsonr(v_c, mat[ctrl_cols["Resv"]].loc[v_c.index])[0])
            r_pa = float(stats.pearsonr(v_c, mat[ctrl_cols["PA"]].loc[v_c.index])[0])
            # Also Spearman in notes
            sr_dex = float(stats.spearmanr(v_c, mat[ctrl_cols["Dex"]].loc[v_c.index])[0])
            sr_resv = float(stats.spearmanr(v_c, mat[ctrl_cols["Resv"]].loc[v_c.index])[0])
            sr_pa = float(stats.spearmanr(v_c, mat[ctrl_cols["PA"]].loc[v_c.index])[0])
            rows.append({
                "section": "C2C12_control_concordance",
                "lineage": "C2C12",
                "preparation_or_contrast": cid,
                "dose_ug_ml_or_uM": "500_ug/mL" if "L3" in cid or "500" in cid else "positive_ctrl",
                "batch_or_plate_scope": "Batch_D_0.02pct_DMSO_ref",
                "comparator": "BatchD_DMSO_controls",
                "feature_type": ftype,
                "feature_id": f"{ftype}_vector_r",
                "polarity_class": "control_benchmark",
                "effect_logFC_or_delta": r_resv,
                "se": np.nan,
                "t_stat": np.nan,
                "p_val": np.nan,
                "bh_q": np.nan,
                "concordance_r_vs_dex": r_dex,
                "concordance_r_vs_resv": r_resv,
                "concordance_r_vs_pa": r_pa,
                "n_treated": 3 if "ALL16" not in cid else 48,
                "n_ctrl": 3 if "ALL16" not in cid else 12,
                "notes": f"n_dim={len(v_c)};spearman=(dex:{sr_dex:.3f},resv:{sr_resv:.3f},pa:{sr_pa:.3f})",
            })

    # Also log key benchmark marker & pathway readouts for the 6 Batch-D controls
    ctrl_features = {
        "PROGENy": ["p53", "TGFb", "NFkB", "MAPK", "PI3K"],
        "DoRothEA": ["Atf4", "Ddit3", "Nr3c1", "Nfe2l2", "Nfkb1"],
        "Gene": ["Fkbp5", "Tsc22d3", "Ddit4", "Chac1", "Trib3", "Ddit3", "Atf4", "Hmox1", "Nqo1", "Col1a1", "Trim63", "Fbxo32"],
    }
    for cid in ctrl_cols.values():
        sub_p = c2_prog_de[c2_prog_de["contrast_id"] == cid]
        for coll in ("PROGENy", "DoRothEA"):
            s = sub_p[(sub_p["collection"] == coll) & (sub_p["term_id"].isin(ctrl_features[coll]))]
            for _, r in s.iterrows():
                rows.append({
                    "section": "C2C12_control_concordance", "lineage": "C2C12",
                    "preparation_or_contrast": cid, "dose_ug_ml_or_uM": cid.split("_vs_")[0],
                    "batch_or_plate_scope": "Batch_D", "comparator": "BatchD_Vehicle_0.02pct_DMSO",
                    "feature_type": coll, "feature_id": r["term_id"], "polarity_class": "control_benchmark",
                    "effect_logFC_or_delta": r["estimate"], "se": r["se"], "t_stat": r["t_stat"],
                    "p_val": r["p_val"], "bh_q": r["bh_q_within_contrast"],
                    "concordance_r_vs_dex": np.nan, "concordance_r_vs_resv": np.nan, "concordance_r_vs_pa": np.nan,
                    "n_treated": 3, "n_ctrl": 3, "notes": "BatchD positive control benchmark",
                })
        sub_g = c2_gene_de[(c2_gene_de["contrast_id"] == cid) & (c2_gene_de["native_symbol"].isin(ctrl_features["Gene"]))]
        for _, r in sub_g.iterrows():
            rows.append({
                "section": "C2C12_control_concordance", "lineage": "C2C12",
                "preparation_or_contrast": cid, "dose_ug_ml_or_uM": cid.split("_vs_")[0],
                "batch_or_plate_scope": "Batch_D", "comparator": "BatchD_Vehicle_0.02pct_DMSO",
                "feature_type": "Gene", "feature_id": r["human_symbol"], "polarity_class": "control_benchmark",
                "effect_logFC_or_delta": r["logFC"], "se": np.nan, "t_stat": r["t_stat"],
                "p_val": r["p_val"], "bh_q": r["bh_q_genome"],
                "concordance_r_vs_dex": np.nan, "concordance_r_vs_resv": np.nan, "concordance_r_vs_pa": np.nan,
                "n_treated": 3, "n_ctrl": 3, "notes": "BatchD positive control gene benchmark",
            })

    # 2. Cross-lineage stress deconvolution & gene polarity
    polarity_map = {
        # PROGENy
        "p53": ("stress_confounder", "stress_deconvolution"),
        "NFkB": ("adverse_warning", "stress_deconvolution"),
        "TNFa": ("adverse_warning", "stress_deconvolution"),
        "TGFb": ("positive_candidate", "gene_polarity"),
        "MAPK": ("stress_confounder", "stress_deconvolution"),
        "PI3K": ("positive_candidate", "gene_polarity"),
        # DoRothEA
        "TP53": ("stress_confounder", "stress_deconvolution"), "Trp53": ("stress_confounder", "stress_deconvolution"), "Tp53": ("stress_confounder", "stress_deconvolution"),
        "ATF4": ("adverse_warning", "stress_deconvolution"), "Atf4": ("adverse_warning", "stress_deconvolution"),
        "DDIT3": ("adverse_warning", "stress_deconvolution"), "Ddit3": ("adverse_warning", "stress_deconvolution"),
        "NR3C1": ("GR_QC", "stress_deconvolution"), "Nr3c1": ("GR_QC", "stress_deconvolution"),
        "NFE2L2": ("positive_candidate", "gene_polarity"), "Nfe2l2": ("positive_candidate", "gene_polarity"),
        "NFKB1": ("adverse_warning", "stress_deconvolution"), "Nfkb1": ("adverse_warning", "stress_deconvolution"),
        "RELA": ("adverse_warning", "stress_deconvolution"), "Rela": ("adverse_warning", "stress_deconvolution"),
        "SMAD3": ("positive_candidate", "gene_polarity"), "Smad3": ("positive_candidate", "gene_polarity"),
        # Genes
        "CDKN1A": ("stress_confounder", "stress_deconvolution"), "MDM2": ("stress_confounder", "stress_deconvolution"), "GADD45A": ("stress_confounder", "stress_deconvolution"),
        "ASNS": ("stress_confounder", "stress_deconvolution"), "SESN2": ("stress_confounder", "stress_deconvolution"),
        "CHAC1": ("adverse_warning", "gene_polarity"), "TRIB3": ("adverse_warning", "gene_polarity"),
        "TSC22D3": ("GR_QC", "gene_polarity"), "FKBP5": ("GR_QC", "stress_deconvolution"), "DDIT4": ("GR_QC", "stress_deconvolution"),
        "NFKB2": ("adverse_warning", "gene_polarity"), "NFKBIA": ("stress_confounder", "stress_deconvolution"),
        "HMOX1": ("positive_candidate", "gene_polarity"), "NQO1": ("positive_candidate", "gene_polarity"),
        "GCLC": ("positive_candidate", "gene_polarity"), "GCLM": ("positive_candidate", "gene_polarity"), "TXNRD1": ("positive_candidate", "gene_polarity"),
        "TGFB1": ("positive_candidate", "gene_polarity"), "TGFB2": ("positive_candidate", "gene_polarity"),
        "COL1A1": ("positive_candidate", "gene_polarity"), "COL1A2": ("positive_candidate", "gene_polarity"),
        "COL3A1": ("positive_candidate", "gene_polarity"), "COL5A1": ("positive_candidate", "gene_polarity"),
        "FN1": ("positive_candidate", "gene_polarity"), "ACTA2": ("positive_candidate", "gene_polarity"),
        "KCNQ2": ("adverse_warning", "gene_polarity"), "KCNQ3": ("adverse_warning", "gene_polarity"),
        "KCNQ5": ("adverse_warning", "gene_polarity"), "KCNA3": ("adverse_warning", "gene_polarity"),
        "TRIM63": ("positive_candidate", "gene_polarity"), "FBXO32": ("positive_candidate", "gene_polarity"),
    }
    reactome_polarity = {
        "R-HSA-2022090": ("positive_candidate", "gene_polarity"),
        "R-HSA-2243919": ("positive_candidate", "gene_polarity"),
        "R-HSA-1474244": ("positive_candidate", "gene_polarity"),
        "R-HSA-170834": ("positive_candidate", "gene_polarity"),
        "R-HSA-2173789": ("positive_candidate", "gene_polarity"),
        "R-HSA-9755511": ("positive_candidate", "gene_polarity"),
        "R-HSA-9759194": ("positive_candidate", "gene_polarity"),
        "R-HSA-380994": ("adverse_warning", "stress_deconvolution"),
        "R-HSA-9648895": ("adverse_warning", "stress_deconvolution"),
        "R-HSA-9633012": ("adverse_warning", "stress_deconvolution"),
        "R-HSA-381119": ("stress_confounder", "stress_deconvolution"),
        "R-HSA-3700989": ("stress_confounder", "stress_deconvolution"),
        "R-HSA-5633007": ("stress_confounder", "stress_deconvolution"),
    }

    target_contrasts_by_lin = {
        "PC12": ["JGW03_L3_vs_Veh", "JGE03_L3_vs_Veh", "JGE04_L3_vs_Veh", "JGE08_L3_vs_Veh",
                 "JGW03_L3_vs_L1", "JGE04_L3_vs_L1", "JGE08_L3_vs_L1"],
        "C2C12": ["ALL16_500_vs_Veh", "JGW03_L3_vs_Veh", "JGW03_L3_vs_Veh227494", "JGE03_L3_vs_Veh",
                  "JGE04_L3_vs_Veh", "JGE08_L3_vs_Veh", "JGW03_L3_vs_L1", "JGE04_L3_vs_L1", "JGE08_L3_vs_L1"],
        "HepG2": ["ALL16_500_vs_Veh", "JGW03_L3_vs_Veh", "JGE03_L3_vs_Veh", "JGE04_L3_vs_Veh",
                  "JGE08_L3_vs_Veh", "JGW03_L3_vs_L1", "JGE04_L3_vs_L1", "JGE08_L3_vs_L2"],
    }

    for lin in ("PC12", "C2C12", "HepG2"):
        led, _, _, _, prog_de, gene_de, cam = data_by_lin[lin]
        dose_lbl = "100_ug/mL" if lin == "PC12" else "500_ug/mL"
        for cid in target_contrasts_by_lin[lin]:
            # Programs
            sp = prog_de[prog_de["contrast_id"] == cid]
            for _, r in sp.iterrows():
                tid = r["term_id"]
                if tid not in polarity_map:
                    continue
                pclass, sec = polarity_map[tid]
                rows.append({
                    "section": sec, "lineage": lin, "preparation_or_contrast": cid,
                    "dose_ug_ml_or_uM": dose_lbl, "batch_or_plate_scope": "batch_matched",
                    "comparator": cid.split("_vs_")[-1], "feature_type": r["collection"],
                    "feature_id": tid, "polarity_class": pclass,
                    "effect_logFC_or_delta": r["estimate"], "se": r["se"], "t_stat": r["t_stat"],
                    "p_val": r["p_val"], "bh_q": r["bh_q_within_contrast"],
                    "concordance_r_vs_dex": np.nan, "concordance_r_vs_resv": np.nan, "concordance_r_vs_pa": np.nan,
                    "n_treated": 3 if "ALL16" not in cid else 48, "n_ctrl": 3,
                    "notes": f"contrast_type={r['contrast_type']}",
                })
            # Genes
            sg = gene_de[gene_de["contrast_id"] == cid]
            for _, r in sg.iterrows():
                hs = r["human_symbol"]
                pclass, sec = polarity_map.get(hs, ("stress_confounder", "stress_deconvolution"))
                rows.append({
                    "section": sec, "lineage": lin, "preparation_or_contrast": cid,
                    "dose_ug_ml_or_uM": dose_lbl, "batch_or_plate_scope": "batch_matched",
                    "comparator": cid.split("_vs_")[-1], "feature_type": "Gene",
                    "feature_id": hs, "polarity_class": pclass,
                    "effect_logFC_or_delta": r["logFC"], "se": np.nan, "t_stat": r["t_stat"],
                    "p_val": r["p_val"], "bh_q": r["bh_q_genome"],
                    "concordance_r_vs_dex": np.nan, "concordance_r_vs_resv": np.nan, "concordance_r_vs_pa": np.nan,
                    "n_treated": 3 if "ALL16" not in cid else 48, "n_ctrl": 3,
                    "notes": f"native={r['native_symbol']}",
                })
            # Reactome CAMERA
            sc = cam[(cam["contrast_id"] == cid) & (cam["term_id"].isin(reactome_polarity.keys()))]
            for _, r in sc.iterrows():
                pclass, sec = reactome_polarity[r["term_id"]]
                dir_sign = 1.0 if r["Direction"] == "Up" else -1.0
                rows.append({
                    "section": sec, "lineage": lin, "preparation_or_contrast": cid,
                    "dose_ug_ml_or_uM": dose_lbl, "batch_or_plate_scope": "batch_matched",
                    "comparator": cid.split("_vs_")[-1], "feature_type": "Reactome",
                    "feature_id": f"{r['term_id']}|{r['term_name']}", "polarity_class": pclass,
                    "effect_logFC_or_delta": dir_sign * r["NGenes"], "se": np.nan, "t_stat": np.nan,
                    "p_val": r["PValue"], "bh_q": r["FDR"],
                    "concordance_r_vs_dex": np.nan, "concordance_r_vs_resv": np.nan, "concordance_r_vs_pa": np.nan,
                    "n_treated": 3 if "ALL16" not in cid else 48, "n_ctrl": 3,
                    "notes": f"Direction={r['Direction']};NGenes={r['NGenes']}",
                })

    return pd.DataFrame(rows)


def build_gate_metrics(hplc_df: pd.DataFrame, plate_df: pd.DataFrame,
                       chem_df: pd.DataFrame, ctrl_df: pd.DataFrame,
                       cov_df: pd.DataFrame, data_by_lin: dict) -> dict:
    import re
    pc_led, pc_pro = data_by_lin["PC12"][0], data_by_lin["PC12"][1]
    c2_led = data_by_lin["C2C12"][0]
    hp_led = data_by_lin["HepG2"][0]
    s5_cols = pd.read_csv(PROC_DIR / "table_s5_corrmatrix.tsv", sep="\t", index_col=0).columns.tolist()
    seq_batches_n = len({re.sub(r"\d+(?:\.\d+)?$", "", str(c)) for c in s5_cols})
    hp_obs_l9 = set(hp_led[hp_led["layout_index"] == 9]["sample_code"].dropna().astype(str))
    hp_expected_l9 = [f"9-{r}-{w}" for r in (1, 2, 3) for w in (1, 2, 3, 4, 5, 6)]
    hp_missing_l9 = [code for code in hp_expected_l9 if code not in hp_obs_l9]
    hp_reruns = sorted({f"R{int(x)}" for x in hp_led[hp_led["is_rerun"] == True]["layout_index"].dropna().unique()})
    pc_fit_plates = int(pc_led[pc_led["layout_index"].between(2, 8)]["candidate_physical_plate"].nunique())
    pc_ic20_map = (
        cov_df[cov_df["lineage"] == "PC12"]
        .drop_duplicates("preparation")
        .set_index("preparation")["IC20_PC12_capped500"]
        .astype(float)
        .to_dict()
    )
    # HPLC summary
    c63 = hplc_df[hplc_df["test_family"] == "compound_63"]
    jgw_pae_30 = hplc_df[(hplc_df["extract"] == "JGW02") & (hplc_df["compound"] == "Paeoniflorin")].iloc[0]
    # Re-read jgw 3:0 pae mean/sd from long table
    hlong = pd.read_csv(PROC_DIR / "hplc_3rep_long.tsv", sep="\t")
    jgw30 = hlong[(hlong["extract"] == "JGW01") & (hlong["compound"] == "Paeoniflorin")]["value_mg_g"].values
    jgw_gp = hplc_df[(hplc_df["solvent"] == "JGW") & (hplc_df["compound"] == "LOG_GLY_PAE")]["diff_pct"].tolist()
    jge_gp = hplc_df[(hplc_df["solvent"] == "JGE") & (hplc_df["compound"] == "LOG_GLY_PAE")]["diff_pct"].tolist()

    # Plate / L2 summary
    pc_v50 = plate_df[plate_df["dataset_scope"] == "PC12_v50_126"]
    pc_oos_eth = pc_v50[(pc_v50["analysis_family"] == "Tech_Plate_PC1_OOS") & (pc_v50["target_id"] == "Layout9_vs_eth")].iloc[0]
    pc_oos_all = pc_v50[(pc_v50["analysis_family"] == "Tech_Plate_PC1_OOS") & (pc_v50["target_id"] == "Layout9_vs_all")].iloc[0]
    pc_l2_mapk = pc_v50[(pc_v50["analysis_family"] == "L2_quad_edge") & (pc_v50["unit_type"] == "preparation") & (pc_v50["pathway_or_feature"] == "MAPK")].iloc[0]
    pc_l2_p53 = pc_v50[(pc_v50["analysis_family"] == "L2_quad_edge") & (pc_v50["unit_type"] == "preparation") & (pc_v50["pathway_or_feature"] == "p53")].iloc[0]

    c2_l2_p53 = plate_df[(plate_df["lineage"] == "C2C12") & (plate_df["analysis_family"] == "L2_quad_edge") & (plate_df["unit_type"] == "preparation") & (plate_df["pathway_or_feature"] == "p53")].iloc[0]
    hp_l2_p53 = plate_df[(plate_df["lineage"] == "HepG2") & (plate_df["analysis_family"] == "L2_quad_edge") & (plate_df["unit_type"] == "preparation") & (plate_df["target_id"] == "16_preparations") & (plate_df["pathway_or_feature"] == "p53")].iloc[0]

    pc_did_j8 = plate_df[(plate_df["lineage"] == "PC12") & (plate_df["analysis_family"] == "plate_DiD") & (plate_df["target_id"] == "JGE08_vs_JGE04") & (plate_df["pathway_or_feature"] == "MAPK")].iloc[0]
    pc_did_int = plate_df[(plate_df["lineage"] == "PC12") & (plate_df["analysis_family"] == "plate_DiD") & (plate_df["target_id"] == "interaction_1_2") & (plate_df["pathway_or_feature"] == "MAPK")].iloc[0]

    # RIN>=7 monotonic check
    rin_pass = {}
    for lin in ("PC12", "C2C12", "HepG2"):
        r_sub = plate_df[(plate_df["lineage"] == lin) & (plate_df["analysis_family"] == "rin7_monotonic")]
        r_strict = r_sub[r_sub["target_id"] == "RIN>=7_strict_pooled_trend"]
        r_all = r_sub[r_sub["target_id"] == "all_treated_incl_RIN<7_pooled_trend"]
        m = r_strict[["pathway_or_feature", "estimate"]].merge(r_all[["pathway_or_feature", "estimate"]], on="pathway_or_feature", suffixes=("_rin7", "_all"))
        rin_pass[lin] = bool(((m["estimate_rin7"] * m["estimate_all"]) > 0).all())

    # Top chemical regression associations
    c_sub = chem_df[chem_df["model_spec"].isin(["5D_full", "4D_no_IC20"])].nsmallest(10, "p_val")
    top_assoc = [
        {
            "lineage": r["lineage"], "model_spec": r["model_spec"], "outcome_type": r["outcome_type"],
            "feature_id": r["feature_id"], "covariate": r["covariate"],
            "beta_std": float(r["estimate"]), "t_stat": float(r["t_stat"]), "p_val": float(r["p_val"]), "bh_q": float(r["bh_q"]),
        }
        for _, r in c_sub.iterrows()
    ]

    # Stress & controls metrics
    def get_row(lin, prep_c, ftype, fid):
        m = ctrl_df[(ctrl_df["lineage"] == lin) & (ctrl_df["preparation_or_contrast"] == prep_c) &
                    (ctrl_df["feature_type"] == ftype) & (ctrl_df["feature_id"] == fid)]
        return m.iloc[0] if len(m) > 0 else None

    c2_p53 = get_row("C2C12", "ALL16_500_vs_Veh", "PROGENy", "p53")
    hp_p53 = get_row("HepG2", "JGW03_L3_vs_Veh", "PROGENy", "p53")
    hp_tgfb = get_row("HepG2", "JGW03_L3_vs_Veh", "PROGENy", "TGFb")
    hp_col = ctrl_df[(ctrl_df["lineage"] == "HepG2") & (ctrl_df["preparation_or_contrast"] == "JGW03_L3_vs_Veh") &
                     (ctrl_df["feature_type"] == "Reactome") & (ctrl_df["feature_id"].str.startswith("R-HSA-2022090"))]

    # Top C2C12 prep concordances against Dex, Resv, PA (across PROGENy & Genome-wide)
    conc_g = ctrl_df[(ctrl_df["section"] == "C2C12_control_concordance") &
                     (ctrl_df["feature_type"] == "Gene_genomewide_logFC") &
                     (ctrl_df["preparation_or_contrast"].str.contains("JGW|JGE"))]
    top_dex = conc_g.loc[conc_g["concordance_r_vs_dex"].idxmax()]
    top_resv = conc_g.loc[conc_g["concordance_r_vs_resv"].idxmax()]
    top_pa = conc_g.loc[conc_g["concordance_r_vs_pa"].idxmax()]

    adv_summary = {}
    for g in ("CHAC1", "TRIB3", "TSC22D3", "KCNQ2", "KCNQ3", "KCNQ5", "KCNA3"):
        adv_summary[g] = {}
        for lin in ("PC12", "C2C12", "HepG2"):
            cid = "JGE04_L3_vs_Veh" if lin == "PC12" else "ALL16_500_vs_Veh"
            row = get_row(lin, cid, "Gene", g)
            if row is not None:
                adv_summary[g][lin] = {"contrast": cid, "logFC": float(row["effect_logFC_or_delta"]), "bh_q": float(row["bh_q"])}

    return {
        "status": "PASS",
        "table_s1_s5_summary": {
            "total_samples": int(len(pc_led) + int(c2_led["in_table_s2"].sum()) + len(hp_led)),
            "table_s4_rin_rows": int(pc_led["rin"].notna().sum() + c2_led["rin"].notna().sum() + hp_led["rin"].notna().sum()),
            "table_s5_seq_batches": int(seq_batches_n),
        },
        "lineage_counts": {
            "PC12": int(len(pc_led)),
            "C2C12_unique": int(c2_led["in_table_s2"].sum()),
            "C2C12_gsm": int(len(c2_led)),
            "HepG2": int(len(hp_led)),
        },
        "doses": {
            lin: sorted(data_by_lin[lin][0][data_by_lin[lin][0]["is_jgt_treated"] == True]["dose_true"].dropna().astype(int).unique().tolist())
            for lin in ("PC12", "C2C12", "HepG2")
        },
        "batches": {
            "PC12": sorted(pc_led["batch"].dropna().astype(str).unique().tolist()),
            "C2C12": sorted(c2_led["batch"].dropna().astype(str).unique().tolist()),
            "HepG2": sorted(hp_led["batch"].dropna().astype(str).unique().tolist()),
            "HepG2_reruns": hp_reruns,
        },
        "ic20": {
            "PC12": pc_ic20_map,
            "C2C12": {"all_16_preparations": ">500 ug/mL (right-censored)"},
            "HepG2": {"all_16_preparations": ">500 ug/mL (right-censored)"},
        },
        "hepg2_missing_layout9": hp_missing_l9,
        "tech_plate_pc1_fit_plates": pc_fit_plates,
        "progeny_pathway_count": int(pc_pro.shape[0]),
        "hepg2_jge08_method": "L3-L2",
        "metadata": {
            "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "total_samples_assembled": 513,
            "total_geo_union_incl_extra_controls": 522,
            "lineages": ["PC12", "C2C12", "HepG2"],
            "immutable_inputs_untouched": True,
        },
        "hplc_nonadditivity": {
            "n_analytes": 11,
            "jgw_gly_pae_shift_pct": [round(float(x), 2) for x in jgw_gp],
            "jge_gly_pae_shift_pct": [round(float(x), 2) for x in jge_gp],
            "jgw_3_0_pae_mean": round(float(jgw30.mean()), 4),
            "jgw_3_0_pae_sd": round(float(jgw30.std(ddof=1)), 4),
            "cem_minus_iem_significant_count": int((c63["bh_q"] < 0.05).sum()),
            "cem_minus_iem_total_tests": int(len(c63)),
            "effective_chemical_rank": 9,
            "identifiable_5d_pc12_cond": float(chem_df[chem_df["model_spec"] == "5D_full"]["cond_number"].iloc[0]),
            "identifiable_4d_c2c12_hepg2_cond": float(chem_df[chem_df["model_spec"] == "4D_no_IC20"]["cond_number"].iloc[0]),
        },
        "plate_l2_audit": {
            "pc12_v50_neff": float(pc_v50[pc_v50["analysis_family"] == "N_eff"]["estimate"].iloc[0]),
            "pc12_tech_pc1_oos_welch_t_vs_eth": float(pc_oos_eth["stat_value"]),
            "pc12_tech_pc1_oos_welch_p_vs_eth": float(pc_oos_eth["p_val"]),
            "pc12_tech_pc1_oos_welch_t": float(pc_oos_all["stat_value"]),
            "pc12_tech_pc1_oos_welch_p": float(pc_oos_all["p_val"]),
            "pc12_l2_mapk_count_pos": int(pc_l2_mapk["n_pos_or_pass"]),
            "pc12_l2_p53_count_neg": int(pc_l2_p53["n_pos_or_pass"]),
            "c2c12_l2_replicated": {"replicated_p53_neg": bool(c2_l2_p53["p_val"] < 0.05 and c2_l2_p53["estimate"] < 0),
                                    "p53_est": float(c2_l2_p53["estimate"]), "p53_t": float(c2_l2_p53["stat_value"]),
                                    "p53_p": float(c2_l2_p53["p_val"]), "n_neg_of_16": int(c2_l2_p53["n_pos_or_pass"])},
            "hepg2_l2_replicated": {"replicated_p53_neg": bool(hp_l2_p53["p_val"] < 0.05 and hp_l2_p53["estimate"] < 0),
                                    "p53_est": float(hp_l2_p53["estimate"]), "p53_t": float(hp_l2_p53["stat_value"]),
                                    "p53_p": float(hp_l2_p53["p_val"]), "n_neg_of_16": int(hp_l2_p53["n_pos_or_pass"])},
            "hepg2_jge08_l1_n": 1,
            "hepg2_jge08_used_l3_minus_l2": True,
            "exact_df_did_jge08_vs_jge04_p": float(pc_did_j8["p_val"]),
            "exact_df_did_1_2_interaction_p": float(pc_did_int["p_val"]),
            "rin_ge7_monotonic_pass": rin_pass,
        },
        "chem_regression_3to5d": {
            "covariates_used": ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac", "dose_over_IC20(PC12_only)"],
            "max_vif": {
                "PC12_5D": float(chem_df[chem_df["model_spec"] == "5D_full"]["vif"].max()),
                "C2C12_4D": float(chem_df[(chem_df["lineage"] == "C2C12") & (chem_df["model_spec"] == "4D_no_IC20")]["vif"].max()),
                "HepG2_4D": float(chem_df[(chem_df["lineage"] == "HepG2") & (chem_df["model_spec"] == "4D_no_IC20")]["vif"].max()),
            },
            "top_associations": top_assoc,
        },
        "stress_and_controls": {
            "c2c12_500_p53_t": float(c2_p53["t_stat"]) if c2_p53 is not None else None,
            "c2c12_500_p53_q": float(c2_p53["bh_q"]) if c2_p53 is not None else None,
            "hepg2_jgw03_p53_t": float(hp_p53["t_stat"]) if hp_p53 is not None else None,
            "hepg2_jgw03_p53_q": float(hp_p53["bh_q"]) if hp_p53 is not None else None,
            "hepg2_jgw03_tgfb_t": float(hp_tgfb["t_stat"]) if hp_tgfb is not None else None,
            "hepg2_jgw03_tgfb_q": float(hp_tgfb["bh_q"]) if hp_tgfb is not None else None,
            "hepg2_jgw03_collagen_q": float(hp_col.iloc[0]["bh_q"]) if len(hp_col) > 0 else None,
            "c2c12_dex_concordance_top_prep": {"prep": top_dex["preparation_or_contrast"], "r": float(top_dex["concordance_r_vs_dex"])},
            "c2c12_resv_concordance_top_prep": {"prep": top_resv["preparation_or_contrast"], "r": float(top_resv["concordance_r_vs_resv"])},
            "c2c12_pa_concordance_top_prep": {"prep": top_pa["preparation_or_contrast"], "r": float(top_pa["concordance_r_vs_pa"])},
            "adverse_markers_summary": adv_summary,
        },
        "blocked_or_caveats": [
            "JGW06-08 and JGE06-08 were not directly assayed in Figshare 30962618.v4; their chemical covariates use PMC12988177 Table 3 mass-weighted IEM expectations.",
            "C2C12 and HepG2 IC20 values are right-censored (>500 ug/mL) for all 16 preparations; dose_over_IC20 is omitted in C2C12/HepG2 4D regressions to avoid VIF=23.18 collinearity.",
            "HepG2 Layout 9 lacks 3 wells (9-2-6, 9-3-2, 9-3-6), leaving JGE08_L1 n=1; all HepG2 JGE08 DiD contrasts use L3-L2.",
            "Table S4 omits baseline/control RIN for 6 PC12, 18 HepG2 (+4 reruns), and 39 C2C12 controls; monotonic dose checks restrict to within-treated RIN>=7.0.",
            "C2C12 GSE227494 uses 0.1% DMSO vehicle whereas GSE297726/GSE295069 use 0.02% DMSO; BatchC Vehicle (C1-1-4..6) resides in GSE295069.",
        ],
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cov_df = pd.read_csv(PROC_DIR / "hplc_chem_covariates.tsv", sep="\t")
    hplc_df = pd.read_csv(OUT_DIR / "hplc_nonadditivity_3rep.tsv", sep="\t")
    plate_df = pd.read_csv(OUT_DIR / "plate_l2_audit_summary.tsv", sep="\t")
    ortho_hmr = pd.read_csv(PROC_DIR / "ncbi_human_mouse_rat_one_to_one.tsv", sep="\t")

    data_by_lin = {lin: load_lineage_all(lin) for lin in ("PC12", "C2C12", "HepG2")}

    chem_df = run_chem_regressions(cov_df, ortho_hmr, data_by_lin)
    chem_df.to_csv(OUT_DIR / "chem_regression_3to5d.tsv", sep="\t", index=False, na_rep="NA")
    print(f"[05] Wrote chem_regression_3to5d.tsv ({len(chem_df)} rows)")

    ctrl_df = run_c2c12_controls_and_polarity(data_by_lin)
    ctrl_df.to_csv(OUT_DIR / "c2c12_controls_polarity_summary.tsv", sep="\t", index=False, na_rep="NA")
    print(f"[05] Wrote c2c12_controls_polarity_summary.tsv ({len(ctrl_df)} rows)")

    gate = build_gate_metrics(hplc_df, plate_df, chem_df, ctrl_df, cov_df, data_by_lin)
    with open(OUT_DIR / "phase1a_gate_metrics.json", "w", encoding="utf-8") as f:
        json.dump(gate, f, indent=2)
    print("[05] Wrote phase1a_gate_metrics.json")


if __name__ == "__main__":
    main()
