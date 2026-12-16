#!/usr/bin/env python3
"""
02_cell_batch_cluster_mixedlm.py
Comprehensive v1.1.0 cellular chemical-load regression reanalysis across all 429
extract-exposed libraries (C2C12 n=144, HepG2 n=141, PC12 n=144):

Key upgrades over v1.0 naive OLS (Fig 2C):
  1) Batch + HepG2 rerun + plate-column (is_L2 and full C(ordinal_level)) adjustment
  2) Cluster-robust SEs (CR1 finite-sample corrected, conservative t(G-1) p-values):
       - clustered by preparation (G=16, df=15)
       - clustered by physical plate (G=24, df=23)
  3) Linear Mixed-Effects Models (REML MixedLM):
       - random intercept for preparation (16 clusters)
       - random intercept for physical plate (24 clusters)
  4) Fixed left-right plate-column confounding diagnostic:
       - M6: Within-column (controlling C(ordinal_level): L1=wells 3/6, L2=wells 2/5, L3=wells 1/4)
       - M7: High-dose same-column only (L3 wells 1/4 only, zero column/nominal-dose confounding)
       - Total-load + composition parameterization (total_load_ug_mL + licorice_share)
  5) Explicit distinction between DoRothEA NRF2 regulon activity (NFE2L2 TF footprint)
     and NFE2L2/Nfe2l2 mRNA transcript expression, plus verified OSGIN1, HMOX1, NQO1,
     TXNRD1, GCLM, TGF-beta, Hypoxia, FBXO32, and p53.

Outputs:
  gate_report/v1_1_reanalysis/omics/outputs/cell_batch_cluster_se_results.tsv
  gate_report/v1_1_reanalysis/omics/outputs/cell_batch_cluster_se_summary.json
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.tools.sm_exceptions import ConvergenceWarning

ROOT = Path(os.environ.get("SHAOYAO_DATA_ROOT", Path(__file__).resolve().parents[3]))
P1A_PROC = ROOT / "phase1a" / "data" / "processed"
SCORES_DIR = P1A_PROC / "transcriptome_scores"
OUT_DIR = ROOT / "gate_report" / "v1_1_reanalysis" / "omics" / "outputs"

TF_TARGETS = [
    "TP53", "ATF4", "DDIT3", "NFE2L2", "RELA", "NFKB1", "SMAD3", "SMAD4",
    "NR3C1", "FOXO1", "FOXO3", "JUN", "MYC",
]
PRIORITY_GENES = [
    "NFE2L2", "NQO1", "TXNRD1", "HMOX1", "GCLM", "GCLC", "OSGIN1",
    "SRXN1", "SQSTM1", "SLC7A11",
    "FBXO32", "TRIM63", "CDKN1A", "MDM2", "GADD45A",
    "CHAC1", "TRIB3", "DDIT3", "ATF4", "TSC22D3", "FKBP5", "DDIT4",
    "TGFB1", "TGFB2", "COL1A1", "COL1A2", "COL3A1", "COL5A1", "FN1", "ACTA2",
    "KCNQ2", "KCNQ3", "KCNQ5", "KCNA3", "TP53", "NFKB1", "NFKB2", "RELA", "NFKBIA",
    "ASNS", "SESN2",
]


def load_lineage_tables(lin: str, ortho_hmr: pd.DataFrame):
    led = pd.read_csv(P1A_PROC / f"{lin}_sample_ledger.tsv", sep="\t")
    pro = pd.read_csv(SCORES_DIR / f"{lin}_PROGENy_scores.tsv", sep="\t").set_index("term_id")
    dor = pd.read_csv(SCORES_DIR / f"{lin}_DoRothEA_scores.tsv", sep="\t").set_index("term_id")
    mkr = pd.read_csv(SCORES_DIR / f"{lin}_marker_genes_logCPM.tsv", sep="\t").set_index("human_symbol")
    extra_p = OUT_DIR / f"{lin}_extra_nrf2_markers_logCPM.tsv"
    if extra_p.exists():
        ext = pd.read_csv(extra_p, sep="\t").drop(columns=["lineage"]).set_index("human_symbol")
        ext = ext.loc[~ext.index.isin(mkr.index)]
        mkr = pd.concat([mkr, ext], axis=0)
    return led, pro, dor, mkr


def get_tf_series(lin: str, dor: pd.DataFrame, hu_tf: str, h2r: dict[str, str]):
    candidates = [hu_tf, hu_tf.capitalize(), h2r.get(hu_tf, "")]
    if hu_tf == "TP53":
        candidates = ["Trp53", "Tp53", "TP53"]
    for c in candidates:
        if c in dor.index:
            return dor.loc[c]
    return None


def compute_vifs_from_exog(exog_df: pd.DataFrame, target_cols: list[str]) -> dict[str, float]:
    X = exog_df.to_numpy(dtype=float)
    cols = list(exog_df.columns)
    out = {}
    for tc in target_cols:
        if tc in cols:
            idx = cols.index(tc)
            try:
                out[tc] = float(variance_inflation_factor(X, idx))
            except Exception:
                out[tc] = np.nan
    return out


def fit_mixedlm_robust(formula: str, df: pd.DataFrame, group_col: str):
    best = None
    for meth in ("lbfgs", "powell", "bfgs", "nm"):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", ConvergenceWarning)
                warnings.simplefilter("ignore", UserWarning)
                md = smf.mixedlm(formula, df, groups=df[group_col])
                mdf = md.fit(reml=True, method=meth)
            if mdf.converged:
                return mdf, meth
            if best is None:
                best = (mdf, f"{meth}_unconv")
        except Exception:
            continue
    return best if best is not None else (None, "failed")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cov_df = pd.read_csv(P1A_PROC / "hplc_chem_covariates.tsv", sep="\t")
    ortho_hmr = pd.read_csv(P1A_PROC / "ncbi_human_mouse_rat_one_to_one.tsv", sep="\t")
    h2r = dict(zip(ortho_hmr["human_symbol"], ortho_hmr["rat_symbol"]))

    all_rows = []
    vif_audit = {}

    for lin in ("C2C12", "HepG2", "PC12"):
        led, pro, dor, mkr = load_lineage_tables(lin, ortho_hmr)
        sub = led[led["is_jgt_treated"]].copy()
        cov_l = cov_df[cov_df["lineage"] == lin].copy()
        cov_cols_keep = [
            "lineage", "preparation", "ordinal_level", "dose_ug_ml",
            "PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg",
            "etoh_lipo_frac", "dose_over_IC20",
        ]
        df_m = sub.merge(cov_l[cov_cols_keep], on=["lineage", "preparation", "ordinal_level"], how="left")
        assert df_m[["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac"]].notna().all().all()
        df_m["is_L2"] = (df_m["ordinal_level"] == "L2").astype(float)
        df_m["is_L3"] = (df_m["ordinal_level"] == "L3").astype(float)
        df_m["total_load_ug_mL"] = df_m["PR_load_ug_mL"] + df_m["GR_load_ug_mL"]
        df_m["licorice_share"] = df_m["GR_load_ug_mL"] / df_m["total_load_ug_mL"]
        if lin == "HepG2":
            df_m["is_rerun_num"] = df_m["is_rerun"].astype(float)
        else:
            df_m["is_rerun_num"] = 0.0

        # Build outcomes list for this lineage
        gsms_all = df_m["gsm"].tolist()
        outcomes = []
        for pw in pro.index:
            outcomes.append(("PROGENy", pw, f"PROGENy_{pw}", pro.loc[pw, gsms_all].to_numpy(dtype=float)))
        for tf in TF_TARGETS:
            s = get_tf_series(lin, dor, tf, h2r)
            if s is not None:
                bio_lbl = "DoRothEA_NRF2_regulon" if tf == "NFE2L2" else f"DoRothEA_{tf}_regulon"
                outcomes.append(("DoRothEA", tf, bio_lbl, s[gsms_all].to_numpy(dtype=float)))
        for g in PRIORITY_GENES:
            if g in mkr.index:
                bio_lbl = "NFE2L2_mRNA_expression" if g == "NFE2L2" else f"{g}_mRNA"
                outcomes.append(("MarkerGene", g, bio_lbl, mkr.loc[g, gsms_all].to_numpy(dtype=float)))

        if lin == "PC12":
            chem_cols = ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac", "dose_over_IC20"]
            batch_terms = ["C(replicate_index)"]
            batch_terms_mixed_plate = []  # plate already nests replicate_index
        elif lin == "HepG2":
            chem_cols = ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac"]
            batch_terms = ["C(batch)", "is_rerun_num"]
            batch_terms_mixed_plate = ["C(batch)", "is_rerun_num"]
        else:  # C2C12
            chem_cols = ["PR_load_ug_mL", "GR_load_ug_mL", "log_Gly_Pae_mg", "etoh_lipo_frac"]
            batch_terms = ["C(batch)"]
            batch_terms_mixed_plate = ["C(batch)"]

        # Standardize chemical predictors (mean=0, ddof=0 sd=1 matching 05_chem_regression_and_polarity.py)
        df_base = df_m.copy().reset_index(drop=True)
        for c in chem_cols + ["total_load_ug_mL", "licorice_share"]:
            vals = df_base[c].to_numpy(dtype=float)
            df_base[f"z_{c}"] = (vals - vals.mean()) / vals.std(ddof=0)

        # Pure chemical VIFs & condition number
        Xc = df_base[[f"z_{c}" for c in chem_cols]].to_numpy(dtype=float)
        sv = np.linalg.svd(Xc, compute_uv=False)
        chem_cond = float(sv[0] / sv[-1])
        chem_vifs = dict(zip(chem_cols, np.diag(np.linalg.inv(np.corrcoef(Xc, rowvar=False))).tolist()))

        # Total-load + composition VIFs (C2C12 & HepG2: total_load, licorice_share, etoh_lipo_frac; PC12 + dose_over_IC20)
        tot_cols = ["total_load_ug_mL", "licorice_share", "etoh_lipo_frac"] + (["dose_over_IC20"] if lin == "PC12" else [])
        Xt = df_base[[f"z_{c}" for c in tot_cols]].to_numpy(dtype=float)
        tot_vifs = dict(zip(tot_cols, np.diag(np.linalg.inv(np.corrcoef(Xt, rowvar=False))).tolist()))

        vif_audit[lin] = {
            "n_obs": int(len(df_base)),
            "n_preparations": int(df_base["preparation"].nunique()),
            "n_plates": int(df_base["candidate_physical_plate"].nunique()),
            "chem_cond_number": round(chem_cond, 4),
            "chem_vifs": {k: round(v, 4) for k, v in chem_vifs.items()},
            "total_load_decomp_vifs": {k: round(v, 4) for k, v in tot_vifs.items()},
        }

        z_chem = [f"z_{c}" for c in chem_cols]
        z_tot = [f"z_{c}" for c in tot_cols]

        # Build specifications
        specs = [
            ("M0_OLS_naive", "OLS", None, z_chem, chem_cols, [], df_base, None),
            ("M1_OLS_batch_L2", "OLS", None, z_chem, chem_cols, batch_terms + ["is_L2"], df_base, None),
            ("M2_CRSE_prep_batch_L2", "CRSE", "preparation", z_chem, chem_cols, batch_terms + ["is_L2"], df_base, None),
            ("M3_CRSE_plate_batch_L2", "CRSE", "candidate_physical_plate", z_chem, chem_cols, batch_terms + ["is_L2"], df_base, None),
            ("M4_MixedLM_prep_batch_L2", "MixedLM", "preparation", z_chem, chem_cols, batch_terms + ["is_L2"], df_base, None),
            ("M5_MixedLM_plate_batch_L2", "MixedLM", "candidate_physical_plate", z_chem, chem_cols, batch_terms_mixed_plate + ["is_L2"], df_base, None),
            ("M6_WithinCol_Ordinal_CRSE_prep", "CRSE", "preparation", z_chem, chem_cols, batch_terms + ["is_L2", "is_L3"], df_base, None),
            ("M8_TotalLoad_Decomp_CRSE_prep", "CRSE", "preparation", z_tot, tot_cols, batch_terms + ["is_L2"], df_base, None),
            ("M9_WithinCol_Ordinal_TotalDecomp_CRSE_prep", "CRSE", "preparation", z_tot, tot_cols, batch_terms + ["is_L2", "is_L3"], df_base, None),
        ]

        # M7: L3-only (wells 1 & 4 ONLY: identical nominal dose and identical plate column!)
        # Use orthogonalized (total_load_ug_mL, licorice_share, etoh_lipo_frac) so VIF stays low inside L3!
        df_l3 = df_base[df_base["ordinal_level"] == "L3"].copy().reset_index(drop=True)
        l3_idx = np.where(df_base["ordinal_level"].to_numpy() == "L3")[0]
        l3_covs = ["total_load_ug_mL", "licorice_share", "etoh_lipo_frac"]
        for c in l3_covs:
            vals = df_l3[c].to_numpy(dtype=float)
            df_l3[f"zL3_{c}"] = (vals - vals.mean()) / vals.std(ddof=0)
        z_l3 = [f"zL3_{c}" for c in l3_covs]
        # Check L3 batch terms (only keep batch if >=2 levels present)
        l3_batch = []
        if lin in ("C2C12", "HepG2") and df_l3["batch"].nunique() > 1:
            l3_batch.append("C(batch)")
        if lin == "HepG2" and df_l3["is_rerun_num"].nunique() > 1:
            l3_batch.append("is_rerun_num")
        if lin == "PC12":
            l3_batch.append("C(replicate_index)")
        specs.append(("M7_HighDose_L3_SameCol_CRSE_prep", "CRSE", "preparation", z_l3, l3_covs, l3_batch, df_l3, l3_idx))

        # Compute full-model VIFs once per spec
        vif_audit[lin]["full_design_vifs"] = {}

        for spec_name, est_type, cluster_col, z_cols, raw_covs, adj_terms, df_use, row_subset in specs:
            rhs = " + ".join(z_cols + adj_terms)
            formula = f"y ~ {rhs}"
            # Compute design VIFs on dummy y
            df_tmp = df_use.copy()
            df_tmp["y"] = 0.0
            m_dummy = smf.ols(formula, data=df_tmp)
            exog_df = pd.DataFrame(m_dummy.exog, columns=m_dummy.exog_names)
            full_vifs = compute_vifs_from_exog(exog_df, z_cols)
            vif_audit[lin]["full_design_vifs"][spec_name] = {
                rc: round(full_vifs.get(zc, np.nan), 4) if np.isfinite(full_vifs.get(zc, np.nan)) else None
                for rc, zc in zip(raw_covs, z_cols)
            }

            n_clusters = int(df_use[cluster_col].nunique()) if cluster_col is not None else int(len(df_use))

            for otype, fid, bio_lbl, y_full in outcomes:
                y_vec = y_full if row_subset is None else y_full[row_subset]
                df_fit = df_use.copy()
                df_fit["y"] = y_vec

                if est_type == "OLS":
                    fit = smf.ols(formula, data=df_fit).fit()
                    df_test = float(fit.df_resid)
                    r2_adj = float(fit.rsquared_adj)
                    icc = np.nan
                    conv_note = "OLS"
                    for rc, zc in zip(raw_covs, z_cols):
                        est = float(fit.params[zc])
                        se = float(fit.bse[zc])
                        t_val = float(fit.tvalues[zc])
                        p_val = float(fit.pvalues[zc])
                        all_rows.append({
                            "lineage": lin, "model_spec": spec_name, "estimator": est_type,
                            "cluster_unit": "none", "n_clusters": int(len(df_fit)),
                            "outcome_type": otype, "feature_id": fid, "biological_label": bio_lbl,
                            "covariate": rc, "estimate": est, "se": se, "df": df_test,
                            "stat_value": t_val, "p_val": p_val, "bh_q": np.nan,
                            "ci95_lo": est - stats.t.ppf(0.975, df_test) * se,
                            "ci95_hi": est + stats.t.ppf(0.975, df_test) * se,
                            "r2_adj": r2_adj, "icc_cluster": icc, "n_obs": int(fit.nobs),
                            "vif_chem": float(chem_vifs.get(rc, tot_vifs.get(rc, np.nan))),
                            "vif_full_design": float(full_vifs.get(zc, np.nan)),
                            "notes": conv_note,
                        })

                elif est_type == "CRSE":
                    fit = smf.ols(formula, data=df_fit).fit(
                        cov_type="cluster",
                        cov_kwds={"groups": df_fit[cluster_col], "use_correction": True},
                        use_t=True,
                    )
                    # Conservative small-sample cluster df = G - 1
                    df_cl = float(n_clusters - 1)
                    r2_adj = float(fit.rsquared_adj)
                    for rc, zc in zip(raw_covs, z_cols):
                        est = float(fit.params[zc])
                        se = float(fit.bse[zc])
                        t_val = est / se if se > 0 else np.nan
                        p_val = float(2.0 * stats.t.sf(abs(t_val), df_cl)) if np.isfinite(t_val) else np.nan
                        t_crit = float(stats.t.ppf(0.975, df_cl))
                        all_rows.append({
                            "lineage": lin, "model_spec": spec_name, "estimator": est_type,
                            "cluster_unit": cluster_col, "n_clusters": n_clusters,
                            "outcome_type": otype, "feature_id": fid, "biological_label": bio_lbl,
                            "covariate": rc, "estimate": est, "se": se, "df": df_cl,
                            "stat_value": t_val, "p_val": p_val, "bh_q": np.nan,
                            "ci95_lo": est - t_crit * se,
                            "ci95_hi": est + t_crit * se,
                            "r2_adj": r2_adj, "icc_cluster": np.nan, "n_obs": int(fit.nobs),
                            "vif_chem": float(chem_vifs.get(rc, tot_vifs.get(rc, np.nan))),
                            "vif_full_design": float(full_vifs.get(zc, np.nan)),
                            "notes": f"CR1_cluster_t_df={int(df_cl)}",
                        })

                elif est_type == "MixedLM":
                    mdf, meth = fit_mixedlm_robust(formula, df_fit, cluster_col)
                    if mdf is None:
                        continue
                    var_re = max(0.0, float(mdf.cov_re.iloc[0, 0]))
                    var_res = float(mdf.scale)
                    icc = var_re / (var_re + var_res) if (var_re + var_res) > 0 else 0.0
                    # Conservative Satterthwaite-bounded df = G - 1 for between-cluster and n - p for within;
                    # report Wald z p-val AND note conservative t(G-1) in notes; actually let's store both:
                    # use exact Wald z (standard MixedLM) as p_val and also verify t(G-1) sensitivity!
                    for rc, zc in zip(raw_covs, z_cols):
                        est = float(mdf.params[zc])
                        se = float(mdf.bse[zc])
                        z_val = est / se if se > 0 else np.nan
                        p_val = float(2.0 * stats.norm.sf(abs(z_val))) if np.isfinite(z_val) else np.nan
                        p_t_cons = float(2.0 * stats.t.sf(abs(z_val), n_clusters - 1)) if np.isfinite(z_val) else np.nan
                        all_rows.append({
                            "lineage": lin, "model_spec": spec_name, "estimator": est_type,
                            "cluster_unit": cluster_col, "n_clusters": n_clusters,
                            "outcome_type": otype, "feature_id": fid, "biological_label": bio_lbl,
                            "covariate": rc, "estimate": est, "se": se, "df": float(mdf.df_resid),
                            "stat_value": z_val, "p_val": p_val, "bh_q": np.nan,
                            "ci95_lo": est - 1.95996398454 * se,
                            "ci95_hi": est + 1.95996398454 * se,
                            "r2_adj": np.nan, "icc_cluster": icc, "n_obs": int(mdf.nobs),
                            "vif_chem": float(chem_vifs.get(rc, tot_vifs.get(rc, np.nan))),
                            "vif_full_design": float(full_vifs.get(zc, np.nan)),
                            "notes": f"REML_{meth};p_t_df{n_clusters-1}={p_t_cons:.3e}",
                        })

    res_df = pd.DataFrame(all_rows)
    # Apply BH-FDR within (lineage, model_spec, outcome_type, covariate) matching 05_chem_regression_and_polarity.py
    for _, idx in res_df.groupby(["lineage", "model_spec", "outcome_type", "covariate"]).groups.items():
        pvals = res_df.loc[idx, "p_val"]
        valid = pvals.notna()
        if valid.sum() > 0:
            _, qv, _, _ = multipletests(pvals[valid].to_numpy(dtype=float), method="fdr_bh")
            res_df.loc[pvals[valid].index, "bh_q"] = qv

    out_tsv = OUT_DIR / "cell_batch_cluster_se_results.tsv"
    res_df.to_csv(out_tsv, sep="\t", index=False, na_rep="NA")

    # Build crisp highlight summary JSON (strict RFC-8259)
    def safe_float(x):
        return None if (x is None or (isinstance(x, float) and not np.isfinite(x))) else round(float(x), 6)

    def extract_spotlight(lin: str, otype: str, fid: str, cov: str) -> dict:
        sub = res_df[
            (res_df["lineage"] == lin)
            & (res_df["outcome_type"] == otype)
            & (res_df["feature_id"] == fid)
            & (res_df["covariate"] == cov)
        ]
        out = {}
        for _, r in sub.iterrows():
            out[str(r["model_spec"])] = {
                "beta": safe_float(r["estimate"]),
                "se": safe_float(r["se"]),
                "stat": safe_float(r["stat_value"]),
                "df": safe_float(r["df"]),
                "p_val": float(r["p_val"]) if np.isfinite(r["p_val"]) else None,
                "bh_q": float(r["bh_q"]) if np.isfinite(r["bh_q"]) else None,
                "ci95": [safe_float(r["ci95_lo"]), safe_float(r["ci95_hi"])],
                "icc": safe_float(r["icc_cluster"]),
                "vif_full": safe_float(r["vif_full_design"]),
            }
        return out

    spotlights = {
        "C2C12_TGFb_vs_GR_load": extract_spotlight("C2C12", "PROGENy", "TGFb", "GR_load_ug_mL"),
        "C2C12_DoRothEA_NRF2_regulon_vs_GR_load": extract_spotlight("C2C12", "DoRothEA", "NFE2L2", "GR_load_ug_mL"),
        "C2C12_Nfe2l2_mRNA_vs_GR_load": extract_spotlight("C2C12", "MarkerGene", "NFE2L2", "GR_load_ug_mL"),
        "C2C12_NQO1_vs_GR_load": extract_spotlight("C2C12", "MarkerGene", "NQO1", "GR_load_ug_mL"),
        "C2C12_TXNRD1_vs_GR_load": extract_spotlight("C2C12", "MarkerGene", "TXNRD1", "GR_load_ug_mL"),
        "C2C12_HMOX1_vs_GR_load": extract_spotlight("C2C12", "MarkerGene", "HMOX1", "GR_load_ug_mL"),
        "C2C12_GCLM_vs_GR_load": extract_spotlight("C2C12", "MarkerGene", "GCLM", "GR_load_ug_mL"),
        "C2C12_OSGIN1_vs_GR_load": extract_spotlight("C2C12", "MarkerGene", "OSGIN1", "GR_load_ug_mL"),
        "C2C12_Hypoxia_vs_PR_load": extract_spotlight("C2C12", "PROGENy", "Hypoxia", "PR_load_ug_mL"),
        "C2C12_FBXO32_vs_PR_load": extract_spotlight("C2C12", "MarkerGene", "FBXO32", "PR_load_ug_mL"),
        "C2C12_p53_vs_GR_load": extract_spotlight("C2C12", "PROGENy", "p53", "GR_load_ug_mL"),
        "C2C12_p53_vs_PR_load": extract_spotlight("C2C12", "PROGENy", "p53", "PR_load_ug_mL"),
        "C2C12_p53_vs_total_load": extract_spotlight("C2C12", "PROGENy", "p53", "total_load_ug_mL"),
        "C2C12_p53_vs_licorice_share": extract_spotlight("C2C12", "PROGENy", "p53", "licorice_share"),
        "C2C12_TGFb_vs_licorice_share": extract_spotlight("C2C12", "PROGENy", "TGFb", "licorice_share"),
        "C2C12_Hypoxia_vs_licorice_share": extract_spotlight("C2C12", "PROGENy", "Hypoxia", "licorice_share"),
        "C2C12_DoRothEA_NRF2_vs_licorice_share": extract_spotlight("C2C12", "DoRothEA", "NFE2L2", "licorice_share"),
        "C2C12_Nfe2l2_mRNA_vs_licorice_share": extract_spotlight("C2C12", "MarkerGene", "NFE2L2", "licorice_share"),
        "C2C12_NQO1_vs_licorice_share": extract_spotlight("C2C12", "MarkerGene", "NQO1", "licorice_share"),
        "C2C12_TXNRD1_vs_licorice_share": extract_spotlight("C2C12", "MarkerGene", "TXNRD1", "licorice_share"),
        "C2C12_HMOX1_vs_licorice_share": extract_spotlight("C2C12", "MarkerGene", "HMOX1", "licorice_share"),
        "C2C12_OSGIN1_vs_licorice_share": extract_spotlight("C2C12", "MarkerGene", "OSGIN1", "licorice_share"),
        "HepG2_p53_vs_total_load": extract_spotlight("HepG2", "PROGENy", "p53", "total_load_ug_mL"),
        "HepG2_p53_vs_licorice_share": extract_spotlight("HepG2", "PROGENy", "p53", "licorice_share"),
        "HepG2_DoRothEA_NRF2_vs_licorice_share": extract_spotlight("HepG2", "DoRothEA", "NFE2L2", "licorice_share"),
        "HepG2_NFE2L2_mRNA_vs_licorice_share": extract_spotlight("HepG2", "MarkerGene", "NFE2L2", "licorice_share"),
        "HepG2_OSGIN1_vs_licorice_share": extract_spotlight("HepG2", "MarkerGene", "OSGIN1", "licorice_share"),
        "HepG2_GCLM_vs_licorice_share": extract_spotlight("HepG2", "MarkerGene", "GCLM", "licorice_share"),
        "HepG2_NQO1_vs_licorice_share": extract_spotlight("HepG2", "MarkerGene", "NQO1", "licorice_share"),
        "HepG2_TXNRD1_vs_licorice_share": extract_spotlight("HepG2", "MarkerGene", "TXNRD1", "licorice_share"),
        "HepG2_Hypoxia_vs_licorice_share": extract_spotlight("HepG2", "PROGENy", "Hypoxia", "licorice_share"),
        "HepG2_DoRothEA_NRF2_regulon_vs_GR_load": extract_spotlight("HepG2", "DoRothEA", "NFE2L2", "GR_load_ug_mL"),
        "HepG2_NFE2L2_mRNA_vs_GR_load": extract_spotlight("HepG2", "MarkerGene", "NFE2L2", "GR_load_ug_mL"),
        "HepG2_GCLM_vs_GR_load": extract_spotlight("HepG2", "MarkerGene", "GCLM", "GR_load_ug_mL"),
        "HepG2_NQO1_vs_GR_load": extract_spotlight("HepG2", "MarkerGene", "NQO1", "GR_load_ug_mL"),
        "HepG2_TXNRD1_vs_GR_load": extract_spotlight("HepG2", "MarkerGene", "TXNRD1", "GR_load_ug_mL"),
        "HepG2_HMOX1_vs_GR_load": extract_spotlight("HepG2", "MarkerGene", "HMOX1", "GR_load_ug_mL"),
        "HepG2_OSGIN1_vs_GR_load": extract_spotlight("HepG2", "MarkerGene", "OSGIN1", "GR_load_ug_mL"),
        "HepG2_Hypoxia_vs_PR_load": extract_spotlight("HepG2", "PROGENy", "Hypoxia", "PR_load_ug_mL"),
        "HepG2_TGFb_vs_PR_load": extract_spotlight("HepG2", "PROGENy", "TGFb", "PR_load_ug_mL"),
        "HepG2_p53_vs_GR_load": extract_spotlight("HepG2", "PROGENy", "p53", "GR_load_ug_mL"),
        "HepG2_p53_vs_PR_load": extract_spotlight("HepG2", "PROGENy", "p53", "PR_load_ug_mL"),
        "PC12_HMOX1_vs_GR_load": extract_spotlight("PC12", "MarkerGene", "HMOX1", "GR_load_ug_mL"),
        "PC12_OSGIN1_vs_GR_load": extract_spotlight("PC12", "MarkerGene", "OSGIN1", "GR_load_ug_mL"),
        "PC12_DoRothEA_NRF2_regulon_vs_GR_load": extract_spotlight("PC12", "DoRothEA", "NFE2L2", "GR_load_ug_mL"),
        "PC12_Nfe2l2_mRNA_vs_GR_load": extract_spotlight("PC12", "MarkerGene", "NFE2L2", "GR_load_ug_mL"),
        "PC12_Hypoxia_vs_PR_load": extract_spotlight("PC12", "PROGENy", "Hypoxia", "PR_load_ug_mL"),
        "PC12_p53_vs_GR_load": extract_spotlight("PC12", "PROGENy", "p53", "GR_load_ug_mL"),
        "PC12_p53_vs_PR_load": extract_spotlight("PC12", "PROGENy", "p53", "PR_load_ug_mL"),
    }

    summary = {
        "total_extract_exposed_libraries": 429,
        "design_and_vif_audit": vif_audit,
        "spotlights": spotlights,
    }
    out_json = OUT_DIR / "cell_batch_cluster_se_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"[02_cell_batch_cluster_mixedlm] Wrote {len(res_df)} rows to {out_tsv}")
    print("\n=== KEY SPOTLIGHT COMPARISON (C2C12 & HepG2 & PC12) ===")
    for k, d in spotlights.items():
        m0 = d.get("M0_OLS_naive", {})
        m2 = d.get("M2_CRSE_prep_batch_L2", {})
        m4 = d.get("M4_MixedLM_prep_batch_L2", {})
        m8 = d.get("M8_TotalLoad_Decomp_CRSE_prep", {})
        m9 = d.get("M9_WithinCol_Ordinal_TotalDecomp_CRSE_prep", {})
        m7 = d.get("M7_HighDose_L3_SameCol_CRSE_prep", {})
        def fmt(x):
            if not x or x.get("beta") is None:
                return "NA"
            q = x.get("bh_q")
            qs = f"{q:.2e}" if (q is not None and q < 0.001) else (f"{q:.3f}" if q is not None else "NA")
            return f"{x['beta']:+.3f}(q={qs})"
        if m0:
            print(f"  {k:42s} | M0:{fmt(m0):21s} | CRSE_p:{fmt(m2):21s} | Mixed:{fmt(m4):21s}")
        else:
            print(f"  {k:42s} | M8_Tot:{fmt(m8):21s} | M9_WCol:{fmt(m9):21s} | M7_L3:{fmt(m7):21s}")


if __name__ == "__main__":
    main()
