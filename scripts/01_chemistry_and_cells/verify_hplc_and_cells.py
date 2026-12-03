from pathlib import Path
import os
import json, math, pathlib
import numpy as np
import pandas as pd
from scipy import stats

root = pathlib.Path(os.environ.get("SHAOYAO_DATA_ROOT", Path(__file__).resolve().parents[1]))
out_dir = root / "gate_report/manuscript/verification_data"
out_dir.mkdir(parents=True, exist_ok=True)

# 1. Exact HPLC 6-test Gly/Pae geometric fold-difference + Welch-Satterthwaite CIs & BH FDR + 1:1 individual shifts
hplc = pd.read_csv(root / "phase1a/data/processed/hplc_3rep_long.tsv", sep="\t")
# Dry-extract mass fractions from Baek et al. Table 3 (rounded & unrounded)
# Check exact Table 3 weights in 02_hplc_nonadditivity.py
print("Unique extracts in hplc_3rep_long.tsv:", sorted(hplc["extract"].unique()))

weights = {
    ("JGW", "2:1"): (0.67, 0.33),
    ("JGW", "1:1"): (0.51, 0.49),
    ("JGW", "1:2"): (0.34, 0.66),
    ("JGE", "2:1"): (0.67, 0.33),
    ("JGE", "1:1"): (0.50, 0.50),
    ("JGE", "1:2"): (0.33, 0.67),
}
ext_map = {
    ("JGW", "2:1"): "JGW02", ("JGW", "1:1"): "JGW03", ("JGW", "1:2"): "JGW04",
    ("JGE", "2:1"): "JGE02", ("JGE", "1:1"): "JGE03", ("JGE", "1:2"): "JGE04",
}
single_map = {
    "JGW": ("JGW01", "JGW05"),
    "JGE": ("JGE01", "JGE05"),
}

rows = []
for (solv, ratio), (w_pr, w_gr) in weights.items():
    ext = ext_map[(solv, ratio)]
    pr_ext, gr_ext = single_map[solv]
    pae_co = hplc[(hplc["extract"] == ext) & (hplc["compound"] == "Paeoniflorin")].sort_values("rep")["value_mg_g"].to_numpy()
    gly_co = hplc[(hplc["extract"] == ext) & (hplc["compound"] == "Glycyrrhizin")].sort_values("rep")["value_mg_g"].to_numpy()
    pae_pr = hplc[(hplc["extract"] == pr_ext) & (hplc["compound"] == "Paeoniflorin")].sort_values("rep")["value_mg_g"].to_numpy()
    gly_gr = hplc[(hplc["extract"] == gr_ext) & (hplc["compound"] == "Glycyrrhizin")].sort_values("rep")["value_mg_g"].to_numpy()

    # Arithmetic ratio (mean/mean) and predicted IEM arithmetic ratio
    meas_arith = float(gly_co.mean() / pae_co.mean())
    pred_gly_mean = float(w_gr * gly_gr.mean())
    pred_pae_mean = float(w_pr * pae_pr.mean())
    pred_arith = float(pred_gly_mean / pred_pae_mean)
    pct_diff_arith = 100.0 * (meas_arith / pred_arith - 1.0)
    pae_pct_vs_pred = 100.0 * (float(pae_co.mean()) / pred_pae_mean - 1.0)
    gly_pct_vs_pred = 100.0 * (float(gly_co.mean()) / pred_gly_mean - 1.0)

    # Geometric log-ratio comparison with 3-source Welch-Satterthwaite df
    log_co = np.log(gly_co / pae_co)
    log_gr = np.log(w_gr * gly_gr)
    log_pr = np.log(w_pr * pae_pr)
    diff_log = float(log_co.mean() - (log_gr.mean() - log_pr.mean()))
    v1 = float(log_co.var(ddof=1) / len(log_co))
    v2 = float(log_gr.var(ddof=1) / len(log_gr))
    v3 = float(log_pr.var(ddof=1) / len(log_pr))
    se = math.sqrt(v1 + v2 + v3)
    df_ws = ((v1 + v2 + v3) ** 2) / (v1**2 / (len(log_co) - 1) + v2**2 / (len(log_gr) - 1) + v3**2 / (len(log_pr) - 1))
    t_stat = diff_log / se
    p_val = float(2 * stats.t.sf(abs(t_stat), df_ws))
    t_crit = float(stats.t.ppf(0.975, df_ws))
    geom_fold = math.exp(diff_log)
    ci_lo = math.exp(diff_log - t_crit * se)
    ci_hi = math.exp(diff_log + t_crit * se)

    rows.append({
        "protocol": "Water reflux (100 C, 3 h, 1:10)" if solv == "JGW" else "70% EtOH ultrasound (2x1 h, 1:4)",
        "solvent": solv, "ratio": ratio, "extract": ext,
        "measured_gly_pae_arith": round(meas_arith, 4),
        "predicted_gly_pae_arith": round(pred_arith, 4),
        "pct_diff_arith": round(pct_diff_arith, 2),
        "pae_pct_vs_pred": round(pae_pct_vs_pred, 2),
        "gly_pct_vs_pred": round(gly_pct_vs_pred, 2),
        "geom_fold": round(geom_fold, 4),
        "geom_ci95_lo": round(ci_lo, 4),
        "geom_ci95_hi": round(ci_hi, 4),
        "df_ws": round(df_ws, 3),
        "p_val": p_val,
    })

hdf = pd.DataFrame(rows)
# BH FDR across the 6 tests
order = np.argsort(hdf["p_val"].to_numpy())
m = len(hdf)
q = np.empty(m)
prev = 1.0
for rank_rev in range(m - 1, -1, -1):
    idx = order[rank_rev]
    val = min(prev, hdf["p_val"].iloc[idx] * m / (rank_rev + 1))
    q[idx] = val
    prev = val
hdf["bh_fdr_6"] = q
hdf.to_csv(out_dir / "hplc_6ratio_verified.tsv", sep="\t", index=False)
print("\n=== VERIFIED 6-TEST HPLC RATIO TABLE ===")
print(hdf[["solvent","ratio","measured_gly_pae_arith","predicted_gly_pae_arith","pct_diff_arith","pae_pct_vs_pred","gly_pct_vs_pred","geom_fold","geom_ci95_lo","geom_ci95_hi","p_val","bh_fdr_6"]].to_string(index=False))

# 2. Extract exact 48 preparation-by-cell-line p53 L2 contrasts & 1:2 ethanol MAPK DiD CIs across PC12/C2C12/HepG2
pl = pd.read_csv(root / "phase1a/outputs/plate_l2_audit_summary.tsv", sep="\t")
prep_p53 = pl[(pl["analysis_family"] == "L2_quad_edge") & (pl["unit_type"] == "preparation") & (pl["pathway_or_feature"] == "p53") & (~pl["target_id"].isin(["14_preparations", "16_preparations"]))].copy()
print("\n=== PER-PREPARATION L2 p53 COUNTS ===")
for lin, grp in prep_p53.groupby("lineage"):
    print(f"  {lin}: n_preps={len(grp)}, neg={(grp['estimate']<0).sum()}/{len(grp)}, mean={grp['estimate'].mean():.4f}")
prep_p53[["lineage", "target_id", "estimate", "stat_value", "p_val"]].to_csv(out_dir / "cell_48prep_p53_verified.tsv", sep="\t", index=False)

did_mapk = pl[(pl["analysis_family"] == "plate_DiD") & (pl["target_id"] == "JGE08_vs_JGE04") & (pl["pathway_or_feature"] == "MAPK")].copy()
# Compute 95% CIs directly from estimate, stat_value (t), and df1
did_rows = []
for _, r in did_mapk.iterrows():
    est = float(r["estimate"])
    tval = float(r["stat_value"])
    df1 = float(r["df1"])
    se = abs(est / tval) if tval != 0 else float("nan")
    tc = float(stats.t.ppf(0.975, df1))
    did_rows.append({
        "lineage": r["lineage"], "estimate": round(est, 4), "se": round(se, 4),
        "df": df1, "ci95_lo": round(est - tc * se, 4), "ci95_hi": round(est + tc * se, 4),
        "p_val": float(r["p_val"]), "bh_q_55": float(r["bh_q"]),
    })
did_df = pd.DataFrame(did_rows)
did_df.to_csv(out_dir / "cell_1to2_etoh_mapk_did_verified.tsv", sep="\t", index=False)
print("\n=== 1:2 ETHANOL MAPK DiD (JGE08 - JGE04) ACROSS 3 LINEAGES ===")
print(did_df.to_string(index=False))
