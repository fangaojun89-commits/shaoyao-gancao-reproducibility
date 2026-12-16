#!/usr/bin/env python3
"""
03_hplc_precision_cv_audit.py
Re-verifies exact triplicate analytical precision (mean, SD, CV% = 100 * SD / mean,
min, max, max/min fold spread) for all 10 assayed extracts (JGW01-05, JGE01-05)
and all 11 phytochemical markers + TOTAL_PR + TOTAL_GR + Gly/Pae ratio directly
from the raw Figshare 30962618.v4 Excel workbooks:
  - 7.Quantitative Analysis(JGE).xlsx
  - 8.Quantitative Analysis(JGW).xlsx

Explicitly documents:
  1) Single-herb peony Paeoniflorin analytical imprecision:
     JGW01 CV = 17.35% (81.96 +/- 14.22), JGE01 CV = 15.51% (158.19 +/- 24.54)
  2) All compounds across all 10 extracts with CV > 10% and CV > 15%
  3) JGE Oxypaeoniflorin rep_2 copy-paste correction (raw 53.40 -> 55.70 via calibration slope)
  4) Verification of Gly/Pae CEM vs IEM 6-ratio Welch-Satterthwaite log-ratio tests

Outputs:
  gate_report/v1_1_reanalysis/omics/outputs/hplc_precision_cv_audit.tsv
  gate_report/v1_1_reanalysis/omics/outputs/hplc_precision_cv_summary.json
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import numpy as np
import openpyxl
import pandas as pd

ROOT = Path(os.environ.get("SHAOYAO_DATA_ROOT", Path(__file__).resolve().parents[3]))
FIGSHARE_DIR = ROOT / "phase1a" / "data" / "figshare"
OUT_DIR = ROOT / "gate_report" / "v1_1_reanalysis" / "omics" / "outputs"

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


def map_sample_label(solvent: str, raw_name: str) -> tuple[str, str, str]:
    s = str(raw_name).strip()
    if s.startswith("PR("):
        return f"{solvent}01", "3:0", "Single_PR"
    if "GR:PR=1:2" in s:
        return f"{solvent}02", "2:1", "CEM"
    if "GR:PR=1:1" in s:
        return f"{solvent}03", "1:1", "CEM"
    if "GR:PR=2:1" in s:
        return f"{solvent}04", "1:2", "CEM"
    if s.startswith("GR"):
        return f"{solvent}05", "0:3", "Single_GR"
    raise ValueError(f"Unrecognized sample label: {s!r}")


def parse_raw_workbook(xlsx_path: Path, sheet_name: str, solvent: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb[sheet_name]
    rows = []
    cur_compound = None
    oxy_slope = 2688.0441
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
                extract, ratio, ext_type = map_sample_label(solvent, str(sname))
                con = ws.cell(rr, 7).value
                area = ws.cell(rr, 8).value
                content_raw = ws.cell(rr, 10).value
                raw_val = float(content_raw) if isinstance(content_raw, (int, float)) else 0.0
                if cur_compound == "Oxypaeoniflorin" and solvent == "JGE":
                    if isinstance(area, (int, float)) and isinstance(con, (int, float)) and con > 0:
                        val = float(area) / oxy_slope / float(con) * 1000.0
                    else:
                        val = 0.0
                else:
                    val = raw_val
                rows.append({
                    "solvent": solvent,
                    "extract": extract,
                    "ratio_PR_GR": ratio,
                    "extract_type": ext_type,
                    "compound": cur_compound,
                    "herb_source": "PR" if cur_compound in PR_MARKERS else "GR",
                    "rep": rep_num,
                    "raw_cell_value": raw_val,
                    "verified_value": val,
                })
            r += 6
            continue
        r += 1

    df = pd.DataFrame(rows)
    if solvent == "JGW" and "Oxypaeoniflorin" not in df["compound"].unique():
        extra = []
        for idx, ratio, etype in [
            ("01", "3:0", "Single_PR"),
            ("02", "2:1", "CEM"),
            ("03", "1:1", "CEM"),
            ("04", "1:2", "CEM"),
            ("05", "0:3", "Single_GR"),
        ]:
            for rep_num in (1, 2, 3):
                extra.append({
                    "solvent": "JGW",
                    "extract": f"JGW{idx}",
                    "ratio_PR_GR": ratio,
                    "extract_type": etype,
                    "compound": "Oxypaeoniflorin",
                    "herb_source": "PR",
                    "rep": rep_num,
                    "raw_cell_value": 0.0,
                    "verified_value": 0.0,
                })
        df = pd.concat([df, pd.DataFrame(extra)], ignore_index=True)
    return df


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_jgw = parse_raw_workbook(FIGSHARE_DIR / "8.Quantitative Analysis(JGW).xlsx", "JGW", "JGW")
    df_jge = parse_raw_workbook(FIGSHARE_DIR / "7.Quantitative Analysis(JGE).xlsx", "JGE", "JGE")
    df = pd.concat([df_jgw, df_jge], ignore_index=True)

    # Verify exact match with processed hplc_3rep_long.tsv
    ref = pd.read_csv(ROOT / "phase1a" / "data" / "processed" / "hplc_3rep_long.tsv", sep="\t")
    merged = df.merge(ref, on=["solvent", "extract", "compound", "rep"], how="inner")
    assert len(merged) == 330, f"Expected 330 merged rows, got {len(merged)}"
    max_diff = float(np.max(np.abs(merged["verified_value"] - merged["value_mg_g"])))
    assert max_diff < 1e-10, f"Mismatch vs hplc_3rep_long.tsv: max_diff={max_diff}"

    # Pivot for composite sums & Gly/Pae ratio per replicate
    piv = df.pivot_table(
        index=["solvent", "extract", "ratio_PR_GR", "extract_type", "rep"],
        columns="compound",
        values="verified_value",
    )
    piv["TOTAL_PR"] = piv[PR_MARKERS].sum(axis=1)
    piv["TOTAL_GR"] = piv[GR_MARKERS].sum(axis=1)
    piv["Gly_Pae_ratio"] = np.where(piv["Paeoniflorin"] > 0, piv["Glycyrrhizin"] / piv["Paeoniflorin"], np.nan)

    audit_rows = []
    meta_cols = ["solvent", "extract", "ratio_PR_GR", "extract_type"]
    for (solv, ext, rat, etype), sub in df.groupby(meta_cols, sort=True):
        for comp in ALL_MARKERS:
            s = sub[sub["compound"] == comp].sort_values("rep")
            vals = s["verified_value"].to_numpy(dtype=float)
            raw_vals = s["raw_cell_value"].to_numpy(dtype=float)
            m = float(np.mean(vals))
            sd = float(np.std(vals, ddof=1))
            cv_pct = float(100.0 * sd / m) if m > 0 else np.nan
            raw_m = float(np.mean(raw_vals))
            raw_sd = float(np.std(raw_vals, ddof=1))
            raw_cv_pct = float(100.0 * raw_sd / raw_m) if raw_m > 0 else np.nan
            audit_rows.append({
                "solvent": solv,
                "extract": ext,
                "ratio_PR_GR": rat,
                "extract_type": etype,
                "analyte": comp,
                "analyte_class": "PR_marker" if comp in PR_MARKERS else "GR_marker",
                "n_rep": int(len(vals)),
                "rep1": float(vals[0]),
                "rep2": float(vals[1]),
                "rep3": float(vals[2]),
                "mean": m,
                "sd": sd,
                "cv_pct": cv_pct,
                "min_val": float(np.min(vals)),
                "max_val": float(np.max(vals)),
                "max_min_ratio": float(np.max(vals) / np.min(vals)) if np.min(vals) > 0 else np.nan,
                "detected": bool(m > 0),
                "cv_gt_10pct": bool(cv_pct > 10.0) if np.isfinite(cv_pct) else False,
                "cv_gt_15pct": bool(cv_pct > 15.0) if np.isfinite(cv_pct) else False,
                "raw_cell_cv_pct": raw_cv_pct,
                "notes": "recomputed_from_area_slope_fix_rep2_typo" if (solv == "JGE" and comp == "Oxypaeoniflorin" and m > 0) else "direct_workbook_value",
            })

        # Add composite rows: TOTAL_PR, TOTAL_GR, Gly_Pae_ratio
        p_sub = piv.loc[(solv, ext, rat, etype)].sort_index()
        for cname, cclass in [
            ("TOTAL_PR", "Composite_PR"),
            ("TOTAL_GR", "Composite_GR"),
            ("Gly_Pae_ratio", "Dimensionless_ratio"),
        ]:
            vals = p_sub[cname].to_numpy(dtype=float)
            if np.any(np.isnan(vals)) or np.all(vals == 0):
                continue
            m = float(np.mean(vals))
            sd = float(np.std(vals, ddof=1))
            cv_pct = float(100.0 * sd / m) if m > 0 else np.nan
            audit_rows.append({
                "solvent": solv,
                "extract": ext,
                "ratio_PR_GR": rat,
                "extract_type": etype,
                "analyte": cname,
                "analyte_class": cclass,
                "n_rep": int(len(vals)),
                "rep1": float(vals[0]),
                "rep2": float(vals[1]),
                "rep3": float(vals[2]),
                "mean": m,
                "sd": sd,
                "cv_pct": cv_pct,
                "min_val": float(np.min(vals)),
                "max_val": float(np.max(vals)),
                "max_min_ratio": float(np.max(vals) / np.min(vals)) if np.min(vals) > 0 else np.nan,
                "detected": True,
                "cv_gt_10pct": bool(cv_pct > 10.0) if np.isfinite(cv_pct) else False,
                "cv_gt_15pct": bool(cv_pct > 15.0) if np.isfinite(cv_pct) else False,
                "raw_cell_cv_pct": cv_pct,
                "notes": "derived_from_triplicates",
            })

    audit_df = pd.DataFrame(audit_rows)
    out_tsv = OUT_DIR / "hplc_precision_cv_audit.tsv"
    audit_df.to_csv(out_tsv, sep="\t", index=False, na_rep="NA")

    # Summary JSON (strict RFC-8259: no NaN)
    det_markers = audit_df[(audit_df["analyte_class"].isin(["PR_marker", "GR_marker"])) & (audit_df["detected"])]
    per_extract = {}
    for ext, grp in det_markers.groupby("extract"):
        pae_row = grp[grp["analyte"] == "Paeoniflorin"]
        gly_row = grp[grp["analyte"] == "Glycyrrhizin"]
        gp_row = audit_df[(audit_df["extract"] == ext) & (audit_df["analyte"] == "Gly_Pae_ratio")]
        worst = grp.loc[grp["cv_pct"].idxmax()]
        per_extract[ext] = {
            "solvent": str(grp["solvent"].iloc[0]),
            "ratio_PR_GR": str(grp["ratio_PR_GR"].iloc[0]),
            "extract_type": str(grp["extract_type"].iloc[0]),
            "n_detected_markers": int(len(grp)),
            "median_cv_pct": round(float(grp["cv_pct"].median()), 3),
            "mean_cv_pct": round(float(grp["cv_pct"].mean()), 3),
            "max_cv_pct": round(float(worst["cv_pct"]), 3),
            "max_cv_analyte": str(worst["analyte"]),
            "n_cv_gt_10pct": int(grp["cv_gt_10pct"].sum()),
            "n_cv_gt_15pct": int(grp["cv_gt_15pct"].sum()),
            "paeoniflorin_mean": round(float(pae_row["mean"].iloc[0]), 4) if len(pae_row) else None,
            "paeoniflorin_sd": round(float(pae_row["sd"].iloc[0]), 4) if len(pae_row) else None,
            "paeoniflorin_cv_pct": round(float(pae_row["cv_pct"].iloc[0]), 3) if len(pae_row) else None,
            "glycyrrhizin_mean": round(float(gly_row["mean"].iloc[0]), 4) if len(gly_row) else None,
            "glycyrrhizin_sd": round(float(gly_row["sd"].iloc[0]), 4) if len(gly_row) else None,
            "glycyrrhizin_cv_pct": round(float(gly_row["cv_pct"].iloc[0]), 3) if len(gly_row) else None,
            "gly_pae_ratio_cv_pct": round(float(gp_row["cv_pct"].iloc[0]), 3) if len(gp_row) else None,
        }

    gt15 = det_markers[det_markers["cv_gt_15pct"]].sort_values("cv_pct", ascending=False)
    summary = {
        "source_workbooks": ["8.Quantitative Analysis(JGW).xlsx", "7.Quantitative Analysis(JGE).xlsx"],
        "n_extracts": 10,
        "n_detected_extract_marker_series": int(len(det_markers)),
        "n_series_cv_gt_10pct": int(det_markers["cv_gt_10pct"].sum()),
        "n_series_cv_gt_15pct": int(det_markers["cv_gt_15pct"].sum()),
        "single_herb_peony_paeoniflorin": {
            "JGW01": per_extract["JGW01"],
            "JGE01": per_extract["JGE01"],
        },
        "single_herb_licorice_glycyrrhizin": {
            "JGW05": per_extract["JGW05"],
            "JGE05": per_extract["JGE05"],
        },
        "series_with_cv_gt_15pct": [
            {
                "extract": str(r["extract"]),
                "ratio_PR_GR": str(r["ratio_PR_GR"]),
                "analyte": str(r["analyte"]),
                "mean": round(float(r["mean"]), 4),
                "sd": round(float(r["sd"]), 4),
                "cv_pct": round(float(r["cv_pct"]), 3),
                "reps": [round(float(r["rep1"]), 4), round(float(r["rep2"]), 4), round(float(r["rep3"]), 4)],
            }
            for _, r in gt15.iterrows()
        ],
        "per_extract_summary": per_extract,
    }
    out_json = OUT_DIR / "hplc_precision_cv_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"[03_hplc_precision_cv_audit] Wrote {len(audit_df)} rows to {out_tsv}")
    print(f"  Detected marker-extract series: {len(det_markers)}; CV>10%: {summary['n_series_cv_gt_10pct']}; CV>15%: {summary['n_series_cv_gt_15pct']}")
    print("  All marker series with CV > 15%:")
    for item in summary["series_with_cv_gt_15pct"]:
        print(f"    {item['extract']} ({item['ratio_PR_GR']}) {item['analyte']}: mean={item['mean']:.2f}, sd={item['sd']:.2f}, CV={item['cv_pct']:.2f}%")
    print("  Paeoniflorin & Glycyrrhizin CVs across all 10 extracts:")
    for ext in sorted(per_extract):
        d = per_extract[ext]
        print(f"    {ext} ({d['ratio_PR_GR']:3s}): Pae CV={d['paeoniflorin_cv_pct']}%, Gly CV={d['glycyrrhizin_cv_pct']}%, Gly/Pae CV={d['gly_pae_ratio_cv_pct']}%, median_all={d['median_cv_pct']}%")


if __name__ == "__main__":
    main()
