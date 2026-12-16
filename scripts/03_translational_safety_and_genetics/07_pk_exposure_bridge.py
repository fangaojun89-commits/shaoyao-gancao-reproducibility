#!/usr/bin/env python3
"""
07_pk_exposure_bridge.py
Quantitative Human Plasma PK (Sadakane et al. 2015, J Pharm Sci 104(11):3952-3959,
PMID 26211516; single oral 2.5 g and 5.0 g Shakuyakukanzoto in healthy adults) vs. In Vitro Nominal
Exposure Bridge across PC12 (4/20/100 ug/mL) and C2C12/HepG2 (20/100/500 ug/mL),
computed directly from Figshare 30962618.v4 quantitative HPLC assays.
Outputs:
  - phase2_probes/outputs/pk_exposure_bridge_sadakane2015.tsv
  - phase2_probes/outputs/pk_exposure_bridge_sadakane2015.json
"""
from __future__ import annotations

import os

import json
from pathlib import Path
import numpy as np
import pandas as pd

PHASE1A_PROC = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase1a/data/processed"))
OUT_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase2_probes/outputs"))

# Published human plasma Cmax (ng/mL) after single oral 2.5 g and 5.0 g Shakuyakukanzoto
# Source: Sadakane et al., J Pharm Sci 2015;104(11):3952-3959 (PMID: 26211516), Table 2
# Note: 18beta-glycyrrhetinic acid (GA) is a colonic microbial metabolite of glycyrrhizin (not present in raw extract).
SADAKANE_2015_PK = {
    "Paeoniflorin": {"mw": 480.46, "cmax_2_5g_ng_ml": 29.4, "cmax_5_0g_ng_ml": 51.6, "tmax_h": 1.0, "class": "PR_monoterpene_glycoside"},
    "Albiflorin": {"mw": 480.46, "cmax_2_5g_ng_ml": 18.0, "cmax_5_0g_ng_ml": 34.4, "tmax_h": 1.0, "class": "PR_monoterpene_glycoside"},
    "Glycyrrhizin": {"mw": 822.93, "cmax_2_5g_ng_ml": 10.6, "cmax_5_0g_ng_ml": 16.5, "tmax_h": 2.0, "class": "GR_triterpene_saponin_parent"},
    "Isoliquiritigenin": {"mw": 256.25, "cmax_2_5g_ng_ml": 0.11, "cmax_5_0g_ng_ml": 0.19, "tmax_h": 0.5, "class": "GR_chalcone_aglycone"},
    "Glycycoumarin": {"mw": 368.38, "cmax_2_5g_ng_ml": 2.1, "cmax_5_0g_ng_ml": 4.7, "tmax_h": 0.5, "class": "GR_arylcoumarin"},
}
METABOLITE_GA_PK = {
    "compound": "18beta-Glycyrrhetinic acid (colonic metabolite of Glycyrrhizin)",
    "mw": 470.68,
    "cmax_2_5g_ng_ml": 81.9,
    "cmax_5_0g_ng_ml": 172.0,
    "tmax_h": 9.3,
    "hsd11b2_ic50_nM_range": "5-50 nM (~2.4-23.5 ng/mL)",
    "in_vitro_parent_gap_note": "Absent from cell-free extract media lacking gut microbiota beta-glucuronidase; accounts for real-world oral 11beta-HSD2 inhibition.",
}


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    hplc = pd.read_csv(PHASE1A_PROC / "hplc_3rep_long.tsv", sep="\t")
    # Mean mg/g per extract x compound (mg/g == ug/mg; at extract dose D ug/mL, compound conc in ng/mL = (mg/g) * D)
    # Proof: 1 mg/g = 1 ug/mg = 1e-3 ug/ug = 1 ng/ug -> D ug/mL * (c mg/g) = c * D ng/mL!
    means = hplc.groupby(["extract", "solvent", "ratio", "compound"], as_index=False)["value_mg_g"].mean()

    key_extracts = ["JGW02", "JGW03", "JGW04", "JGE02", "JGE03", "JGE04"]
    doses_by_lineage = {
        "PC12": [4, 20, 100],
        "C2C12_HepG2": [20, 100, 500],
    }

    rows = []
    for _, r in means[means["extract"].isin(key_extracts)].iterrows():
        comp = str(r["compound"])
        if comp not in SADAKANE_2015_PK:
            continue
        pk = SADAKANE_2015_PK[comp]
        mg_per_g = float(r["value_mg_g"])
        for lin_grp, doses in doses_by_lineage.items():
            for d_ug_ml in doses:
                conc_ng_ml = mg_per_g * d_ug_ml
                # Dimensional analysis: 1 ng/mL = 1 ug/L = 1e-6 g/L; (1e-6 g/L) / (MW g/mol) = (1 / MW) umol/L (uM)
                conc_uM = conc_ng_ml / pk["mw"]
                fold_25 = conc_ng_ml / pk["cmax_2_5g_ng_ml"]
                fold_50 = conc_ng_ml / pk["cmax_5_0g_ng_ml"]
                rows.append({
                    "lineage_group": lin_grp,
                    "extract": r["extract"],
                    "solvent": r["solvent"],
                    "ratio_PR_GR": r["ratio"],
                    "extract_dose_ug_mL": d_ug_ml,
                    "compound": comp,
                    "compound_class": pk["class"],
                    "hplc_content_mg_g": round(mg_per_g, 4),
                    "nominal_medium_ng_mL": round(conc_ng_ml, 2),
                    "nominal_medium_uM": round(conc_uM, 4),
                    "sadakane2015_cmax_2_5g_ng_mL": pk["cmax_2_5g_ng_ml"],
                    "sadakane2015_cmax_5_0g_ng_mL": pk["cmax_5_0g_ng_ml"],
                    "fold_over_human_cmax_2_5g": round(fold_25, 2),
                    "fold_over_human_cmax_5_0g": round(fold_50, 2),
                })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_DIR / "pk_exposure_bridge_sadakane2015.tsv", sep="\t", index=False)

    # Summary highlights for 1:1 JGW03 and 1:2 JGE04 at L1/L2/L3
    jgw03_500 = out_df[(out_df["extract"] == "JGW03") & (out_df["extract_dose_ug_mL"] == 500)]
    jge04_100 = out_df[(out_df["extract"] == "JGE04") & (out_df["lineage_group"] == "PC12") & (out_df["extract_dose_ug_mL"] == 100)]
    jge04_500 = out_df[(out_df["extract"] == "JGE04") & (out_df["extract_dose_ug_mL"] == 500)]
    summary = {
        "reference": "Sadakane et al. 2015 (J Pharm Sci 104(11):3952-3959; PMID 26211516) single oral 2.5 g / 5.0 g Shakuyakukanzoto human PK",
        "n_rows": int(len(out_df)),
        "jgw03_500ug_mL_C2C12_HepG2": jgw03_500[["compound", "nominal_medium_ng_mL", "nominal_medium_uM", "fold_over_human_cmax_5_0g"]].to_dict(orient="records"),
        "jge04_100ug_mL_PC12": jge04_100[["compound", "nominal_medium_ng_mL", "nominal_medium_uM", "fold_over_human_cmax_5_0g"]].to_dict(orient="records"),
        "jge04_500ug_mL_C2C12_HepG2": jge04_500[["compound", "nominal_medium_ng_mL", "nominal_medium_uM", "fold_over_human_cmax_5_0g"]].to_dict(orient="records"),
        "metabolite_gap": METABOLITE_GA_PK,
    }
    with (OUT_DIR / "pk_exposure_bridge_sadakane2015.json").open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"[07_pk_exposure_bridge] Wrote {len(out_df)} exposure-PK rows.")
    print("  JGW03 @ 500 ug/mL (C2C12/HepG2):")
    print(jgw03_500[["compound", "nominal_medium_ng_mL", "nominal_medium_uM", "fold_over_human_cmax_5_0g"]].to_string(index=False))
    print("  JGE04 @ 100 ug/mL (PC12) & 500 ug/mL (C2C12/HepG2):")
    print(jge04_500[["compound", "nominal_medium_ng_mL", "nominal_medium_uM", "fold_over_human_cmax_5_0g"]].to_string(index=False))


if __name__ == "__main__":
    main()
