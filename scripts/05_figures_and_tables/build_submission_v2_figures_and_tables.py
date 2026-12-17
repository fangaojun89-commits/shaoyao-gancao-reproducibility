#!/usr/bin/env python3
"""
build_submission_v2_figures_and_tables.py  (v1.1.0)
Generates publication-grade figures (Submission_Fig1..Fig5 + FigS1) and concise Main Tables
(Submission_Table_1 & Submission_Table_2) directly from verified raw recomputations and
v1.1.0 omics/safety reanalysis outputs under gate_report/.

Publication technical specs (BMC Pharmacology and Toxicology / Springer Nature SNAPP):
  - Vector PDF (pdf.fonttype=42, 100% embedded Arial including mathtext, 600 DPI)
  - 600 DPI 24-bit RGB PNG (alpha channel stripped)
  - Print-scaled canvases ensuring all regular text spans >= 6.6 pt at 174 mm (full-page width)
  - Standardized font-weight hierarchy: regular weight on all numeric data labels and axis ticks;
    bold reserved strictly for structural anchors (panel titles, Fig 1 protocol headers, focal
    thresholds/boundaries)
  - Unified restrained cool slate-tint callout box (#F4F7FA / #94A3B8 lw=0.75 / #000000)
  - Frameless standard data-series legends (frameon=False)
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = Path(os.environ.get("SHAOYAO_DATA_ROOT", Path(__file__).resolve().parents[2]))
P1A = ROOT / "phase1a" / "outputs"
P2 = ROOT / "phase2_probes" / "outputs"
VER = ROOT / "gate_report" / "manuscript" / "verification_data"
V11_OM = ROOT / "gate_report" / "v1_1_reanalysis" / "omics" / "outputs"
V11_SF = ROOT / "gate_report" / "v1_1_reanalysis" / "safety" / "outputs"
OUT = ROOT / "gate_report" / "manuscript" / "figures_v2"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.bfit": "Arial:bold:italic",
    "mathtext.sf": "Arial",
    "mathtext.default": "regular",
    "text.color": "#000000",
    "axes.labelcolor": "#000000",
    "xtick.color": "#000000",
    "ytick.color": "#000000",
    "axes.edgecolor": "#000000",
    "font.size": 10.0,
    "axes.titlesize": 11.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.6,
    "xtick.labelsize": 9.6,
    "ytick.labelsize": 9.6,
    "legend.fontsize": 9.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 600,
})

# Restrained colorblind-safe palette
C_WATER = "#1B5E7A"
C_ETOH  = "#B84A27"
C_TEAL  = "#217B6E"
C_SLATE = "#64748B"
C_LIGHT = "#CBD5E1"
C_RED   = "#B91C1C"
C_BLACK = "#000000"

# Unified cool neutral slate-tint callout box
CALLOUT_BBOX = dict(
    boxstyle="round,pad=0.32,rounding_size=0.15",
    facecolor="#F4F7FA",
    edgecolor="#94A3B8",
    linewidth=0.75,
    alpha=0.96,
)
# Opaque white text halo for annotations crossing dashed reference lines
HALO_BBOX = dict(
    boxstyle="square,pad=0.06",
    facecolor="white",
    edgecolor="none",
    alpha=0.92,
)


def add_callout(
    ax: plt.Axes,
    x: float,
    y: float,
    text: str,
    ha: str = "left",
    va: str = "bottom",
    fontsize: float = 9.4,
    linespacing: float = 1.20,
    pad: float | None = None,
) -> None:
    bbox = dict(CALLOUT_BBOX)
    if pad is not None:
        bbox["boxstyle"] = f"round,pad={pad},rounding_size=0.15"
    ax.text(
        x, y, text,
        transform=ax.transAxes,
        ha=ha, va=va,
        fontsize=fontsize,
        linespacing=linespacing,
        color=C_BLACK,
        multialignment="left",
        zorder=10,
        bbox=bbox,
    )


def save_fig(fig: plt.Figure, stem: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    pdf_p = OUT / f"{stem}.pdf"
    png_p = OUT / f"{stem}.png"
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.10, dpi=600)
    fig.savefig(png_p, bbox_inches="tight", pad_inches=0.10, dpi=600, facecolor="white", transparent=False)
    plt.close(fig)
    # Strip alpha channel -> strict 24-bit RGB 600 DPI PNG
    with Image.open(png_p) as im:
        im.convert("RGB").save(png_p, dpi=(600, 600))


def df_to_md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]).replace("|", "/") for c in cols) + " |")
    return "\n".join(lines) + "\n"


def build_tables() -> None:
    """Build v1.1.0 Table 1 (Study Architecture) and Table 2 (Principal Quantitative Findings) from verified outputs."""
    OUT.mkdir(parents=True, exist_ok=True)

    # Load verified v1.1.0 outputs dynamically
    limma_s = json.loads((V11_OM / "gse227495_post_adjustment_limma_summary.json").read_text(encoding="utf-8"))
    ecm_s = pd.read_csv(V11_OM / "gse227495_ecm19_sensitivity.tsv", sep="\t")
    nh_res = pd.read_csv(V11_SF / "nhanes_svyglm_v1_1_results.tsv", sep="\t")
    fa_df = pd.read_csv(V11_SF / "faers_v1_1_disproportionality.tsv", sep="\t")
    fa_diur = pd.read_csv(V11_SF / "faers_v1_1_diuretic_coexposure.tsv", sep="\t")
    hsd_j = json.loads((V11_SF / "hsd11b2_renal_constraint_v1_1.json").read_text(encoding="utf-8"))

    def _ecm_row(norm: str, sub: str, c: str) -> pd.Series:
        return ecm_s[(ecm_s["row_type"] == "contrast") & (ecm_s["normalization"] == norm) & (ecm_s["sample_subset"] == sub) & (ecm_s["muscle"] == "SO") & (ecm_s["contrast_or_arm"] == c)].iloc[0]

    e_all43 = _ecm_row("TMM_log2CPM", "all43_inclusive", "JGT_All_vs_DEX")
    e_ex35  = _ecm_row("TMM_log2CPM", "excl_S3_5_n42", "JGT_All_vs_DEX")
    e_ex4   = _ecm_row("TMM_log2CPM", "excl_all4_n39", "JGT_All_vs_DEX")
    e_adj   = _ecm_row("TMM_log2CPM_adj_Clock_S44", "excl_all4_n39", "JGT_All_vs_DEX")

    def _nh_row(model: str, term: str) -> pd.Series:
        return nh_res[(nh_res["model_group"] == "Primary_NoKmeds") & (nh_res["model"] == model) & (nh_res["term"] == term)].iloc[0]

    nh_nstr_d = _nh_row("Primary_NoKmeds_Hypok_lt3.5_joint4", "stratum4NoStroke_KDeplDiuretic")
    nh_str_d  = _nh_row("Primary_NoKmeds_Hypok_lt3.5_joint4", "stratum4Stroke_KDeplDiuretic")
    nh_inter  = _nh_row("Primary_NoKmeds_Hypok_lt3.5_interaction", "stroke:k_depleting_diuretic")
    nh_kmean  = _nh_row("Primary_NoKmeds_SerumK_mmolL_joint4", "stratum4Stroke_KDeplDiuretic")

    def _fa_jp(ae: str) -> pd.Series:
        return fa_df[(fa_df["background"] == "Japan_Primary_occurcountry_JP") & (fa_df["skt_subset"] == "All_roles") & (fa_df["adverse_event"] == ae)].iloc[0]

    fa_pa   = _fa_jp("Pseudoaldosteronism")
    fa_hk   = _fa_jp("Hypokalaemia")
    fa_comp = _fa_jp("K_Pseudoaldosteronism_composite")
    fa_d_jp = fa_diur[fa_diur["stratum"] == "Japan_Primary_AllRoles"].iloc[0]
    fa_d_gl = fa_diur[fa_diur["stratum"] == "Global_AllRoles"].iloc[0]

    m0_v = limma_s["paired_voom_models"]["voom_9arm_M0_naive"]
    m1_v = limma_s["paired_voom_models"]["voom_9arm_M1_QC4"]
    m2_j = limma_s["paired_voom_models"]["voom_6jgt_M2_QC3_ClockMouse_S44"]

    gn = hsd_j["resources"]["gnomad_v4"]

    t1 = pd.DataFrame([
        {
            "Study Component": "Extract chemistry (Figshare v4; Baek et al., 2026)",
            "Experimental Units": "10 extracts across 2 protocols (3 analytical repeats/extract; 11 markers)",
            "Exposure / Sampling Frame": "Water reflux (100 °C, 3 h, 1:10) vs. 70% EtOH ultrasound (2 × 1 h, 1:4); 2:1, 1:1, 1:2",
            "Analytical Question": "Do co-extract marker ratios match yield-weighted single-herb predictions, and how repeatable are single-herb references?",
        },
        {
            "Study Component": "Multi-lineage cell transcriptomes (GSE298414, GSE289929, GSE297726, GSE295069, GSE227494, GSE299063)",
            "Experimental Units": "513 catalogue profiles (429 extract-exposed; 16 preparations × 3 lineages; 522 normalized)",
            "Exposure / Sampling Frame": "PC12 (4, 20, 100 µg/mL), C2C12 & HepG2 (20, 100, 500 µg/mL); fixed 6-well plate columns",
            "Analytical Question": "Which transcriptional axes survive batch/plate-column confounding and preparation-clustered inference?",
        },
        {
            "Study Component": "Mouse paired skeletal muscle (GSE227495; Kim et al., 2024)",
            "Experimental Units": "43 male C57BL/6N mice (86 paired gastrocnemius & soleus libraries; 9 arms)",
            "Exposure / Sampling Frame": "Oral aqueous co-extract (100 or 400 mg/kg/d) + IP DEX (25 mg/kg/d) vs. DEX & resveratrol (200 mg/kg/d)",
            "Analytical Question": "Do apparent herb-ratio-by-muscle interactions survive outlier QC, sequential circadian drift, and S4-4 batch adjustment?",
        },
        {
            "Study Component": "Human chronic spastic contracture muscle (GSE31243; Smith et al., 2012)",
            "Experimental Units": "20 pediatric participants (10 CP, 10 surgical controls; 2 hamstrings/person)",
            "Exposure / Sampling Frame": "Untreated chronic clinical contracture (GPL571 RMA & GCRMA; age/sex adjusted)",
            "Analytical Question": "How does the common 19-gene ECM score behave in chronic human muscle contracture?",
        },
        {
            "Study Component": "Human acute spinal cord injury muscle (GSE21497; Urso et al., 2007; Reich et al., 2010)",
            "Experimental Units": "10 adult SCI patients (20 paired vastus lateralis biopsies, day 2 & day 5)",
            "Exposure / Sampling Frame": "Untreated acute neurogenic unloading (GPL570 MAS5 log2 + quantile normalization)",
            "Analytical Question": "Does the identical 19-gene ECM score diverge during acute unloading vs. chronic contracture?",
        },
        {
            "Study Component": "US population electrolyte survey (CDC NHANES 2011–March 2020)",
            "Experimental Units": "23,216 adults descriptive / 23,172 adjusted survey regression (68 strata, 140 PSUs; df = 72)",
            "Exposure / Sampling Frame": "Clinical stroke history & K-depleting diuretics → serum K; non-Kampo baseline (R survey::svyglm)",
            "Analytical Question": "What is the 4-stratum baseline hypokalemia risk and stroke × diuretic interaction prior to herbal exposure?",
        },
        {
            "Study Component": "Spontaneous adverse event reports (OpenFDA FAERS; READUS-PV)",
            "Experimental Units": "1,057 Japan reports (N = 538,436 JP background); 1,209 global sensitivity (N = 21,054,159)",
            "Exposure / Sampling Frame": "Spontaneous reports stratified by ICH E2B drug role and complete K-diuretic brand/generic matching",
            "Analytical Question": "Do hypokalemia and pseudoaldosteronism signals persist under Japan-restricted background and drug-role stratification?",
        },
        {
            "Study Component": "Human renal HSD11B2 cis-eQTL & constraint audit (NephQTL2, Susztak, GTEx, gnomAD v4)",
            "Experimental Units": "Kidney tubule/meta cohorts (N = 311/240, 659, 686, 73/103); gnomAD v4 & OMIM *614232/#218030",
            "Exposure / Sampling Frame": "Germline renal cis-regulatory availability & recessive loss-of-function constraint (16q22.1)",
            "Analytical Question": "Are valid renal HSD11B2 cis-eQTL instruments available for two-sample Mendelian randomization?",
        },
    ])
    t1.to_csv(OUT / "Submission_Table_1_Study_Architecture.tsv", sep="\t", index=False)
    (OUT / "Submission_Table_1_Study_Architecture.md").write_text(
        "# Table 1. Study cohorts, experimental units, sampling frames, and analytical questions.\n\n" + df_to_md(t1),
        encoding="utf-8",
    )

    t2 = pd.DataFrame([
        {
            "Domain": "Chemistry (Water reflux)",
            "Contrast / Endpoint": "Co-extract vs. predicted Gly/Pae (2:1, 1:1, 1:2)",
            "Primary Estimate (95% CI)": "Fold 0.60 (0.41–0.88), 0.53 (0.36–0.79), 0.67 (0.45–1.00)",
            "Multiplicity-Adjusted P / FDR": "BH q = 0.039, 0.036, 0.061 (6 ratio tests); JGW01 Pae CV = 17.4%",
            "Interpretation Boundary": "Analytical repeatability (n = 3); reflects complete water reflux protocol (100 °C, 3 h, 1:10)",
        },
        {
            "Domain": "Chemistry (70% EtOH ultrasound)",
            "Contrast / Endpoint": "Co-extract vs. predicted Gly/Pae (2:1, 1:1, 1:2)",
            "Primary Estimate (95% CI)": "Fold 1.75 (1.25–2.45), 1.22 (0.87–1.72), 1.94 (1.40–2.70)",
            "Multiplicity-Adjusted P / FDR": "BH q = 0.036, 0.151, 0.036 (6 ratio tests); JGE01 Pae CV = 15.5%",
            "Interpretation Boundary": "Analytical repeatability (n = 3); reflects complete 70% EtOH ultrasound protocol (2 × 1 h, 1:4)",
        },
        {
            "Domain": "Cell cultures (429 exposed)",
            "Contrast / Endpoint": "Plate-column p53 dip & batch/CRSE redox axes",
            "Primary Estimate (95% CI)": "p53 mid-dip 47/48; CRSE C2C12 NQO1 +1.18, TGF-β -0.51, NRF2 regulon +0.29; HepG2 OSGIN1 +0.42",
            "Multiplicity-Adjusted P / FDR": "Prep-clustered CRSE q = 5.5e-10 (NQO1), 5.8e-7 (TGF-β), 1.6e-4 (NRF2); p53 high-conc. same-col. q ≥ 0.21",
            "Interpretation Boundary": "p53 confounded by fixed columns; NRF2 regulon & redox targets survive same-column high-conc.; NFE2L2 mRNA null",
        },
        {
            "Domain": "Cell cultures (PC12 1:2 EtOH)",
            "Contrast / Endpoint": "MAPK endpoint contrast (JGE08 − JGE04) & JGE04 genes",
            "Primary Estimate (95% CI)": "MAPK contrast -0.440 (-0.631 to -0.250); PC12 KCNQ3 -1.15, KCNA3 -0.99, CHAC1 +0.60",
            "Multiplicity-Adjusted P / FDR": "MAPK nominal P = 0.0030, BH q = 0.134 (55 contrasts); JGE04 genes q ≤ 0.033",
            "Interpretation Boundary": "Candidate readout for counterbalanced repeat; no functional electrophysiology or free-medium PK",
        },
        {
            "Domain": "Mouse paired muscle (n = 43)",
            "Contrast / Endpoint": "Ratio × Muscle 2-df interaction (naive vs. adjusted)",
            "Primary Estimate (95% CI)": (
                f"Naive: {m0_v['n_fdr05']} voom / 381 dual (G8 vs G9 Resv r = 0.949, 0 DEGs); "
                f"QC4: {m1_v['n_fdr05']}; Clock+S4-4 adj: {m2_j['n_fdr05']} (6-JGT) / 0 dual overlap"
            ),
            "Multiplicity-Adjusted P / FDR": (
                f"Cebpb FDR {m0_v['cebpb']['bh_fdr']:.2e} (naive) → {m2_j['cebpb']['bh_fdr']:.3f} (6-JGT adj., P = {m2_j['cebpb']['p_val']:.3f})"
            ),
            "Interpretation Boundary": "Apparent ratio × muscle signal confounded by sequential circadian drift, S4-4 soleus step, and 4 outliers",
        },
        {
            "Domain": "Mouse 19-gene ECM (n = 43)",
            "Contrast / Endpoint": "Soleus JGT − DEX sensitivity (all 43 → QC → Clock+S4-4)",
            "Primary Estimate (95% CI)": (
                f"All 43: {e_all43['estimate']:.2f} ({e_all43['ci95_lo']:.2f} to {e_all43['ci95_hi']:.2f}); "
                f"Excl S3-5: {e_ex35['estimate']:.2f} ({e_ex35['ci95_lo']:.2f} to {e_ex35['ci95_hi']:.2f}); "
                f"Excl 4: {e_ex4['estimate']:.2f}; Clock+S4-4 adj: +{e_adj['estimate']:.2f} ({e_adj['ci95_lo']:.2f} to {e_adj['ci95_hi']:.2f})"
            ),
            "Multiplicity-Adjusted P / FDR": (
                f"P = {e_all43['p_val']:.3f} (all 43), {e_ex35['p_val']:.4f} (excl S3-5), "
                f"{e_ex4['p_val']:.3f} (excl 4), {e_adj['p_val']:.3f} (Clock+S4-4 adj.)"
            ),
            "Interpretation Boundary": "Unadjusted drop driven by S2-4/S3-5 outliers and sacrifice/batch drift; null after adjustment (Resv adj. P = 0.632)",
        },
        {
            "Domain": "Human CP contracture (n = 20)",
            "Contrast / Endpoint": "Common 19-gene ECM score (CP vs. TD hamstrings)",
            "Primary Estimate (95% CI)": "Unadj +0.93 (0.45–1.41); Age+sex RMA +0.71 (0.08–1.35); GCRMA +0.92 (0.09–1.76)",
            "Multiplicity-Adjusted P / FDR": "P = 0.00067 (unadj); P = 0.029 (RMA adj); P = 0.032 (GCRMA adj)",
            "Interpretation Boundary": "Untreated pediatric contracture (CP mean 10.45 vs. TD 14.75 yr); no herbal intervention",
        },
        {
            "Domain": "Human acute SCI (n = 10)",
            "Contrast / Endpoint": "Common 19-gene ECM score (Day 5 vs. Day 2 vastus lateralis)",
            "Primary Estimate (95% CI)": "-0.47 (-0.99 to 0.05); single-gene COL4A1 -1.03",
            "Multiplicity-Adjusted P / FDR": "Paired score P = 0.073; COL4A1 genome FDR = 0.0078",
            "Interpretation Boundary": "Untreated acute neurogenic unloading; opposite direction to chronic CP contracture",
        },
        {
            "Domain": "Population survey (NHANES)",
            "Contrast / Endpoint": "4-stratum svyglm K < 3.5 & stroke × K-diuretic (N = 23,172)",
            "Primary Estimate (95% CI)": (
                f"No stroke+diur aOR {nh_nstr_d['or_or_beta']:.2f} ({nh_nstr_d['ci95_lo']:.2f}–{nh_nstr_d['ci95_hi']:.2f}); "
                f"Stroke+diur aOR {nh_str_d['or_or_beta']:.2f} ({nh_str_d['ci95_lo']:.2f}–{nh_str_d['ci95_hi']:.2f}); "
                f"Interaction OR {nh_inter['or_or_beta']:.3f}; mean K {nh_kmean['or_or_beta']:.3f} mmol/L"
            ),
            "Multiplicity-Adjusted P / FDR": (
                f"P = {nh_nstr_d['p_val']:.2e} (no stroke+diur); P = {nh_str_d['p_val']:.2e} (stroke+diur); "
                f"interaction P = {nh_inter['p_val']:.4f}"
            ),
            "Interpretation Boundary": "Pre-exposure US baseline (68 strata, 140 PSUs; no K-meds); stroke carries 2.8× diuretic use (28.6% vs. 10.2%)",
        },
        {
            "Domain": "Pharmacovigilance (FAERS)",
            "Contrast / Endpoint": "Japan-primary SKT disproportionality & diuretic co-exposure",
            "Primary Estimate (95% CI)": (
                f"JP Pseudoaldo ROR {fa_pa['ror']:.2f} (IC025 {fa_pa['ic025']:.2f}); "
                f"Hypokalaemia {fa_hk['ror']:.2f} (IC025 {fa_hk['ic025']:.2f}); "
                f"K-comp {fa_comp['ror']:.2f}; K-diur JP OR {fa_d_jp['fisher_or']:.2f} / Global {fa_d_gl['fisher_or']:.2f}"
            ),
            "Multiplicity-Adjusted P / FDR": (
                f"JP Fisher P = {fa_pa['fisher_p']:.2e} (PA), {fa_hk['fisher_p']:.2e} (HK), "
                f"{fa_d_jp['fisher_p']:.4f} (JP diur); Suspect vs Concomitant 24.4% vs 2.0%"
            ),
            "Interpretation Boundary": "READUS-PV Japan-restricted background (N = 538,436); 91% global reports list SKT as Concomitant; no incidence",
        },
        {
            "Domain": "Human renal HSD11B2 audit",
            "Contrast / Endpoint": "4 kidney eQTL cohorts (N = 73–686) + gnomAD v4 + OMIM",
            "Primary Estimate (95% CI)": (
                f"0 renal HSD11B2 cis-eQTLs across NephQTL2, Sheng, Liu (Table S4/S5), & GTEx; "
                f"gnomAD v4 pLI = {gn['pLI']:.1e}, LOEUF = {gn['LOEUF_oe_lof_upper']:.2f}, missense Z = {gn['mis_z']:.2f}"
            ),
            "Multiplicity-Adjusted P / FDR": "NephQTL2 TUBE FDR = 0.348, GLOM FDR = 0.588; Liu S11/S12: 8 meQTL CpGs, 37 eQTMs",
            "Interpretation Boundary": "Autosomal-recessive AME (OMIM #218030) tolerates het LoF; absence of common renal IVs withholds renal MR",
        },
    ])
    t2.to_csv(OUT / "Submission_Table_2_Principal_Quantitative_Findings.tsv", sep="\t", index=False)
    (OUT / "Submission_Table_2_Principal_Quantitative_Findings.md").write_text(
        "# Table 2. Principal quantitative findings, uncertainty intervals, multiplicity-adjusted values, and interpretation boundaries.\n\n" + df_to_md(t2),
        encoding="utf-8",
    )


def build_fig1() -> None:
    """Fig 1: Marker Balance (Dumbbell Measured vs Predicted + Log-Scale Geometric Fold Forest + Single-Herb Peony CV)."""
    h6 = pd.read_csv(VER / "hplc_6ratio_verified.tsv", sep="\t")
    cv_df = pd.read_csv(V11_OM / "hplc_precision_cv_audit.tsv", sep="\t")
    cv_jgw1 = float(cv_df[(cv_df["extract"] == "JGW01") & (cv_df["analyte"] == "Paeoniflorin")]["cv_pct"].iloc[0])
    cv_jge1 = float(cv_df[(cv_df["extract"] == "JGE01") & (cv_df["analyte"] == "Paeoniflorin")]["cv_pct"].iloc[0])

    y_pos = [5.4, 4.4, 3.4, 2.0, 1.0, 0.0]
    labels = ["2:1", "1:1", "1:2", "2:1", "1:1", "1:2"]
    colors = [C_WATER] * 3 + [C_ETOH] * 3

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 4.8), gridspec_kw={"wspace": 0.25})

    # Panel A: Measured vs Predicted Gly/Pae dumbbell plot
    for y, (_, r), col in zip(y_pos, h6.iterrows(), colors):
        m_v = float(r["measured_gly_pae_arith"])
        p_v = float(r["predicted_gly_pae_arith"])
        ax1.plot([p_v, m_v], [y, y], color=col, lw=2.0, zorder=2)
        ax1.scatter([p_v], [y], s=58, facecolors="white", edgecolors=col, lw=1.7, zorder=4)
        ax1.scatter([m_v], [y], s=58, facecolors=col, edgecolors=col, lw=1.2, zorder=5)
        off = -0.26 if m_v < p_v else 0.26
        ha = "right" if m_v < p_v else "left"
        ax1.text(m_v + off, y, f"{m_v:.2f}", va="center", ha=ha, fontsize=9.2, color=C_BLACK)

    ax1.text(0.05, 6.08, "Water reflux (100 °C, 3 h, 1:10 w/v)", fontsize=9.4, fontweight="bold", color=C_WATER)
    ax1.text(0.05, 2.66, "70% ethanol ultrasound (2 × 1 h, 1:4 w/v)", fontsize=9.4, fontweight="bold", color=C_ETOH)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.set_ylabel("Crude-herb mass ratio (Peony : Licorice)")
    ax1.set_xlabel("Glycyrrhizin / Paeoniflorin ratio")
    ax1.set_xlim(-0.55, 9.5)
    ax1.set_ylim(-2.15, 6.65)
    ax1.set_title("A  Measured vs. predicted marker ratio", loc="left", pad=8)
    h_m = ax1.scatter([], [], s=52, facecolors=C_BLACK, edgecolors=C_BLACK, label="Measured co-extract")
    h_p = ax1.scatter([], [], s=52, facecolors="white", edgecolors=C_BLACK, lw=1.6, label="Predicted single-herb mixture")
    ax1.legend(handles=[h_m, h_p], frameon=False, labelcolor=C_BLACK, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=9.4)

    # Panel B: Geometric fold-difference (95% CI) on log scale
    ax2.axvline(1.0, color=C_SLATE, ls="--", lw=1.0, zorder=1)
    for y, (_, r), col in zip(y_pos, h6.iterrows(), colors):
        gf = float(r["geom_fold"])
        lo = float(r["geom_ci95_lo"])
        hi = float(r["geom_ci95_hi"])
        qv = float(r["bh_fdr_6"])
        ax2.errorbar([gf], [y], xerr=[[gf - lo], [hi - gf]], fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=3.8, ms=6.2, zorder=4)
        ax2.text(
            hi * 1.09, y,
            rf"{gf:.2f}× ($\mathit{{q}}$={qv:.3f})",
            va="center", ha="left",
            fontsize=9.0,
            color=C_BLACK,
            zorder=6,
            bbox=HALO_BBOX,
        )

    ax2.set_xscale("log")
    ax2.set_xticks([0.33, 0.5, 1.0, 2.0, 3.0])
    ax2.set_xticklabels(["0.33", "0.5", "1", "2", "3"])
    ax2.set_xlim(0.28, 10.5)
    ax2.set_ylim(-2.15, 6.65)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels)
    ax2.set_xlabel("Geometric fold difference (Co-extract / Pred., 95% CI)")
    ax2.set_title("B  Co-extract deviation relative to prediction", loc="left", pad=8)
    ax2.text(0.30, 6.08, r"Water reflux (4/6 total ratio tests $\mathbfit{q}$<0.05)", fontsize=9.2, fontweight="bold", color=C_WATER)
    ax2.text(0.30, 2.66, "70% ethanol ultrasound", fontsize=9.2, fontweight="bold", color=C_ETOH)
    add_callout(
        ax2, 0.02, 0.02,
        f"1:1 driver inversion (Pae / Gly):\nWater: +63.0% / −12.5% | EtOH: −1.6% / +21.0%\nSingle-herb Pae CV: JGW01 {cv_jgw1:.1f}%, JGE01 {cv_jge1:.1f}%",
        ha="left", va="bottom", fontsize=8.8, linespacing=1.18,
    )

    save_fig(fig, "Submission_Fig1_Chemistry_Nonadditivity")


def build_fig2() -> None:
    """Fig 2: 3-lineage plate design (A, B), batch/CRSE-adjusted non-confounded axes (C), & PC12 JGE04 shifts (D)."""
    df48 = pd.read_csv(VER / "cell_48prep_p53_exact.tsv", sep="\t")
    did  = pd.read_csv(VER / "cell_1to2_etoh_mapk_did_verified.tsv", sep="\t")
    c_v11 = pd.read_csv(V11_OM / "cell_batch_cluster_se_results.tsv", sep="\t")
    gm1a = json.loads((P1A / "phase1a_gate_metrics.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(9.5, 7.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.45, wspace=0.44)

    # Panel A: All 48 preparation-by-cell-line middle-concentration p53 contrasts
    ax = fig.add_subplot(gs[0, 0])
    lins = ["PC12", "C2C12", "HepG2"]
    cols_lin = [C_WATER, C_TEAL, C_ETOH]
    rng = np.random.default_rng(42)
    ax.axvline(0.0, color=C_SLATE, ls="--", lw=1.0, zorder=1)
    for idx, (lin, col) in enumerate(zip(lins, cols_lin)):
        vals = df48[df48["lineage"] == lin]["p53_mid_minus_endpoint_mean"].to_numpy(dtype=float)
        jitter = rng.uniform(-0.11, 0.11, size=len(vals))
        ax.scatter(vals, np.full_like(vals, idx - 0.08) + jitter, s=22, facecolors="none", edgecolors=col, lw=1.15, alpha=0.92, zorder=4)
        mv = float(vals.mean())
        ax.plot([mv, mv], [idx - 0.20, idx + 0.22], color=col, ls=":", lw=0.9, alpha=0.75, zorder=2)
        ax.scatter([mv], [idx + 0.22], s=38, marker="D", facecolors=col, edgecolors=C_BLACK, lw=0.5, zorder=5)
        n_neg = int((vals < 0).sum())
        ax.text(0.06, idx, f"mean = −{abs(mv):.3f}\n({n_neg}/{len(vals)} < 0)", va="center", ha="left", fontsize=9.8, color=C_BLACK)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["PC12\n(n=144)", "C2C12\n(n=144)", "HepG2\n(n=141)"], fontsize=9.8)
    ax.tick_params(axis="x", labelsize=9.8)
    ax.invert_yaxis()
    ax.set_xlim(-1.16, 0.78)
    ax.set_ylim(2.58, -0.58)
    ax.set_xlabel("Middle-conc. p53 − endpoint mean (PROGENy)", fontsize=10.4)
    ax.set_title("A  Middle-conc. p53 pattern (47/48 preps)", loc="left", pad=8)
    h1 = ax.scatter([], [], s=24, facecolors="none", edgecolors=C_BLACK, lw=1.15, label="Preparation")
    h2 = ax.scatter([], [], s=38, marker="D", facecolors=C_BLACK, edgecolors=C_BLACK, lw=0.5, label="Lineage mean")
    ax.legend(handles=[h1, h2], frameon=False, labelcolor=C_BLACK, loc="upper left", fontsize=9.8)

    # Panel B: 1:2 Ethanol MAPK DiD (JGE08 - JGE04)
    ax = fig.add_subplot(gs[0, 1])
    ax.axvline(0.0, color=C_SLATE, ls="--", lw=1.0, zorder=1)
    for idx, (lin, col) in enumerate(zip(lins, cols_lin)):
        r = did[did["lineage"] == lin].iloc[0]
        est, lo, hi, pv, qv = float(r["estimate"]), float(r["ci95_lo"]), float(r["ci95_hi"]), float(r["p_val"]), float(r["bh_q_55"])
        ax.errorbar([est], [idx], xerr=[[est - lo], [hi - est]], fmt="D", color=col, ecolor=col, elinewidth=1.8, capsize=3.8, ms=5.8, zorder=4)
        s_est = f"−{abs(est):.3f}" if est < 0 else f"+{est:.3f}"
        ax.text(
            est, idx - 0.25,
            rf"{s_est} ($\mathit{{p}}$={pv:.3f}, $\mathit{{q}}$={qv:.3f})",
            ha="center", va="bottom",
            fontsize=9.8,
            color=C_BLACK,
            zorder=6,
            bbox=HALO_BBOX,
        )
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["PC12\n(4 vs. 100 µg/mL)", "C2C12\n(20 vs. 500 µg/mL)", "HepG2\n(100 vs. 500 µg/mL)"], fontsize=9.8)
    ax.tick_params(axis="x", labelsize=9.8)
    ax.invert_yaxis()
    ax.set_xlim(-1.02, 0.74)
    ax.set_ylim(2.45, -0.64)
    ax.set_xlabel("MAPK endpoint DiD (Separate − Co-extract, 95% CI)", fontsize=10.4)
    ax.set_title("B  1:2 ethanol extraction MAPK contrast", loc="left", pad=8)

    # Panel C: Batch-adjusted + preparation-clustered CRSE chemical-load associations (zero column-confounded p53; DoRothEA NRF2 regulon)
    ax = fig.add_subplot(gs[1, 0])
    m2 = c_v11[c_v11["model_spec"] == "M2_CRSE_prep_batch_L2"]
    specs_c = [
        ("C2C12", "PROGENy_TGFb",          "GR_load_ug_mL", "C2C12 TGF-β ~ licorice"),
        ("C2C12", "NQO1_mRNA",             "GR_load_ug_mL", "C2C12 NQO1 ~ licorice"),
        ("HepG2", "PROGENy_Hypoxia",       "PR_load_ug_mL", "HepG2 Hypoxia ~ peony"),
        ("C2C12", "PROGENy_Hypoxia",       "PR_load_ug_mL", "C2C12 Hypoxia ~ peony"),
        ("C2C12", "HMOX1_mRNA",            "GR_load_ug_mL", "C2C12 HMOX1 ~ licorice"),
        ("HepG2", "GCLM_mRNA",             "GR_load_ug_mL", "HepG2 GCLM ~ licorice"),
        ("HepG2", "OSGIN1_mRNA",           "GR_load_ug_mL", "HepG2 OSGIN1 ~ licorice"),
        ("C2C12", "DoRothEA_NRF2_regulon", "GR_load_ug_mL", "C2C12 NRF2 regulon ~ lic."),
    ]
    rows_c = []
    for lin, blbl, cov, disp in specs_c:
        r = m2[(m2["lineage"] == lin) & (m2["biological_label"] == blbl) & (m2["covariate"] == cov)].iloc[0]
        rows_c.append((disp, float(r["estimate"]), float(r["bh_q"])))
    yc = np.arange(len(rows_c))
    betas = [x[1] for x in rows_c]
    cols_c = [C_WATER if b < 0 else C_ETOH for b in betas]
    ax.barh(yc, betas, color=cols_c, height=0.60)
    ax.axvline(0.0, color=C_BLACK, lw=0.9)
    for i, (disp, bv, qv) in enumerate(rows_c):
        ha = "right" if bv < 0 else "left"
        off = -0.05 if bv < 0 else 0.05
        sb = f"−{abs(bv):.2f}" if bv < 0 else f"+{bv:.2f}"
        sq = f"{qv:.1e}" if qv < 0.001 else f"{qv:.3f}"
        ax.text(bv + off, i, rf"{sb} ($\mathit{{q}}$={sq})", va="center", ha=ha, fontsize=9.8, color=C_BLACK)
    ax.set_yticks(yc)
    ax.set_yticklabels([x[0] for x in rows_c], fontsize=9.8)
    ax.tick_params(axis="x", labelsize=9.8)
    ax.invert_yaxis()
    ax.set_xlim(-2.90, 3.15)
    ax.set_ylim(11.6, -0.65)
    ax.set_xlabel("Batch-adj. slope (CRSE by prep; chem VIF ≤ 1.80)", fontsize=10.4)
    ax.set_title("C  Batch-adjusted chemical-load axes", loc="left", pad=8)
    add_callout(
        ax, 0.02, 0.02,
        "p53: column-confounded (same-col. null)\nNFE2L2 mRNA: null (HepG2 q=0.31)\nHepG2 redox targets survive same-col.",
        ha="left", va="bottom", fontsize=9.5, linespacing=1.16,
    )

    # Panel D: PC12 JGE04 (100 µg/mL, Gly/Pae=7.72) gene-level transcript shifts
    ax = fig.add_subplot(gs[1, 1])
    adv = gm1a["stress_and_controls"]["adverse_markers_summary"]
    genes_d = ["KCNQ3", "KCNA3", "KCNQ5", "KCNQ2", "TSC22D3", "TRIB3", "CHAC1"]
    vals_d = [adv[g]["PC12"]["logFC"] for g in genes_d]
    qs_d   = [adv[g]["PC12"]["bh_q"] for g in genes_d]
    yd = np.arange(len(genes_d))
    ax.barh(yd, vals_d, color=[C_WATER if v < 0 else C_ETOH for v in vals_d], height=0.58)
    ax.axvline(0.0, color=C_BLACK, lw=0.9)
    for i, (v, qv) in enumerate(zip(vals_d, qs_d)):
        ha = "right" if v < 0 else "left"
        off = -0.06 if v < 0 else 0.06
        sv = f"−{abs(v):.2f}" if v < 0 else f"+{v:.2f}"
        lbl = rf"{sv} ($\mathit{{q}}$={qv:.1e})" if qv < 0.01 else rf"{sv} ($\mathit{{q}}$={qv:.3f})"
        ax.text(v + off, i, lbl, va="center", ha=ha, fontsize=9.8, color=C_BLACK)
    ax.set_yticks(yd)
    ax.set_yticklabels(genes_d, fontsize=9.8)
    ax.tick_params(axis="x", labelsize=9.8)
    ax.invert_yaxis()
    ax.set_xlim(-4.05, 3.65)
    ax.set_xlabel(r"$\log_2$ fold change vs. vehicle (PC12 JGE04, 100 µg/mL)", fontsize=10.4)
    ax.set_title("D  PC12 JGE04 ion-channel & stress shifts", loc="left", pad=8)
    add_callout(ax, 0.98, 0.97, "Transcriptional\nshifts only;\nno functional assay", ha="right", va="top", fontsize=9.8)

    save_fig(fig, "Submission_Fig2_Cell_Design_and_Chemical_Axes")


def build_fig3() -> None:
    """Fig 3 (v1.1.0 Redesign): Mouse GSE227495 9-Arm Cebpb/Resv Parity, Circadian Drift, S4-4 Step & Post-Adjustment Collapse."""
    ceb9 = pd.read_csv(V11_OM / "gse227495_cebpb_all9arms.tsv", sep="\t")
    circ = pd.read_csv(V11_OM / "gse227495_circadian_batch_audit.tsv", sep="\t")
    limm = json.loads((V11_OM / "gse227495_post_adjustment_limma_summary.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(10.4, 8.0))
    gs = gridspec.GridSpec(2, 2, hspace=0.45, wspace=0.42)

    # Panel A: All 9 arms (n=43 mice) paired GA - SO Cebpb trajectory + S4-4 boundary + G8 vs G9 Resv parity
    ax1 = fig.add_subplot(gs[0, 0])
    arm_order = ["NonTreat", "DEX", "JGT02_100", "JGT02_400", "JGT03_100", "JGT03_400", "JGT04_100", "JGT04_400", "Resv_200"]
    arm_lbls  = ["G1\nNT", "G2\nDEX", "G3\n2:1\n100", "G4\n2:1\n400", "G5\n1:1\n100", "G6\n1:1\n400", "G7\n1:2\n100", "G8\n1:2\n400", "G9\nResv"]
    ax1.axhline(0.0, color=C_SLATE, ls="--", lw=0.9, zorder=1)
    ax1.axvline(3.0, color=C_RED, ls="--", lw=1.1, zorder=2)
    ax1.text(3.18, 1.56, "S4-4 step", color=C_RED, fontweight="bold", fontsize=9.6, ha="left", va="top")

    rng = np.random.default_rng(11)
    for ai, arm in enumerate(arm_order):
        sub = ceb9[ceb9["arm"] == arm]
        vals = sub["cebpb_ga_minus_so"].to_numpy(dtype=float)
        mv = float(vals.mean())
        ax1.plot([ai - 0.28, ai + 0.28], [mv, mv], color=C_BLACK, lw=2.0, zorder=3)
        for _, row in sub.iterrows():
            v = float(row["cebpb_ga_minus_so"])
            post = int(row["post_s44_era"]) == 1
            outl = bool(row["outlier_mouse_all4"])
            dx = float(rng.uniform(-0.14, 0.14))
            if arm == "JGT02_400":
                dx = -0.18 if not post else +0.18
            col = C_ETOH if post else C_WATER
            mk = "D" if outl else "o"
            ax1.scatter([ai + dx], [v], s=42 if outl else 38, marker=mk,
                        facecolors="white" if outl else col, edgecolors=C_BLACK if outl else col,
                        lw=1.3 if outl else 0.8, alpha=0.95, zorder=5)

    ax1.set_xticks(range(len(arm_order)))
    ax1.set_xticklabels(arm_lbls, fontsize=9.4)
    ax1.set_xlim(-0.6, 8.6)
    ax1.set_ylim(-3.45, 1.68)
    ax1.set_ylabel(r"GA − SO $\mathit{Cebpb}$ ($\log_2$ CPM)")
    ax1.set_title(r"A  Paired $\mathbfit{Cebpb}$ across all 9 arms (n = 43)", loc="left", pad=8)
    h_pre  = ax1.scatter([], [], s=38, marker="o", facecolors=C_WATER, edgecolors=C_WATER, label="Pre-S4-4")
    h_post = ax1.scatter([], [], s=38, marker="o", facecolors=C_ETOH, edgecolors=C_ETOH, label="Post-S4-4")
    h_out  = ax1.scatter([], [], s=40, marker="D", facecolors="white", edgecolors=C_BLACK, lw=1.3, label="QC outlier")
    ax1.legend(handles=[h_pre, h_post, h_out], frameon=False, labelcolor=C_BLACK, loc="upper left", fontsize=9.3, handletextpad=0.25, borderaxespad=0.2)
    add_callout(
        ax1, 0.98, 0.02,
        "G8 (1:2, 400) vs. G9 (Resv):\n381-gene r = 0.949 (380/381 sign)\n0/15,328 DEGs (Cebpb p = 0.996)",
        ha="right", va="bottom", fontsize=9.4, linespacing=1.18,
    )

    # Panel B: Sequential-order (1..43) monotonic circadian drift in GA (All 9 arms vs DEX G2-G9)
    ax2 = fig.add_subplot(gs[0, 1])
    genes_b = ["Per2", "Tef", "Per3", "Hlf", "Fkbp5", "Arntl", "Clock"]
    c_ga = circ[(circ["audit_section"] == "circadian_drift_spearman") & (circ["muscle"] == "GA")]
    rho_all = [float(c_ga[(c_ga["scope"] == "All_9_arms_G1_G9_n43") & (c_ga["feature"] == g)]["estimate"].iloc[0]) for g in genes_b]
    rho_dex = [float(c_ga[(c_ga["scope"] == "DEX_arms_G2_G9_n38") & (c_ga["feature"] == g)]["estimate"].iloc[0]) for g in genes_b]
    yb = np.arange(len(genes_b))
    bh = 0.34
    ax2.axvline(0.0, color=C_BLACK, lw=0.9)
    ax2.barh(yb - bh / 2, rho_all, height=bh, color=C_WATER, label="All 9 arms (n=43)")
    ax2.barh(yb + bh / 2, rho_dex, height=bh, color=C_TEAL, label="DEX G2–G9 (n=38)")
    for i, (ra, rd) in enumerate(zip(rho_all, rho_dex)):
        sa = f"+{ra:.2f}" if ra > 0 else f"−{abs(ra):.2f}"
        sd = f"+{rd:.2f}" if rd > 0 else f"−{abs(rd):.2f}"
        ax2.text(ra + (0.04 if ra > 0 else -0.04), i - bh / 2, sa, va="center", ha="left" if ra > 0 else "right", fontsize=9.4, color=C_BLACK)
        ax2.text(rd + (0.04 if rd > 0 else -0.04), i + bh / 2, sd, va="center", ha="left" if rd > 0 else "right", fontsize=9.4, color=C_BLACK)
    ax2.set_yticks(yb)
    ax2.set_yticklabels(genes_b, fontsize=9.6, fontstyle="italic")
    ax2.invert_yaxis()
    ax2.set_xlim(-1.28, 1.32)
    ax2.set_ylim(6.75, -0.75)
    ax2.set_xlabel("Spearman ρ vs. sequential mouse order (GA)")
    ax2.set_title("B  Circadian & GR drift across sacrifice order", loc="left", pad=8)
    ax2.legend(frameon=False, labelcolor=C_BLACK, loc="lower right", fontsize=9.4, handlelength=1.1)
    # Placed in completely open TOP-LEFT quadrant (y=0..3 all bars go right)
    add_callout(
        ax2, 0.02, 0.97,
        "Clock PC1 variance:\nGA 75.1% | SO 85.0%\nGA–SO r = 0.788",
        ha="left", va="top", fontsize=9.4, linespacing=1.18,
    )

    # Panel C: Abrupt soleus-only S4-4 technical batch cliff across mouse_seq 1..43
    ax3 = fig.add_subplot(gs[1, 0])
    seq = ceb9["mouse_seq"].to_numpy(dtype=float)
    lars = ceb9["lars2_so_log2cpm"].to_numpy(dtype=float)
    rn7  = ceb9["rn7s2_so_log2cpm"].to_numpy(dtype=float)
    pre_m = ceb9["post_s44_era"].to_numpy() == 0
    post_m = ~pre_m

    ax3.axvline(17.5, color=C_RED, ls="--", lw=1.1, zorder=2)
    ax3.text(18.2, 11.05, "S4-4 cliff (seq = 18)", color=C_RED, fontweight="bold", fontsize=9.5, ha="left", va="top")
    ax3.scatter(seq, lars, s=36, c=C_WATER, alpha=0.92, zorder=4, label=r"SO $\mathit{Lars2}$")
    ax3.scatter(seq, rn7, s=36, marker="^", c=C_ETOH, alpha=0.92, zorder=4, label=r"SO $\mathit{Rn7s2}$")
    ax3.plot([1, 17], [lars[pre_m].mean(), lars[pre_m].mean()], color=C_WATER, lw=2.0, zorder=3)
    ax3.plot([18, 43], [lars[post_m].mean(), lars[post_m].mean()], color=C_WATER, lw=2.0, zorder=3)
    ax3.plot([1, 17], [rn7[pre_m].mean(), rn7[pre_m].mean()], color=C_ETOH, lw=2.0, zorder=3)
    ax3.plot([18, 43], [rn7[post_m].mean(), rn7[post_m].mean()], color=C_ETOH, lw=2.0, zorder=3)

    ax3.set_xlim(0, 44.5)
    ax3.set_ylim(-4.6, 11.45)
    ax3.set_xlabel("Sequential mouse order (G1-1 = 1 to G9-5 = 43)")
    ax3.set_ylabel(r"Soleus expression ($\log_2$ CPM)")
    ax3.set_title("C  Soleus-only S4-4 technical batch step", loc="left", pad=8)
    ax3.legend(frameon=False, labelcolor=C_BLACK, loc="upper left", fontsize=9.4, handletextpad=0.3)
    add_callout(
        ax3, 0.98, 0.02,
        "Post- vs. pre-S4-4 (SO vs. GA):\nLars2: SO +1.80 | GA −0.11 (p=0.30)\nRn7s2: SO +2.81 | GA −0.18 (p=0.28)\nRplp2: SO +0.61 | GA −0.04 (p=0.60)",
        ha="right", va="bottom", fontsize=9.3, linespacing=1.15,
    )

    # Panel D: Progressive limma/voom Ratio x Muscle collapse (M0 -> M1 -> M2)
    ax4 = fig.add_subplot(gs[1, 1])
    pv = limm["paired_voom_models"]
    ov = limm["dual_model_overlap_counts"]
    bars_d = [
        ("M0: Naive 9-arm\nvoom (n=43)",               pv["voom_9arm_M0_naive"]["n_fdr05"],               C_SLATE, r"479 ($\mathit{Cebpb}$ q=2.4e-7)"),
        ("M1: Excl. 4 QC\noutliers (n=39)",            pv["voom_9arm_M1_QC4"]["n_fdr05"],                 C_ETOH,  r"2,076 ($\mathit{Cebpb}$ q=1.1e-7)"),
        ("M2a: 6-JGT QC3\n+ S4-4 only (n=26)",         pv["voom_6jgt_M2a_QC3_S44_only"]["n_fdr05"],       C_WATER, r"943 ($\mathit{Cebpb}$ q=0.008)"),
        ("M2b: 6-JGT QC3\n+ Clock only (n=26)",        pv["voom_6jgt_M2b_QC3_ClockMouse_only"]["n_fdr05"], C_TEAL, r"4 ($\mathit{Cebpb}$ q=0.137)"),
        ("M2: 6-JGT QC3 +\nClock + S4-4 (n=26)",       pv["voom_6jgt_M2_QC3_ClockMouse_S44"]["n_fdr05"],  C_BLACK, r"0 ($\mathit{Cebpb}$ q=0.586)"),
        ("M2: 9-arm dual-\nmodel overlap (n=39)",      ov["post_adj_9arm_M2_ClockMouse_S44_overlap"],     C_BLACK, r"0 (voom $\mathit{Cebpb}$ q=0.218)"),
    ]
    yd = np.arange(len(bars_d))
    cnts = [b[1] for b in bars_d]
    ax4.barh(yd, cnts, color=[b[2] for b in bars_d], height=0.58)
    for i, (_, cnt, _, lbl) in enumerate(bars_d):
        ax4.text(cnt + 45, i, lbl, va="center", ha="left", fontsize=9.4, color=C_BLACK)
    ax4.set_yticks(yd)
    ax4.set_yticklabels([b[0] for b in bars_d], fontsize=9.4)
    ax4.invert_yaxis()
    ax4.set_xlim(0, 3950)
    ax4.set_ylim(9.1, -0.65)
    ax4.set_xlabel("Significant interaction genes (BH FDR < 0.05 / 15,328)")
    ax4.set_title("D  Post-adjustment interaction collapse", loc="left", pad=8)
    add_callout(
        ax4, 0.02, 0.02,
        "4 QC outlier libraries:\nG3-1, S3-5: necrosis (Myh3/Postn)\nS4-1: fast-twitch | S2-4: macrophage",
        ha="left", va="bottom", fontsize=9.3, linespacing=1.16,
    )

    save_fig(fig, "Submission_Fig3_Mouse_Paired_Muscle_Interaction")


def build_fig4_and_s1() -> None:
    """Fig 4: Mouse 19-gene ECM QC/Adjustment Sensitivity (A) & Untreated Human Cohorts (B) + Fig S1 heatmap."""
    ecm_s = pd.read_csv(V11_OM / "gse227495_ecm19_sensitivity.tsv", sep="\t")
    hu = json.loads((VER / "human_19gene_ecm_verified.json").read_text(encoding="utf-8"))
    g19 = pd.read_csv(VER / "unified_19gene_ecm_gene_level.tsv", sep="\t")

    def _get_so(norm: str, sub: str, con: str) -> tuple[float, float, float, float]:
        r = ecm_s[
            (ecm_s["row_type"] == "contrast")
            & (ecm_s["normalization"] == norm)
            & (ecm_s["sample_subset"] == sub)
            & (ecm_s["muscle"] == "SO")
            & (ecm_s["contrast_or_arm"] == con)
        ].iloc[0]
        return float(r["estimate"]), float(r["ci95_lo"]), float(r["ci95_hi"]), float(r["p_val"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.8, 5.6), gridspec_kw={"wspace": 0.40})

    # Panel A: Mouse 19-gene ECM soleus sensitivity ladder
    ax1.axvline(0.0, color=C_SLATE, ls="--", lw=1.0, zorder=1)
    m_items = [
        ("JGT − DEX\n(all 43 mice)",          _get_so("TMM_log2CPM", "all43_inclusive", "JGT_All_vs_DEX"),          C_TEAL),
        ("JGT − DEX\n(excl. S3-5, n=42)",     _get_so("TMM_log2CPM", "excl_S3_5_n42", "JGT_All_vs_DEX"),            C_TEAL),
        ("JGT − DEX\n(excl. 4, n=39)",        _get_so("TMM_log2CPM", "excl_all4_n39", "JGT_All_vs_DEX"),            C_TEAL),
        ("JGT − DEX\n(Clock+S4-4, n=39)",     _get_so("TMM_log2CPM_adj_Clock_S44", "excl_all4_n39", "JGT_All_vs_DEX"), C_WATER),
        ("DEX − NonTreat\n(excl. 4, n=39)",   _get_so("TMM_log2CPM", "excl_all4_n39", "DEX_vs_NonTreat"),           C_SLATE),
        ("Resv − DEX\n(excl. 4, n=39)",       _get_so("TMM_log2CPM", "excl_all4_n39", "Resv_200_vs_DEX"),           C_ETOH),
    ]
    for i, (lbl, (est, lo, hi, pv), col) in enumerate(m_items):
        ax1.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=3.8, ms=6.0, zorder=4)
        s_est = f"−{abs(est):.2f}" if est < 0 else f"+{est:.2f}"
        s_lo  = f"−{abs(lo):.2f}" if lo < 0 else f"+{lo:.2f}"
        s_hi  = f"−{abs(hi):.2f}" if hi < 0 else f"+{hi:.2f}"
        sp = f"{pv:.4f}" if pv < 0.002 else f"{pv:.3f}"
        ax1.text(est, i - 0.24, rf"{s_est} ({s_lo} to {s_hi}; $\mathit{{p}}$={sp})", ha="center", va="bottom", fontsize=9.5, color=C_BLACK, zorder=6, bbox=HALO_BBOX)
    ax1.set_yticks(range(len(m_items)))
    ax1.set_yticklabels([x[0] for x in m_items], fontsize=9.6)
    ax1.tick_params(axis="x", labelsize=9.6)
    ax1.invert_yaxis()
    ax1.set_xlim(-2.05, 1.45)
    ax1.set_ylim(7.35, -0.78)
    ax1.set_xlabel(r"Mean 19-gene $\log_2$ difference (95% CI)", fontsize=10.4)
    ax1.set_title("A  Mouse soleus ECM sensitivity (GSE227495)", loc="left", pad=8)
    add_callout(
        ax1, 0.02, 0.02,
        "Clock + S4-4 adj. (n=39):\nResv − DEX = −0.17 (p=0.632)\nGA JGT − DEX = −0.12 (p=0.365)",
        ha="left", va="bottom", fontsize=9.4, linespacing=1.18,
    )

    # Panel B: Human skeletal muscle context (GSE31243 & GSE21497)
    ax2.axvline(0.0, color=C_SLATE, ls="--", lw=1.0, zorder=1)
    h_items = [
        ("CP vs. TD\n(RMA unadjusted)", hu["gse31243_rma"]["unadj"], C_WATER),
        ("CP vs. TD\n(RMA age + sex)", hu["gse31243_rma"]["agesex"], C_WATER),
        ("CP vs. TD\n(GCRMA age + sex)", hu["gse31243_gcrma"]["agesex"], C_TEAL),
        ("Acute SCI\n(Day 5 vs. Day 2)", hu["gse21497_sci"], C_ETOH),
    ]
    for i, (lbl, obj, col) in enumerate(h_items):
        est = float(obj["est"]); lo, hi = float(obj["ci95"][0]), float(obj["ci95"][1])
        ax2.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=4.0, ms=6.4, zorder=4)
        s_est = f"−{abs(est):.2f}" if est < 0 else f"+{est:.2f}"
        s_lo  = f"−{abs(lo):.2f}" if lo < 0 else f"+{lo:.2f}"
        s_hi  = f"−{abs(hi):.2f}" if hi < 0 else f"+{hi:.2f}"
        ax2.text(est, i - 0.24, f"{s_est} ({s_lo} to {s_hi})", ha="center", va="bottom", fontsize=9.6, color=C_BLACK, zorder=6, bbox=HALO_BBOX)
    ax2.set_yticks([0, 1, 2, 3])
    ax2.set_yticklabels([x[0] for x in h_items], fontsize=9.6)
    ax2.tick_params(axis="x", labelsize=9.6)
    ax2.invert_yaxis()
    ax2.set_xlim(-1.55, 2.25)
    ax2.set_ylim(3.55, -0.68)
    ax2.set_xlabel(r"Mean 19-gene $\log_2$ difference (95% CI)", fontsize=10.4)
    ax2.set_title("B  Untreated human cohorts (GSE31243 & GSE21497)", loc="left", pad=8)

    save_fig(fig, "Submission_Fig4_Unified_19Gene_ECM_Cross_Cohort")

    # Figure S1: Complete 19-gene heatmap (clean 3-line mouse labels -> zero x-tick touching)
    g312_full = pd.read_csv(ROOT / "phase1b/outputs/gse31243_all_genes_limma.tsv", sep="\t").set_index("gene_symbol")
    g214_full = pd.read_csv(P2 / "gse21497_all_genes_limma.tsv", sep="\t").set_index("gene_symbol")
    g19 = g19.copy()
    g19["cp_agesex_logfc"] = [float(g312_full.loc[s, "cp_vs_td_adj_agesex_logfc"]) for s in g19["gene_symbol"]]
    sci_vals = []
    for s in g19["gene_symbol"]:
        key = "CTGF" if (s == "CCN2" and "CCN2" not in g214_full.index and "CTGF" in g214_full.index) else s
        sci_vals.append(float(g214_full.loc[key, "logFC"]) if key in g214_full.index else float("nan"))
    g19["sci_d5_vs_d2_logfc"] = sci_vals
    g19.to_csv(VER / "unified_19gene_ecm_gene_level.tsv", sep="\t", index=False)

    g19_s = g19.sort_values("cp_unadj_logfc", ascending=False).reset_index(drop=True)
    cols_h = ["mouse_so_logfc", "mouse_ga_logfc", "cp_unadj_logfc", "cp_agesex_logfc", "sci_d5_vs_d2_logfc"]
    col_lbls = ["Mouse Soleus\nJGT vs. DEX\n(all 43)", "Mouse Gastroc\nJGT vs. DEX\n(all 43)", "Human CP\nUnadjusted\n(n = 20)", "Human CP\nAge + Sex\n(n = 20)", "Human Acute SCI\nDay 5 vs. Day 2\n(n = 10)"]
    mat = g19_s[cols_h].to_numpy(dtype=float)

    fig_s, ax_s = plt.subplots(figsize=(7.6, 6.9))
    im = ax_s.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-1.5, vmax=1.5)
    ax_s.set_xticks(np.arange(len(col_lbls)))
    ax_s.set_xticklabels(col_lbls, fontsize=9.1, color=C_BLACK)
    ax_s.set_yticks(np.arange(len(g19_s)))
    ax_s.set_yticklabels(g19_s["gene_symbol"].tolist(), fontsize=9.2, color=C_BLACK)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if not math.isnan(v):
                sv = f"−{abs(v):.2f}" if v < 0 else f"+{v:.2f}"
                ax_s.text(j, i, sv, ha="center", va="center", fontsize=8.8, color="white" if abs(v) > 0.85 else C_BLACK)
    cbar = fig_s.colorbar(im, ax=ax_s, fraction=0.036, pad=0.03)
    cbar.set_label(r"Mean $\log_2$ expression difference", fontsize=10.2, color=C_BLACK)
    cbar.ax.tick_params(labelsize=9.4, colors=C_BLACK)
    ax_s.set_title("Gene-level differences across the common 19-gene ECM panel", loc="left", pad=10, fontsize=11.0, color=C_BLACK)
    save_fig(fig_s, "Submission_FigS1_19Gene_ECM_Heatmap")


def build_fig5() -> None:
    """Fig 5 (v1.1.0 Redesign): NHANES 4-stratum svyglm (A), READUS-PV Japan-primary FAERS (B), & 4-Cohort Renal HSD11B2 Audit (C)."""
    nh_str = pd.read_csv(V11_SF / "nhanes_svyglm_v1_1_strata.tsv", sep="\t").set_index("stratum")
    nh_res = pd.read_csv(V11_SF / "nhanes_svyglm_v1_1_results.tsv", sep="\t")
    fa_df  = pd.read_csv(V11_SF / "faers_v1_1_disproportionality.tsv", sep="\t")
    fa_di  = pd.read_csv(V11_SF / "faers_v1_1_diuretic_coexposure.tsv", sep="\t")
    hsd_j  = json.loads((V11_SF / "hsd11b2_renal_constraint_v1_1.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(9.5, 8.6))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.12, 1.05], width_ratios=[1.02, 1.15], hspace=0.44, wspace=0.50)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    # Panel A: NHANES 2011-March 2020 (Exact R survey::svyglm 4-stratum vulnerability + interaction)
    strata = ["NoStroke_NoKDeplDiuretic", "Stroke_NoKDeplDiuretic", "NoStroke_KDeplDiuretic", "Stroke_KDeplDiuretic"]
    slbls = ["No stroke\nNo diur.\n(n=19,560)", "Stroke\nNo diur.\n(n=666)", "No stroke\n+K diur.\n(n=2,696)", "Stroke\n+K diur.\n(n=294)"]
    k35 = [float(nh_str.loc[s, "weighted_hypok_lt35_pct"]) for s in strata]
    k38 = [float(nh_str.loc[s, "weighted_lowk_lt38_pct"]) for s in strata]
    xa = np.arange(len(strata))
    bw, off = 0.31, 0.20
    ax1.bar(xa - off, k35, bw, color=C_ETOH, label=r"$\mathrm{K}^+$<3.5")
    ax1.bar(xa + off, k38, bw, color=C_WATER, label=r"$\mathrm{K}^+$<3.8 mmol/L")
    for i, (v35, v38) in enumerate(zip(k35, k38)):
        ax1.text(i - off - 0.07, v35 + 1.1, f"{v35:.1f}%", ha="center", va="bottom", fontsize=9.8, color=C_BLACK)
        ax1.text(i + off, v38 + 2.2, f"{v38:.1f}%", ha="center", va="bottom", fontsize=9.8, color=C_BLACK)
    ax1.set_xticks(xa)
    ax1.set_xticklabels(slbls, fontsize=9.8)
    ax1.tick_params(axis="y", labelsize=9.8)
    ax1.set_xlim(-0.62, 3.62)
    ax1.set_ylim(0, 92)
    ax1.set_ylabel("Survey-weighted prevalence (%)", fontsize=10.4)
    ax1.set_title("A  NHANES baseline risk (N = 23,216)\n[Exposure: stroke & diuretics]", loc="left", fontsize=11.0, pad=7)
    ax1.legend(frameon=False, labelcolor=C_BLACK, loc="upper left", ncol=2, fontsize=9.8, handlelength=1.1, columnspacing=0.9, bbox_to_anchor=(-0.02, 1.02))

    def _nh_val(mod: str, term: str) -> pd.Series:
        return nh_res[(nh_res["model_group"] == "Primary_NoKmeds") & (nh_res["model"] == mod) & (nh_res["term"] == term)].iloc[0]

    r_nsd = _nh_val("Primary_NoKmeds_Hypok_lt3.5_joint4", "stratum4NoStroke_KDeplDiuretic")
    r_sd  = _nh_val("Primary_NoKmeds_Hypok_lt3.5_joint4", "stratum4Stroke_KDeplDiuretic")
    r_int = _nh_val("Primary_NoKmeds_Hypok_lt3.5_interaction", "stroke:k_depleting_diuretic")
    add_callout(
        ax1, 0.02, 0.86,
        f"svyglm K < 3.5 (no K-meds):\nNo stroke + diur: aOR {r_nsd['or_or_beta']:.2f}\nStroke + diur: aOR {r_sd['or_or_beta']:.2f}\nStroke × diur: OR {r_int['or_or_beta']:.2f} (p={r_int['p_val']:.3f})\nDiuretic use: 28.6% vs. 10.2%",
        ha="left", va="top", fontsize=9.7, linespacing=1.16,
    )

    # Panel B: OpenFDA FAERS READUS-PV Japan-Restricted Primary (N = 538,436, SKT n = 1,057)
    keep_ae = [
        "Pseudoaldosteronism",
        "K_Pseudoaldosteronism_composite",
        "Blood potassium decreased",
        "Hypokalaemia",
        "Muscular weakness",
        "Oedema peripheral",
        "Electrocardiogram QT prolonged",
        "Rhabdomyolysis",
    ]
    fsub = fa_df[(fa_df["background"] == "Japan_Primary_occurcountry_JP") & (fa_df["skt_subset"] == "All_roles") & (fa_df["adverse_event"].isin(keep_ae))].copy()
    fsub["ord"] = fsub["adverse_event"].map({k: i for i, k in enumerate(keep_ae)})
    fsub = fsub.sort_values("ord")
    yb = np.arange(len(fsub))
    ax2.axvline(1.0, color=C_SLATE, ls="--", lw=0.9, zorder=1)
    for i, (_, r) in enumerate(fsub.iterrows()):
        ror = (int(r["a_drug_ae"]) * int(r["d_other_other"])) / (int(r["b_drug_other"]) * int(r["c_other_ae"]))
        lo, hi, ic025 = float(r["ror_ci95_lo"]), float(r["ror_ci95_hi"]), float(r["ic025"])
        col = C_ETOH if ic025 > 0 else C_SLATE
        ax2.errorbar([ror], [i], xerr=[[ror - lo], [hi - ror]], fmt="o", color=col, ecolor=col, elinewidth=1.6, capsize=3.0, ms=5.6, zorder=4)
        s_ic = f"+{ic025:.2f}" if ic025 > 0 else f"−{abs(ic025):.2f}"
        ax2.text(hi * 1.18, i, f"{ror:.1f} ({s_ic})" if ror >= 10 else f"{ror:.2f} ({s_ic})", va="center", ha="left", fontsize=9.8, color=C_BLACK)

    ax2.set_xscale("log")
    ax2.set_xticks([1, 10, 100, 1000])
    ax2.set_xticklabels(["1", "10", "100", "1,000"], fontsize=9.8)
    lbl_map = {
        "K_Pseudoaldosteronism_composite": r"$\mathrm{K}^+$/Pseudoaldo.",
        "Blood potassium decreased": r"Blood $\mathrm{K}^+$ decreased",
        "Electrocardiogram QT prolonged": "ECG QT prolonged",
    }
    ax2.set_yticks(yb)
    ax2.set_yticklabels([f"{lbl_map.get(r['adverse_event'], r['adverse_event'])} (n={int(r['a_drug_ae'])})" for _, r in fsub.iterrows()], fontsize=9.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0.45, 3200)
    # Dedicated open band below Rhabdomyolysis (y=7) so bottom callout never touches ANY label
    ax2.set_ylim(12.2, -0.65)
    ax2.set_xlabel(r"Japan-primary ROR (95% CI) & Norén $\mathrm{IC}_{025}$", fontsize=10.4)
    ax2.set_title("B  OpenFDA FAERS Japan primary (n = 1,057)\n[Reporting imbalance; not incidence]", loc="left", fontsize=11.0, pad=7)
    d_jp = fa_di[fa_di["stratum"] == "Japan_Primary_AllRoles"].iloc[0]
    d_gl = fa_di[fa_di["stratum"] == "Global_AllRoles"].iloc[0]
    add_callout(
        ax2, 0.02, 0.02,
        f"JP Suspect vs. Concom.: 24.4% vs. 2.0% (100% PA)\nK-diuretic (LASIX): JP OR {d_jp['fisher_or']:.2f} (p={d_jp['fisher_p']:.3f}); Gl. {d_gl['fisher_or']:.2f}\nILD/Hepatic ROR: 21.9/25.8 → 1.68/1.64",
        ha="left", va="bottom", fontsize=9.6, linespacing=1.16,
    )

    # Panel C (Full width): 4-Cohort Renal HSD11B2 Zero-eQTL & Recessive/Epigenetic Audit (NO 13q34)
    cohorts_c = [
        ("Liu et al. 2022 Kidney Meta\n(Table S4: 10,430 eGenes)",           686, "N = 686  |  0 HSD11B2 eQTLs  (8 meQTLs, 37 eQTMs)"),
        ("Sheng et al. 2021 Susztak\n(6,594 tubule / 7,243 glom)",          659, "N = 659 (356/303)  |  0 HSD11B2 eQTLs"),
        ("NephQTL2 Tubulointerstitium\n(Han et al. 2023; 24,475 genes)",    311, "N = 311  |  0 eQTLs  (FDR = 0.348)"),
        ("NephQTL2 Glomerulus\n(Han et al. 2023; 24,475 genes)",            240, "N = 240  |  0 eQTLs  (FDR = 0.588)"),
        ("GTEx v10 / v8 Kidney Cortex\n(Portal API v2; non-renal unprox.)", 103, "N = 103 (v8: 73)  |  0 eQTLs"),
    ]
    yc = np.arange(len(cohorts_c))
    ns = [c[1] for c in cohorts_c]
    ax3.barh(yc, ns, color=C_LIGHT, edgecolor=C_SLATE, lw=1.0, height=0.58, zorder=3)
    for i, (_, nv, annot) in enumerate(cohorts_c):
        ax3.text(nv + 22, i, annot, va="center", ha="left", fontsize=9.8, color=C_BLACK)
    ax3.set_yticks(yc)
    ax3.set_yticklabels([c[0] for c in cohorts_c], fontsize=9.8)
    ax3.tick_params(axis="x", labelsize=9.8)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 2280)
    ax3.set_ylim(4.75, -0.65)
    ax3.set_xlabel(r"Kidney eQTL cohort sample size ($\mathit{N}$); all 5 compartments yield 0 $\mathit{HSD11B2}$ $\mathit{cis}$-eQTLs", fontsize=10.4)
    ax3.set_title(r"C  Human renal $\mathbfit{HSD11B2}$ $\mathbfit{cis}$-eQTL audit [Exposure: germline proxies]", loc="left", fontsize=11.0, pad=8)

    gn = hsd_j["resources"]["gnomad_v4"]
    add_callout(
        ax3, 0.99, 0.04,
        "Genetic-instrument abstention (no renal MR):\n"
        "• OMIM *614232/#218030 AME is autosomal recessive\n"
        f"• gnomAD v4: pLI = $1.2\\times 10^{{-5}}$, LOEUF = {gn['LOEUF_oe_lof_upper']:.2f}, missense Z = {gn['mis_z']:.2f}\n"
        "  (het LoF tolerated; not dominant haploinsufficiency)\n"
        "• Liu 2022 epigenetics: 8 meQTL CpGs ($p=3.1\\times 10^{{-34}}$),\n"
        "  37 eQTMs (lead $\\beta = -0.48$, FDR = $1.0\\times 10^{{-17}}$)",
        ha="right", va="bottom", fontsize=9.7, linespacing=1.18,
    )

    save_fig(fig, "Submission_Fig5_Translational_Safety_Context")


def main() -> None:
    build_tables()
    build_fig1()
    build_fig2()
    build_fig3()
    build_fig4_and_s1()
    build_fig5()
    print("[build_submission_v2 v1.1.0] Generated 600 DPI RGB PNGs, pure-Arial vector PDFs, and Tables 1–2.")


if __name__ == "__main__":
    main()
