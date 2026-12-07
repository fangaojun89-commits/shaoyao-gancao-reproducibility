#!/usr/bin/env python3
"""
build_submission_v2_figures_and_tables.py
Generates clean, uncluttered, journal-ready publication figures (Submission_Fig1..Fig5 + FigS1)
and concise Main Tables (Submission_Table_1 & Submission_Table_2) directly from verified raw
recomputations and M1-M4 analytical outputs under gate_report/manuscript/.
"""
from __future__ import annotations

import json
import os
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = Path(os.environ.get("SHAOYAO_DATA_ROOT", Path(__file__).resolve().parents[2]))
P1A = ROOT / "phase1a" / "outputs"
P2 = ROOT / "phase2_probes" / "outputs"
VER = ROOT / "gate_report" / "manuscript" / "verification_data"
OUT = ROOT / "gate_report" / "manuscript" / "figures_v2"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
})

# Restrained Nature/BJP colorblind-safe palette
C_WATER = "#1B5E7A"
C_ETOH  = "#B84A27"
C_TEAL  = "#217B6E"
C_SLATE = "#64748B"
C_AMBER = "#C27D1A"
C_DARK  = "#1E293B"
C_LIGHT = "#94A3B8"


def save_fig(fig: plt.Figure, stem: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight", dpi=300)
    fig.savefig(OUT / f"{stem}.png", bbox_inches="tight", dpi=300)
    plt.close(fig)


def df_to_md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]).replace("|", "/") for c in cols) + " |")
    return "\n".join(lines) + "\n"


def build_tables() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    # Table 1: Concise Study Architecture (Units, Sampling Frame, Question Addressed)
    t1 = pd.DataFrame([
        {
            "Study Component": "Extract chemistry (Figshare v4; Baek et al., 2026)",
            "Experimental Units": "10 extracts across 2 protocols (3 analytical repeats/extract; 11 markers)",
            "Exposure / Sampling Frame": "Water reflux (100 °C, 3 h, 1:10) vs. 70% EtOH ultrasound (2 × 1 h, 1:4); 2:1, 1:1, 1:2",
            "Analytical Question": "Do co-extract marker ratios match yield-weighted single-herb extract predictions?",
        },
        {
            "Study Component": "Multi-lineage cell transcriptomes (GSE298414, GSE289929, GSE297726, GSE295069, GSE227494, GSE299063)",
            "Experimental Units": "513 catalogue profiles (429 extract-exposed; 16 preparations × 3 lineages; 522 normalized)",
            "Exposure / Sampling Frame": "PC12 (4, 20, 100 µg/mL), C2C12 & HepG2 (20, 100, 500 µg/mL); fixed 6-well column layout",
            "Analytical Question": "How do fixed plate-column design and extract composition shape pathway and gene responses?",
        },
        {
            "Study Component": "Mouse paired oral skeletal muscle (GSE227495; Kim et al., 2024)",
            "Experimental Units": "43 male C57BL/6N mice (86 paired gastrocnemius & soleus libraries; 9 arms)",
            "Exposure / Sampling Frame": "Oral aqueous co-extract (100 or 400 mg/kg/d) + IP DEX (25 mg/kg/d) vs. DEX & resveratrol (200 mg/kg/d)",
            "Analytical Question": "Does crude-herb ratio modify within-animal transcriptional differences between muscles?",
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
            "Experimental Units": "23,216 adults descriptive / 23,213 adjusted regression (140 PSU clusters; Kish effective n = 11,649.5)",
            "Exposure / Sampling Frame": "Clinical stroke history (MCQ160F) & K-depleting diuretics → serum K (LBXSKSI); non-Kampo baseline",
            "Analytical Question": "What is the baseline hypokalemia vulnerability in stroke survivors taking K-depleting diuretics?",
        },
        {
            "Study Component": "Spontaneous adverse event reports (OpenFDA FAERS; PMDA JADER audited)",
            "Experimental Units": "1,209 Shakuyakukanzoto reports among 21,054,159 FAERS records (JADER CAPTCHA-restricted)",
            "Exposure / Sampling Frame": "Spontaneous post-marketing reports (disproportionality only; no exposed denominator)",
            "Analytical Question": "Are hypokalemia/pseudoaldosteronism signals enriched and amplified with concomitant diuretics?",
        },
        {
            "Study Component": "Human cis-eQTL & GWAS genetics (NephQTL2, Susztak, GTEx v10, FUSION, MVP)",
            "Experimental Units": "Kidney tubule (N = 311/356/686), skeletal muscle (N = 871/288), MVP K/SBP (N = 421,503–603,756)",
            "Exposure / Sampling Frame": "Germline cis-regulatory proxies (HSD11B2 at 16q22.1; COL4A1/COL4A2 at 13q34)",
            "Analytical Question": "Are renal HSD11B2 instruments available, and do muscle COL4A1/2 loci carry vascular pleiotropy?",
        },
    ])
    t1.to_csv(OUT / "Submission_Table_1_Study_Architecture.tsv", sep="\t", index=False)
    (OUT / "Submission_Table_1_Study_Architecture.md").write_text("# Table 1. Study cohorts, experimental units, sampling frames, and analytical questions\n\n" + df_to_md(t1), encoding="utf-8")

    # Table 2: Principal Quantitative Findings with Exact 95% CIs, Adjusted P/FDR, & Interpretation Boundaries
    h6 = pd.read_csv(VER / "hplc_6ratio_verified.tsv", sep="\t")
    dm = json.loads((VER / "dual_model_and_19gene_mouse_verified.json").read_text(encoding="utf-8"))
    hu = json.loads((VER / "human_19gene_ecm_verified.json").read_text(encoding="utf-8"))
    nh = json.loads((P2 / "probe_nhanes.json").read_text(encoding="utf-8"))
    fa_df = pd.read_csv(P2 / "faers_shakuyakukanzoto_supplementary.tsv", sep="\t").set_index("adverse_event")
    fa = json.loads((P2 / "faers_shakuyakukanzoto_supplementary.json").read_text(encoding="utf-8"))

    nh_a = nh["adjusted_regression_highlights"]["stroke_plus_k_depleting_diuretic_vs_ref"]
    t2 = pd.DataFrame([
        {
            "Domain": "Chemistry (Water reflux)",
            "Contrast / Endpoint": "Co-extract vs. predicted Gly/Pae (2:1, 1:1, 1:2)",
            "Primary Estimate (95% CI)": "Fold 0.60 (0.41–0.88), 0.53 (0.36–0.79), 0.67 (0.45–1.00)",
            "Multiplicity-Adjusted P / FDR": "BH q = 0.039, 0.036, 0.061 (6 ratio tests)",
            "Interpretation Boundary": "Analytical repeatability (n = 3); reflects complete water reflux protocol (100 °C, 3 h, 1:10)",
        },
        {
            "Domain": "Chemistry (70% EtOH ultrasound)",
            "Contrast / Endpoint": "Co-extract vs. predicted Gly/Pae (2:1, 1:1, 1:2)",
            "Primary Estimate (95% CI)": "Fold 1.75 (1.25–2.45), 1.22 (0.87–1.72), 1.94 (1.40–2.70)",
            "Multiplicity-Adjusted P / FDR": "BH q = 0.036, 0.151, 0.036 (6 ratio tests)",
            "Interpretation Boundary": "Analytical repeatability (n = 3); reflects complete 70% EtOH ultrasound protocol (2 × 1 h, 1:4)",
        },
        {
            "Domain": "Cell cultures (429 exposed)",
            "Contrast / Endpoint": "Middle-concentration p53 minus endpoint mean (48 combos)",
            "Primary Estimate (95% CI)": "47/48 negative (PC12 -0.157, C2C12 -0.416, HepG2 -0.291)",
            "Multiplicity-Adjusted P / FDR": "Descriptive across fixed layouts (14/15 complete HepG2)",
            "Interpretation Boundary": "Middle concentration coincided with wells 2 & 5; position and curvature are confounded",
        },
        {
            "Domain": "Cell cultures (PC12 1:2 EtOH)",
            "Contrast / Endpoint": "MAPK concentration-endpoint DiD (JGE08 − JGE04)",
            "Primary Estimate (95% CI)": "-0.440 (-0.631 to -0.250); C2C12 -0.097; HepG2 +0.078",
            "Multiplicity-Adjusted P / FDR": "Nominal P = 0.0030; BH q = 0.134 (55 contrasts)",
            "Interpretation Boundary": "Candidate readout for a counterbalanced repeat; does not survive 55-test FDR",
        },
        {
            "Domain": "Mouse oral muscle (n = 43)",
            "Contrast / Endpoint": "Genome-wide Ratio × Muscle 2-df interaction (15,328 genes)",
            "Primary Estimate (95% CI)": f"479 paired voom / {dm['dual_model']['n_mouse_diff_fdr05']} mouse-diff ({dm['dual_model']['n_both_fdr05']} overlap; F rho = {dm['dual_model']['f_stat_spearman_rho']:.3f})",
            "Multiplicity-Adjusted P / FDR": "Cebpb FDR = 2.23e-7 (paired voom) / 3.53e-5 (mouse-diff)",
            "Interpretation Boundary": "Aqueous co-extracts only (100 & 400 mg/kg/d); same 43 animals across both statistical models",
        },
        {
            "Domain": "Mouse 19-gene ECM (n = 43)",
            "Contrast / Endpoint": "Oral decoction (6 arms) vs. DEX + vehicle (Soleus / GA / SO–GA)",
            "Primary Estimate (95% CI)": "SO -0.47 (-1.21 to 0.27); GA -0.13 (-0.75 to 0.48); SO–GA -0.34 (-1.42 to 0.75)",
            "Multiplicity-Adjusted P / FDR": "BH P = 0.611, 0.666, 0.666; ratio F(2,34) = 0.26, P = 0.769",
            "Interpretation Boundary": "95% CIs span zero; 16/19 opposite signs vs. CP descriptive; KEGG 70-gene adjGR mroast q = 0.0175 sensitivity only",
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
            "Contrast / Endpoint": "Stroke + K-depleting diuretic vs. reference (n = 23,213)",
            "Primary Estimate (95% CI)": "K < 3.5 aOR 3.56 (2.11–6.02); K < 3.8 aOR 2.53 (1.70–3.76); mean K -0.128 (-0.194 to -0.062) mmol/L",
            "Multiplicity-Adjusted P / FDR": "P = 2.11e-6 (<3.5); P = 4.47e-6 (<3.8); P = 1.32e-4 (WLS)",
            "Interpretation Boundary": "Pre-exposure US baseline risk (exposure = stroke & diuretics, not Kampo); 2011–March 2020",
        },
        {
            "Domain": "Pharmacovigilance (FAERS)",
            "Contrast / Endpoint": "Shakuyakukanzoto reporting odds (n = 1,209 reports)",
            "Primary Estimate (95% CI)": "Hypokalaemia ROR 15.98 (11.7–21.8); Pseudoaldo. ROR 835.4 (427–1,634); Diuretic OR 2.09",
            "Multiplicity-Adjusted P / FDR": "Fisher P = 2.86e-34, 6.99e-24; diuretic P = 0.0393",
            "Interpretation Boundary": "Spontaneous reporting imbalance only (no exposed denominator)",
        },
        {
            "Domain": "Human cis-genetics (16q22 / 13q34)",
            "Contrast / Endpoint": "HSD11B2 renal tubule & COL4A1/COL4A2 muscle cis-QTLs",
            "Primary Estimate (95% CI)": "HSD11B2: 0 renal IVs; COL4A1 rs11617955 (F = 229.0 GTEx, 178.6 FUSION; CAD H4 = 1.000); COL4A2 rs7991332 (F = 170.2), rs56378529 (F = 60.0; CAD H4 = 0.882), FUSION tuQTL rs9521765 (F = 34.5; CAD H4 = 0.968)",
            "Multiplicity-Adjusted P / FDR": "NephQTL2 HSD11B2 FDR = 0.348; MVP SBP/K coloc.abf PP.H4 = 0.029–0.035",
            "Interpretation Boundary": "Germline regulatory proxies (lifelong systemic effect); cannot calibrate oral formulation safety",
        },
    ])
    t2.to_csv(OUT / "Submission_Table_2_Principal_Quantitative_Findings.tsv", sep="\t", index=False)
    (OUT / "Submission_Table_2_Principal_Quantitative_Findings.md").write_text("# Table 2. Summary of principal quantitative findings, uncertainty intervals, and interpretation boundaries\n\n" + df_to_md(t2), encoding="utf-8")


def build_fig1() -> None:
    """Fig 1: Clean 2-panel Marker Balance (Dumbbell Measured vs Predicted + Log-Scale Geometric Fold Forest)."""
    h6 = pd.read_csv(VER / "hplc_6ratio_verified.tsv", sep="\t")
    # Row order top-to-bottom: Water 2:1, 1:1, 1:2, gap, Ethanol 2:1, 1:1, 1:2
    y_pos = [5.4, 4.4, 3.4, 2.0, 1.0, 0.0]
    labels = ["2:1", "1:1", "1:2", "2:1", "1:1", "1:2"]
    colors = [C_WATER] * 3 + [C_ETOH] * 3

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7), gridspec_kw={"wspace": 0.28})

    # Panel A: Measured vs Predicted Gly/Pae dumbbell plot
    for y, (_, r), col in zip(y_pos, h6.iterrows(), colors):
        m_v = float(r["measured_gly_pae_arith"])
        p_v = float(r["predicted_gly_pae_arith"])
        ax1.plot([p_v, m_v], [y, y], color=col, lw=1.8, zorder=2)
        ax1.scatter([p_v], [y], s=52, facecolors="white", edgecolors=col, lw=1.6, zorder=4)
        ax1.scatter([m_v], [y], s=52, facecolors=col, edgecolors=col, lw=1.2, zorder=5)
        # Clean non-overlapping numeric label on the outer side of measured dot
        off = -0.22 if m_v < p_v else 0.22
        ha = "right" if m_v < p_v else "left"
        ax1.text(m_v + off, y, f"{m_v:.2f}", va="center", ha=ha, fontsize=7.6, fontweight="bold", color=col)

    ax1.text(0.12, 6.02, "Water reflux (100 °C, 3 h, 1:10 w/v)", fontsize=8.0, fontweight="bold", color=C_WATER)
    ax1.text(0.12, 2.62, "70% ethanol ultrasound (2 × 1 h, 1:4 w/v)", fontsize=8.0, fontweight="bold", color=C_ETOH)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.set_ylabel("Crude-herb mass ratio (Peony : Licorice)")
    ax1.set_xlabel("Glycyrrhizin / Paeoniflorin ratio")
    ax1.set_xlim(-0.3, 9.1)
    ax1.set_ylim(-0.65, 6.55)
    ax1.set_title("A  Measured vs. predicted marker ratio", loc="left", pad=8)
    # Legend cleanly below x-axis
    h_m = ax1.scatter([], [], s=45, facecolors=C_DARK, edgecolors=C_DARK, label="Measured co-extract")
    h_p = ax1.scatter([], [], s=45, facecolors="white", edgecolors=C_DARK, lw=1.5, label="Predicted single-herb mixture")
    ax1.legend(handles=[h_m, h_p], frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7.6)

    # Panel B: Geometric fold-difference (95% CI) on log scale
    for y, (_, r), col in zip(y_pos, h6.iterrows(), colors):
        gf = float(r["geom_fold"])
        lo = float(r["geom_ci95_lo"])
        hi = float(r["geom_ci95_hi"])
        qv = float(r["bh_fdr_6"])
        ax2.errorbar([gf], [y], xerr=[[gf - lo], [hi - gf]], fmt="o", color=col, ecolor=col, elinewidth=1.6, capsize=3.5, ms=6.0, zorder=4)
        ax2.text(hi * 1.07, y, f"{gf:.2f}x (q={qv:.3f})", va="center", ha="left", fontsize=7.3, fontweight="bold" if qv < 0.05 else "normal", color=col)

    ax2.axvline(1.0, color=C_SLATE, ls="--", lw=1.0)
    ax2.set_xscale("log")
    ax2.set_xticks([0.33, 0.5, 1.0, 2.0, 3.0])
    ax2.set_xticklabels(["0.33", "0.5", "1", "2", "3"])
    ax2.set_xlim(0.28, 5.8)
    ax2.set_ylim(-0.65, 6.55)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels)
    ax2.set_xlabel("Geometric fold difference (Co-extract / Predicted, 95% CI)")
    ax2.set_title("B  Co-extract deviation relative to prediction", loc="left", pad=8)
    ax2.text(0.30, 6.02, "Water reflux (4/6 total ratio tests q<0.05)", fontsize=7.8, fontweight="bold", color=C_WATER)
    ax2.text(0.30, 2.62, "70% ethanol ultrasound", fontsize=7.8, fontweight="bold", color=C_ETOH)
    ax2.text(0.02, 0.04, "1:1 driver inversion:\nWater: Pae +63.0%, Gly -12.5%\nEtOH: Pae -1.6%, Gly +21.0%",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=6.7,
             bbox=dict(boxstyle="round,pad=0.26", fc="#F8FAFC", ec="#CBD5E1"))

    save_fig(fig, "Submission_Fig1_Chemistry_Nonadditivity")


def build_fig2() -> None:
    """Fig 2: 3-lineage plate/concentration design (48 preps p53 + 1:2 EtOH MAPK DiD) & hypothesis-generating chemical axes."""
    df48 = pd.read_csv(VER / "cell_48prep_p53_exact.tsv", sep="\t")
    did  = pd.read_csv(VER / "cell_1to2_etoh_mapk_did_verified.tsv", sep="\t")
    chem = pd.read_csv(P1A / "chem_regression_3to5d.tsv", sep="\t")
    gm1a = json.loads((P1A / "phase1a_gate_metrics.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(12.2, 8.2))
    gs = gridspec.GridSpec(2, 2, hspace=0.40, wspace=0.38)

    # Panel A: All 48 preparation-by-cell-line middle-concentration p53 contrasts
    ax = fig.add_subplot(gs[0, 0])
    lins = ["PC12", "C2C12", "HepG2"]
    cols_lin = [C_WATER, C_TEAL, C_ETOH]
    rng = np.random.default_rng(42)
    for idx, (lin, col) in enumerate(zip(lins, cols_lin)):
        vals = df48[df48["lineage"] == lin]["p53_mid_minus_endpoint_mean"].to_numpy(dtype=float)
        jitter = rng.uniform(-0.15, 0.15, size=len(vals))
        ax.scatter(vals, np.full_like(vals, idx) + jitter, s=28, facecolors="none", edgecolors=col, lw=1.2, alpha=0.9, zorder=3)
        mv = float(vals.mean())
        ax.scatter([mv], [idx], s=68, marker="D", facecolors=col, edgecolors="white", lw=0.8, zorder=5)
        n_neg = int((vals < 0).sum())
        ax.text(0.05, idx, f"mean={mv:.3f}\n({n_neg}/{len(vals)} < 0)", va="center", ha="left", fontsize=7.2, color=col, fontweight="bold")
    ax.axvline(0.0, color=C_SLATE, ls="--", lw=1.0)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["PC12\n(n=144 exposed)", "C2C12\n(n=144 exposed)", "HepG2\n(n=141 exposed)"])
    ax.invert_yaxis()
    ax.set_xlim(-1.18, 0.42)
    ax.set_xlabel("Middle-concentration p53 minus endpoint mean (PROGENy score)")
    ax.set_title("A  Middle-concentration p53 pattern (47/48 preparations)", loc="left", pad=8)
    h1 = ax.scatter([], [], s=28, facecolors="none", edgecolors=C_DARK, lw=1.2, label="Preparation")
    h2 = ax.scatter([], [], s=52, marker="D", facecolors=C_DARK, label="Lineage mean")
    ax.legend(handles=[h1, h2], frameon=False, loc="lower left", fontsize=7.3)

    # Panel B: 1:2 Ethanol MAPK DiD (JGE08 - JGE04) with nominal 95% CIs & BH q
    ax = fig.add_subplot(gs[0, 1])
    for idx, (lin, col) in enumerate(zip(lins, cols_lin)):
        r = did[did["lineage"] == lin].iloc[0]
        est, lo, hi, pv, qv = float(r["estimate"]), float(r["ci95_lo"]), float(r["ci95_hi"]), float(r["p_val"]), float(r["bh_q_55"])
        ax.errorbar([est], [idx], xerr=[[est - lo], [hi - est]], fmt="D", color=col, ecolor=col, elinewidth=1.6, capsize=3.5, ms=6.0, zorder=4)
        ax.text(est, idx - 0.24, f"{est:+.3f} (P={pv:.3f}, q={qv:.3f})", ha="center", va="bottom", fontsize=7.1, color=col, fontweight="bold" if pv < 0.05 else "normal")
    ax.axvline(0.0, color=C_SLATE, ls="--", lw=1.0)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["PC12\n(4 vs. 100 µg/mL)", "C2C12\n(20 vs. 500 µg/mL)", "HepG2\n(100 vs. 500 µg/mL)"])
    ax.invert_yaxis()
    ax.set_xlim(-0.75, 0.60)
    ax.set_ylim(2.45, -0.55)
    ax.set_xlabel("Difference in MAPK endpoint change (Separate - Co-extract, 95% CI)")
    ax.set_title("B  1:2 ethanol extraction-method MAPK contrast", loc="left", pad=8)

    # Panel C: Low-collinearity 4D-5D chemical-load regressions (standardized beta)
    ax = fig.add_subplot(gs[1, 0])
    top_c = chem[chem["model_spec"].isin(["5D_full", "4D_no_IC20"])].nsmallest(8, "p_val").copy()
    lbls_c = [
        f"{r['lineage']} {r['feature_id']} ~ "
        f"{r['covariate'].replace('_ug_mL', '').replace('GR_load', 'licorice load').replace('PR_load', 'peony load')}"
        for _, r in top_c.iterrows()
    ]
    betas = top_c["estimate"].to_numpy(dtype=float)
    yc = np.arange(len(lbls_c))
    cols_c = [C_WATER if b < 0 else C_ETOH for b in betas]
    ax.barh(yc, betas, color=cols_c, height=0.58)
    ax.axvline(0.0, color=C_DARK, lw=0.9)
    for i, (_, r) in enumerate(top_c.iterrows()):
        bv = float(r["estimate"])
        ha = "right" if bv < 0 else "left"
        off = -0.03 if bv < 0 else 0.03
        ax.text(bv + off, i, f"{bv:+.2f} (q={r['bh_q']:.1e})", va="center", ha=ha, fontsize=6.9)
    ax.set_yticks(yc)
    ax.set_yticklabels(lbls_c, fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlim(-1.15, 1.75)
    ax.set_xlabel("Standardized regression slope (4D/5D models; max VIF: C2C12/HepG2=1.80)")
    ax.set_title("C  Chemical-load transcriptional associations", loc="left", pad=8)

    # Panel D: PC12 JGE04 (100 ug/mL, Gly/Pae=7.72) gene-level transcript shifts (hypothesis-generating)
    ax = fig.add_subplot(gs[1, 1])
    adv = gm1a["stress_and_controls"]["adverse_markers_summary"]
    genes_d = ["KCNQ3", "KCNA3", "KCNQ5", "KCNQ2", "TSC22D3", "TRIB3", "CHAC1"]
    vals_d = [adv[g]["PC12"]["logFC"] for g in genes_d]
    qs_d   = [adv[g]["PC12"]["bh_q"] for g in genes_d]
    yd = np.arange(len(genes_d))
    ax.barh(yd, vals_d, color=[C_WATER if v < 0 else C_ETOH for v in vals_d], height=0.56)
    ax.axvline(0.0, color=C_DARK, lw=0.9)
    for i, (v, qv) in enumerate(zip(vals_d, qs_d)):
        ha = "right" if v < 0 else "left"
        off = -0.04 if v < 0 else 0.04
        lbl = f"{v:+.2f} (q={qv:.1e})" if qv < 0.01 else f"{v:+.2f} (q={qv:.3f})"
        ax.text(v + off, i, lbl, va="center", ha=ha, fontsize=7.0, fontweight="bold")
    ax.set_yticks(yd)
    ax.set_yticklabels(genes_d, fontweight="bold", fontsize=7.7)
    ax.invert_yaxis()
    ax.set_xlim(-2.15, 1.95)
    ax.set_xlabel(r"$\log_2$ fold change vs. vehicle (PC12 JGE04, 100 µg/mL)")
    ax.set_title("D  PC12 JGE04 ion-channel and stress transcript shifts", loc="left", pad=8)
    ax.text(0.98, 0.96, "Transcriptional shifts only;\nno functional assay",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.4, color=C_SLATE,
            bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#CBD5E1"))

    save_fig(fig, "Submission_Fig2_Cell_Design_and_Chemical_Axes")


def build_fig3() -> None:
    """Fig 3: Dual-Model Mouse Ratio x Muscle Interaction & Individual Mouse Cebpb Paired Differences."""
    dual = pd.read_csv(VER / "gse227495_dual_model_interaction.tsv", sep="\t")
    ceb  = pd.read_csv(VER / "gse227495_cebpb_mouse_diffs.tsv", sep="\t")
    dm   = json.loads((VER / "dual_model_and_19gene_mouse_verified.json").read_text(encoding="utf-8"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7), gridspec_kw={"wspace": 0.30})

    # Panel A: Dual-model log10(1 + F) scatter
    x_all = np.log10(1.0 + np.maximum(dual["F_voom_paired"].to_numpy(dtype=float), 0.0))
    y_all = np.log10(1.0 + np.maximum(dual["F_mouse_diff"].to_numpy(dtype=float), 0.0))
    cls = dual["sig_class"].to_numpy()
    m_n = cls == "Neither"
    m_o = cls == "One"
    m_b = cls == "Both"
    ax1.scatter(x_all[m_n], y_all[m_n], s=6, c="#CBD5E1", alpha=0.55, rasterized=True, label=f"Neither (n={m_n.sum():,})")
    ax1.scatter(x_all[m_o], y_all[m_o], s=11, c=C_ETOH, alpha=0.75, label=f"One model FDR<0.05 (n={m_o.sum()})")
    ax1.scatter(x_all[m_b], y_all[m_b], s=13, c=C_WATER, alpha=0.85, label=f"Both models FDR<0.05 (n={m_b.sum()})")
    # Annotate Cebpb
    c_idx = dual["mgi_symbol"] == "Cebpb"
    if c_idx.any():
        cx = float(x_all[c_idx][0]); cy = float(y_all[c_idx][0])
        ax1.scatter([cx], [cy], s=65, facecolors="none", edgecolors=C_DARK, lw=1.4, zorder=6)
        ax1.annotate("Cebpb", (cx, cy), xytext=(-46, -12), textcoords="offset points",
                     fontsize=7.8, fontweight="bold", fontstyle="italic", color=C_DARK,
                     arrowprops=dict(arrowstyle="-", color=C_DARK, lw=0.8))
    ax1.set_xlabel(r"Paired voom model, $\log_{10}(1 + F)$")
    ax1.set_ylabel(r"Within-mouse difference model, $\log_{10}(1 + F)$")
    ax1.set_title("A  Herb ratio × muscle interaction (43 mice)", loc="left", pad=8)
    ax1.legend(frameon=False, loc="upper left", fontsize=7.2, markerscale=1.4)
    ax1.text(0.97, 0.04, f"15,328 expressed genes\nF-statistic Spearman rho = {dm['dual_model']['f_stat_spearman_rho']:.3f}",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=7.2,
             bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#CBD5E1"))

    # Panel B: Individual decoction-treated mouse Cebpb (GA - SO log2 CPM) across 2:1, 1:1, 1:2
    sub = ceb[ceb["ratio"].isin(["2:1", "1:1", "1:2"])].copy()
    rat_pos = {"2:1": 0.0, "1:1": 1.0, "1:2": 2.0}
    rng = np.random.default_rng(7)
    for r_lbl, xp in rat_pos.items():
        for dose, dx, mk, col in ((100, -0.16, "o", C_WATER), (400, +0.16, "^", C_ETOH)):
            g = sub[(sub["ratio"] == r_lbl) & (sub["dose_mg_kg"] == dose)]["ga_minus_so_log2cpm"].to_numpy(dtype=float)
            jit = rng.uniform(-0.06, 0.06, size=len(g))
            ax2.scatter(np.full_like(g, xp + dx) + jit, g, s=42, marker=mk, facecolors="none", edgecolors=col, lw=1.4, zorder=4)
            mv = float(g.mean())
            ax2.plot([xp + dx - 0.10, xp + dx + 0.10], [mv, mv], color=col, lw=2.2, zorder=5)
    ax2.axhline(0.0, color=C_SLATE, ls="--", lw=0.9)
    ax2.set_xticks([0, 1, 2])
    ax2.set_xticklabels(["2:1", "1:1", "1:2"])
    ax2.set_xlabel("Crude-herb ratio (Peony : Licorice; n=29 decoction mice)")
    ax2.set_ylabel(r"Gastrocnemius − soleus $\mathit{Cebpb}$ ($\log_2$ CPM)")
    ax2.set_title("B  Paired within-mouse Cebpb response", loc="left", pad=8)
    h100 = ax2.scatter([], [], s=40, marker="o", facecolors="none", edgecolors=C_WATER, lw=1.4, label="100 mg/kg/day")
    h400 = ax2.scatter([], [], s=40, marker="^", facecolors="none", edgecolors=C_ETOH, lw=1.4, label="400 mg/kg/day")
    ax2.legend(handles=[h100, h400], frameon=False, loc="upper left", fontsize=7.5)
    ax2.text(0.97, 0.04, "Paired voom FDR = 2.23e-7\n2:1 vs 1:1 = -1.09 log2\n1:1 vs 1:2 = -0.72 log2",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=7.1,
             bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#CBD5E1"))

    save_fig(fig, "Submission_Fig3_Mouse_Paired_Muscle_Interaction")


def build_fig4_and_s1() -> None:
    """Fig 4: Unified 19-gene ECM score across Mouse & Human cohorts + Fig S1 complete 19-gene heatmap."""
    dm = json.loads((VER / "dual_model_and_19gene_mouse_verified.json").read_text(encoding="utf-8"))
    hu = json.loads((VER / "human_19gene_ecm_verified.json").read_text(encoding="utf-8"))
    g19 = pd.read_csv(VER / "unified_19gene_ecm_gene_level.tsv", sep="\t")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.3), gridspec_kw={"wspace": 0.44})

    # Panel A: Mouse oral decoction (n=43 mice)
    m_items = [
        ("Soleus\n(JGT vs DEX)", dm["mouse_19gene_ecm"]["soleus"], C_TEAL),
        ("Gastrocnemius\n(JGT vs DEX)", dm["mouse_19gene_ecm"]["gastrocnemius"], C_WATER),
        ("Soleus minus\ngastrocnemius", dm["mouse_19gene_ecm"]["soleus_minus_gastrocnemius"], C_SLATE),
    ]
    for i, (lbl, obj, col) in enumerate(m_items):
        est = float(obj["est"]); lo, hi = float(obj["ci95"][0]), float(obj["ci95"][1])
        ax1.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, elinewidth=1.7, capsize=3.8, ms=6.2)
        ax1.text(est, i - 0.23, f"{est:+.2f} ({lo:+.2f} to {hi:+.2f})", ha="center", va="bottom", fontsize=7.2, color=col, fontweight="bold")
    ax1.axvline(0.0, color=C_SLATE, ls="--", lw=1.0)
    ax1.set_yticks([0, 1, 2])
    ax1.set_yticklabels([x[0] for x in m_items])
    ax1.invert_yaxis()
    ax1.set_xlim(-1.65, 1.35)
    ax1.set_ylim(2.55, -0.58)
    ax1.set_xlabel(r"Difference in mean 19-gene $\log_2$ expression (95% CI)")
    ax1.set_title("A  Mouse oral decoction (GSE227495, n=43)", loc="left", pad=8)
    ax1.text(0.02, 0.04, "Soleus arm-specific variance CI: -1.15 to +0.21\nLeave-one-mouse-out range: -0.64 to -0.27\nHerb-ratio difference: F(2,34)=0.26, P=0.769",
             transform=ax1.transAxes, ha="left", va="bottom", fontsize=6.6, color=C_DARK,
             bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#CBD5E1"))

    # Panel B: Human skeletal muscle context (GSE31243 & GSE21497)
    h_items = [
        ("CP vs TD\n(RMA unadjusted)", hu["gse31243_rma"]["unadj"], C_WATER),
        ("CP vs TD\n(RMA age + sex)", hu["gse31243_rma"]["agesex"], C_WATER),
        ("CP vs TD\n(GCRMA age + sex)", hu["gse31243_gcrma"]["agesex"], C_TEAL),
        ("Acute SCI\n(Day 5 vs Day 2)", hu["gse21497_sci"], C_ETOH),
    ]
    for i, (lbl, obj, col) in enumerate(h_items):
        est = float(obj["est"]); lo, hi = float(obj["ci95"][0]), float(obj["ci95"][1])
        ax2.errorbar([est], [i], xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, elinewidth=1.7, capsize=3.8, ms=6.2)
        ax2.text(est, i - 0.25, f"{est:+.2f} ({lo:+.2f} to {hi:+.2f})", ha="center", va="bottom", fontsize=7.1, color=col, fontweight="bold")
    ax2.axvline(0.0, color=C_SLATE, ls="--", lw=1.0)
    ax2.set_yticks([0, 1, 2, 3])
    ax2.set_yticklabels([x[0] for x in h_items])
    ax2.invert_yaxis()
    ax2.set_xlim(-1.45, 2.05)
    ax2.set_ylim(3.55, -0.62)
    ax2.set_xlabel(r"Difference in mean 19-gene $\log_2$ expression (95% CI)")
    ax2.set_title("B  Human muscle cohorts (GSE31243 & GSE21497)", loc="left", pad=8)

    save_fig(fig, "Submission_Fig4_Unified_19Gene_ECM_Cross_Cohort")

    # Supplementary Figure S1: Complete 19-gene heatmap (fill exact age+sex & CTGF->CCN2)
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
    col_lbls = ["Mouse Soleus\n(JGT vs DEX)", "Mouse Gastroc\n(JGT vs DEX)", "Human CP\n(Unadjusted)", "Human CP\n(Age + Sex)", "Human Acute SCI\n(Day 5 vs Day 2)"]
    mat = g19_s[cols_h].to_numpy(dtype=float)

    fig_s, ax_s = plt.subplots(figsize=(8.6, 7.6))
    im = ax_s.imshow(mat, aspect="auto", cmap="RdBu_r", vmin=-1.5, vmax=1.5)
    ax_s.set_xticks(np.arange(len(col_lbls)))
    ax_s.set_xticklabels(col_lbls, fontsize=8.0, fontweight="bold")
    ax_s.set_yticks(np.arange(len(g19_s)))
    ax_s.set_yticklabels(g19_s["gene_symbol"].tolist(), fontsize=8.2, fontweight="bold")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if not math.isnan(v):
                ax_s.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.4, color="white" if abs(v) > 0.85 else C_DARK)
    cbar = fig_s.colorbar(im, ax=ax_s, fraction=0.035, pad=0.03)
    cbar.set_label(r"Mean $\log_2$ expression difference", fontsize=8.2)
    ax_s.set_title("Figure S1. Gene-level differences across the common 19-gene ECM panel", loc="left", pad=10)
    save_fig(fig_s, "Submission_FigS1_19Gene_ECM_Heatmap")


def build_fig5() -> None:
    """Fig 5: Clean 3-panel Segregated Translational Safety & Genetic Context (Distinct Exposure & Sampling Frames)."""
    nh = json.loads((P2 / "probe_nhanes.json").read_text(encoding="utf-8"))
    fa = json.loads((P2 / "faers_shakuyakukanzoto_supplementary.json").read_text(encoding="utf-8"))
    fa_df = pd.read_csv(P2 / "faers_shakuyakukanzoto_supplementary.tsv", sep="\t")
    mr = json.loads((P2 / "probe_mr_coloc.json").read_text(encoding="utf-8"))

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.6, 4.9), gridspec_kw={"wspace": 0.48})

    # Panel A: NHANES 2011-March 2020 (Population baseline vulnerability)
    xt = nh["stroke_diuretic_k_crosstabs"]
    strata = ["NoStroke_NoKDeplDiuretic", "Stroke_NoKDeplDiuretic", "NoStroke_KDeplDiuretic", "Stroke_KDeplDiuretic"]
    slbls = ["No stroke\nNo diuretic\n(n=19,560)", "Stroke\nNo diuretic\n(n=666)", "No stroke\n+K-depl diur\n(n=2,696)", "Stroke\n+K-depl diur\n(n=294)"]
    k35 = [xt[s]["weighted_hypok_lt35_pct"] for s in strata]
    k38 = [xt[s]["weighted_lowk_lt38_pct"] for s in strata]
    xa = np.arange(len(strata))
    ax1.bar(xa - 0.18, k35, 0.34, color=C_ETOH, label="K+ < 3.5 mmol/L")
    ax1.bar(xa + 0.18, k38, 0.34, color=C_WATER, label="K+ < 3.8 mmol/L")
    for i, (v35, v38) in enumerate(zip(k35, k38)):
        ax1.text(i - 0.18, v35 + 0.9, f"{v35:.1f}%", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=C_ETOH)
        ax1.text(i + 0.18, v38 + 0.9, f"{v38:.1f}%", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=C_WATER)
    ax1.set_xticks(xa)
    ax1.set_xticklabels(slbls, fontsize=6.7)
    ax1.set_ylim(0, 56)
    ax1.set_ylabel("Survey-weighted prevalence (%)")
    ax1.set_title("A  NHANES baseline risk (N=23,216)\n[Exposure: stroke & diuretics]", loc="left", fontsize=8.8, pad=6)
    ax1.legend(frameon=False, loc="upper left", fontsize=6.9)
    adj = nh["adjusted_regression_highlights"]["stroke_plus_k_depleting_diuretic_vs_ref"]
    ax1.text(0.98, 0.97, f"Stroke + diuretic (adj.):\nK<3.5 aOR={adj['hypok_lt35_aOR']:.2f} (2.11–6.02)\nMean K={adj['serum_k_delta_mmol_l']:.3f} mmol/L\nCKD 38.3% | Age ≥65: 63.0%",
             transform=ax1.transAxes, ha="right", va="top", fontsize=6.4,
             bbox=dict(boxstyle="round,pad=0.25", fc="#FFF7ED", ec="#FDBA74"))

    # Panel B: OpenFDA FAERS spontaneous disproportionality
    keep_ae = [
        "Pseudoaldosteronism", "Hypokalaemia", "Hypokalaemia_OR_Pseudoaldosteronism_composite",
        "Rhabdomyolysis", "Blood potassium decreased", "Oedema peripheral",
        "Electrocardiogram QT prolonged", "Muscle weakness", "Hypertension",
    ]
    fsub = fa_df[fa_df["adverse_event"].isin(keep_ae)].copy()
    fsub["ord"] = fsub["adverse_event"].map({k: i for i, k in enumerate(keep_ae)})
    fsub = fsub.sort_values("ord")
    yb = np.arange(len(fsub))
    rors = fsub["ror"].to_numpy(dtype=float)
    lo = fsub["ror_ci_lo"].to_numpy(dtype=float)
    hi = fsub["ror_ci_hi"].to_numpy(dtype=float)
    ax2.errorbar(rors, yb, xerr=[rors - lo, hi - rors], fmt="o", color=C_ETOH, ecolor=C_DARK, elinewidth=1.2, capsize=2.5, ms=5.0)
    ax2.axvline(1.0, color=C_SLATE, ls="--", lw=0.9)
    ax2.set_xscale("log")
    lbl_map = {
        "Hypokalaemia_OR_Pseudoaldosteronism_composite": "K+/Pseudoaldo. composite",
        "Blood potassium decreased": "Blood K+ decreased",
        "Electrocardiogram QT prolonged": "ECG QT prolonged",
    }
    ax2.set_yticks(yb)
    ax2.set_yticklabels([f"{lbl_map.get(r['adverse_event'], r['adverse_event'])} (n={int(r['a_drug_ae'])})" for _, r in fsub.iterrows()], fontsize=6.9)
    ax2.invert_yaxis()
    for i, (_, r) in enumerate(fsub.iterrows()):
        ax2.text(float(r["ror_ci_hi"]) * 1.15, i, f"{r['ror']:.1f}", va="center", fontsize=6.7, fontweight="bold")
    ax2.set_xlim(0.7, 6500)
    ax2.set_xlabel("Reporting odds ratio (95% CI, log scale)")
    ax2.set_title("B  OpenFDA FAERS (n=1,209 reports)\n[Reporting imbalance; not incidence]", loc="left", fontsize=8.8, pad=6)
    dc = fa["diuretic_coexposure_within_shakuyakukanzoto"]
    ax2.text(0.98, 0.04, f"Concomitant K-depl diuretic:\n{dc['rate_with_diuretic_pct']:.1f}% vs {dc['rate_without_diuretic_pct']:.1f}%\nOR={dc['within_drug_fisher_or']:.2f}, P={dc['within_drug_fisher_p']:.3f}",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=6.4,
             bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#FCA5A5"))

    # Panel C: Human cis-regulatory architecture & genetic safety context (reconciled 100% against raw JSON)
    col1 = next(x for x in mr["muscle_targets_probed"] if x["gene_symbol"] == "COL4A1")
    col2 = next(x for x in mr["muscle_targets_probed"] if x["gene_symbol"] == "COL4A2")
    ot_cs = json.loads((ROOT / "phase2_probes" / "data" / "mr_coloc" / "opentargets_v4_credible_sets.json").read_text(encoding="utf-8"))
    # Verify exact FUSION COL4A2 tuQTL rs9521765 F-stat & Coronary atherosclerosis H4 from raw OpenTargets v4 JSON
    fusion_col2_tu = next(
        r for r in ot_cs["COL4A2"]
        if r["study"].get("projectId") == "FUSION"
        and r["study"].get("studyType") == "tuqtl"
        and "skeletal muscle" in ((r["study"].get("biosample") or {}).get("biosampleName", "")).lower()
        and "rs9521765" in (r["variant"].get("rsIds") or [])
    )
    f_col2_tu = (float(fusion_col2_tu["beta"]) / float(fusion_col2_tu["standardError"])) ** 2
    h4_col2_tu = max(
        float(c["h4"]) for c in fusion_col2_tu["colocalisation"]["rows"]
        if "coronary atherosclerosis" in ((c["otherStudyLocus"]["study"].get("traitFromSource") or "").lower())
    )
    # Verify exact FUSION COL4A1 eQTL rs11617955 CAD H4 from raw OpenTargets v4 JSON
    fusion_col1_eq = next(
        r for r in ot_cs["COL4A1"]
        if r["study"].get("projectId") == "FUSION"
        and r["study"].get("studyType") == "eqtl"
        and "skeletal muscle" in ((r["study"].get("biosample") or {}).get("biosampleName", "")).lower()
        and "rs11617955" in (r["variant"].get("rsIds") or [])
    )
    f_col1_fu = (float(fusion_col1_eq["beta"]) / float(fusion_col1_eq["standardError"])) ** 2
    h4_col1_fu = max(
        float(c["h4"]) for c in fusion_col1_eq["colocalisation"]["rows"]
        if "coronary artery disease" in ((c["otherStudyLocus"]["study"].get("traitFromSource") or "").lower())
    )
    f_col2_cad = next(
        x["f_stat"] for x in col2["opentargets_susie_coloc_vascular_top"] if x["rsid"] == "rs56378529"
    )
    h4_col2_cad = next(
        x["ot_susie_pp_h4"] for x in col2["opentargets_susie_coloc_vascular_top"] if x["rsid"] == "rs56378529"
    )

    items_c = [
        ("HSD11B2\nNephQTL2 tubule (N=311)", 0.0, "0 IVs (FDR=0.348)\nOMIM #218030", C_LIGHT),
        ("HSD11B2\nSusztak/GTEx kidney", 0.0, "0 IVs (no renal MR)", C_LIGHT),
        ("COL4A1 (rs11617955)\nGTEx v10 eQTL (N=871)", col1["max_f_stat"], f"F={col1['max_f_stat']:.1f} | CAD SuSiE H4=1.00", C_ETOH),
        ("COL4A1 (rs11617955)\nFUSION eQTL (N=288)", f_col1_fu, f"F={f_col1_fu:.1f} | CAD SuSiE H4={h4_col1_fu:.2f}", C_AMBER),
        ("COL4A2 (rs7991332)\nGTEx v10 eQTL (N=871)", col2["max_f_stat"], f"F={col2['max_f_stat']:.1f} | MVP SBP/K null", C_SLATE),
        ("COL4A2 (rs56378529)\nGTEx v10 eQTL (N=871)", f_col2_cad, f"F={f_col2_cad:.1f} | CAD SuSiE H4={h4_col2_cad:.2f}", C_WATER),
        ("COL4A2 (rs9521765)\nFUSION tuQTL (N=288)", f_col2_tu, f"F={f_col2_tu:.1f} | CAD SuSiE H4={h4_col2_tu:.2f}", C_TEAL),
    ]
    yc = np.arange(len(items_c))
    ax3.barh(yc, [it[1] for it in items_c], color=[it[3] for it in items_c], height=0.58)
    ax3.axvline(10.0, color="#991B1B", ls="--", lw=0.9, label="F = 10")
    for i, (_, fv, txt, _) in enumerate(items_c):
        x_t = 18.0 if fv < 10.0 else fv + 8.0
        ax3.text(x_t, i, txt, va="center", fontsize=6.2, fontweight="bold" if fv > 10 else "normal")
    ax3.set_yticks(yc)
    ax3.set_yticklabels([it[0] for it in items_c], fontsize=6.4)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 520)
    ax3.set_xlabel("Cis-QTL instrument F-statistic")
    ax3.set_title("C  Human cis-regulatory architecture\n[Exposure: germline proxies]", loc="left", fontsize=8.8, pad=6)
    ax3.text(0.98, 0.97, "Single-signal MVP SBP/K:\ncoloc.abf PP.H4 = 0.029–0.035",
             transform=ax3.transAxes, ha="right", va="top", fontsize=6.0, color=C_SLATE,
             bbox=dict(boxstyle="round,pad=0.20", fc="#F8FAFC", ec="#CBD5E1"))

    save_fig(fig, "Submission_Fig5_Translational_Safety_Context")


def main() -> None:
    build_tables()
    build_fig1()
    build_fig2()
    build_fig3()
    build_fig4_and_s1()
    build_fig5()
    print("[build_submission_v2] Generated Submission_Table_1/2 and Submission_Fig1..Fig5 + FigS1.")


if __name__ == "__main__":
    main()
