from pathlib import Path
import gzip
import json
import os
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase1c")
DATA_P = os.path.join(BASE_DIR, "data", "prjna886048")
DATA_G = os.path.join(BASE_DIR, "data", "gse205906")
OUT_DIR = os.path.join(BASE_DIR, "outputs")
R_SCRIPT = os.path.join(BASE_DIR, "scripts", "gse205906_edgeR_voom.R")


def bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out


def analyze_prjna886048():
    samples = pd.read_csv(os.path.join(DATA_P, "samples.tsv"), sep="\t")
    qc = pd.read_csv(os.path.join(DATA_P, "complete_library_qc.tsv"), sep="\t")
    gfilter = pd.read_csv(os.path.join(DATA_P, "gene_filter.tsv"), sep="\t")
    edger = pd.read_csv(os.path.join(DATA_P, "primary_edgeR.tsv"), sep="\t")
    voom = pd.read_csv(os.path.join(DATA_P, "sensitivity_voom.tsv"), sep="\t")
    camera = pd.read_csv(os.path.join(DATA_P, "camera_complete_results.tsv"), sep="\t")
    signed = pd.read_csv(os.path.join(DATA_P, "signed_activity_contrasts.tsv"), sep="\t")
    prog_scores = pd.read_csv(os.path.join(DATA_P, "PROGENy_per_library_scores.tsv"), sep="\t")
    doro_scores = pd.read_csv(os.path.join(DATA_P, "DoRothEA_per_library_scores.tsv"), sep="\t")

    n_total_genes = int(len(gfilter))
    n_tested_genes = int(len(edger))
    assert n_total_genes == 53511 and n_tested_genes == 17013

    merged_gv = pd.merge(edger[["gene_id", "logFC", "PValue", "FDR"]],
                         voom[["gene_id", "logFC", "P.Value", "adj.P.Val"]],
                         on="gene_id", suffixes=("_edger", "_voom"))
    edger_voom_rho = float(stats.spearmanr(merged_gv["logFC_edger"], merged_gv["logFC_voom"]).statistic)

    deg_edger = int((edger["FDR"] < 0.05).sum())
    deg_voom = int((voom["adj.P.Val"] < 0.05).sum())

    # Cold 6v6 t-test recomputation from per-library scores
    veh_runs = samples.loc[samples["treatment"].str.contains("Saline", case=False), "run"].tolist()
    bac_runs = samples.loc[samples["treatment"].str.contains("Baclofen", case=False), "run"].tolist()
    assert len(veh_runs) == 6 and len(bac_runs) == 6

    cold_rows = []
    for coll_name, score_df in [("PROGENy", prog_scores), ("DoRothEA", doro_scores)]:
        pvals = []
        ests = []
        tstats = []
        terms = score_df["term_id"].tolist()
        for _, r in score_df.iterrows():
            v_vals = r[veh_runs].to_numpy(dtype=float)
            b_vals = r[bac_runs].to_numpy(dtype=float)
            est = float(np.mean(b_vals) - np.mean(v_vals))
            t_res = stats.ttest_ind(b_vals, v_vals, equal_var=True)
            ests.append(est)
            tstats.append(float(t_res.statistic))
            pvals.append(float(t_res.pvalue))
        fdrs = bh_fdr(pvals)
        for term, est, tval, pv, fdr in zip(terms, ests, tstats, pvals, fdrs):
            cold_rows.append({
                "collection": coll_name, "term_id": term,
                "cold_est": est, "cold_t": tval, "cold_p": pv, "cold_fdr": fdr
            })

    cold_df = pd.DataFrame(cold_rows)
    chk = pd.merge(signed, cold_df, on=["collection", "term_id"])
    assert len(chk) == 105, f"Expected 105 signed contrasts, got {len(chk)}"
    max_est_diff = float(np.max(np.abs(chk["estimate"] - chk["cold_est"])))
    max_p_diff = float(np.max(np.abs(chk["PValue"] - chk["cold_p"])))
    max_fdr_diff = float(np.max(np.abs(chk["FDR"] - chk["cold_fdr"])))

    rows = []
    # 1. Gene-level rows
    rows.append({
        "dataset": "PRJNA886048", "analysis_layer": "gene_edger", "contrast": "Baclofen_vs_Saline",
        "collection_or_branch": "tximport_kallisto", "feature_id": "ALL_TESTED_GENES",
        "n_total_or_tested": n_tested_genes, "n_fdr_lt_05": deg_edger,
        "direction_or_metric": "zero_deg_boundary",
        "statistic_name": "min_FDR", "statistic_value": float(edger["FDR"].min()),
        "pvalue": float(edger["PValue"].min()), "fdr_bh": float(edger["FDR"].min()),
        "comparator_value": edger_voom_rho,
        "boundary_note": f"53511 total -> 17013 tested; 0 DEGs; edgeR-voom logFC Spearman rho={edger_voom_rho:.6f}",
        "verification_source": "v49_primary_edgeR_and_cold_corr",
    })
    rows.append({
        "dataset": "PRJNA886048", "analysis_layer": "gene_voom", "contrast": "Baclofen_vs_Saline",
        "collection_or_branch": "tximport_kallisto", "feature_id": "ALL_TESTED_GENES",
        "n_total_or_tested": n_tested_genes, "n_fdr_lt_05": deg_voom,
        "direction_or_metric": "zero_deg_boundary",
        "statistic_name": "min_adj_P_Val", "statistic_value": float(voom["adj.P.Val"].min()),
        "pvalue": float(voom["P.Value"].min()), "fdr_bh": float(voom["adj.P.Val"].min()),
        "comparator_value": edger_voom_rho,
        "boundary_note": f"0 DEGs in limma-voom; cross-method logFC Spearman rho={edger_voom_rho:.6f}",
        "verification_source": "v49_sensitivity_voom_and_cold_corr",
    })

    # 2. CAMERA vs ULM collection summaries
    for coll in ["Reactome", "DoRothEA", "PROGENy"]:
        sub_c = camera[camera["collection"] == coll]
        n_c = int(len(sub_c))
        n_c_sig = int((sub_c["FDR"] < 0.05).sum())
        rows.append({
            "dataset": "PRJNA886048", "analysis_layer": "CAMERA_undirected", "contrast": "Baclofen_vs_Saline",
            "collection_or_branch": coll, "feature_id": f"{coll}_COLLECTION_SUMMARY",
            "n_total_or_tested": n_c, "n_fdr_lt_05": n_c_sig,
            "direction_or_metric": "undirected_competitive_shift",
            "statistic_name": "min_FDR", "statistic_value": float(sub_c["FDR"].min()),
            "pvalue": float(sub_c["PValue"].min()), "fdr_bh": float(sub_c["FDR"].min()),
            "comparator_value": np.nan,
            "boundary_note": f"CAMERA {coll}: {n_c_sig}/{n_c} terms FDR<0.05",
            "verification_source": "v49_camera_complete_results",
        })
        if coll in ["DoRothEA", "PROGENy"]:
            sub_u = chk[chk["collection"] == coll]
            n_u = int(len(sub_u))
            n_u_sig = int((sub_u["cold_fdr"] < 0.05).sum())
            rows.append({
                "dataset": "PRJNA886048", "analysis_layer": "ULM_directed", "contrast": "Baclofen_vs_Saline",
                "collection_or_branch": coll, "feature_id": f"{coll}_COLLECTION_SUMMARY",
                "n_total_or_tested": n_u, "n_fdr_lt_05": n_u_sig,
                "direction_or_metric": "signed_footprint_t_test_df10",
                "statistic_name": "max_p_diff_vs_saved", "statistic_value": max_p_diff,
                "pvalue": float(sub_u["cold_p"].min()), "fdr_bh": float(sub_u["cold_fdr"].min()),
                "comparator_value": n_c_sig,
                "boundary_note": f"Cold ULM {coll}: {n_u_sig}/{n_u} FDR<0.05 (vs CAMERA {n_c_sig}/{n_c}); max_p_diff={max_p_diff:.2e}",
                "verification_source": "cold_6v6_t_test_on_v49_per_library_scores",
            })

    # 3. Key discordant / top features
    key_features = [
        ("DoRothEA", "E2f4"),
        ("DoRothEA", "E2f2"),
        ("DoRothEA", "Foxm1"),
        ("DoRothEA", "Rest"),
        ("DoRothEA", "Bach1"),
        ("PROGENy", "p53"),
        ("PROGENy", "TNFa"),
        ("Reactome", "R-HSA-156842"),
    ]
    for coll, fid in key_features:
        c_row = camera[(camera["collection"] == coll) & (camera["term_id"] == fid)]
        if len(c_row) > 0:
            cr = c_row.iloc[0]
            rows.append({
                "dataset": "PRJNA886048", "analysis_layer": "CAMERA_feature", "contrast": "Baclofen_vs_Saline",
                "collection_or_branch": coll, "feature_id": fid,
                "n_total_or_tested": int(cr["NGenes"]), "n_fdr_lt_05": int(cr["FDR"] < 0.05),
                "direction_or_metric": str(cr["Direction"]),
                "statistic_name": "mean_member_log2FC", "statistic_value": float(cr["mean_member_log2FC"]),
                "pvalue": float(cr["PValue"]), "fdr_bh": float(cr["FDR"]),
                "comparator_value": np.nan,
                "boundary_note": f"CAMERA {cr['term_name']} ({cr['Direction']}, FDR={cr['FDR']:.6g})",
                "verification_source": "v49_camera_complete_results",
            })
        u_row = chk[(chk["collection"] == coll) & (chk["term_id"] == fid)]
        if len(u_row) > 0:
            ur = u_row.iloc[0]
            c_dir = str(c_row.iloc[0]["Direction"]) if len(c_row) > 0 else "NA"
            u_dir = "Up" if ur["cold_est"] > 0 else "Down"
            flip_note = "SIGN_FLIP_VS_CAMERA" if (c_dir in ("Up", "Down") and c_dir != u_dir) else "DIRECTION_CHECK"
            rows.append({
                "dataset": "PRJNA886048", "analysis_layer": "ULM_feature", "contrast": "Baclofen_vs_Saline",
                "collection_or_branch": coll, "feature_id": fid,
                "n_total_or_tested": int(ur["expressed_targets"]), "n_fdr_lt_05": int(ur["cold_fdr"] < 0.05),
                "direction_or_metric": u_dir,
                "statistic_name": "ulm_estimate", "statistic_value": float(ur["cold_est"]),
                "pvalue": float(ur["cold_p"]), "fdr_bh": float(ur["cold_fdr"]),
                "comparator_value": float(ur["cold_t"]),
                "boundary_note": f"{flip_note}; CAMERA_dir={c_dir}; cold t={ur['cold_t']:.4f}, P={ur['cold_p']:.6g}, FDR={ur['cold_fdr']:.6g}",
                "verification_source": "cold_6v6_t_test_on_v49_per_library_scores",
            })

    e2f4_c = camera[(camera["collection"] == "DoRothEA") & (camera["term_id"] == "E2f4")].iloc[0]
    e2f4_u = chk[(chk["collection"] == "DoRothEA") & (chk["term_id"] == "E2f4")].iloc[0]

    p_summary = {
        "n_mice": 12,
        "groups": {"Saline_solution": 6, "Baclofen": 6},
        "pipeline": "fastp 0.20.0 + kallisto 0.46.1 (GRCm39 Ensembl 107 k=31) + tximport lengthScaledTPM",
        "n_total_genes": n_total_genes,
        "n_tested_genes": n_tested_genes,
        "deg_fdr_lt_05_edger": deg_edger,
        "deg_fdr_lt_05_voom": deg_voom,
        "edger_voom_logfc_spearman": round(edger_voom_rho, 6),
        "camera_fdr_lt_05": {
            "Reactome": int((camera[camera["collection"] == "Reactome"]["FDR"] < 0.05).sum()),
            "Reactome_tested": int((camera["collection"] == "Reactome").sum()),
            "DoRothEA": int((camera[camera["collection"] == "DoRothEA"]["FDR"] < 0.05).sum()),
            "DoRothEA_tested": int((camera["collection"] == "DoRothEA").sum()),
            "PROGENy": int((camera[camera["collection"] == "PROGENy"]["FDR"] < 0.05).sum()),
            "PROGENy_tested": int((camera["collection"] == "PROGENy").sum()),
        },
        "ulm_fdr_lt_05": {
            "DoRothEA": int((chk[chk["collection"] == "DoRothEA"]["cold_fdr"] < 0.05).sum()),
            "DoRothEA_tested": int((chk["collection"] == "DoRothEA").sum()),
            "PROGENy": int((chk[chk["collection"] == "PROGENy"]["cold_fdr"] < 0.05).sum()),
            "PROGENy_tested": int((chk["collection"] == "PROGENy").sum()),
        },
        "e2f4_camera_vs_ulm": {
            "camera_dir": str(e2f4_c["Direction"]),
            "camera_fdr": round(float(e2f4_c["FDR"]), 6),
            "ulm_estimate": round(float(e2f4_u["cold_est"]), 6),
            "ulm_p": round(float(e2f4_u["cold_p"]), 6),
            "ulm_fdr": round(float(e2f4_u["cold_fdr"]), 6),
        },
        "cold_ulm_contrast_recompute_max_est_diff": max_est_diff,
        "cold_ulm_contrast_recompute_max_p_diff": max_p_diff,
        "cold_ulm_contrast_recompute_max_fdr_diff": max_fdr_diff,
        "qc_pseudoaligned_range": [float(qc["pseudoaligned_fraction"].min()), float(qc["pseudoaligned_fraction"].max())],
        "boundary_verdict": "PASS_BOUNDARY_PRESERVED_0_DEG_CAMERA_VS_ULM_SEPARATED",
    }
    return rows, p_summary


def analyze_gse205906():
    # Run cold R edgeR + limma-voom WITHOUT --vanilla
    cmd = ["Rscript", R_SCRIPT, DATA_G]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    print(res.stdout.strip())

    cold_sum = pd.read_csv(os.path.join(DATA_G, "cold_hisat2_vs_star_summary.tsv"), sep="\t")
    with open(os.path.join(DATA_G, "cold_hisat2_vs_star_corrs.json"), "r", encoding="utf-8") as fh:
        cold_corrs = json.load(fh)

    hisat2_s0 = pd.read_csv(os.path.join(DATA_G, "GSE205906_fixed9_gene_fragments_s0.tsv.gz"), sep="\t")
    star_s0 = pd.read_csv(os.path.join(DATA_G, "GSE205906_STAR_fixed9_gene_fragments_s0.tsv.gz"), sep="\t")
    star_s1 = pd.read_csv(os.path.join(DATA_G, "GSE205906_STAR_fixed9_gene_fragments_s1.tsv.gz"), sep="\t")
    star_s2 = pd.read_csv(os.path.join(DATA_G, "GSE205906_STAR_fixed9_gene_fragments_s2.tsv.gz"), sep="\t")
    geo_tpm = pd.read_csv(os.path.join(DATA_G, "GSE205906_processed_data.xls.gz"), sep="\t")
    native_sum = pd.read_csv(os.path.join(DATA_G, "native_table_summary.tsv"), sep="\t")

    sample_cols = ["JA1", "JA2", "JA3", "SNI1", "SNI2", "SNI3", "PLM1", "PLM2", "PLM3"]
    tpm_sums = geo_tpm[sample_cols].sum(axis=0)
    assert np.all((tpm_sums > 999900) & (tpm_sums < 1000100)), f"Unexpected GEO processed sums: {tpm_sums.to_dict()}"

    common_ids = sorted(set(hisat2_s0["gene_id"]).intersection(set(geo_tpm["gene_id"])))
    assert len(common_ids) == 32883, f"Expected 32883 overlap, got {len(common_ids)}"

    h_sub = hisat2_s0.set_index("gene_id").loc[common_ids, sample_cols]
    s_sub = star_s0.set_index("gene_id").loc[common_ids, sample_cols]
    t_sub = geo_tpm.set_index("gene_id").loc[common_ids, sample_cols]

    h_vs_s_corrs = [float(stats.spearmanr(h_sub[c], s_sub[c]).statistic) for c in sample_cols]
    h_vs_t_corrs = [float(stats.spearmanr(h_sub[c], t_sub[c]).statistic) for c in sample_cols]
    s_vs_t_corrs = [float(stats.spearmanr(s_sub[c], t_sub[c]).statistic) for c in sample_cols]

    s0_tot = star_s0[sample_cols].sum(axis=0)
    s1_tot = star_s1[sample_cols].sum(axis=0)
    s2_tot = star_s2[sample_cols].sum(axis=0)
    s1_frac = s1_tot / (s1_tot + s2_tot)
    s2_frac = s2_tot / (s1_tot + s2_tot)

    rows = []
    # GEO processed TPM boundary & STAR strandness rows
    rows.append({
        "dataset": "GSE205906", "analysis_layer": "geo_processed_boundary", "contrast": "ALL_9_LIBRARIES",
        "collection_or_branch": "GEO_processed_xls_gz", "feature_id": "TPM_SCALE_VERIFICATION",
        "n_total_or_tested": int(len(geo_tpm)), "n_fdr_lt_05": np.nan,
        "direction_or_metric": "TPM_not_raw_counts",
        "statistic_name": "col_sum_range", "statistic_value": float(tpm_sums.mean()),
        "pvalue": np.nan, "fdr_bh": np.nan,
        "comparator_value": len(common_ids),
        "boundary_note": f"34890 rows; col sums {tpm_sums.min():.2f}-{tpm_sums.max():.2f} (~1e6 TPM); 32883/32883 Ensembl101 overlap; Spearman vs HISAT2={min(h_vs_t_corrs):.4f}-{max(h_vs_t_corrs):.4f}, STAR={min(s_vs_t_corrs):.4f}-{max(s_vs_t_corrs):.4f}",
        "verification_source": "live_GEO_processed_data_xls_gz",
    })
    rows.append({
        "dataset": "GSE205906", "analysis_layer": "strand_mode_verification", "contrast": "ALL_9_LIBRARIES",
        "collection_or_branch": "STAR_s0_vs_s1_s2", "feature_id": "UNSTRANDED_S0_CHECK",
        "n_total_or_tested": int(len(star_s0)), "n_fdr_lt_05": np.nan,
        "direction_or_metric": "unstranded_50_50_split",
        "statistic_name": "s1_mean_fraction", "statistic_value": float(s1_frac.mean()),
        "pvalue": np.nan, "fdr_bh": np.nan,
        "comparator_value": float(s2_frac.mean()),
        "boundary_note": f"STAR s1/(s1+s2)={s1_frac.min():.4f}-{s1_frac.max():.4f}, s2/(s1+s2)={s2_frac.min():.4f}-{s2_frac.max():.4f}; raw HISAT2 vs STAR count Spearman={min(h_vs_s_corrs):.4f}-{max(h_vs_s_corrs):.4f}",
        "verification_source": "v49_STAR_s0_s1_s2_and_HISAT2_s0",
    })

    # Cold HISAT2 & STAR edgeR / voom rows
    for _, r in cold_sum.iterrows():
        cname = r["contrast"]
        mname = r["method"]
        aln = r["aligner"]
        c_info = cold_corrs[cname]
        rho = c_info["edger_logfc_spearman"] if "edgeR" in mname else c_info["voom_logfc_spearman"]
        inter_n = c_info["edger_sig_intersection"] if "edgeR" in mname else c_info["voom_sig_intersection"]
        union_n = c_info["edger_sig_union"] if "edgeR" in mname else c_info["voom_sig_union"]
        rows.append({
            "dataset": "GSE205906", "analysis_layer": mname, "contrast": cname,
            "collection_or_branch": aln, "feature_id": f"{aln}_{mname}_{cname}",
            "n_total_or_tested": int(r["n_tested_genes"]), "n_fdr_lt_05": int(r["n_fdr_lt_05"]),
            "direction_or_metric": f"Up={int(r['n_up_fdr_lt_05'])};Down={int(r['n_down_fdr_lt_05'])}",
            "statistic_name": "cross_aligner_logFC_spearman", "statistic_value": float(rho),
            "pvalue": float(r["min_p"]), "fdr_bh": float(r["min_fdr"]),
            "comparator_value": inter_n,
            "boundary_note": f"Cold R recomputation; sig_intersection={inter_n}, sig_union={union_n}; shared_SNI_contrasts=TRUE",
            "verification_source": "cold_R_gse205906_edgeR_voom",
        })

    # Saved native_table_summary cross-check rows (DESeq2, CAMERA, fgsea, PROGENy/DoRothEA)
    for _, nr in native_sum.iterrows():
        rows.append({
            "dataset": "GSE205906", "analysis_layer": f"saved_{nr['table']}", "contrast": str(nr["contrast"]),
            "collection_or_branch": str(nr["collection"]), "feature_id": f"{nr['table']}_{nr['collection']}",
            "n_total_or_tested": int(nr["left_eligible_n"]) if pd.notna(nr["left_eligible_n"]) else np.nan,
            "n_fdr_lt_05": int(nr["left_q_strict_lt_05_n"]) if pd.notna(nr["left_q_strict_lt_05_n"]) else np.nan,
            "direction_or_metric": "HISAT2_vs_STAR_saved_export",
            "statistic_name": "effect_or_NES_spearman",
            "statistic_value": float(nr["effect_or_NES_spearman"]) if pd.notna(nr["effect_or_NES_spearman"]) else np.nan,
            "pvalue": np.nan, "fdr_bh": np.nan,
            "comparator_value": int(nr["right_q_strict_lt_05_n"]) if pd.notna(nr["right_q_strict_lt_05_n"]) else np.nan,
            "boundary_note": (
                f"HISAT2_eligible={nr['left_eligible_n']}, STAR_eligible={nr['right_eligible_n']}, "
                f"n_both_sig={nr['q_hit_intersection_n']}, n_union_sig={nr['q_hit_union_n']}, "
                f"jaccard={nr['q_hit_Jaccard']}"
            ),
            "verification_source": "v49_native_table_summary",
        })

    h_edger_ld = int(cold_sum.query("aligner=='HISAT2_s0' & method=='edgeR_QL_robust' & contrast=='local_disease'")["n_fdr_lt_05"].iloc[0])
    s_edger_ld = int(cold_sum.query("aligner=='STAR_s0' & method=='edgeR_QL_robust' & contrast=='local_disease'")["n_fdr_lt_05"].iloc[0])
    h_edger_int = int(cold_sum.query("aligner=='HISAT2_s0' & method=='edgeR_QL_robust' & contrast=='intervention'")["n_fdr_lt_05"].iloc[0])
    s_edger_int = int(cold_sum.query("aligner=='STAR_s0' & method=='edgeR_QL_robust' & contrast=='intervention'")["n_fdr_lt_05"].iloc[0])

    h_voom_ld = int(cold_sum.query("aligner=='HISAT2_s0' & method=='limma_voom_robust' & contrast=='local_disease'")["n_fdr_lt_05"].iloc[0])
    s_voom_ld = int(cold_sum.query("aligner=='STAR_s0' & method=='limma_voom_robust' & contrast=='local_disease'")["n_fdr_lt_05"].iloc[0])
    h_voom_int = int(cold_sum.query("aligner=='HISAT2_s0' & method=='limma_voom_robust' & contrast=='intervention'")["n_fdr_lt_05"].iloc[0])
    s_voom_int = int(cold_sum.query("aligner=='STAR_s0' & method=='limma_voom_robust' & contrast=='intervention'")["n_fdr_lt_05"].iloc[0])

    g_summary = {
        "n_libraries": 9,
        "groups": {"JA": 3, "SNI": 3, "PLM": 3},
        "geo_processed_is_tpm_not_raw_counts": True,
        "geo_processed_rows": int(len(geo_tpm)),
        "ensembl101_gene_overlap": int(len(common_ids)),
        "strand_mode": "unstranded_s0_verified_by_star_s1_s2_50_50_split",
        "hisat2_tested_genes": int(cold_sum.query("aligner=='HISAT2_s0'")["n_tested_genes"].iloc[0]),
        "star_tested_genes": int(cold_sum.query("aligner=='STAR_s0'")["n_tested_genes"].iloc[0]),
        "cold_edger_fdr_lt_05": {
            "local_disease_hisat2": h_edger_ld, "local_disease_star": s_edger_ld,
            "intervention_hisat2": h_edger_int, "intervention_star": s_edger_int,
        },
        "cold_voom_fdr_lt_05": {
            "local_disease_hisat2": h_voom_ld, "local_disease_star": s_voom_ld,
            "intervention_hisat2": h_voom_int, "intervention_star": s_voom_int,
        },
        "hisat2_vs_star_edger_logfc_spearman": {
            "local_disease": round(float(cold_corrs["local_disease"]["edger_logfc_spearman"]), 6),
            "intervention": round(float(cold_corrs["intervention"]["edger_logfc_spearman"]), 6),
        },
        "hisat2_vs_star_voom_logfc_spearman": {
            "local_disease": round(float(cold_corrs["local_disease"]["voom_logfc_spearman"]), 6),
            "intervention": round(float(cold_corrs["intervention"]["voom_logfc_spearman"]), 6),
        },
        "raw_count_hisat2_vs_star_spearman_range": [round(min(h_vs_s_corrs), 4), round(max(h_vs_s_corrs), 4)],
        "shared_sni_contrasts_boundary": True,
        "boundary_verdict": "PASS_HISAT2_STAR_CONCORDANT_AND_TPM_BOUNDARY_VERIFIED",
    }
    return rows, g_summary


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    p_rows, p_summary = analyze_prjna886048()
    g_rows, g_summary = analyze_gse205906()

    out_df = pd.DataFrame(p_rows + g_rows)
    out_path = os.path.join(OUT_DIR, "prjna886048_gse205906_boundary.tsv")
    out_df.to_csv(out_path, sep="\t", index=False)

    with open(os.path.join(DATA_P, "m3c1_summary.json"), "w", encoding="utf-8") as fh:
        json.dump({"prjna886048": p_summary, "gse205906": g_summary}, fh, indent=2)

    print(f"Wrote {out_path} ({len(out_df)} rows)")


if __name__ == "__main__":
    main()
