from pathlib import Path
import glob
import gzip
import json
import os
import re
import sys
import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats

BASE_DIR = str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "")
DATA_DIR = os.path.join(BASE_DIR, "phase1c", "data", "gse222322")
SEC_DIR = os.path.join(DATA_DIR, "sections")
OUT_DIR = os.path.join(BASE_DIR, "phase1c", "outputs")

# Reuse exact curated panel from 04_gse190442_pseudobulk.py
sys.path.insert(0, os.path.join(BASE_DIR, "phase1c", "scripts"))
from importlib import import_module
pb_mod = import_module("04_gse190442_pseudobulk")

NICHE_MARKERS = {
    "Ventral_Motoneuron": ["CHAT", "SLC18A3", "MNX1"],
    "Gray_Astro_Synaptic": ["AQP4", "ALDH1L1", "SLC17A6", "GAD1", "GAD2"],
    "White_Matter_Myelin": ["MBP", "PLP1", "CLDN11", "MOG"],
    "Microglia_Immune": ["CX3CR1", "P2RY12", "TREM2"],
}


def parse_donor_mapping_with_erratum():
    map_path = os.path.join(DATA_DIR, "GSE222322_donor_to_patient_ids.csv.gz")
    df = pd.read_csv(map_path, skipinitialspace=True)
    df.columns = [c.strip() for c in df.columns]
    df["Visium_ID"] = df["Visium_ID"].astype(str).str.strip()
    df["raw_patient_id"] = df["Patient_ID"].astype(int)
    df["corrected_patient_id"] = df["raw_patient_id"]

    # Official 2026-05-25 GEO erratum: Donor45 raw Patient_ID=2 -> Patient_ID=15
    d45_mask = df["Visium_ID"] == "Donor45"
    assert int(d45_mask.sum()) == 1, "Expected Donor45 in donor_to_patient_ids.csv.gz"
    raw_d45 = int(df.loc[d45_mask, "raw_patient_id"].iloc[0])
    assert raw_d45 == 2, f"Expected raw Donor45 Patient_ID=2, got {raw_d45}"
    df.loc[d45_mask, "corrected_patient_id"] = 15

    # Verify erratum text is present in series_matrix
    sm_path = os.path.join(DATA_DIR, "GSE222322_series_matrix.txt.gz")
    erratum_confirmed = False
    with gzip.open(sm_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if "Donor45 to Patient_ID 15" in line:
                erratum_confirmed = True
                break
    assert erratum_confirmed, "2026-05-25 Donor45->15 erratum not found in GSE222322_series_matrix.txt.gz"
    assert sorted(df["corrected_patient_id"].unique().tolist()) == [3, 12, 13, 15]
    return df


def parse_series_matrix_sections():
    sm_path = os.path.join(DATA_DIR, "GSE222322_series_matrix.txt.gz")
    gsms = []
    titles = []
    chars = []
    supp_files = []
    with gzip.open(sm_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.split("\t")[1:]]
                chars.append(vals)
            elif line.startswith("!Sample_supplementary_file"):
                vals = [x.strip().strip('"') for x in line.split("\t")[1:]]
                supp_files.append(vals)

    assert len(gsms) == 20, f"Expected 20 GSM sections, got {len(gsms)}"
    records = []
    for i, gsm in enumerate(gsms):
        title = titles[i] if i < len(titles) else ""
        char_str = " | ".join(c[i] for c in chars if i < len(c))
        # Extract Donor ID (Donor19, Donor43, Donor47, Donor45) and slide/level
        m_donor = re.search(r"(Donor\d+)", title + " " + char_str)
        visium_id = m_donor.group(1) if m_donor else "UNKNOWN"
        if "L5" in title or "L5" in char_str or "S1" in title or "S1" in char_str:
            level = "L5/S1"
        elif "L3" in title or "L3" in char_str or "L4" in title or "L4" in char_str:
            level = "L3/L4"
        else:
            # Fallback from verified series metadata
            level = "L5/S1" if visium_id == "Donor47" else "L3/L4"

        h5_file = ""
        pos_file = ""
        for sf in supp_files:
            u = sf[i] if i < len(sf) else ""
            fn = os.path.basename(u)
            if fn.endswith("_filtered_feature_bc_matrix.h5"):
                h5_file = fn
            elif fn.endswith("_tissue_positions.csv.gz"):
                pos_file = fn

        m_slide = re.search(r"_(V\d+)(?:-|_|$)", h5_file or pos_file)
        if not m_slide:
            m_slide = re.search(r"(V\d+)", title + " " + char_str)
        slide_id = m_slide.group(1) if m_slide else "UNKNOWN"

        records.append({
            "gsm": gsm,
            "title": title,
            "Visium_ID": visium_id,
            "slide_id": slide_id,
            "spinal_level": level,
            "h5_file": h5_file,
            "pos_file": pos_file,
        })
    return pd.DataFrame(records)


def read_tissue_positions(pos_path):
    with gzip.open(pos_path, "rt", encoding="utf-8", errors="replace") as fh:
        first_line = fh.readline().strip()
    has_header = first_line.lower().startswith("barcode,") or first_line.lower().startswith('"barcode",')
    cols = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
    if has_header:
        df = pd.read_csv(pos_path)
        df.columns = [c.strip() for c in df.columns]
    else:
        df = pd.read_csv(pos_path, header=None, names=cols)
    df["barcode"] = df["barcode"].astype(str).str.strip()
    df["in_tissue"] = df["in_tissue"].astype(int)
    return df, has_header


def read_10x_h5(h5_path):
    with h5py.File(h5_path, "r") as f:
        m = f["matrix"]
        barcodes = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in m["barcodes"][:]]
        data = m["data"][:]
        indices = m["indices"][:]
        indptr = m["indptr"][:]
        shape = tuple(m["shape"][:])
        feat_names = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in m["features"]["name"][:]]
        feat_ids = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in m["features"]["id"][:]]
    mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    return mat, barcodes, feat_names, feat_ids


def safe_spearman(x, y):
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return np.nan
    r = stats.spearmanr(x, y).statistic
    return float(r) if np.isfinite(r) else np.nan


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    donor_map = parse_donor_mapping_with_erratum()
    sec_meta = parse_series_matrix_sections()
    sec_meta = pd.merge(sec_meta, donor_map, on="Visium_ID", how="left")
    assert sec_meta["corrected_patient_id"].isna().sum() == 0

    panel, extra_added = pb_mod.build_target_panel()
    target_genes = sorted(panel.keys())
    # Handle HGNC symbol aliases across SpaceRanger hg38 vs CellRanger references (e.g. CTGF/CCN2, VSX2/CHX10)
    alias_candidates = {
        "CTGF": ["CTGF", "CCN2"],
        "VSX2": ["VSX2", "CHX10"],
    }
    all_needed_genes = set(target_genes)
    for cands in alias_candidates.values():
        all_needed_genes.update(cands)
    for mlist in NICHE_MARKERS.values():
        all_needed_genes.update(mlist)

    headerless_count = 0
    headered_count = 0
    total_in_tissue_spots = 0
    section_qc_rows = []

    # Store per-section metrics per gene
    # key: (gsm, gene) -> dict
    sec_gene_records = []
    gene_ensembl_map = {}

    for _, srow in sec_meta.iterrows():
        gsm = srow["gsm"]
        h5_path = os.path.join(SEC_DIR, srow["h5_file"])
        pos_path = os.path.join(SEC_DIR, srow["pos_file"])
        if not os.path.exists(h5_path) or not os.path.exists(pos_path):
            raise FileNotFoundError(f"Missing section files for {gsm}: {h5_path} / {pos_path}")

        pos_df, has_header = read_tissue_positions(pos_path)
        if has_header:
            headered_count += 1
        else:
            headerless_count += 1

        in_tissue_set = set(pos_df.loc[pos_df["in_tissue"] == 1, "barcode"].tolist())
        mat, barcodes, feat_names, feat_ids = read_10x_h5(h5_path)

        # Subset matrix columns to in_tissue == 1 spots
        keep_col_idx = [idx for idx, bc in enumerate(barcodes) if bc in in_tissue_set]
        n_in_tissue_pos = len(in_tissue_set)
        n_in_tissue_h5 = len(keep_col_idx)
        assert n_in_tissue_h5 > 0, f"No in_tissue spots matched in {gsm}"
        total_in_tissue_spots += n_in_tissue_h5

        mat_sub = mat[:, keep_col_idx].tocsr()
        spot_totals = np.asarray(mat_sub.sum(axis=0)).ravel().astype(np.float64)
        sec_total_umi = float(np.sum(spot_totals))
        safe_spot_totals = np.where(spot_totals > 0, spot_totals, 1.0)

        # Map gene symbol -> row indices (handle rare duplicate symbols by summing)
        sym_to_rows = {}
        for r_i, sym in enumerate(feat_names):
            if sym in all_needed_genes:
                sym_to_rows.setdefault(sym, []).append(r_i)
                if sym not in gene_ensembl_map:
                    gene_ensembl_map[sym] = feat_ids[r_i]

        def get_gene_spot_counts(sym):
            cands = alias_candidates.get(sym, [sym])
            r_list = []
            used_sym = None
            for cand in cands:
                if cand in sym_to_rows:
                    r_list = sym_to_rows[cand]
                    used_sym = cand
                    break
            if not r_list:
                return None
            if sym not in gene_ensembl_map and used_sym in gene_ensembl_map:
                gene_ensembl_map[sym] = gene_ensembl_map[used_sym]
            if len(r_list) == 1:
                return np.asarray(mat_sub[r_list[0], :].todense()).ravel().astype(np.float64)
            return np.asarray(mat_sub[r_list, :].sum(axis=0)).ravel().astype(np.float64)

        def get_gene_log2_cp10k(cnts):
            if cnts is None:
                return np.zeros(n_in_tissue_h5, dtype=np.float64)
            return np.log2(cnts / safe_spot_totals * 1e4 + 1.0)

        # Compute 4 niche module scores per spot
        niche_scores = {}
        for n_name, m_genes in NICHE_MARKERS.items():
            mat_m = []
            for mg in m_genes:
                c = get_gene_spot_counts(mg)
                if c is not None:
                    mat_m.append(get_gene_log2_cp10k(c))
            niche_scores[n_name] = np.mean(mat_m, axis=0) if mat_m else np.zeros(n_in_tissue_h5, dtype=np.float64)

        section_qc_rows.append({
            "gsm": gsm,
            "Visium_ID": srow["Visium_ID"],
            "raw_patient_id": int(srow["raw_patient_id"]),
            "corrected_patient_id": int(srow["corrected_patient_id"]),
            "erratum_applied": "Donor45:Patient_ID_2->15" if srow["Visium_ID"] == "Donor45" else "none",
            "slide_id": srow["slide_id"],
            "spinal_level": srow["spinal_level"],
            "tissue_positions_has_header": bool(has_header),
            "n_positions_total": int(len(pos_df)),
            "n_positions_in_tissue": int(n_in_tissue_pos),
            "n_h5_barcodes_in_tissue": int(n_in_tissue_h5),
            "total_in_tissue_umi": int(round(sec_total_umi)),
        })

        for gene in target_genes:
            cnts = get_gene_spot_counts(gene)
            if cnts is None:
                raw_sum = 0.0
                pct_expr = 0.0
                log2_cpm = 0.0
                rho_mn = rho_ga = rho_wm = rho_mg = np.nan
            else:
                raw_sum = float(np.sum(cnts))
                pct_expr = float(np.mean(cnts > 0))
                cpm = (raw_sum / sec_total_umi * 1e6) if sec_total_umi > 0 else 0.0
                log2_cpm = float(np.log2(cpm + 1.0))
                g_spot = get_gene_log2_cp10k(cnts)
                rho_mn = safe_spearman(g_spot, niche_scores["Ventral_Motoneuron"])
                rho_ga = safe_spearman(g_spot, niche_scores["Gray_Astro_Synaptic"])
                rho_wm = safe_spearman(g_spot, niche_scores["White_Matter_Myelin"])
                rho_mg = safe_spearman(g_spot, niche_scores["Microglia_Immune"])

            sec_gene_records.append({
                "gsm": gsm,
                "Visium_ID": srow["Visium_ID"],
                "corrected_patient_id": int(srow["corrected_patient_id"]),
                "spinal_level": srow["spinal_level"],
                "gene_symbol": gene,
                "detected_in_section": int(raw_sum > 0),
                "log2_cpm": log2_cpm,
                "pct_spots_expr": pct_expr,
                "rho_ventral_mn": rho_mn,
                "rho_gray_astro": rho_ga,
                "rho_wm_myelin": rho_wm,
                "rho_microglia": rho_mg,
            })

    qc_df = pd.DataFrame(section_qc_rows)
    qc_df.to_csv(os.path.join(OUT_DIR, "gse222322_section_metadata_erratum.tsv"), sep="\t", index=False)

    sec_df = pd.DataFrame(sec_gene_records)

    # Aggregate section -> patient (n=4 corrected patients: 3, 12, 13, 15)
    pat_agg = (
        sec_df.groupby(["gene_symbol", "corrected_patient_id", "Visium_ID", "spinal_level"], as_index=False)
        .agg(
            n_sections_pat=("gsm", "count"),
            n_sec_det_pat=("detected_in_section", "sum"),
            pat_log2_cpm=("log2_cpm", "mean"),
            pat_pct_spots=("pct_spots_expr", "mean"),
            pat_rho_mn=("rho_ventral_mn", "mean"),
            pat_rho_ga=("rho_gray_astro", "mean"),
            pat_rho_wm=("rho_wm_myelin", "mean"),
            pat_rho_mg=("rho_microglia", "mean"),
        )
    )

    out_rows = []
    target_genes_found = 0
    for gene in target_genes:
        alias, cat = panel[gene]
        sub_s = sec_df[sec_df["gene_symbol"] == gene]
        sub_p = pat_agg[pat_agg["gene_symbol"] == gene].sort_values("corrected_patient_id")
        if gene in gene_ensembl_map:
            target_genes_found += 1

        n_sec_det = int(sub_s["detected_in_section"].sum())
        n_pat_det = int((sub_p["n_sec_det_pat"] > 0).sum())

        pat_mean_log2 = float(sub_p["pat_log2_cpm"].mean())
        pat_sd_log2 = float(sub_p["pat_log2_cpm"].std(ddof=1))
        pat_mean_pct = float(sub_p["pat_pct_spots"].mean())

        def nanmean_or_zero(series):
            vals = series.dropna().to_numpy(dtype=float)
            return round(float(np.mean(vals)), 6) if len(vals) > 0 else 0.0

        r_mn = nanmean_or_zero(sub_p["pat_rho_mn"])
        r_ga = nanmean_or_zero(sub_p["pat_rho_ga"])
        r_wm = nanmean_or_zero(sub_p["pat_rho_wm"])
        r_mg = nanmean_or_zero(sub_p["pat_rho_mg"])

        niche_dict = {
            "Ventral_Motoneuron": r_mn,
            "Gray_Astro_Synaptic": r_ga,
            "White_Matter_Myelin": r_wm,
            "Microglia_Immune": r_mg,
        }
        best_niche, best_rho = max(niche_dict.items(), key=lambda kv: kv[1])
        if n_pat_det == 0 or best_rho <= 0.0:
            best_niche = "Unclassified_LowExpr"

        l3_l4_vals = sub_p.loc[sub_p["spinal_level"] == "L3/L4", "pat_log2_cpm"]
        l5_s1_vals = sub_p.loc[sub_p["spinal_level"] == "L5/S1", "pat_log2_cpm"]
        l3_l4_mean = float(l3_l4_vals.mean()) if len(l3_l4_vals) > 0 else 0.0
        l5_s1_mean = float(l5_s1_vals.mean()) if len(l5_s1_vals) > 0 else 0.0

        pat_str_parts = []
        for _, pr in sub_p.iterrows():
            pid = int(pr["corrected_patient_id"])
            vid = pr["Visium_ID"]
            tag = f"P{pid}({vid}_erratum)" if vid == "Donor45" else f"P{pid}({vid})"
            pat_str_parts.append(f"{tag}:{pr['pat_log2_cpm']:.4f}")

        out_rows.append({
            "gene_symbol": gene,
            "query_alias": alias,
            "ensembl_id": gene_ensembl_map.get(gene, "NOT_FOUND"),
            "panel_category": cat,
            "n_patients": 4,
            "n_sections": 20,
            "n_patients_detected": n_pat_det,
            "n_sections_detected": n_sec_det,
            "patient_mean_log2_cpm": round(pat_mean_log2, 6),
            "patient_sd_log2_cpm": round(pat_sd_log2, 6),
            "patient_mean_pct_spots_expr": round(pat_mean_pct, 6),
            "patient_mean_rho_ventral_mn": r_mn,
            "patient_mean_rho_gray_astro": r_ga,
            "patient_mean_rho_wm_myelin": r_wm,
            "patient_mean_rho_microglia": r_mg,
            "top_spatial_niche": best_niche,
            "l3_l4_mean_log2_cpm": round(l3_l4_mean, 6),
            "l5_s1_mean_log2_cpm": round(l5_s1_mean, 6),
            "patient_log2_cpm_by_corrected_id": ";".join(pat_str_parts),
            "erratum_applied": "Donor45:Patient_ID_2->15",
            "statistical_unit": "patient_n4_over_20_sections",
        })

    out_df = pd.DataFrame(out_rows)
    out_path = os.path.join(OUT_DIR, "gse222322_visium_spatial_mapping.tsv")
    out_df.to_csv(out_path, sep="\t", index=False)

    summary = {
        "n_patients": 4,
        "n_sections": 20,
        "erratum_donor45_raw_pid": 2,
        "erratum_donor45_corrected_pid": 15,
        "erratum_applied": True,
        "headerless_sections_count": headerless_count,
        "headered_sections_count": headered_count,
        "total_in_tissue_spots": total_in_tissue_spots,
        "target_genes_tested": len(target_genes),
        "target_genes_found": target_genes_found,
        "extra_phase1b_locked_added": extra_added,
    }
    with open(os.path.join(DATA_DIR, "gse222322_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print("GSE222322 Visium spatial mapping complete:", json.dumps(summary))


if __name__ == "__main__":
    main()
