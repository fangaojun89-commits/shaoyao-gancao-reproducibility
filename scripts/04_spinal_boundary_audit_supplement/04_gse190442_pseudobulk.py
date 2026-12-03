from pathlib import Path
import csv
import gzip
import json
import os
import sys
import numpy as np
import pandas as pd

BASE_DIR = str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "")
DATA_DIR = os.path.join(BASE_DIR, "phase1c", "data", "gse190442")
OUT_DIR = os.path.join(BASE_DIR, "phase1c", "outputs")
PHASE1B_LOCKED = os.path.join(BASE_DIR, "phase1b", "outputs", "phase1b_locked_muscle_targets.tsv")

CURATED_PANEL = [
    # ion_channel_excitability (11)
    ("KCNQ2", "KCNQ2", "ion_channel_excitability"),
    ("KCNQ3", "KCNQ3", "ion_channel_excitability"),
    ("KCNQ5", "KCNQ5", "ion_channel_excitability"),
    ("KCNA3", "KCNA3", "ion_channel_excitability"),
    ("KCNC1", "KCNC1", "ion_channel_excitability"),
    ("KCNC2", "KCNC2", "ion_channel_excitability"),
    ("SCN1A", "SCN1A", "ion_channel_excitability"),
    ("SCN8A", "SCN8A", "ion_channel_excitability"),
    ("CACNA1C", "CACNA1C", "ion_channel_excitability"),
    ("CACNA1D", "CACNA1D", "ion_channel_excitability"),
    ("SLC12A5", "SLC12A5", "ion_channel_excitability"),
    # isr_p53_stress (8)
    ("CHAC1", "CHAC1", "isr_p53_stress"),
    ("TRIB3", "TRIB3", "isr_p53_stress"),
    ("ATF3", "ATF3", "isr_p53_stress"),
    ("ATF4", "ATF4", "isr_p53_stress"),
    ("DDIT4", "DDIT4", "isr_p53_stress"),
    ("TP53", "TP53", "isr_p53_stress"),
    ("CDKN1A", "CDKN1A", "isr_p53_stress"),
    ("MDM2", "MDM2", "isr_p53_stress"),
    # gr_mr_qc_safety (4)
    ("TSC22D3", "TSC22D3", "gr_mr_qc_safety"),
    ("FKBP5", "FKBP5", "gr_mr_qc_safety"),
    ("NR3C1", "NR3C1", "gr_mr_qc_safety"),
    ("HSD11B2", "HSD11B2", "gr_mr_qc_safety"),
    # redox_mapk_tf (9)
    ("NFE2L2", "NFE2L2", "redox_mapk_tf"),
    ("HMOX1", "HMOX1", "redox_mapk_tf"),
    ("SLC7A11", "SLC7A11", "redox_mapk_tf"),
    ("MAPK1", "MAPK1", "redox_mapk_tf"),
    ("MAPK3", "MAPK3", "redox_mapk_tf"),
    ("E2F4", "E2F4", "redox_mapk_tf"),
    ("REST", "REST", "redox_mapk_tf"),
    ("JUN", "JUN", "redox_mapk_tf"),
    ("FOS", "FOS", "redox_mapk_tf"),
    # ecm_tgfb_fibrosis (6)
    ("TGFB1", "TGFB1", "ecm_tgfb_fibrosis"),
    ("COL1A1", "COL1A1", "ecm_tgfb_fibrosis"),
    ("COL3A1", "COL3A1", "ecm_tgfb_fibrosis"),
    ("ACTA2", "ACTA2", "ecm_tgfb_fibrosis"),
    ("CTGF", "CCN2->CTGF", "ecm_tgfb_fibrosis"),
    ("SERPINE1", "SERPINE1", "ecm_tgfb_fibrosis"),
    # muscle_atrophy_mito_nmj (14)
    ("TRIM63", "TRIM63", "muscle_atrophy_mito_nmj"),
    ("FBXO32", "FBXO32", "muscle_atrophy_mito_nmj"),
    ("FOXO3", "FOXO3", "muscle_atrophy_mito_nmj"),
    ("MTOR", "MTOR", "muscle_atrophy_mito_nmj"),
    ("PPARGC1A", "PPARGC1A", "muscle_atrophy_mito_nmj"),
    ("ATP2A1", "ATP2A1", "muscle_atrophy_mito_nmj"),
    ("ATP2A2", "ATP2A2", "muscle_atrophy_mito_nmj"),
    ("CHAT", "CHAT", "muscle_atrophy_mito_nmj"),
    ("SLC18A3", "SLC18A3", "muscle_atrophy_mito_nmj"),
    ("ACHE", "ACHE", "muscle_atrophy_mito_nmj"),
    ("CHRNA1", "CHRNA1", "muscle_atrophy_mito_nmj"),
    ("CHRNB1", "CHRNB1", "muscle_atrophy_mito_nmj"),
    ("CHRND", "CHRND", "muscle_atrophy_mito_nmj"),
    ("CHRNE", "CHRNE", "muscle_atrophy_mito_nmj"),
    # spinal_neurotrans_marker (26)
    ("GABBR1", "GABBR1", "spinal_neurotrans_marker"),
    ("GABBR2", "GABBR2", "spinal_neurotrans_marker"),
    ("GAD1", "GAD1", "spinal_neurotrans_marker"),
    ("GAD2", "GAD2", "spinal_neurotrans_marker"),
    ("SLC17A6", "SLC17A6", "spinal_neurotrans_marker"),
    ("SLC17A7", "SLC17A7", "spinal_neurotrans_marker"),
    ("SLC6A5", "SLC6A5", "spinal_neurotrans_marker"),
    ("GRIN1", "GRIN1", "spinal_neurotrans_marker"),
    ("GRIA1", "GRIA1", "spinal_neurotrans_marker"),
    ("MNX1", "MNX1", "spinal_neurotrans_marker"),
    ("RBFOX3", "RBFOX3", "spinal_neurotrans_marker"),
    ("VSX2", "CHX10->VSX2", "spinal_neurotrans_marker"),
    ("SCG2", "SCG2", "spinal_neurotrans_marker"),
    ("CLDN11", "CLDN11", "spinal_neurotrans_marker"),
    ("MBP", "MBP", "spinal_neurotrans_marker"),
    ("PLP1", "PLP1", "spinal_neurotrans_marker"),
    ("MOG", "MOG", "spinal_neurotrans_marker"),
    ("GSN", "GSN", "spinal_neurotrans_marker"),
    ("ALDH1L1", "ALDH1L1", "spinal_neurotrans_marker"),
    ("AQP4", "AQP4", "spinal_neurotrans_marker"),
    ("GFAP", "GFAP", "spinal_neurotrans_marker"),
    ("CX3CR1", "CX3CR1", "spinal_neurotrans_marker"),
    ("P2RY12", "P2RY12", "spinal_neurotrans_marker"),
    ("TREM2", "TREM2", "spinal_neurotrans_marker"),
    ("PDGFRA", "PDGFRA", "spinal_neurotrans_marker"),
    ("CSPG4", "CSPG4", "spinal_neurotrans_marker"),
]


def build_target_panel():
    panel = {g: (alias, cat) for g, alias, cat in CURATED_PANEL}
    extra_added = []
    if os.path.exists(PHASE1B_LOCKED):
        try:
            df_locked = pd.read_csv(PHASE1B_LOCKED, sep="\t")
            col = "human_ortholog" if "human_ortholog" in df_locked.columns else (
                "gene_symbol" if "gene_symbol" in df_locked.columns else None
            )
            if col:
                for val in df_locked[col].dropna().astype(str):
                    sym = val.strip().upper()
                    if sym == "CCN2":
                        sym = "CTGF"
                    elif sym == "CHX10":
                        sym = "VSX2"
                    if sym and sym not in panel:
                        panel[sym] = (val.strip(), "phase1b_locked")
                        extra_added.append(sym)
        except Exception as exc:
            print(f"[WARN] Could not parse {PHASE1B_LOCKED}: {exc}", file=sys.stderr)
    return panel, extra_added


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    meta_path = os.path.join(DATA_DIR, "GSE190442_aggregated_metadata_postqc.csv.gz")
    counts_path = os.path.join(DATA_DIR, "GSE190442_aggregated_counts_postqc.csv.gz")

    if not os.path.exists(meta_path) or not os.path.exists(counts_path):
        raise FileNotFoundError(f"Missing GSE190442 inputs in {DATA_DIR}. Run 00_stage_phase1c_data.py first.")

    meta = pd.read_csv(meta_path)
    assert len(meta) == 55289, f"Expected 55289 nuclei, got {len(meta)}"
    assert "Unnamed: 0" in meta.columns, "Expected 'Unnamed: 0' barcode column"

    meta_barcodes = meta["Unnamed: 0"].astype(str).tolist()
    meta_idx_map = {bc: i for i, bc in enumerate(meta_barcodes)}
    assert len(meta_idx_map) == len(meta_barcodes), "Duplicate barcodes in metadata"

    donors = sorted(meta["sample"].unique().tolist())
    assert donors == [1, 2, 3, 4, 5, 6, 7], f"Expected donors 1..7, got {donors}"
    donor_to_idx = {d: i for i, d in enumerate(donors)}

    # Normalize top-level strata (preserving raw typo 'Astrcytes')
    raw_top_levels = meta["top_level_annotation"].astype(str).tolist()
    norm_top_levels = ["Astrocytes" if x == "Astrcytes" else x for x in raw_top_levels]
    assert "Astrcytes" in raw_top_levels, "Expected verbatim typo 'Astrcytes' in metadata"

    top_classes = sorted(set(norm_top_levels))
    assert len(top_classes) == 11, f"Expected 11 top_level classes, got {len(top_classes)}"

    # Stratum list: 11 top_level + Neurons_Motoneurons = 12 strata
    strata = sorted(top_classes + ["Neurons_Motoneurons"])
    raw_annotation_map = {s: ("Astrcytes" if s == "Astrocytes" else s) for s in top_classes}
    raw_annotation_map["Neurons_Motoneurons"] = "Neurons/Motoneurons"
    annot_level_map = {s: "top_level" for s in top_classes}
    annot_level_map["Neurons_Motoneurons"] = "subtype"

    top_class_to_idx = {s: i for i, s in enumerate(top_classes)}
    donor_arr = np.array([donor_to_idx[d] for d in meta["sample"].tolist()], dtype=np.int32)
    top_arr = np.array([top_class_to_idx[s] for s in norm_top_levels], dtype=np.int32)
    top_group_idx = donor_arr * len(top_classes) + top_arr  # 0..76

    mn_mask = (meta["subtype_annotation"].astype(str) == "Motoneurons").to_numpy()
    n_motoneurons = int(mn_mask.sum())
    assert n_motoneurons == 1331, f"Expected 1331 Motoneurons, got {n_motoneurons}"
    mn_donor_arr = donor_arr[mn_mask]

    # Precompute nuclei counts per (donor, stratum)
    nuclei_per_top = np.bincount(top_group_idx, minlength=7 * 11).reshape(7, 11)
    nuclei_per_mn = np.bincount(mn_donor_arr, minlength=7)

    panel, extra_added = build_target_panel()
    target_genes = set(panel.keys())

    total_umi_top = np.zeros((7, 11), dtype=np.float64)
    total_umi_mn = np.zeros(7, dtype=np.float64)

    gene_sums_top = {}
    gene_expr_top = {}
    gene_sums_mn = {}
    gene_expr_mn = {}

    n_genes_total = 0
    barcode_bijection_verified = False

    with gzip.open(counts_path, "rt", encoding="utf-8", errors="replace") as fh:
        header_line = fh.readline().rstrip("\r\n")
        header_fields = next(csv.reader([header_line]))
        raw_barcodes = header_fields[1:]
        norm_barcodes = [bc.replace(".", "-") for bc in raw_barcodes]
        assert len(norm_barcodes) == 55289, f"Expected 55289 count columns, got {len(norm_barcodes)}"
        assert set(norm_barcodes) == set(meta_barcodes), "Barcode bijection failed after . -> - normalization"
        barcode_bijection_verified = True

        if norm_barcodes == meta_barcodes:
            col_to_meta = None
        else:
            col_to_meta = np.array([meta_idx_map[bc] for bc in norm_barcodes], dtype=np.int64)
            # Reorder group arrays into count-column order
            top_group_idx = top_group_idx[col_to_meta]
            mn_mask = mn_mask[col_to_meta]
            mn_donor_arr = donor_arr[col_to_meta][mn_mask]

        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            comma_pos = line.find(",")
            if comma_pos < 0:
                continue
            gene = line[:comma_pos].strip().strip('"')
            vals_str = line[comma_pos + 1:]
            if '"' in vals_str:
                vals = np.array(next(csv.reader([vals_str])), dtype=np.float64)
            else:
                vals = np.fromstring(vals_str, sep=",", dtype=np.float64)
            if vals.size != 55289:
                raise ValueError(f"Gene {gene} has {vals.size} columns, expected 55289")

            n_genes_total += 1
            total_umi_top += np.bincount(top_group_idx, weights=vals, minlength=77).reshape(7, 11)
            total_umi_mn += np.bincount(mn_donor_arr, weights=vals[mn_mask], minlength=7)

            if gene in target_genes:
                gene_sums_top[gene] = np.bincount(top_group_idx, weights=vals, minlength=77).reshape(7, 11)
                gene_expr_top[gene] = np.bincount(top_group_idx, weights=(vals > 0).astype(np.float64), minlength=77).reshape(7, 11)
                mn_vals = vals[mn_mask]
                gene_sums_mn[gene] = np.bincount(mn_donor_arr, weights=mn_vals, minlength=7)
                gene_expr_mn[gene] = np.bincount(mn_donor_arr, weights=(mn_vals > 0).astype(np.float64), minlength=7)

    # Write donor-strata QC table
    qc_rows = []
    for s in strata:
        if s == "Neurons_Motoneurons":
            nuc_vec = nuclei_per_mn
            umi_vec = total_umi_mn
        else:
            s_idx = top_class_to_idx[s]
            nuc_vec = nuclei_per_top[:, s_idx]
            umi_vec = total_umi_top[:, s_idx]
        for d_i, d_id in enumerate(donors):
            qc_rows.append({
                "donor": f"Donor{d_id}",
                "stratum": s,
                "raw_annotation": raw_annotation_map[s],
                "annotation_level": annot_level_map[s],
                "n_nuclei": int(nuc_vec[d_i]),
                "total_umi": int(round(umi_vec[d_i])),
            })
    pd.DataFrame(qc_rows).to_csv(os.path.join(OUT_DIR, "gse190442_donor_strata_qc.tsv"), sep="\t", index=False)

    # Assemble donor-level pseudobulk table
    records = []
    for gene in sorted(target_genes):
        alias, cat = panel[gene]
        if gene not in gene_sums_top:
            continue
        gene_stratum_means = {}
        gene_rows = []
        for s in strata:
            if s == "Neurons_Motoneurons":
                raw_vec = gene_sums_mn[gene]
                expr_vec = gene_expr_mn[gene]
                tot_vec = total_umi_mn
                nuc_vec = nuclei_per_mn
            else:
                s_idx = top_class_to_idx[s]
                raw_vec = gene_sums_top[gene][:, s_idx]
                expr_vec = gene_expr_top[gene][:, s_idx]
                tot_vec = total_umi_top[:, s_idx]
                nuc_vec = nuclei_per_top[:, s_idx]

            cpm_vec = np.where(tot_vec > 0, raw_vec / tot_vec * 1e6, 0.0)
            log2_cpm_vec = np.log2(cpm_vec + 1.0)
            pct_nuc_vec = np.where(nuc_vec > 0, expr_vec / nuc_vec, 0.0)

            mean_log2 = float(np.mean(log2_cpm_vec))
            gene_stratum_means[s] = mean_log2

            q75, q25 = np.percentile(log2_cpm_vec, [75, 25])
            donor_vals_str = ";".join(f"D{donors[i]}:{log2_cpm_vec[i]:.4f}" for i in range(7))

            gene_rows.append({
                "gene_symbol": gene,
                "query_alias": alias,
                "panel_category": cat,
                "stratum": s,
                "raw_annotation": raw_annotation_map[s],
                "annotation_level": annot_level_map[s],
                "n_donors": 7,
                "total_nuclei_in_stratum": int(np.sum(nuc_vec)),
                "n_donors_detected": int(np.sum(raw_vec > 0)),
                "mean_cpm": round(float(np.mean(cpm_vec)), 6),
                "sd_cpm": round(float(np.std(cpm_vec, ddof=1)), 6),
                "mean_log2_cpm": round(mean_log2, 6),
                "sd_log2_cpm": round(float(np.std(log2_cpm_vec, ddof=1)), 6),
                "median_log2_cpm": round(float(np.median(log2_cpm_vec)), 6),
                "iqr_log2_cpm": round(float(q75 - q25), 6),
                "donor_mean_pct_nuclei_expr": round(float(np.mean(pct_nuc_vec)), 6),
                "donor_log2_cpm_values": donor_vals_str,
                "dominant_stratum_for_gene": "",
                "statistical_unit": "donor_n7",
            })

        dom_stratum = max(gene_stratum_means.items(), key=lambda kv: kv[1])[0]
        for row in gene_rows:
            row["dominant_stratum_for_gene"] = dom_stratum
        records.extend(gene_rows)

    out_df = pd.DataFrame(records)
    out_path = os.path.join(OUT_DIR, "gse190442_donor_pseudobulk.tsv")
    out_df.to_csv(out_path, sep="\t", index=False)

    summary = {
        "n_donors": 7,
        "n_nuclei": 55289,
        "n_genes_total": n_genes_total,
        "n_strata": len(strata),
        "motoneurons_nuclei": n_motoneurons,
        "astrocytes_raw_typo_verified": True,
        "barcode_bijection_verified": barcode_bijection_verified,
        "target_genes_tested": len(target_genes),
        "target_genes_found": len(gene_sums_top),
        "extra_phase1b_locked_added": extra_added,
        "virtual_ko_executed": False,
        "single_nucleus_pseudoreplication_used": False,
    }
    with open(os.path.join(DATA_DIR, "gse190442_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print("GSE190442 donor pseudobulk complete:", json.dumps(summary))


if __name__ == "__main__":
    main()
