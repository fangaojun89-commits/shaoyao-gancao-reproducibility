#!/usr/bin/env python3
"""
01_fetch_phase1a_data.py
Fetch and verify Phase 1A raw datasets:
  1. Figshare 30962618.v4 (6 files, exact MD5 verification)
  2. PMC12988177 Tables S1-S5 (MOESM1..5_ESM.xlsx)
  3. Six GEO series (GSE298414, GSE289929, GSE297726, GSE295069, GSE227494, GSE299063)
  4. Build unified per-lineage sample ledgers & RSEM expected_count matrices
     (PC12=162, C2C12=183 S2 / 186 +C_veh / 192 union, HepG2=168)
  5. Build orthology/gene mapping tables from MGI MRK_ENSEMBL.rpt & NCBI gene groups.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

PHASE1A_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase1a"))
DATA_DIR = PHASE1A_DIR / "data"
FIGSHARE_DIR = DATA_DIR / "figshare"
PMC_DIR = DATA_DIR / "pmc12988177"
GEO_DIR = DATA_DIR / "geo"
RES_DIR = DATA_DIR / "resources"
PROCESSED_DIR = DATA_DIR / "processed"

FIGSHARE_FILES = [
    ("60673172", "1.meta_data.xlsx", "fc1080f9233d2cf81730b411426f4ab4"),
    ("60712600", "5.Analytical results(JGE).xlsx", "f672fb5cbddcd69d959c79b2888295a2"),
    ("60673238", "6.Analytical results(JGW).xlsx", "826a9c444d9140cc459d11955648d816"),
    ("60673241", "7.Quantitative Analysis(JGE).xlsx", "1a327b2cf1b55cb3045e1a41e5944fa2"),
    ("60673244", "8.Quantitative Analysis(JGW).xlsx", "31468a12efb06928902599b1b87d81e7"),
    ("60695923", "Readme.docx", "a6c62e595c470e10ee70449178295d38"),
]

PMC_FILES = [
    (f"MOESM{i}_ESM.xlsx",
     f"https://static-content.springer.com/esm/art%3A10.1038%2Fs41597-026-06759-6/MediaObjects/41597_2026_6759_MOESM{i}_ESM.xlsx")
    for i in range(1, 6)
]

GEO_FILES = {
    "GSE298414": [
        ("GSE298414_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298414/matrix/GSE298414_series_matrix.txt.gz"),
        ("GSE298414_RAW.tar",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298414/suppl/GSE298414_RAW.tar"),
    ],
    "GSE289929": [
        ("GSE289929_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289929/matrix/GSE289929_series_matrix.txt.gz"),
        ("GSE289929_RAW.tar",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289929/suppl/GSE289929_RAW.tar"),
    ],
    "GSE297726": [
        ("GSE297726_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297726/matrix/GSE297726_series_matrix.txt.gz"),
        ("GSE297726_RAW.tar",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297726/suppl/GSE297726_RAW.tar"),
    ],
    "GSE295069": [
        ("GSE295069_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295069/matrix/GSE295069_series_matrix.txt.gz"),
        ("GSE295069_RAW.tar",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295069/suppl/GSE295069_RAW.tar"),
    ],
    "GSE227494": [
        ("GSE227494_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227494/matrix/GSE227494_series_matrix.txt.gz"),
        ("GSE227494_JGT_RCM_C2C12.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227494/suppl/GSE227494_JGT_RCM_C2C12.txt.gz"),
    ],
    "GSE299063": [
        ("GSE299063_series_matrix.txt.gz",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299063/matrix/GSE299063_series_matrix.txt.gz"),
        ("GSE299063_RAW.tar",
         "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299063/suppl/GSE299063_RAW.tar"),
    ],
}

# Shared 6-well layout -> preparation mapping (Layouts 2-9)
LAYOUT_WELL_TO_PREP = {
    (2, 1): "JGW01", (2, 2): "JGW01", (2, 3): "JGW01",
    (2, 4): "JGW02", (2, 5): "JGW02", (2, 6): "JGW02",
    (3, 1): "JGW03", (3, 2): "JGW03", (3, 3): "JGW03",
    (3, 4): "JGW04", (3, 5): "JGW04", (3, 6): "JGW04",
    (4, 1): "JGW05", (4, 2): "JGW05", (4, 3): "JGW05",
    (4, 4): "JGW06", (4, 5): "JGW06", (4, 6): "JGW06",
    (5, 1): "JGW07", (5, 2): "JGW07", (5, 3): "JGW07",
    (5, 4): "JGW08", (5, 5): "JGW08", (5, 6): "JGW08",
    (6, 1): "JGE01", (6, 2): "JGE01", (6, 3): "JGE01",
    (6, 4): "JGE02", (6, 5): "JGE02", (6, 6): "JGE02",
    (7, 1): "JGE03", (7, 2): "JGE03", (7, 3): "JGE03",
    (7, 4): "JGE04", (7, 5): "JGE04", (7, 6): "JGE04",
    (8, 1): "JGE05", (8, 2): "JGE05", (8, 3): "JGE05",
    (8, 4): "JGE06", (8, 5): "JGE06", (8, 6): "JGE06",
    (9, 1): "JGE07", (9, 2): "JGE07", (9, 3): "JGE07",
    (9, 4): "JGE08", (9, 5): "JGE08", (9, 6): "JGE08",
}

WELL_TO_LEVEL = {1: "L3", 2: "L2", 3: "L1", 4: "L3", 5: "L2", 6: "L1"}

PREP_META = {
    "JGW01": ("Water", "PR", "3:0"),
    "JGW02": ("Water", "CEM", "2:1"),
    "JGW03": ("Water", "CEM", "1:1"),
    "JGW04": ("Water", "CEM", "1:2"),
    "JGW05": ("Water", "GR", "0:3"),
    "JGW06": ("Water", "IEM", "2:1"),
    "JGW07": ("Water", "IEM", "1:1"),
    "JGW08": ("Water", "IEM", "1:2"),
    "JGE01": ("Ethanol", "PR", "3:0"),
    "JGE02": ("Ethanol", "CEM", "2:1"),
    "JGE03": ("Ethanol", "CEM", "1:1"),
    "JGE04": ("Ethanol", "CEM", "1:2"),
    "JGE05": ("Ethanol", "GR", "0:3"),
    "JGE06": ("Ethanol", "IEM", "2:1"),
    "JGE07": ("Ethanol", "IEM", "1:1"),
    "JGE08": ("Ethanol", "IEM", "1:2"),
}

C2C12_LAYOUT10_CONTROLS = {
    1: ("Dexamethasone", 1.0, "uM", "DMSO_0.02pct"),
    2: ("Celecoxib", 5.0, "uM", "DMSO_0.02pct"),
    3: ("Resveratrol", 50.0, "uM", "DMSO_0.02pct"),
    4: ("Arachidonic_acid", 50.0, "uM", "DMSO_0.02pct"),
    5: ("Calcitriol", 10.0, "uM", "DMSO_0.02pct"),
    6: ("Palmitic_acid", 250.0, "uM", "DMSO_0.02pct"),
}

PC12_LAYOUT1_CONTROLS = {
    1: ("Non_treat", 0.0, "none"),
    2: ("Vehicle", 0.0, "DMSO"),
    3: ("Amifostine", 10.0, "uM"),
    4: ("Resveratrol", 50.0, "uM"),
    5: ("Duloxetine", 10.0, "uM"),
    6: ("Aspirin", 100.0, "uM"),
}

HEPG2_LAYOUT1_CONTROLS = {
    4: ("TSA", 0.5, "uM"),
    5: ("Wortmannin", 1.0, "uM"),
    6: ("Vorinostat", 2.0, "uM"),
}


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def curl_download(url: str, dest: Path, retries: int = 3) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        cmd = ["curl.exe", "-sL", "--fail", "--retry", "3", "--connect-timeout", "30", url, "-o", str(tmp)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0 and tmp.exists() and tmp.stat().st_size > 0:
            tmp.replace(dest)
            return
        print(f"  [warn] attempt {attempt}/{retries} failed for {url}: rc={res.returncode} {res.stderr.strip()}")
        time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to download {url}")


def fetch_figshare(skip_download: bool) -> dict:
    FIGSHARE_DIR.mkdir(parents=True, exist_ok=True)
    status = {}
    for fid, fname, expected_md5 in FIGSHARE_FILES:
        dest = FIGSHARE_DIR / fname
        if not skip_download or not dest.exists():
            if dest.exists() and md5_file(dest) == expected_md5:
                pass
            else:
                url = f"https://ndownloader.figshare.com/files/{fid}"
                print(f"[Figshare] Downloading {fname} ({fid})...")
                curl_download(url, dest)
        actual_md5 = md5_file(dest)
        if actual_md5 != expected_md5:
            raise RuntimeError(f"MD5 mismatch for {fname}: got {actual_md5}, expected {expected_md5}")
        status[fname] = {"bytes": dest.stat().st_size, "md5": actual_md5, "verified": True}
    print(f"[Figshare] Verified all {len(FIGSHARE_FILES)} files with exact MD5s.")
    return status


def fetch_pmc_tables(skip_download: bool) -> None:
    PMC_DIR.mkdir(parents=True, exist_ok=True)
    for fname, url in PMC_FILES:
        dest = PMC_DIR / fname
        if not skip_download and not dest.exists():
            print(f"[PMC12988177] Downloading {fname}...")
            curl_download(url, dest)
        elif not dest.exists():
            raise FileNotFoundError(f"Missing {dest} under --skip-download")
    print("[PMC12988177] All 5 supplementary Excel files present.")


def fetch_geo(skip_download: bool) -> None:
    GEO_DIR.mkdir(parents=True, exist_ok=True)
    for gse, files in GEO_FILES.items():
        gse_dir = GEO_DIR / gse
        gse_dir.mkdir(parents=True, exist_ok=True)
        for fname, url in files:
            dest = gse_dir / fname
            if not skip_download and not dest.exists():
                print(f"[GEO:{gse}] Downloading {fname}...")
                curl_download(url, dest)
            elif not dest.exists():
                raise FileNotFoundError(f"Missing {dest} under --skip-download")
    print("[GEO] All 6 GEO series_matrix and raw/count archives present.")


def parse_series_matrix(gz_path: Path) -> pd.DataFrame:
    fields: dict[str, list[str]] = {}
    chars_list: list[list[str]] = []
    desc_list: list[list[str]] = []
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            key = parts[0][1:]  # strip leading !
            vals = [v.strip('"') for v in parts[1:]]
            if key == "Sample_characteristics_ch1":
                chars_list.append(vals)
            elif key == "Sample_description":
                desc_list.append(vals)
            else:
                fields[key] = vals
    gsms = fields["Sample_geo_accession"]
    n = len(gsms)
    rows = []
    for i in range(n):
        row = {
            "gsm": gsms[i],
            "title": fields.get("Sample_title", [""] * n)[i],
            "source_name": fields.get("Sample_source_name_ch1", [""] * n)[i],
            "suppl_1": fields.get("Sample_supplementary_file_1", [""] * n)[i],
            "relation": fields.get("Sample_relation", [""] * n)[i],
            "description": " | ".join(d[i] for d in desc_list if i < len(d)),
            "characteristics": " | ".join(c[i] for c in chars_list if i < len(c)),
        }
        # extract library name & biosample
        m_lib = re.search(r"Library name:\s*([^\s|]+)", row["description"])
        row["sm_library_name"] = m_lib.group(1) if m_lib else ""
        m_bio = re.search(r"BioSample:\s*(SAMN\d+)", row["relation"])
        row["biosample"] = m_bio.group(1) if m_bio else ""
        m_batch = re.search(r"batch:\s*([A-Za-z0-9_]+)", row["characteristics"])
        row["sm_batch"] = m_batch.group(1) if m_batch else ""
        m_dose = re.search(r"treatment dose:\s*([^\s|]+)", row["characteristics"])
        row["sm_dose"] = m_dose.group(1) if m_dose else ""
        rows.append(row)
    return pd.DataFrame(rows)


def load_pmc_tables() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    s1 = pd.read_excel(PMC_DIR / "MOESM1_ESM.xlsx", sheet_name="HepG2", header=1)
    s2 = pd.read_excel(PMC_DIR / "MOESM2_ESM.xlsx", sheet_name="C2C12", header=1)
    s3 = pd.read_excel(PMC_DIR / "MOESM3_ESM.xlsx", sheet_name="PC12", header=1)
    s4 = pd.read_excel(PMC_DIR / "MOESM4_ESM.xlsx", sheet_name="RNAQC_Allcellines", header=1)
    s4 = s4.dropna(how="all").loc[:, ~s4.columns.str.contains("^Unnamed")]
    s5 = pd.read_excel(PMC_DIR / "MOESM5_ESM.xlsx", sheet_name="corrmatrix.out", header=1, index_col=0)
    # Clean trailing spaces in column names for S1-S3
    for df in (s1, s2, s3):
        df.columns = [str(c).strip() for c in df.columns]
    s4.columns = [str(c).strip() for c in s4.columns]
    # Save S5 clean TSV
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    s5.to_csv(PROCESSED_DIR / "table_s5_corrmatrix.tsv", sep="\t")
    return s1, s2, s3, s4, s5


def extract_rsem_tar(tar_path: Path, gsms_expected: list[str]) -> pd.DataFrame:
    """Extract expected_count (col 5 in RSEM genes.results) keyed by GSM prefix."""
    series_dict: dict[str, pd.Series] = {}
    gene_index = None
    with tarfile.open(tar_path, "r") as tf:
        for member in tf.getmembers():
            if not member.isfile() or not member.name.endswith(".genes.results.gz"):
                continue
            bname = os.path.basename(member.name)
            m = re.match(r"(GSM\d+)_", bname)
            if not m:
                continue
            gsm = m.group(1)
            raw_bytes = tf.extractfile(member).read()
            with gzip.open(io.BytesIO(raw_bytes), "rt", encoding="utf-8") as gz:
                df = pd.read_csv(gz, sep="\t", usecols=["gene_id", "expected_count"])
            if gene_index is None:
                gene_index = df["gene_id"].values
            else:
                if not np.array_equal(gene_index, df["gene_id"].values):
                    df = df.set_index("gene_id").reindex(gene_index)
                    series_dict[gsm] = pd.Series(df["expected_count"].values, index=gene_index)
                    continue
            series_dict[gsm] = pd.Series(df["expected_count"].values, index=gene_index)
    missing = set(gsms_expected) - set(series_dict.keys())
    if missing:
        raise RuntimeError(f"Missing GSMs in {tar_path.name}: {sorted(missing)}")
    mat = pd.DataFrame({g: series_dict[g] for g in gsms_expected}, index=gene_index)
    mat.index.name = "gene_id"
    return mat


def build_orthology_and_annotations() -> None:
    """Build 1-to-1 human/mouse/rat orthology from NCBI gene groups and mouse ENSMUSG->MGI map from MRK_ENSEMBL.rpt."""
    ncbi_dir = RES_DIR / "ncbi_gene_groups_20260817"
    hu = pd.read_csv(ncbi_dir / "NCBI_human_protein_coding_gene_groups_2026-08-18.tsv", sep="\t")
    ms = pd.read_csv(ncbi_dir / "NCBI_mouse_protein_coding_gene_groups_2026-08-18.tsv", sep="\t")
    rt = pd.read_csv(ncbi_dir / "NCBI_rat_protein_coding_gene_groups_2026-08-18.tsv", sep="\t")

    def one_to_one(df: pd.DataFrame, sym_col: str) -> pd.DataFrame:
        cnt = df.groupby("Gene Group Identifier").size()
        keep = cnt[cnt == 1].index
        sub = df[df["Gene Group Identifier"].isin(keep)][["Gene Group Identifier", "Symbol"]].copy()
        return sub.rename(columns={"Symbol": sym_col})

    hu1 = one_to_one(hu, "human_symbol")
    ms1 = one_to_one(ms, "mouse_symbol")
    rt1 = one_to_one(rt, "rat_symbol")
    ortho = hu1.merge(ms1, on="Gene Group Identifier", how="inner").merge(rt1, on="Gene Group Identifier", how="inner")
    ortho.to_csv(PROCESSED_DIR / "ncbi_human_mouse_rat_one_to_one.tsv", sep="\t", index=False)

    # Also 1-to-1 human <-> mouse (without requiring rat) for C2C12 PROGENy/Reactome
    hm = hu1.merge(ms1, on="Gene Group Identifier", how="inner")
    hm.to_csv(PROCESSED_DIR / "ncbi_human_mouse_one_to_one.tsv", sep="\t", index=False)

    # Parse MRK_ENSEMBL.rpt (cols: 0=MGI_ID, 1=MGI_Symbol, 5=Ensembl_Gene_ID)
    mrk_rows = []
    with open(RES_DIR / "MRK_ENSEMBL.rpt", "r", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 6 and parts[5].startswith("ENSMUSG"):
                # Some entries may have space-separated multiple Ensembl IDs
                for eid in parts[5].split():
                    if eid.startswith("ENSMUSG"):
                        mrk_rows.append((eid.strip(), parts[1].strip(), parts[0].strip()))
    mrk_df = pd.DataFrame(mrk_rows, columns=["ensembl_gene_id", "mouse_symbol", "mgi_id"]).drop_duplicates()
    # Keep deterministic 1st entry if an ENSMUSG maps to multiple MGI rows
    mrk_df = mrk_df.drop_duplicates(subset=["ensembl_gene_id"], keep="first")
    mrk_df.to_csv(PROCESSED_DIR / "mgi_ensmusg_to_symbol.tsv", sep="\t", index=False)
    print(f"[Resources] Orthologs: {len(ortho)} 3-way 1:1, {len(hm)} hu-ms 1:1; MGI ENSMUSG map: {len(mrk_df)} rows.")


def parse_well_code(lib_str: str) -> tuple[int | None, int | None, int | None, bool, str]:
    """Parse {layout}-{rep}-{well} and rerun flag from library_name or title/suppl."""
    s = str(lib_str).strip()
    is_rerun = False
    if s.startswith("R") and re.match(r"^R\d+-\d+-\d+$", s):
        is_rerun = True
        code = s[1:]
    elif s.startswith("T_"):
        code = s[2:]
    else:
        code = s
    m = re.match(r"^(\d+)-(\d+)-(\d+)$", code)
    if m:
        return int(m.group(1)), int(m.group(2)), int(m.group(3)), is_rerun, code
    return None, None, None, is_rerun, code


def build_pc12(s3: pd.DataFrame, s4: pd.DataFrame) -> None:
    sm_298 = parse_series_matrix(GEO_DIR / "GSE298414" / "GSE298414_series_matrix.txt.gz")
    sm_289 = parse_series_matrix(GEO_DIR / "GSE289929" / "GSE289929_series_matrix.txt.gz")
    sm_298["series"] = "GSE298414"
    sm_289["series"] = "GSE289929"
    sm = pd.concat([sm_298, sm_289], ignore_index=True)

    # Merge with Table S3 on GSM
    s3_sub = s3.rename(columns={"Sample": "gsm", "Dataset": "s3_dataset", "Title": "s3_title",
                                "library_name": "s3_library_name", "treatment": "s3_treatment",
                                "batch": "s3_batch", "descsription": "s3_description",
                                "Solvent": "s3_solvent", "Combination ratio(PR:GR)": "s3_ratio",
                                "Extraction method": "s3_extraction"})
    df = sm.merge(s3_sub, on="gsm", how="left")
    assert len(df) == 162 and df["s3_library_name"].notna().all(), "PC12 Table S3 join failed!"

    # Extract layout-rep-well from supplementary filename (always has exact l-r-w)
    codes = []
    for _, r in df.iterrows():
        m = re.search(r"_(\d+-\d+-\d+)\.STAR\.RSEM", str(r["suppl_1"]))
        code = m.group(1) if m else str(r["s3_library_name"]).replace("T_", "")
        l, rep, w, is_rr, _ = parse_well_code(code)
        codes.append((code, l, rep, w))
    df["sample_code"] = [c[0] for c in codes]
    df["layout_index"] = [c[1] for c in codes]
    df["replicate_index"] = [c[2] for c in codes]
    df["well_index"] = [c[3] for c in codes]
    df["candidate_physical_plate"] = df.apply(lambda r: f"{r['layout_index']}-{r['replicate_index']}", axis=1)
    df["batch"] = "A"
    df["is_rerun"] = False

    # Assign preparation, extraction, solvent, ratio, true dose (PC12: 4/20/100 ug/mL!)
    preps, groups, solvents, exts, ratios, levels, doses, dose_units, is_treated = [], [], [], [], [], [], [], [], []
    for _, r in df.iterrows():
        l, w = int(r["layout_index"]), int(r["well_index"])
        if l == 1:
            ctrl_name, ctrl_dose, ctrl_unit = PC12_LAYOUT1_CONTROLS[w]
            preps.append(ctrl_name)
            groups.append(ctrl_name)
            solvents.append("DMSO" if w >= 2 else "none")
            exts.append("control")
            ratios.append("control")
            levels.append("control")
            doses.append(ctrl_dose)
            dose_units.append(ctrl_unit)
            is_treated.append(False)
        else:
            prep = LAYOUT_WELL_TO_PREP[(l, w)]
            solv, ext, rat = PREP_META[prep]
            lvl = WELL_TO_LEVEL[w]
            true_dose = {"L1": 4.0, "L2": 20.0, "L3": 100.0}[lvl]
            preps.append(prep)
            groups.append(f"{prep}_{lvl}")
            solvents.append(solv)
            exts.append(ext)
            ratios.append(rat)
            levels.append(lvl)
            doses.append(true_dose)
            dose_units.append("ug/mL")
            is_treated.append(True)

    df["preparation"] = preps
    df["group"] = groups
    df["solvent"] = solvents
    df["extraction"] = exts
    df["ratio_PR_GR"] = ratios
    df["ordinal_level"] = levels
    df["dose_true"] = doses
    df["dose_unit"] = dose_units
    df["is_jgt_treated"] = is_treated
    df["is_missing_well"] = False
    df["lineage"] = "PC12"
    df["in_table_s"] = True

    # Attach Table S4 RIN
    s4_pc12 = s4[s4["Cell line"] == "PC12"][["Sample ID", "RIN"]].rename(columns={"Sample ID": "sample_code", "RIN": "rin"})
    df = df.merge(s4_pc12, on="sample_code", how="left")
    df["rin_ge_7"] = df["rin"].apply(lambda x: bool(x >= 7.0) if pd.notna(x) else np.nan)

    # Cross-check against Review_Evidence PC12_complete_162_GEO_sample_layout.tsv
    ref162 = pd.read_csv(RES_DIR / "PC12_complete_162_GEO_sample_layout.tsv", sep="\t")
    chk = df[["gsm", "layout_index", "replicate_index", "well_index", "ordinal_level"]].merge(
        ref162[["sample_id", "layout_index", "replicate_index", "well_index", "ordinal_level"]],
        left_on="gsm", right_on="sample_id", suffixes=("_new", "_ref")
    )
    assert len(chk) == 162
    assert (chk["layout_index_new"] == chk["layout_index_ref"]).all()
    assert (chk["replicate_index_new"] == chk["replicate_index_ref"]).all()
    assert (chk["well_index_new"] == chk["well_index_ref"]).all()

    df.to_csv(PROCESSED_DIR / "PC12_sample_ledger.tsv", sep="\t", index=False)

    # Counts
    m298 = extract_rsem_tar(GEO_DIR / "GSE298414" / "GSE298414_RAW.tar", sm_298["gsm"].tolist())
    m289 = extract_rsem_tar(GEO_DIR / "GSE289929" / "GSE289929_RAW.tar", sm_289["gsm"].tolist())
    assert m298.index.equals(m289.index), "PC12 gene_id mismatch between GSE298414 and GSE289929!"
    mat = pd.concat([m298, m289], axis=1)[df["gsm"].tolist()]
    mat.to_csv(PROCESSED_DIR / "PC12_expected_counts.tsv.gz", sep="\t", compression="gzip")
    print(f"[PC12] Ledger: {len(df)} samples (RIN matched: {df['rin'].notna().sum()}/162, RIN<7: {(df['rin']<7).sum()}); Counts: {mat.shape}")


def build_hepg2(s1: pd.DataFrame, s4: pd.DataFrame) -> None:
    sm = parse_series_matrix(GEO_DIR / "GSE299063" / "GSE299063_series_matrix.txt.gz")
    sm["series"] = "GSE299063"
    s1_sub = s1.rename(columns={"Sample": "gsm", "Dataset": "s1_dataset", "Title": "s1_title",
                                "library_name": "s1_library_name", "treatment": "s1_treatment",
                                "batch": "s1_batch", "descsription": "s1_description",
                                "Solvent": "s1_solvent", "Combination ratio(PR:GR)": "s1_ratio",
                                "Extraction method": "s1_extraction"})
    df = sm.merge(s1_sub, on="gsm", how="left")
    assert len(df) == 168 and df["s1_library_name"].notna().all(), "HepG2 Table S1 join failed!"

    codes, layouts, reps, wells, reruns, batches = [], [], [], [], [], []
    for _, r in df.iterrows():
        lib = str(r["s1_library_name"]).strip()
        l, rep, w, is_rr, code = parse_well_code(lib)
        # Note batch controls A1-1-1..C1-3-2
        if l is None:
            m = re.match(r"^([ABC]1)-(\d+)-(\d+)$", lib)
            if m:
                code = lib
                l = 0
                rep = int(m.group(2))
                w = int(m.group(3))
        codes.append(code)
        layouts.append(l)
        reps.append(rep)
        wells.append(w)
        reruns.append(is_rr)
        batches.append(str(r["s1_batch"]).strip())

    df["sample_code"] = codes
    df["layout_index"] = layouts
    df["replicate_index"] = reps
    df["well_index"] = wells
    df["is_rerun"] = reruns
    df["batch"] = batches
    df["candidate_physical_plate"] = df.apply(
        lambda r: f"{r['layout_index']}-{r['replicate_index']}" if r["layout_index"] >= 1 else str(r["s1_library_name"]),
        axis=1
    )

    preps, groups, solvents, exts, ratios, levels, doses, dose_units, is_treated = [], [], [], [], [], [], [], [], []
    for _, r in df.iterrows():
        l, w = int(r["layout_index"]), int(r["well_index"])
        lib = str(r["s1_library_name"]).strip()
        if l == 0:
            ctrl = "Non_treat" if w == 1 else "Vehicle"
            preps.append(ctrl)
            groups.append(f"Batch{r['batch']}_{ctrl}")
            solvents.append("DMSO_0.02pct" if w == 2 else "none")
            exts.append("control")
            ratios.append("control")
            levels.append("control")
            doses.append(0.0)
            dose_units.append("none")
            is_treated.append(False)
        elif l == 1:
            ctrl_name, ctrl_dose, ctrl_unit = HEPG2_LAYOUT1_CONTROLS[w]
            preps.append(ctrl_name)
            groups.append(ctrl_name)
            solvents.append("DMSO")
            exts.append("control")
            ratios.append("control")
            levels.append("control")
            doses.append(ctrl_dose)
            dose_units.append(ctrl_unit)
            is_treated.append(False)
        else:
            prep = LAYOUT_WELL_TO_PREP[(l, w)]
            solv, ext, rat = PREP_META[prep]
            lvl = WELL_TO_LEVEL[w]
            true_dose = {"L1": 20.0, "L2": 100.0, "L3": 500.0}[lvl]
            preps.append(prep)
            groups.append(f"{prep}_{lvl}")
            solvents.append(solv)
            exts.append(ext)
            ratios.append(rat)
            levels.append(lvl)
            doses.append(true_dose)
            dose_units.append("ug/mL")
            is_treated.append(True)

    df["preparation"] = preps
    df["group"] = groups
    df["solvent"] = solvents
    df["extraction"] = exts
    df["ratio_PR_GR"] = ratios
    df["ordinal_level"] = levels
    df["dose_true"] = doses
    df["dose_unit"] = dose_units
    df["is_jgt_treated"] = is_treated
    df["lineage"] = "HepG2"
    df["in_table_s"] = True

    # Attach Table S4 RIN: match on non-rerun sample_code (note S4 has 150 rows for HepG2; R* reruns are matched only if not rerun, wait: let's check!)
    s4_hep = s4[s4["Cell line"] == "HepG2"][["Sample ID", "RIN"]].rename(columns={"Sample ID": "sample_code", "RIN": "rin"})
    # Flag whether Sample ID in S4 corresponds to original failed library vs rerun
    df = df.merge(s4_hep, on="sample_code", how="left")
    df["rin_is_original_pre_rerun"] = df["is_rerun"] & df["rin"].notna()
    df["rin_ge_7"] = df["rin"].apply(lambda x: bool(x >= 7.0) if pd.notna(x) else np.nan)

    df.to_csv(PROCESSED_DIR / "HepG2_sample_ledger.tsv", sep="\t", index=False)

    mat = extract_rsem_tar(GEO_DIR / "GSE299063" / "GSE299063_RAW.tar", df["gsm"].tolist())
    mat.to_csv(PROCESSED_DIR / "HepG2_expected_counts.tsv.gz", sep="\t", compression="gzip")
    print(f"[HepG2] Ledger: {len(df)} samples (S4 code matches: {df['rin'].notna().sum()}/168, non-rerun matches: {(df['rin'].notna() & ~df['is_rerun']).sum()}, RIN<7: {(df['rin']<7).sum()}); Counts: {mat.shape}")


def build_c2c12(s2: pd.DataFrame, s4: pd.DataFrame) -> None:
    sm_297 = parse_series_matrix(GEO_DIR / "GSE297726" / "GSE297726_series_matrix.txt.gz")
    sm_295 = parse_series_matrix(GEO_DIR / "GSE295069" / "GSE295069_series_matrix.txt.gz")
    sm_227 = parse_series_matrix(GEO_DIR / "GSE227494" / "GSE227494_series_matrix.txt.gz")
    sm_297["series"] = "GSE297726"
    sm_295["series"] = "GSE295069"
    sm_227["series"] = "GSE227494"
    sm = pd.concat([sm_297, sm_295, sm_227], ignore_index=True)
    assert len(sm) == 192, f"Expected 192 C2C12 GSMs, got {len(sm)}"

    s2_sub = s2.rename(columns={"Sample": "gsm", "Dataset": "s2_dataset", "Title": "s2_title",
                                "library_name": "s2_library_name", "treatment": "s2_treatment",
                                "batch": "s2_batch", "descsription": "s2_description",
                                "Solvent": "s2_solvent", "Combination ratio(PR:GR)": "s2_ratio",
                                "Extraction method": "s2_extraction"})
    df = sm.merge(s2_sub, on="gsm", how="left")
    df["in_table_s2"] = df["s2_library_name"].notna()
    assert df["in_table_s2"].sum() == 183, "Expected 183 Table S2 matches!"

    codes, layouts, reps, wells, batches = [], [], [], [], []
    for _, r in df.iterrows():
        # Library name from S2 if present, else from series_matrix or suppl_1
        lib = str(r["s2_library_name"]).strip() if pd.notna(r["s2_library_name"]) else ""
        if not lib:
            m_sup = re.search(r"_([A-D]1-\d+-\d+|\d+-\d+-\d+)\.STAR", str(r["suppl_1"]))
            if m_sup:
                lib = m_sup.group(1)
            elif r["series"] == "GSE227494":
                # Batch1_non-treat_rep1..3 -> A1-1-1..3; Batch1_vehicle_rep1..3 -> A1-1-4..6
                m_rep = re.search(r"rep(\d+)", str(r["title"]))
                rn = int(m_rep.group(1))
                if "non-treat" in str(r["title"]):
                    lib = f"A1-1-{rn}"
                elif "vehicle" in str(r["title"]):
                    lib = f"A1-1-{rn + 3}"
        l, rep, w, _, code = parse_well_code(lib)
        if l is None:
            m_b = re.match(r"^([ABCD]1)-(\d+)-(\d+)$", lib)
            if m_b:
                code = lib
                l = 0
                rep = int(m_b.group(2))
                w = int(m_b.group(3))
        codes.append(code)
        layouts.append(l)
        reps.append(rep)
        wells.append(w)

        if pd.notna(r["s2_batch"]):
            batches.append(str(r["s2_batch"]).strip())
        elif r["series"] == "GSE295069":
            batches.append("C")
        elif r["series"] == "GSE227494":
            batches.append("A")
        else:
            batches.append(str(r["sm_batch"]).strip())

    df["sample_code"] = codes
    df["layout_index"] = layouts
    df["replicate_index"] = reps
    df["well_index"] = wells
    df["batch"] = batches
    df["is_rerun"] = False
    df["candidate_physical_plate"] = df.apply(
        lambda r: f"{r['layout_index']}-{r['replicate_index']}" if r["layout_index"] >= 1 else f"{r['series']}_{r['sample_code']}",
        axis=1
    )

    # Identify GSE295069 C1-1-4..6 Batch C vehicle (included in 186-sample set)
    df["is_gse295069_batchC_veh"] = (df["series"] == "GSE295069") & (df["layout_index"] == 0)
    df["in_s2_plus_c_veh"] = df["in_table_s2"] | df["is_gse295069_batchC_veh"]
    df["in_geo_union"] = True

    preps, groups, solvents, exts, ratios, levels, doses, dose_units, is_treated, dmso_pct = [], [], [], [], [], [], [], [], [], []
    for _, r in df.iterrows():
        l, w = int(r["layout_index"]), int(r["well_index"])
        ser = r["series"]
        if l == 0:
            ctrl = "Non_treat" if w <= 3 else "Vehicle"
            preps.append(ctrl)
            groups.append(f"Batch{r['batch']}_{ctrl}_{ser}")
            if w <= 3:
                solvents.append("none")
                dmso_pct.append("0")
            else:
                solvents.append("DMSO")
                dmso_pct.append("0.1pct" if ser == "GSE227494" else "0.02pct")
            exts.append("control")
            ratios.append("control")
            levels.append("control")
            doses.append(0.0)
            dose_units.append("none")
            is_treated.append(False)
        elif l == 10:
            cname, cdose, cunit, csolv = C2C12_LAYOUT10_CONTROLS[w]
            preps.append(cname)
            groups.append(cname)
            solvents.append(csolv)
            dmso_pct.append("0.02pct")
            exts.append("positive_control")
            ratios.append("control")
            levels.append("control")
            doses.append(cdose)
            dose_units.append(cunit)
            is_treated.append(False)
        else:
            prep = LAYOUT_WELL_TO_PREP[(l, w)]
            solv, ext, rat = PREP_META[prep]
            lvl = WELL_TO_LEVEL[w]
            true_dose = {"L1": 20.0, "L2": 100.0, "L3": 500.0}[lvl]
            preps.append(prep)
            groups.append(f"{prep}_{lvl}")
            solvents.append(solv)
            dmso_pct.append("none")
            exts.append(ext)
            ratios.append(rat)
            levels.append(lvl)
            doses.append(true_dose)
            dose_units.append("ug/mL")
            is_treated.append(True)

    df["preparation"] = preps
    df["group"] = groups
    df["solvent"] = solvents
    df["vehicle_dmso_pct"] = dmso_pct
    df["extraction"] = exts
    df["ratio_PR_GR"] = ratios
    df["ordinal_level"] = levels
    df["dose_true"] = doses
    df["dose_unit"] = dose_units
    df["is_jgt_treated"] = is_treated
    df["lineage"] = "C2C12"

    # Attach Table S4 RIN (for Table S2 rows, matching sample_code on Layout 2-9)
    s4_c2 = s4[s4["Cell line"] == "C2C12"][["Sample ID", "RIN"]].rename(columns={"Sample ID": "sample_code", "RIN": "rin"})
    df = df.merge(s4_c2, on="sample_code", how="left")
    # Do not accidentally match GSE227494 A1-1-1..6 or GSE295069 C1-1-4..6 if S4 only has treated 2-9
    df["rin_ge_7"] = df["rin"].apply(lambda x: bool(x >= 7.0) if pd.notna(x) else np.nan)

    df.to_csv(PROCESSED_DIR / "C2C12_sample_ledger.tsv", sep="\t", index=False)

    # Extract RSEM matrices for GSE297726 (165) and GSE295069 (12) -> 48,795 ENSMUSG
    m297 = extract_rsem_tar(GEO_DIR / "GSE297726" / "GSE297726_RAW.tar", sm_297["gsm"].tolist())
    m295 = extract_rsem_tar(GEO_DIR / "GSE295069" / "GSE295069_RAW.tar", sm_295["gsm"].tolist())
    assert m297.index.equals(m295.index), "ENSMUSG mismatch between GSE297726 and GSE295069!"
    m_ens = pd.concat([m297, m295], axis=1)

    # Parse GSE227494 space-delimited MGI symbol matrix (42,807 rows)
    with gzip.open(GEO_DIR / "GSE227494" / "GSE227494_JGT_RCM_C2C12.txt.gz", "rt", encoding="utf-8") as f:
        m227 = pd.read_csv(f, sep=r"\s+", index_col=0)
    # Map GSE227494 column codes (A1-1-1..6, 3-1-1..3-3-3) -> GSM
    g227_code_to_gsm = dict(zip(df.loc[df["series"] == "GSE227494", "sample_code"],
                                df.loc[df["series"] == "GSE227494", "gsm"]))
    m227 = m227[[c for c in m227.columns if c in g227_code_to_gsm]].rename(columns=g227_code_to_gsm)
    assert m227.shape[1] == 15, f"Expected 15 columns in GSE227494, got {m227.shape[1]}"

    # Map ENSMUSG -> MGI Symbol via mgi_ensmusg_to_symbol.tsv, collapse duplicate ENSMUSG by highest mean logCPM
    mrk = pd.read_csv(PROCESSED_DIR / "mgi_ensmusg_to_symbol.tsv", sep="\t")
    ens_to_sym = dict(zip(mrk["ensembl_gene_id"], mrk["mouse_symbol"]))
    mapped_syms = pd.Series(m_ens.index.map(ens_to_sym), index=m_ens.index)
    valid_ens = mapped_syms[mapped_syms.notna()].index
    m_ens_mapped = m_ens.loc[valid_ens].copy()
    m_ens_mapped["mouse_symbol"] = mapped_syms.loc[valid_ens].values
    # Label-independent tie-break: mean log2(count + 1) descending, then gene_id ascending
    m_ens_mapped["_mean_expr"] = np.log2(m_ens_mapped.drop(columns=["mouse_symbol"]).values + 1.0).mean(axis=1)
    m_ens_mapped["_gene_id"] = m_ens_mapped.index
    m_ens_mapped = m_ens_mapped.sort_values(["mouse_symbol", "_mean_expr", "_gene_id"], ascending=[True, False, True])
    m_ens_collapsed = m_ens_mapped.drop_duplicates(subset=["mouse_symbol"], keep="first").set_index("mouse_symbol")
    m_ens_collapsed = m_ens_collapsed.drop(columns=["_mean_expr", "_gene_id"])

    # Intersect common MGI symbols with GSE227494
    common_syms = m_ens_collapsed.index.intersection(m227.index)
    m_c2c12 = pd.concat([m_ens_collapsed.loc[common_syms], m227.loc[common_syms]], axis=1)[df["gsm"].tolist()]
    m_c2c12.index.name = "mouse_symbol"
    m_c2c12.to_csv(PROCESSED_DIR / "C2C12_expected_counts.tsv.gz", sep="\t", compression="gzip")
    print(f"[C2C12] Ledger: {len(df)} union ({df['in_table_s2'].sum()} S2, {df['in_s2_plus_c_veh'].sum()} +C_veh); "
          f"Common MGI symbols: {len(common_syms)}/{len(m227)} ({len(common_syms)/len(m227)*100:.1f}%); Counts: {m_c2c12.shape}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-download", action="store_true", help="Use cached downloads; verify MD5s and rebuild processed matrices.")
    args = parser.parse_args()

    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    fig_status = fetch_figshare(args.skip_download)
    fetch_pmc_tables(args.skip_download)
    fetch_geo(args.skip_download)

    build_orthology_and_annotations()
    s1, s2, s3, s4, s5 = load_pmc_tables()
    build_pc12(s3, s4)
    build_hepg2(s1, s4)
    build_c2c12(s2, s4)

    manifest = {
        "figshare_30962618_v4": fig_status,
        "pc12_samples": 162,
        "hepg2_samples": 168,
        "c2c12_s2_samples": 183,
        "c2c12_s2_plus_c_veh": 186,
        "c2c12_geo_union": 192,
        "total_published_unique": 513,
    }
    with open(PROCESSED_DIR / "fetch_manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    print("[01_fetch_phase1a_data] Completed successfully.")


if __name__ == "__main__":
    main()
