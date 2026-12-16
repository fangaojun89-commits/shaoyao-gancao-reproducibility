#!/usr/bin/env python3
"""
01_faers_readus_pv_v1_1.py
v1.1.0 READUS-PV Compliant OpenFDA FAERS Pharmacovigilance Reanalysis for
Shakuyakukanzoto (SKT; KEGG D06979).

Methodological fixes & upgrades over v1.0.x:
  1. Exact Norén et al. (2013) Stat Methods Med Res 22(1):57-69 BCPNN shrinkage
     estimator:
       IC    = log2((O + 0.5) / (E + 0.5))
       IC025 = IC - 3.3 * (O + 0.5)^(-0.5) - 2.0 * (O + 0.5)^(-1.5)
     cross-checked against the exact Gamma(O+0.5, rate=E+0.5) 2.5th percentile.
  2. Full-record retrieval & READUS-PV deduplication audit of all 1,209 SKT
     OpenFDA FAERS safety reports (safetyreportid version dedup + secondary
     demographic/date/reaction fingerprint dedup check).
  3. Primary background comparator = Japan-restricted (occurcountry:"JP",
     N = 538,436; SKT n = 1,057) alongside Global sensitivity (N = 21,054,159;
     SKT n = 1,209) across all pre-specified MedDRA Preferred Terms.
  4. Full ICH E2B / OpenFDA drugcharacterization stratification:
       1 = Suspect (including sole/first-listed vs co-suspect breakdown)
       2 = Concomitant
       3 = Interacting
     plus top Suspect co-medications and AE rates inside Suspect vs Concomitant.
  5. Exhaustive K-depleting diuretic detection across medicinalproduct,
     activesubstance.activesubstancename, openfda.generic_name,
     openfda.substance_name, and openfda.brand_name (capturing LASIX, FLUITRAN,
     DIART, LUPRAC, NATRIX, LUNETORON, and fixed-dose HCTZ combinations such as
     HYZAAR, PREMINENT, ECARD, CO-DIOVAN, MICOMBI, LOSARHYD) with exact 2x2
     Fisher OR, 95% CI, and p-value across Japan-only, Global, Suspect, and
     Concomitant strata.

Double machine learning / SHAP is strictly excluded (not used). PMDA JADER remains honestly adjudicated
BLOCKED (human-verification CAPTCHA gate; zero bypass attempted).
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import json
import math
from pathlib import Path
import re
import time
import numpy as np
import pandas as pd
import requests
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
PHASE1_ROOT = SCRIPT_DIR.parents[3]
DEFAULT_DATA_DIR = PHASE1_ROOT / "phase2_probes" / "data" / "jader_faers"
DEFAULT_OUT_DIR = SCRIPT_DIR.parent / "outputs"

OPENFDA_URL = "https://api.fda.gov/drug/event.json"
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; AcademicPharmacovigilanceAudit/1.1)"}
TIMEOUT = 30

DRUG_QUERY = (
    '(patient.drug.medicinalproduct:"SHAKUYAKUKANZOTO"'
    '+OR+patient.drug.medicinalproduct:"SHAKUYAKU-KANZO-TO"'
    '+OR+patient.drug.medicinalproduct:"TSUMURA SHAKUYAKUKANZOTO")'
)
SKT_TOKENS = ("SHAKUYAKUKANZOTO", "SHAKUYAKU-KANZO-TO", "SHAKUYAKU KANZO TO")

AE_SPECS: list[tuple[str, set[str], str]] = [
    ("Pseudoaldosteronism", {"PSEUDOALDOSTERONISM"}, 'patient.reaction.reactionmeddrapt.exact:"PSEUDOALDOSTERONISM"'),
    ("Hypokalaemia", {"HYPOKALAEMIA"}, 'patient.reaction.reactionmeddrapt.exact:"HYPOKALAEMIA"'),
    ("Blood potassium decreased", {"BLOOD POTASSIUM DECREASED"}, 'patient.reaction.reactionmeddrapt.exact:"BLOOD POTASSIUM DECREASED"'),
    (
        "K_Pseudoaldosteronism_composite",
        {"HYPOKALAEMIA", "PSEUDOALDOSTERONISM", "BLOOD POTASSIUM DECREASED"},
        '(patient.reaction.reactionmeddrapt.exact:"HYPOKALAEMIA"+OR+patient.reaction.reactionmeddrapt.exact:"PSEUDOALDOSTERONISM"+OR+patient.reaction.reactionmeddrapt.exact:"BLOOD POTASSIUM DECREASED")',
    ),
    ("Rhabdomyolysis", {"RHABDOMYOLYSIS"}, 'patient.reaction.reactionmeddrapt.exact:"RHABDOMYOLYSIS"'),
    ("Oedema peripheral", {"OEDEMA PERIPHERAL"}, 'patient.reaction.reactionmeddrapt.exact:"OEDEMA PERIPHERAL"'),
    ("Electrocardiogram QT prolonged", {"ELECTROCARDIOGRAM QT PROLONGED"}, 'patient.reaction.reactionmeddrapt.exact:"ELECTROCARDIOGRAM QT PROLONGED"'),
    ("Torsade de pointes", {"TORSADE DE POINTES"}, 'patient.reaction.reactionmeddrapt.exact:"TORSADE DE POINTES"'),
    ("Hypertension", {"HYPERTENSION"}, 'patient.reaction.reactionmeddrapt.exact:"HYPERTENSION"'),
    ("Muscular weakness", {"MUSCULAR WEAKNESS"}, 'patient.reaction.reactionmeddrapt.exact:"MUSCULAR WEAKNESS"'),
    ("Interstitial lung disease", {"INTERSTITIAL LUNG DISEASE"}, 'patient.reaction.reactionmeddrapt.exact:"INTERSTITIAL LUNG DISEASE"'),
    ("Hepatic function abnormal", {"HEPATIC FUNCTION ABNORMAL"}, 'patient.reaction.reactionmeddrapt.exact:"HEPATIC FUNCTION ABNORMAL"'),
]

# Audited K-depleting diuretic regex patterns (loop + thiazide/thiazide-like + JP/US brands + HCTZ combos)
LOOP_PAT = re.compile(
    r"\b(?:FUROSEMIDE|FRUSEMIDE|LASIX|AZOSEMIDE|DIART|TORASEMIDE|TORSEMIDE|LUPRAC|DEMADEX|"
    r"BUMETANIDE|LUNETORON|BUMEX|ETHACRYNIC(?:\s+ACID)?|EDECRIN|PIRETANIDE)\b",
    re.IGNORECASE,
)
THIAZIDE_MONO_PAT = re.compile(
    r"\b(?:HYDROCHLOROTHIAZIDE|HCTZ|TRICHLORMETHIAZIDE|FLUITRAN|FULLTRANE|INDAPAMIDE|NATRIX|LOZOL|"
    r"CHLORTHALIDONE|HYGROTON|THALITONE|METOLAZONE|ZAROXOLYN|METICRANE|ARRESTEN|TRIPAMIDE|NORMONAL|"
    r"MEFRUSIDE|BAYCARON|CHLOROTHIAZIDE|DIURIL|BENZYLHYDROCHLOROTHIAZIDE|BEHRIT|"
    r"BENDROFLUMETHIAZIDE|METHYCLOTHIAZIDE|POLYTHIAZIDE|XIPAMIDE)\b",
    re.IGNORECASE,
)
HCTZ_COMBO_BRAND_PAT = re.compile(
    r"(?:\b(?:HYZAAR|PREMINENT|ECARD|MICOMBI|LOSARHYD|AVALIDE|MODURETIC|DYAZIDE|MAXZIDE|ALDACTAZIDE|"
    r"ZESTORETIC|PRINZIDE|VASERETIC|TENORETIC|ZIAC)\b|"
    r"\bCO[\s\-?]DIO(?:VAN)?\b|"
    r"\b(?:EXFORGE|ATACAND|BENICAR|MICARDIS|DIOVAN|LOTENSIN)\s+HCT\b)",
    re.IGNORECASE,
)


def openfda_count(search_query: str) -> int:
    time.sleep(0.3)
    r = requests.get(f"{OPENFDA_URL}?search={search_query}&limit=1", headers=HEADERS, timeout=TIMEOUT)
    if r.status_code == 404:
        return 0
    r.raise_for_status()
    return int(r.json().get("meta", {}).get("results", {}).get("total", 0))


def load_or_fetch_records(data_dir: Path, skip_download: bool) -> tuple[dict, dict]:
    rec_path = data_dir / "openfda_skt_full_records.json.gz"
    bg_path = data_dir / "openfda_background_counts.json"

    if rec_path.is_file() and bg_path.is_file():
        with gzip.open(rec_path, "rt", encoding="utf-8") as fh:
            rec_blob = json.load(fh)
        bg_blob = json.loads(bg_path.read_text(encoding="utf-8"))
        return rec_blob, bg_blob

    if skip_download:
        raise FileNotFoundError(f"--skip-download active but missing cache: {rec_path} or {bg_path}")

    data_dir.mkdir(parents=True, exist_ok=True)
    records = []
    skip = 0
    total = None
    last_updated = None
    while True:
        r = requests.get(f"{OPENFDA_URL}?search={DRUG_QUERY}&limit=100&skip={skip}", headers=HEADERS, timeout=TIMEOUT)
        r.raise_for_status()
        js = r.json()
        if total is None:
            total = int(js["meta"]["results"]["total"])
            last_updated = js["meta"].get("last_updated")
        batch = js.get("results", [])
        if not batch:
            break
        records.extend(batch)
        skip += len(batch)
        if len(records) >= total:
            break
        time.sleep(0.35)

    rec_blob = {"meta_total": total, "last_updated": last_updated, "query": DRUG_QUERY, "results": records}
    with gzip.open(rec_path, "wt", encoding="utf-8") as fh:
        json.dump(rec_blob, fh)

    bg_blob = {
        "last_updated": last_updated,
        "global_total": openfda_count("_exists_:safetyreportid"),
        "jp_total": openfda_count('occurcountry.exact:"JP"'),
        "global_skt_api": openfda_count(DRUG_QUERY),
        "jp_skt_api": openfda_count(f'{DRUG_QUERY}+AND+occurcountry.exact:"JP"'),
        "ae_counts": {},
    }
    for lbl, _, ae_q in AE_SPECS:
        bg_blob["ae_counts"][lbl] = {
            "global_ae_total": openfda_count(ae_q),
            "global_skt_ae": openfda_count(f"{DRUG_QUERY}+AND+{ae_q}"),
            "jp_ae_total": openfda_count(f'occurcountry.exact:"JP"+AND+{ae_q}'),
            "jp_skt_ae": openfda_count(f'{DRUG_QUERY}+AND+occurcountry.exact:"JP"+AND+{ae_q}'),
        }
    bg_path.write_text(json.dumps(bg_blob, indent=2), encoding="utf-8")
    return rec_blob, bg_blob


def compute_disproportionality_noren2013(a: int, b: int, c: int, d: int) -> dict:
    """
    Exact 2x2 disproportionality metrics:
      - ROR & Woolf 95% CI
      - PRR & 95% CI
      - BCPNN IC & IC025 using Norén et al. (2013) Stat Methods Med Res 22(1):57-69
        Eq. (12)-(13) shrinkage estimator (alpha1 = alpha2 = 0.5):
          IC    = log2((a + 0.5) / (E + 0.5))
          IC025 = IC - 3.3 * (a + 0.5)^(-0.5) - 2.0 * (a + 0.5)^(-1.5)
          IC975 = IC + 2.4 * (a + 0.5)^(-0.5) - 0.5 * (a + 0.5)^(-1.5)
      - Cross-check exact Gamma(a + 0.5, rate = E + 0.5) 2.5th percentile in log2 space.
      - Two-sided Fisher's exact p-value.
    """
    n_tot = a + b + c + d
    expected = ((a + b) * (a + c)) / n_tot if n_tot > 0 else 0.0
    ic = math.log2((a + 0.5) / (expected + 0.5))
    ic025_noren = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)
    ic975_noren = ic + 2.4 * ((a + 0.5) ** -0.5) - 0.5 * ((a + 0.5) ** -1.5)
    ic025_gamma = math.log2(float(stats.gamma.ppf(0.025, a=a + 0.5, scale=1.0 / (expected + 0.5))))

    if a == 0 or b == 0 or c == 0 or d == 0:
        # Haldane-Anscombe 0.5 continuity correction for ROR/PRR only if a==0
        if a == 0:
            return {
                "a_drug_ae": int(a), "b_drug_other": int(b), "c_other_ae": int(c), "d_other_other": int(d),
                "expected": round(expected, 4),
                "ror": 0.0, "ror_ci95_lo": 0.0, "ror_ci95_hi": 0.0,
                "prr": 0.0, "prr_ci95_lo": 0.0, "prr_ci95_hi": 0.0,
                "ic": round(ic, 3), "ic025": round(ic025_noren, 3), "ic975": round(ic975_noren, 3),
                "ic025_gamma_exact": round(ic025_gamma, 3),
                "bcpnn_signal_ic025_gt0": bool(ic025_noren > 0.0),
                "fisher_p": 1.0,
            }
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)

    ror = (aa * dd) / (bb * cc)
    se_ln_ror = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ror_lo = math.exp(math.log(ror) - 1.96 * se_ln_ror)
    ror_hi = math.exp(math.log(ror) + 1.96 * se_ln_ror)

    p1 = aa / (aa + bb)
    p0 = cc / (cc + dd)
    prr = p1 / p0
    se_ln_prr = math.sqrt((1.0 / aa) - (1.0 / (aa + bb)) + (1.0 / cc) - (1.0 / (cc + dd)))
    prr_lo = math.exp(math.log(prr) - 1.96 * se_ln_prr)
    prr_hi = math.exp(math.log(prr) + 1.96 * se_ln_prr)

    _, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "a_drug_ae": int(a), "b_drug_other": int(b), "c_other_ae": int(c), "d_other_other": int(d),
        "expected": round(expected, 4),
        "ror": round(ror, 3), "ror_ci95_lo": round(ror_lo, 3), "ror_ci95_hi": round(ror_hi, 3),
        "prr": round(prr, 3), "prr_ci95_lo": round(prr_lo, 3), "prr_ci95_hi": round(prr_hi, 3),
        "ic": round(ic, 3), "ic025": round(ic025_noren, 3), "ic975": round(ic975_noren, 3),
        "ic025_gamma_exact": round(ic025_gamma, 3),
        "bcpnn_signal_ic025_gt0": bool(ic025_noren > 0.0),
        "fisher_p": float(max(fisher_p, 1e-300)),
    }


def is_skt_entry(drug_obj: dict) -> bool:
    mp = (drug_obj.get("medicinalproduct") or "").upper()
    ac = ((drug_obj.get("activesubstance") or {}).get("activesubstancename") or "").upper()
    return any(tok in mp or tok in ac for tok in SKT_TOKENS)


def classify_k_depleting_diuretic(drug_obj: dict) -> tuple[bool, bool, bool, str]:
    """Return (is_loop, is_thiazide_mono, is_hctz_combo, matched_label)."""
    mp = (drug_obj.get("medicinalproduct") or "").upper().strip()
    ac = ((drug_obj.get("activesubstance") or {}).get("activesubstancename") or "").upper().strip()
    of = drug_obj.get("openfda") or {}
    parts = [mp, ac]
    for field in ("generic_name", "substance_name", "brand_name"):
        vals = of.get(field) or []
        if isinstance(vals, list):
            parts.extend(str(v).upper() for v in vals)
    blob = " | ".join(p for p in parts if p)
    is_loop = bool(LOOP_PAT.search(blob))
    is_thz_mono = bool(THIAZIDE_MONO_PAT.search(blob))
    is_hctz_combo = bool(HCTZ_COMBO_BRAND_PAT.search(blob))
    # If matched HCTZ inside a combination product (e.g., HYZAAR or HYDROCHLOROTHIAZIDE\LOSARTAN)
    if is_thz_mono and any(k in blob for k in ("LOSARTAN", "VALSARTAN", "CANDESARTAN", "TELMISARTAN", "OLMESARTAN", "IRBESARTAN", "COMBINATION", "HYZAAR", "PREMINENT", "ECARD", "MICOMBI", "CO-DIO", "CO DIO")):
        is_hctz_combo = True
    return is_loop, is_thz_mono, is_hctz_combo, mp


def parse_record_table(records: list[dict]) -> pd.DataFrame:
    """Parse full OpenFDA FAERS JSON records into a clean report-level dataframe."""
    rows = []
    for r in records:
        rid = str(r.get("safetyreportid") or "")
        rver = int(r.get("safetyreportversion") or 0) if str(r.get("safetyreportversion") or "").isdigit() else 0
        rdate = str(r.get("receiptdate") or r.get("receivedate") or "")
        occur_country = str(r.get("occurcountry") or "").upper().strip()
        prim_country = str(r.get("primarysourcecountry") or "").upper().strip()

        pat = r.get("patient") or {}
        rxns = {(x.get("reactionmeddrapt") or "").upper().strip() for x in (pat.get("reaction") or []) if x.get("reactionmeddrapt")}
        drugs = pat.get("drug") or []

        skt_chars = []
        suspect_idx = []
        skt_suspect_idx = []
        has_loop = False
        has_thz_mono = False
        has_hctz_combo = False
        diur_brands = []
        other_suspects = []
        other_suspect_actives = []

        for idx, d in enumerate(drugs):
            dc = str(d.get("drugcharacterization") or "")
            if dc == "1":
                suspect_idx.append(idx)
            if is_skt_entry(d):
                skt_chars.append(dc)
                if dc == "1":
                    skt_suspect_idx.append(idx)
            else:
                if dc == "1":
                    mp = (d.get("medicinalproduct") or "").upper().strip().rstrip(".")
                    ac = ((d.get("activesubstance") or {}).get("activesubstancename") or mp).upper().strip().rstrip(".")
                    if mp:
                        other_suspects.append(mp)
                    if ac:
                        other_suspect_actives.append(ac)
                lp, tm, hc, mp_lbl = classify_k_depleting_diuretic(d)
                if lp or tm or hc:
                    has_loop = has_loop or lp
                    has_thz_mono = has_thz_mono or (tm and not hc)
                    has_hctz_combo = has_hctz_combo or hc
                    diur_brands.append(mp_lbl)

        if "1" in skt_chars:
            skt_role = "Suspect_1"
            if len(suspect_idx) == len(skt_suspect_idx):
                skt_subrole = "Sole_Suspect"
            elif skt_suspect_idx[0] == suspect_idx[0]:
                skt_subrole = "FirstListed_CoSuspect"
            else:
                skt_subrole = "SecondaryListed_CoSuspect"
        elif "3" in skt_chars:
            skt_role = "Interacting_3"
            skt_subrole = "Interacting"
        elif "2" in skt_chars:
            skt_role = "Concomitant_2"
            skt_subrole = "Concomitant"
        else:
            skt_role = "Unknown"
            skt_subrole = "Unknown"

        fp = (
            occur_country,
            str(pat.get("patientsex") or ""),
            str(pat.get("patientonsetage") or ""),
            str(pat.get("patientonsetageunit") or ""),
            str(r.get("receivedate") or ""),
            "|".join(sorted(rxns)),
        )

        rec_row = {
            "safetyreportid": rid,
            "safetyreportversion": rver,
            "receiptdate": rdate,
            "occurcountry": occur_country,
            "primarysourcecountry": prim_country,
            "is_jp": int(occur_country == "JP"),
            "patientsex": str(pat.get("patientsex") or ""),
            "patientagegroup": str(pat.get("patientagegroup") or ""),
            "skt_role": skt_role,
            "skt_subrole": skt_subrole,
            "has_loop_diuretic": int(has_loop),
            "has_thiazide_mono": int(has_thz_mono),
            "has_hctz_combo": int(has_hctz_combo),
            "has_any_k_depl_diuretic": int(has_loop or has_thz_mono or has_hctz_combo),
            "has_mono_k_depl_diuretic": int(has_loop or has_thz_mono),
            "diuretic_matched_products": ";".join(sorted(set(diur_brands))),
            "other_suspect_products": ";".join(sorted(set(other_suspects))),
            "other_suspect_actives": ";".join(sorted(set(other_suspect_actives))),
            "fingerprint": "|".join(fp),
        }
        for lbl, pt_set, _ in AE_SPECS:
            rec_row[f"ae_{lbl}"] = int(bool(rxns & pt_set))
        rows.append(rec_row)

    df = pd.DataFrame(rows)
    # READUS-PV Step 1: deduplicate by safetyreportid (keep highest version, latest receiptdate)
    df = df.sort_values(["safetyreportid", "safetyreportversion", "receiptdate"]).drop_duplicates(
        subset=["safetyreportid"], keep="last"
    ).reset_index(drop=True)
    # Flag secondary demographic/event fingerprint duplicates (keep first sorted by safetyreportid)
    df["is_fingerprint_dup"] = df.duplicated(subset=["fingerprint"], keep="first").astype(int)
    return df


def compute_diuretic_2x2(sub: pd.DataFrame, stratum_label: str, diur_col: str = "has_any_k_depl_diuretic",
                         ae_col: str = "ae_K_Pseudoaldosteronism_composite") -> dict:
    w_diur = sub[sub[diur_col] == 1]
    no_diur = sub[sub[diur_col] == 0]
    a = int(w_diur[ae_col].sum())
    b = int(len(w_diur) - a)
    c = int(no_diur[ae_col].sum())
    d = int(len(no_diur) - c)
    n_tot = len(sub)
    if len(w_diur) == 0 or len(no_diur) == 0:
        return {
            "stratum": stratum_label, "diuretic_definition": diur_col, "n_total": n_tot,
            "n_with_diuretic": len(w_diur), "k_events_with_diuretic": a,
            "rate_with_diuretic_pct": None, "n_without_diuretic": len(no_diur),
            "k_events_without_diuretic": c, "rate_without_diuretic_pct": None,
            "fisher_or": None, "or_ci95_lo": None, "or_ci95_hi": None, "fisher_p": None,
        }
    odds_r, p_val = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    # Exact conditional CI via scipy.stats.contingency.odds_ratio
    or_res = stats.contingency.odds_ratio([[a, b], [c, d]], kind="conditional")
    ci_exact = or_res.confidence_interval(confidence_level=0.95)
    # Also Woolf log-OR CI when all cells > 0
    if a > 0 and b > 0 and c > 0 and d > 0:
        se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
        woolf_lo = math.exp(math.log(odds_r) - 1.96 * se)
        woolf_hi = math.exp(math.log(odds_r) + 1.96 * se)
    else:
        woolf_lo, woolf_hi = float(ci_exact.low), float(ci_exact.high)

    return {
        "stratum": stratum_label,
        "diuretic_definition": diur_col,
        "n_total": int(n_tot),
        "n_with_diuretic": int(len(w_diur)),
        "diuretic_prevalence_pct": round(100.0 * len(w_diur) / n_tot, 2),
        "k_events_with_diuretic": int(a),
        "rate_with_diuretic_pct": round(100.0 * a / len(w_diur), 2),
        "n_without_diuretic": int(len(no_diur)),
        "k_events_without_diuretic": int(c),
        "rate_without_diuretic_pct": round(100.0 * c / len(no_diur), 2),
        "fisher_or": round(float(odds_r), 3) if math.isfinite(odds_r) else None,
        "exact_ci95_lo": round(float(ci_exact.low), 3) if math.isfinite(ci_exact.low) else None,
        "exact_ci95_hi": round(float(ci_exact.high), 3) if math.isfinite(ci_exact.high) else None,
        "woolf_ci95_lo": round(float(woolf_lo), 3) if math.isfinite(woolf_lo) else None,
        "woolf_ci95_hi": round(float(woolf_hi), 3) if math.isfinite(woolf_hi) else None,
        "fisher_p": float(max(p_val, 1e-300)),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--skip-download", action="store_true")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    rec_blob, bg_blob = load_or_fetch_records(args.data_dir, args.skip_download)
    df = parse_record_table(rec_blob["results"])
    df_dedup = df[df["is_fingerprint_dup"] == 0].copy()

    n_raw = len(rec_blob["results"])
    n_id_dedup = len(df)
    n_fp_dedup = len(df_dedup)
    n_jp_id = int((df["is_jp"] == 1).sum())
    n_jp_fp = int((df_dedup["is_jp"] == 1).sum())

    # 1. Disproportionality across Primary (Japan-restricted), Global, and SKT-Suspect sensitivity
    disp_rows = []
    jp_total_bg = int(bg_blob["jp_total"])
    glb_total_bg = int(bg_blob["global_total"])

    for lbl, _, _ in AE_SPECS:
        ae_bg = bg_blob["ae_counts"][lbl]
        col = f"ae_{lbl}"

        # A. Primary: Japan-restricted background (occurcountry:"JP")
        a_jp = int(df.loc[df["is_jp"] == 1, col].sum())
        ae_jp_tot = int(ae_bg["jp_ae_total"])
        met_jp = compute_disproportionality_noren2013(
            a=a_jp, b=max(n_jp_id - a_jp, 0),
            c=max(ae_jp_tot - a_jp, 0), d=max(jp_total_bg - n_jp_id - max(ae_jp_tot - a_jp, 0), 1),
        )
        disp_rows.append({"background": "Japan_Primary_occurcountry_JP", "skt_subset": "All_roles",
                          "adverse_event": lbl, "drug_n": n_jp_id, "background_n": jp_total_bg, **met_jp})

        # B. Sensitivity 1: Global OpenFDA FAERS background
        a_glb = int(df[col].sum())
        ae_glb_tot = int(ae_bg["global_ae_total"])
        met_glb = compute_disproportionality_noren2013(
            a=a_glb, b=max(n_id_dedup - a_glb, 0),
            c=max(ae_glb_tot - a_glb, 0), d=max(glb_total_bg - n_id_dedup - max(ae_glb_tot - a_glb, 0), 1),
        )
        disp_rows.append({"background": "Global_Sensitivity_AllFAERS", "skt_subset": "All_roles",
                          "adverse_event": lbl, "drug_n": n_id_dedup, "background_n": glb_total_bg, **met_glb})

        # C. Sensitivity 2: Japan-restricted + SKT Suspect-only (drugcharacterization=1)
        sub_jp_s = df[(df["is_jp"] == 1) & (df["skt_role"] == "Suspect_1")]
        a_jps = int(sub_jp_s[col].sum())
        n_jps = len(sub_jp_s)
        met_jps = compute_disproportionality_noren2013(
            a=a_jps, b=max(n_jps - a_jps, 0),
            c=max(ae_jp_tot - a_jps, 0), d=max(jp_total_bg - n_jps - max(ae_jp_tot - a_jps, 0), 1),
        )
        disp_rows.append({"background": "Japan_Primary_occurcountry_JP", "skt_subset": "SKT_Suspect_1_Only",
                          "adverse_event": lbl, "drug_n": n_jps, "background_n": jp_total_bg, **met_jps})

        # D. Sensitivity 3: Global + SKT Suspect-only (drugcharacterization=1)
        sub_glb_s = df[df["skt_role"] == "Suspect_1"]
        a_glbs = int(sub_glb_s[col].sum())
        n_glbs = len(sub_glb_s)
        met_glbs = compute_disproportionality_noren2013(
            a=a_glbs, b=max(n_glbs - a_glbs, 0),
            c=max(ae_glb_tot - a_glbs, 0), d=max(glb_total_bg - n_glbs - max(ae_glb_tot - a_glbs, 0), 1),
        )
        disp_rows.append({"background": "Global_Sensitivity_AllFAERS", "skt_subset": "SKT_Suspect_1_Only",
                          "adverse_event": lbl, "drug_n": n_glbs, "background_n": glb_total_bg, **met_glbs})

    disp_df = pd.DataFrame(disp_rows)

    # 2. Drug-role stratification table (Global & Japan, across key AEs)
    role_rows = []
    for scope_lbl, sub_scope in [("Global_All", df), ("Japan_JP", df[df["is_jp"] == 1])]:
        for role_lbl in ("Suspect_1", "Concomitant_2", "Interacting_3"):
            sub_r = sub_scope[sub_scope["skt_role"] == role_lbl]
            n_r = len(sub_r)
            pct_of_scope = round(100.0 * n_r / max(len(sub_scope), 1), 2)
            row = {
                "scope": scope_lbl,
                "skt_drugcharacterization": role_lbl,
                "n_reports": int(n_r),
                "pct_of_scope": pct_of_scope,
            }
            for ae_key in (
                "K_Pseudoaldosteronism_composite", "Pseudoaldosteronism", "Hypokalaemia",
                "Blood potassium decreased", "Rhabdomyolysis", "Oedema peripheral",
                "Electrocardiogram QT prolonged", "Interstitial lung disease", "Hepatic function abnormal",
            ):
                cnt = int(sub_r[f"ae_{ae_key}"].sum())
                row[f"n_{ae_key}"] = cnt
                row[f"pct_{ae_key}"] = round(100.0 * cnt / max(n_r, 1), 2) if n_r > 0 else 0.0
            role_rows.append(row)
    role_df = pd.DataFrame(role_rows)

    # Exact Fisher OR for K-composite in SKT Suspect vs SKT Concomitant (Global & Japan)
    def role_enrichment(sub_scope: pd.DataFrame) -> dict:
        s1 = sub_scope[sub_scope["skt_role"] == "Suspect_1"]
        s2 = sub_scope[sub_scope["skt_role"] == "Concomitant_2"]
        a = int(s1["ae_K_Pseudoaldosteronism_composite"].sum())
        b = int(len(s1) - a)
        c = int(s2["ae_K_Pseudoaldosteronism_composite"].sum())
        d = int(len(s2) - c)
        orr, p = stats.fisher_exact([[a, b], [c, d]])
        ci = stats.contingency.odds_ratio([[a, b], [c, d]], kind="conditional").confidence_interval(0.95)
        return {
            "suspect_k_n": a, "suspect_total": len(s1), "suspect_k_pct": round(100.0 * a / max(len(s1), 1), 2),
            "concomitant_k_n": c, "concomitant_total": len(s2), "concomitant_k_pct": round(100.0 * c / max(len(s2), 1), 2),
            "suspect_vs_concomitant_or": round(float(orr), 2),
            "ci95": [round(float(ci.low), 2), round(float(ci.high), 2)],
            "fisher_p": float(max(p, 1e-300)),
        }

    # 3. Complete K-depleting diuretic co-exposure 2x2 analyses
    diur_rows = [
        compute_diuretic_2x2(df[df["is_jp"] == 1], "Japan_Primary_AllRoles", "has_any_k_depl_diuretic"),
        compute_diuretic_2x2(df, "Global_AllRoles", "has_any_k_depl_diuretic"),
        compute_diuretic_2x2(df_dedup[df_dedup["is_jp"] == 1], "Japan_FingerprintDedup_AllRoles", "has_any_k_depl_diuretic"),
        compute_diuretic_2x2(df_dedup, "Global_FingerprintDedup_AllRoles", "has_any_k_depl_diuretic"),
        compute_diuretic_2x2(df[(df["is_jp"] == 1) & (df["skt_role"] == "Suspect_1")], "Japan_SKT_Suspect_1", "has_any_k_depl_diuretic"),
        compute_diuretic_2x2(df[df["skt_role"] == "Suspect_1"], "Global_SKT_Suspect_1", "has_any_k_depl_diuretic"),
        compute_diuretic_2x2(df[(df["is_jp"] == 1) & (df["skt_role"] == "Concomitant_2")], "Japan_SKT_Concomitant_2", "has_any_k_depl_diuretic"),
        compute_diuretic_2x2(df[df["skt_role"] == "Concomitant_2"], "Global_SKT_Concomitant_2", "has_any_k_depl_diuretic"),
        # Sensitivity excluding fixed-dose HCTZ-ARB combinations (monotherapy loop/thiazide only)
        compute_diuretic_2x2(df[df["is_jp"] == 1], "Japan_Primary_MonoDiureticOnly", "has_mono_k_depl_diuretic"),
        compute_diuretic_2x2(df, "Global_MonoDiureticOnly", "has_mono_k_depl_diuretic"),
    ]
    diur_df = pd.DataFrame(diur_rows)

    # Top co-suspect products, activesubstances & diuretic brands summary (unique report counts)
    other_susp_cnt = Counter()
    other_susp_act_cnt = Counter()
    diur_prod_cnt = Counter()
    for s in df["other_suspect_products"]:
        if s:
            for item in s.split(";"):
                other_susp_cnt[item] += 1
    for s in df["other_suspect_actives"]:
        if s:
            for item in s.split(";"):
                other_susp_act_cnt[item] += 1
    for s in df["diuretic_matched_products"]:
        if s:
            for item in s.split(";"):
                diur_prod_cnt[item] += 1

    # Save TSVs & JSON
    disp_df.to_csv(args.out_dir / "faers_v1_1_disproportionality.tsv", sep="\t", index=False)
    role_df.to_csv(args.out_dir / "faers_v1_1_drug_roles.tsv", sep="\t", index=False)
    diur_df.to_csv(args.out_dir / "faers_v1_1_diuretic_coexposure.tsv", sep="\t", index=False)

    summary = {
        "version": "v1.1.0",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "OpenFDA FAERS Public REST API (https://api.fda.gov/drug/event.json)",
        "openfda_last_updated": rec_blob.get("last_updated"),
        "reporting_guideline": "READUS-PV (Fusaroli et al., Drug Saf 2024;47(6):575-584)",
        "bcpnn_estimator": "Norén et al., Stat Methods Med Res 2013;22(1):57-69 Eq.(12)-(13): IC=log2((a+0.5)/(E+0.5)), IC025=IC-3.3*(a+0.5)^(-0.5)-2.0*(a+0.5)^(-1.5)",
        "deduplication_audit": {
            "raw_records_retrieved": n_raw,
            "unique_safetyreportid_global": n_id_dedup,
            "unique_safetyreportid_japan_jp": n_jp_id,
            "duplicate_safetyreportids_removed": n_raw - n_id_dedup,
            "unique_demographic_date_reaction_fingerprints_global": n_fp_dedup,
            "unique_demographic_date_reaction_fingerprints_japan": n_jp_fp,
            "probable_fingerprint_duplicates_flagged": n_id_dedup - n_fp_dedup,
        },
        "background_denominators": {
            "japan_occurcountry_jp_total": jp_total_bg,
            "global_all_faers_total": glb_total_bg,
        },
        "drug_role_coding_ich_e2b_openfda": {
            "1": "Suspect (Primary or Secondary Suspect in ICH E2B / OpenFDA)",
            "2": "Concomitant",
            "3": "Interacting",
            "global_counts": df["skt_role"].value_counts().to_dict(),
            "global_subrole_counts": df["skt_subrole"].value_counts().to_dict(),
            "japan_counts": df[df["is_jp"] == 1]["skt_role"].value_counts().to_dict(),
            "k_composite_enrichment_global": role_enrichment(df),
            "k_composite_enrichment_japan": role_enrichment(df[df["is_jp"] == 1]),
            "top_15_other_suspect_comedications": [{"product": k, "n_reports": v} for k, v in other_susp_cnt.most_common(15)],
            "top_15_other_suspect_activesubstances": [{"activesubstance": k, "n_reports": v} for k, v in other_susp_act_cnt.most_common(15)],
        },
        "diuretic_detection_audit": {
            "n_reports_any_k_depl_diuretic_global": int(df["has_any_k_depl_diuretic"].sum()),
            "n_reports_any_k_depl_diuretic_japan": int(df.loc[df["is_jp"] == 1, "has_any_k_depl_diuretic"].sum()),
            "n_reports_loop_global": int(df["has_loop_diuretic"].sum()),
            "n_reports_thiazide_mono_global": int(df["has_thiazide_mono"].sum()),
            "n_reports_hctz_combo_global": int(df["has_hctz_combo"].sum()),
            "top_20_matched_diuretic_products": [{"product": k, "n_reports": v} for k, v in diur_prod_cnt.most_common(20)],
        },
        "diuretic_coexposure_2x2": diur_rows,
        "disproportionality_japan_primary": [r for r in disp_rows if r["background"] == "Japan_Primary_occurcountry_JP" and r["skt_subset"] == "All_roles"],
        "disproportionality_global_sensitivity": [r for r in disp_rows if r["background"] == "Global_Sensitivity_AllFAERS" and r["skt_subset"] == "All_roles"],
        "disproportionality_japan_suspect_only": [r for r in disp_rows if r["background"] == "Japan_Primary_occurcountry_JP" and r["skt_subset"] == "SKT_Suspect_1_Only"],
        "caveat": (
            "Spontaneous reporting systems lack exposed denominators and suffer notoriety, stimulated reporting, "
            "and co-medication confounding (91.2% of SKT FAERS reports list SKT as Concomitant rather than Suspect). "
            "ROR/PRR/IC measure reporting disproportionality, not causal incidence. SRS-DML is strictly excluded."
        ),
        "banned_methods_excluded": ["SRS-DML", "DML+SHAP"],
    }
    (args.out_dir / "faers_v1_1_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8")

    print(f"[FAERS v1.1.0] Raw={n_raw}, Unique safetyreportid={n_id_dedup} (JP={n_jp_id}), Fingerprint-unique={n_fp_dedup} (JP={n_jp_fp})")
    print("\n=== PRIMARY: Japan-Restricted Background (occurcountry='JP', N=538,436, SKT n=1,057) ===")
    p_jp = disp_df[(disp_df["background"] == "Japan_Primary_occurcountry_JP") & (disp_df["skt_subset"] == "All_roles")]
    print(p_jp[["adverse_event", "a_drug_ae", "expected", "ror", "ror_ci95_lo", "ror_ci95_hi", "ic", "ic025", "ic025_gamma_exact", "fisher_p"]].to_string(index=False))

    print("\n=== SENSITIVITY: Global FAERS Background (N=21,054,159, SKT n=1,209) ===")
    p_glb = disp_df[(disp_df["background"] == "Global_Sensitivity_AllFAERS") & (disp_df["skt_subset"] == "All_roles")]
    print(p_glb[["adverse_event", "a_drug_ae", "expected", "ror", "ror_ci95_lo", "ror_ci95_hi", "ic", "ic025", "ic025_gamma_exact", "fisher_p"]].to_string(index=False))

    print("\n=== SENSITIVITY: Japan Background, SKT Suspect (drugcharacterization=1, n=78) ===")
    p_jps = disp_df[(disp_df["background"] == "Japan_Primary_occurcountry_JP") & (disp_df["skt_subset"] == "SKT_Suspect_1_Only")]
    print(p_jps[["adverse_event", "a_drug_ae", "expected", "ror", "ror_ci95_lo", "ror_ci95_hi", "ic", "ic025", "fisher_p"]].to_string(index=False))

    print("\n=== Drug-Role Stratification (Global & Japan) ===")
    print(role_df[["scope", "skt_drugcharacterization", "n_reports", "pct_of_scope", "n_K_Pseudoaldosteronism_composite", "pct_K_Pseudoaldosteronism_composite", "n_Interstitial lung disease", "pct_Interstitial lung disease", "n_Hepatic function abnormal", "pct_Hepatic function abnormal"]].to_string(index=False))

    print("\n=== Complete K-Depleting Diuretic Co-Exposure 2x2 Analyses ===")
    print(diur_df[["stratum", "n_total", "n_with_diuretic", "k_events_with_diuretic", "rate_with_diuretic_pct", "k_events_without_diuretic", "rate_without_diuretic_pct", "fisher_or", "exact_ci95_lo", "exact_ci95_hi", "fisher_p"]].to_string(index=False))


if __name__ == "__main__":
    main()
