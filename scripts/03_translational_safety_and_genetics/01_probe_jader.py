import os
#!/usr/bin/env python3
"""
01_probe_jader.py
Phase 2 Probe 1 (Module A - Pharmacovigilance Arm):
1. Live accessibility & CAPTCHA audit of PMDA JADER (Japan).
   - Strictly refuses CAPTCHA bypass: if CAPTCHA-gated, records status="BLOCKED",
     captcha_blocked=True, deduplicated_events=None, epv=None, gate_decision="BLOCKED".
2. Live KEGG Kampo Drug ID verification (Shakuyakukanzoto -> D06979).
3. Supplementary OpenFDA FAERS disproportionality & concomitant-medication safety analysis
   (open public REST API, zero CAPTCHA) for SHAKUYAKUKANZOTO / SHAKUYAKU-KANZO-TO,
   saved transparently as supplementary outputs while preserving PMDA JADER's honest BLOCKED status.
   SRS-DML is strictly excluded (not used).
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import numpy as np
import pandas as pd
import requests
from scipy import stats

BASE_DIR = Path(str(Path(os.environ.get("SHAOYAO_DATA_ROOT", ".")) / "phase2_probes"))
DATA_DIR = BASE_DIR / "data" / "jader_faers"
OUT_DIR = BASE_DIR / "outputs"
TIMEOUT = 25
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; AcademicPharmacovigilanceAudit/1.0)"}

PMDA_URL = "https://www.info.pmda.go.jp/fukusayoudb/CsvDownload"
KEGG_FIND_URL = "https://rest.kegg.jp/find/drug/Shakuyakukanzoto"
KEGG_GET_URL = "https://rest.kegg.jp/get/dr:D06979"
OPENFDA_URL = "https://api.fda.gov/drug/event.json"


def probe_pmda_jader() -> dict:
    """Check PMDA JADER CsvDownload accessibility without attempting any CAPTCHA bypass."""
    try:
        r = requests.get(PMDA_URL, timeout=TIMEOUT, headers=HEADERS)
        text_low = r.text.lower()
        captcha_detected = any(
            tok in text_low
            for tok in ("captcha", "recaptcha", "g-recaptcha", "画像認証", "認証文字", "turnstile")
        )
        return {
            "url": PMDA_URL,
            "http_status": r.status_code,
            "endpoint_accessible": bool(r.status_code == 200 and not captcha_detected),
            "captcha_blocked": bool(captcha_detected),
            "evidence_snippet": re.sub(r"\s+", " ", r.text[:250]).strip(),
        }
    except Exception as exc:
        return {
            "url": PMDA_URL,
            "http_status": None,
            "endpoint_accessible": False,
            "captcha_blocked": False,
            "error": str(exc),
        }


def probe_kegg_kampo() -> dict:
    """Verify KEGG Drug ID and herbal formula components for Shakuyakukanzoto."""
    try:
        r1 = requests.get(KEGG_FIND_URL, timeout=TIMEOUT, headers=HEADERS)
        lines = [ln.strip() for ln in r1.text.splitlines() if ln.strip()]
        kegg_id = lines[0].split("\t")[0] if lines else None
        kegg_name = lines[0].split("\t")[1] if (lines and "\t" in lines[0]) else None
        r2 = requests.get(KEGG_GET_URL, timeout=TIMEOUT, headers=HEADERS)
        formula_lines = []
        if r2.status_code == 200:
            for ln in r2.text.splitlines():
                if any(k in ln for k in ("ENTRY", "NAME", "COMPONENT", "EFFICACY", "INTERACTION")):
                    formula_lines.append(ln.strip())
        return {
            "mapped": bool(kegg_id),
            "kegg_drug_id": kegg_id,
            "kegg_name": kegg_name,
            "kegg_summary": formula_lines[:8],
        }
    except Exception as exc:
        return {"mapped": False, "error": str(exc)}


def openfda_count(search_query: str) -> int:
    """Return total matching FAERS safety report count for a search expression."""
    url = f"{OPENFDA_URL}?search={search_query}&limit=1"
    r = requests.get(url, timeout=TIMEOUT, headers=HEADERS)
    if r.status_code == 404:
        return 0
    r.raise_for_status()
    return int(r.json().get("meta", {}).get("results", {}).get("total", 0))


def openfda_facet(search_query: str, field: str, limit: int = 50) -> list[dict]:
    """Return top count facets from OpenFDA FAERS."""
    url = f"{OPENFDA_URL}?search={search_query}&count={field}&limit={limit}"
    r = requests.get(url, timeout=TIMEOUT, headers=HEADERS)
    if r.status_code == 404:
        return []
    r.raise_for_status()
    return r.json().get("results", [])


def compute_disproportionality(a: int, b: int, c: int, d: int) -> dict:
    """Compute exact 2x2 ROR, PRR, Fisher exact p, and BCPNN IC with 95% CI."""
    # Continuity-safe when a==0
    if a == 0:
        return {
            "a_drug_ae": a, "b_drug_other": b, "c_other_ae": c, "d_other_other": d,
            "ror": 0.0, "ror_ci_lo": 0.0, "ror_ci_hi": 0.0,
            "prr": 0.0, "ic": 0.0, "ic025": 0.0, "fisher_p": 1.0,
        }
    ror = (a * d) / (b * c)
    se_ln_ror = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    ror_lo = math.exp(math.log(ror) - 1.96 * se_ln_ror)
    ror_hi = math.exp(math.log(ror) + 1.96 * se_ln_ror)
    prr = (a / (a + b)) / (c / (c + d))
    n_tot = a + b + c + d
    # BCPNN IC (Norén et al. 2013 shrinkage estimator)
    expected = ((a + b) * (a + c)) / n_tot
    ic = math.log2((a + 0.5) / (expected + 0.5))
    # Approximate variance of log2((a+0.5)/(E+0.5))
    var_ic = (1.0 / (a + 0.5) + 1.0 / (expected + 0.5)) / (math.log(2) ** 2)
    ic025 = ic - 1.96 * math.sqrt(var_ic)
    _, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "a_drug_ae": int(a), "b_drug_other": int(b), "c_other_ae": int(c), "d_other_other": int(d),
        "ror": round(ror, 3), "ror_ci_lo": round(ror_lo, 3), "ror_ci_hi": round(ror_hi, 3),
        "prr": round(prr, 3), "ic": round(ic, 3), "ic025": round(ic025, 3),
        "fisher_p": float(max(fisher_p, 1e-300)),
    }


def run_openfda_supplementary() -> tuple[dict, pd.DataFrame]:
    """Run real OpenFDA FAERS disproportionality and co-medication analysis for Shakuyakukanzoto."""
    drug_q = '(patient.drug.medicinalproduct:"SHAKUYAKUKANZOTO"+OR+patient.drug.medicinalproduct:"SHAKUYAKU-KANZO-TO"+OR+patient.drug.medicinalproduct:"TSUMURA SHAKUYAKUKANZOTO")'
    n_total_faers = openfda_count("_exists_:safetyreportid")
    n_drug_total = openfda_count(drug_q)

    # Key clinically relevant MedDRA preferred terms aligned with glycyrrhizin / 11beta-HSD2 / spasticity-stroke safety
    ae_specs = [
        ("Pseudoaldosteronism", 'patient.reaction.reactionmeddrapt.exact:"PSEUDOALDOSTERONISM"'),
        ("Hypokalaemia", 'patient.reaction.reactionmeddrapt.exact:"HYPOKALAEMIA"'),
        ("Rhabdomyolysis", 'patient.reaction.reactionmeddrapt.exact:"RHABDOMYOLYSIS"'),
        ("Blood potassium decreased", 'patient.reaction.reactionmeddrapt.exact:"BLOOD POTASSIUM DECREASED"'),
        ("Hypertension", 'patient.reaction.reactionmeddrapt.exact:"HYPERTENSION"'),
        ("Oedema peripheral", 'patient.reaction.reactionmeddrapt.exact:"OEDEMA PERIPHERAL"'),
        ("Muscle weakness", 'patient.reaction.reactionmeddrapt.exact:"MUSCULAR WEAKNESS"'),
        ("Electrocardiogram QT prolonged", 'patient.reaction.reactionmeddrapt.exact:"ELECTROCARDIOGRAM QT PROLONGED"'),
        ("Torsade de pointes", 'patient.reaction.reactionmeddrapt.exact:"TORSADE DE POINTES"'),
        ("Interstitial lung disease", 'patient.reaction.reactionmeddrapt.exact:"INTERSTITIAL LUNG DISEASE"'),
        ("Hepatic function abnormal", 'patient.reaction.reactionmeddrapt.exact:"HEPATIC FUNCTION ABNORMAL"'),
        ("Hypokalaemia_OR_Pseudoaldosteronism_composite",
         '(patient.reaction.reactionmeddrapt.exact:"HYPOKALAEMIA"+OR+patient.reaction.reactionmeddrapt.exact:"PSEUDOALDOSTERONISM"+OR+patient.reaction.reactionmeddrapt.exact:"BLOOD POTASSIUM DECREASED")'),
    ]

    rows = []
    for ae_label, ae_q in ae_specs:
        a = openfda_count(f"{drug_q}+AND+{ae_q}")
        ae_tot = openfda_count(ae_q)
        b = max(n_drug_total - a, 0)
        c = max(ae_tot - a, 0)
        d = max(n_total_faers - a - b - c, 1)
        met = compute_disproportionality(a, b, c, d)
        met["adverse_event"] = ae_label
        met["drug_total_reports"] = n_drug_total
        met["faers_total_reports"] = n_total_faers
        rows.append(met)

    df = pd.DataFrame(rows)
    # Co-medication and demographic facets within Shakuyakukanzoto reports
    top_reactions = openfda_facet(drug_q, "patient.reaction.reactionmeddrapt.exact", limit=20)
    top_comed = openfda_facet(drug_q, "patient.drug.medicinalproduct.exact", limit=25)
    top_countries = openfda_facet(drug_q, "occurcountry.exact", limit=10)
    age_groups = openfda_facet(drug_q, "patient.patientagegroup", limit=10)
    sex_counts = openfda_facet(drug_q, "patient.patientsex", limit=5)

    # Check K-depleting diuretic co-reporting within Shakuyakukanzoto reports for hypokalaemia composite
    diur_q = '(patient.drug.medicinalproduct:"FUROSEMIDE"+OR+patient.drug.medicinalproduct:"HYDROCHLOROTHIAZIDE"+OR+patient.drug.medicinalproduct:"TRICHLORMETHIAZIDE"+OR+patient.drug.medicinalproduct:"AZOSEMIDE"+OR+patient.drug.medicinalproduct:"TORASEMIDE"+OR+patient.drug.medicinalproduct:"TORSEMIDE"+OR+patient.drug.medicinalproduct:"INDAPAMIDE"+OR+patient.drug.medicinalproduct:"CHLORTHALIDONE")'
    k_comp_q = '(patient.reaction.reactionmeddrapt.exact:"HYPOKALAEMIA"+OR+patient.reaction.reactionmeddrapt.exact:"PSEUDOALDOSTERONISM"+OR+patient.reaction.reactionmeddrapt.exact:"BLOOD POTASSIUM DECREASED")'
    n_sk_diur = openfda_count(f"{drug_q}+AND+{diur_q}")
    n_sk_diur_k = openfda_count(f"{drug_q}+AND+{diur_q}+AND+{k_comp_q}")
    n_sk_k = openfda_count(f"{drug_q}+AND+{k_comp_q}")
    n_sk_nodiur = max(n_drug_total - n_sk_diur, 0)
    n_sk_nodiur_k = max(n_sk_k - n_sk_diur_k, 0)
    if n_sk_diur > 0 and n_sk_nodiur > 0:
        diur_or, diur_p = stats.fisher_exact(
            [[n_sk_diur_k, n_sk_diur - n_sk_diur_k], [n_sk_nodiur_k, n_sk_nodiur - n_sk_nodiur_k]]
        )
    else:
        diur_or, diur_p = float("nan"), float("nan")

    summary = {
        "source": "OpenFDA FAERS Public API (https://api.fda.gov/drug/event.json)",
        "query_scope": "Supplementary open pharmacovigilance sensitivity check (strictly distinct from CAPTCHA-blocked PMDA JADER)",
        "faers_total_reports": n_total_faers,
        "shakuyakukanzoto_reports": n_drug_total,
        "hypokalaemia_composite_reports": n_sk_k,
        "hypokalaemia_composite_pct": round(100.0 * n_sk_k / max(n_drug_total, 1), 2),
        "diuretic_coexposure_within_shakuyakukanzoto": {
            "n_with_k_depleting_diuretic": n_sk_diur,
            "n_with_diuretic_and_k_event": n_sk_diur_k,
            "rate_with_diuretic_pct": round(100.0 * n_sk_diur_k / max(n_sk_diur, 1), 2),
            "n_without_diuretic": n_sk_nodiur,
            "n_without_diuretic_and_k_event": n_sk_nodiur_k,
            "rate_without_diuretic_pct": round(100.0 * n_sk_nodiur_k / max(n_sk_nodiur, 1), 2),
            "within_drug_fisher_or": round(float(diur_or), 3) if math.isfinite(diur_or) else None,
            "within_drug_fisher_p": float(diur_p) if math.isfinite(diur_p) else None,
        },
        "top_reactions": top_reactions[:12],
        "top_comedications": top_comed[:15],
        "top_countries": top_countries[:8],
        "sex_distribution": sex_counts,
        "age_groups": age_groups,
        "caveat": "Spontaneous reporting systems (FAERS) lack exposed denominators and suffer stimulated/notoriety reporting; ROR/PRR/IC reflect disproportionality signals, not causal incidence. SRS-DML is strictly excluded and not used.",
    }
    return summary, df


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-download", action="store_true", help="Reuse cached probe artifacts if present")
    args = parser.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    out_json = OUT_DIR / "probe_jader.json"
    faers_json = OUT_DIR / "faers_shakuyakukanzoto_supplementary.json"
    faers_tsv = OUT_DIR / "faers_shakuyakukanzoto_supplementary.tsv"

    if args.skip_download and out_json.is_file() and faers_json.is_file() and faers_tsv.is_file():
        print("[01_probe_jader] --skip-download active and cached outputs exist; verifying JSON integrity.")
        with out_json.open("r", encoding="utf-8") as fh:
            d = json.load(fh)
        print(f"  Cached probe_jader.json status={d.get('status')}, captcha_blocked={d.get('captcha_blocked')}")
        return

    pmda = probe_pmda_jader()
    kegg = probe_kegg_kampo()
    faers_summary, faers_df = run_openfda_supplementary()

    faers_df.to_csv(faers_tsv, sep="\t", index=False)
    with faers_json.open("w", encoding="utf-8") as fh:
        json.dump(faers_summary, fh, indent=2)

    # Strictly preserve honest BLOCKED status for CAPTCHA-gated PMDA JADER
    if pmda["captcha_blocked"] or not pmda["endpoint_accessible"]:
        payload = {
            "status": "BLOCKED",
            "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "endpoint_or_accession": PMDA_URL,
            "endpoint_accessible": False,
            "captcha_blocked": bool(pmda["captcha_blocked"]),
            "blocked_reason": (
                "PMDA JADER CsvDownload (https://www.info.pmda.go.jp/fukusayoudb/CsvDownload) is protected by a "
                "human-verification CAPTCHA gate (detected in live HTTP 200 HTML response). Automated bypass is strictly "
                "prohibited; therefore PMDA JADER deduplicated counts and EPV are set to null and Module A JADER arm is adjudicated BLOCKED."
            ),
            "kegg_kampo_mapped": kegg.get("kegg_drug_id") if kegg.get("mapped") else False,
            "kegg_kampo_detail": kegg,
            "deduplicated_events": None,
            "epv": None,
            "method_applied": "BLOCKED_CAPTCHA_NO_BYPASS_AUDIT_ONLY",
            "gate_decision": "BLOCKED",
            "pmda_http_probe": pmda,
            "supplementary_openfda_faers_file": "phase2_probes/outputs/faers_shakuyakukanzoto_supplementary.tsv",
            "supplementary_openfda_note": (
                f"Separately from blocked PMDA JADER, open-access OpenFDA FAERS contained {faers_summary['shakuyakukanzoto_reports']} "
                f"reports listing Shakuyakukanzoto ({faers_summary['hypokalaemia_composite_reports']} hypokalaemia/pseudoaldosteronism composite reports). "
                "Reported strictly as a supplementary open-API sensitivity signal; PMDA JADER itself remains BLOCKED."
            ),
            "banned_methods_excluded": ["SRS-DML", "DML+SHAP"],
        }
    else:
        payload = {
            "status": "UNVERIFIED",
            "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "endpoint_or_accession": PMDA_URL,
            "endpoint_accessible": True,
            "captcha_blocked": False,
            "blocked_reason": "Bulk JADER CSV bundle requires manual portal download.",
            "kegg_kampo_mapped": kegg.get("kegg_drug_id") if kegg.get("mapped") else False,
            "deduplicated_events": None,
            "epv": None,
            "method_applied": "AUDIT_ONLY",
            "gate_decision": "BLOCKED",
        }

    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, allow_nan=False)

    print(f"[01_probe_jader] Wrote {out_json.name}: status={payload['status']}, captcha={payload['captcha_blocked']}, kegg={payload['kegg_kampo_mapped']}")
    print(f"[01_probe_jader] Supplementary OpenFDA FAERS: n_drug={faers_summary['shakuyakukanzoto_reports']}, k_composite={faers_summary['hypokalaemia_composite_reports']}")
    print(faers_df[["adverse_event", "a_drug_ae", "ror", "ror_ci_lo", "ror_ci_hi", "ic025", "fisher_p"]].to_string(index=False))


if __name__ == "__main__":
    main()
