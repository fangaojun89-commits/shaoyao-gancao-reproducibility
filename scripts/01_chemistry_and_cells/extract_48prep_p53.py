from pathlib import Path
import os
import pathlib
import pandas as pd

root = pathlib.Path(os.environ.get("SHAOYAO_DATA_ROOT", Path(__file__).resolve().parents[1]))
out_dir = root / "gate_report/manuscript/verification_data"
out_dir.mkdir(parents=True, exist_ok=True)

rows = []
for lin in ("PC12", "C2C12", "HepG2"):
    sc = pd.read_csv(root / f"phase1a/data/processed/transcriptome_scores/{lin}_PROGENy_scores.tsv", sep="\t").set_index("term_id").T
    sc.index.name = "gsm"
    sc = sc.reset_index()
    lg = pd.read_csv(root / f"phase1a/data/processed/{lin}_sample_ledger.tsv", sep="\t")
    m = sc.merge(lg, on="gsm", how="inner")
    sub = m[m["is_jgt_treated"].astype(str).str.lower() == "true"].copy()
    print(f"{lin}: total_merged={len(m)}, exposed_jgt={len(sub)}, preps={sub['preparation'].nunique()}, levels={sorted(sub['ordinal_level'].unique())}")
    for prep, grp in sorted(sub.groupby("preparation")):
        m_lo = float(grp[grp["ordinal_level"] == "L1"]["p53"].mean())
        m_mi = float(grp[grp["ordinal_level"] == "L2"]["p53"].mean())
        m_hi = float(grp[grp["ordinal_level"] == "L3"]["p53"].mean())
        quad = m_mi - 0.5 * (m_lo + m_hi)
        rows.append({
            "lineage": lin, "preparation": prep,
            "n_low": int((grp["ordinal_level"] == "L1").sum()),
            "n_mid": int((grp["ordinal_level"] == "L2").sum()),
            "n_high": int((grp["ordinal_level"] == "L3").sum()),
            "n_total": int(len(grp)),
            "p53_low": round(m_lo, 5), "p53_mid": round(m_mi, 5), "p53_high": round(m_hi, 5),
            "p53_mid_minus_endpoint_mean": round(quad, 5),
        })

df48 = pd.DataFrame(rows)
df48.to_csv(out_dir / "cell_48prep_p53_exact.tsv", sep="\t", index=False)
print("\n=== ALL 48 PREPARATION-BY-CELL-LINE p53 QUADRATIC SUMMARY ===")
for lin in ("PC12", "C2C12", "HepG2"):
    grp = df48[df48["lineage"] == lin]
    print(f"  {lin}: {int((grp['p53_mid_minus_endpoint_mean'] < 0).sum())}/{len(grp)} negative, mean={grp['p53_mid_minus_endpoint_mean'].mean():.4f}, exposed_libs={int(grp['n_total'].sum())}")
print(f"TOTAL EXPOSED LIBS: {int(df48['n_total'].sum())} | NEGATIVE: {int((df48['p53_mid_minus_endpoint_mean'] < 0).sum())}/{len(df48)}")
print(f"HepG2 excl incomplete JGE08: {int(((df48['lineage']=='HepG2') & (df48['preparation']!='JGE08') & (df48['p53_mid_minus_endpoint_mean']<0)).sum())}/15")
