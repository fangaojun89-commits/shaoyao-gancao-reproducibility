#!/usr/bin/env python3
"""
Phase 1B Step 00: Reproducible Data Fetch & Verification
Downloads all Phase 1B datasets, annotations, gene sets, and literature records
strictly under ./phase1b\\data\\ and records
a verified SHA256 + structural manifest in download_manifest.json.
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import fitz  # pymupdf


PHASE1B_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PHASE1B_ROOT / "data"
OUTPUTS_DIR = PHASE1B_ROOT / "outputs"

TARGETS: list[dict[str, Any]] = [
    {
        "name": "GSE227495_series_matrix.txt.gz",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227495/matrix/GSE227495_series_matrix.txt.gz",
        "category": "gse227495",
        "min_bytes": 3000,
    },
    {
        "name": "GSE227495_JGT_RCM_mouse.txt.gz",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227495/suppl/GSE227495_JGT_RCM_mouse.txt.gz",
        "category": "gse227495",
        "min_bytes": 1000000,
    },
    {
        "name": "GSE31243_series_matrix.txt.gz",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31243/matrix/GSE31243_series_matrix.txt.gz",
        "category": "gse31243",
        "min_bytes": 1000000,
    },
    {
        "name": "GSE31243_RMA.txt.gz",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31243/suppl/GSE31243_RMA.txt.gz",
        "category": "gse31243",
        "min_bytes": 1000000,
    },
    {
        "name": "GSE31243_GCRMA.txt.gz",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31243/suppl/GSE31243_GCRMA.txt.gz",
        "category": "gse31243",
        "min_bytes": 1000000,
    },
    {
        "name": "GPL571.annot.gz",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL571/annot/GPL571.annot.gz",
        "category": "gse31243",
        "min_bytes": 1000000,
    },
    {
        "name": "PMC3024241.html",
        "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC3024241/",
        "category": "mckenzie2008",
        "min_bytes": 50000,
        "user_agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)",
    },
    {
        "name": "PMC3024241.xml",
        "url": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=3024241&retmode=xml",
        "category": "mckenzie2008",
        "min_bytes": 1000,
    },
    {
        "name": "McKenzie-append.pdf",
        "url": "https://web.archive.org/web/20090115145527id_/http://www.rehab.research.va.gov/jour/08/45/2/pdf/McKenzie-append.pdf",
        "category": "mckenzie2008",
        "min_bytes": 50000,
    },
    {
        "name": "PMC3431909.xml",
        "url": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=3431909&retmode=xml",
        "category": "gse31243_ref",
        "min_bytes": 50000,
    },
    {
        "name": "MRK_List2.rpt",
        "url": "https://www.informatics.jax.org/downloads/reports/MRK_List2.rpt",
        "category": "annotations",
        "min_bytes": 10000000,
    },
    {
        "name": "MRK_ENSEMBL.rpt",
        "url": "https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt",
        "category": "annotations",
        "min_bytes": 1000000,
    },
    {
        "name": "HOM_MouseHumanSequence.rpt",
        "url": "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt",
        "category": "annotations",
        "min_bytes": 1000000,
    },
    {
        "name": "hgnc_complete_set.txt",
        "url": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
        "category": "annotations",
        "min_bytes": 5000000,
    },
    {
        "name": "mh.all.v2024.1.Mm.symbols.gmt",
        "url": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/mh.all.v2024.1.Mm.symbols.gmt",
        "category": "genesets",
        "min_bytes": 10000,
    },
    {
        "name": "m2.cp.reactome.v2024.1.Mm.symbols.gmt",
        "url": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/m2.cp.reactome.v2024.1.Mm.symbols.gmt",
        "category": "genesets",
        "min_bytes": 100000,
    },
    {
        "name": "m2.all.v2024.1.Mm.symbols.gmt",
        "url": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/m2.all.v2024.1.Mm.symbols.gmt",
        "category": "genesets",
        "min_bytes": 500000,
    },
    {
        "name": "m5.go.bp.v2024.1.Mm.symbols.gmt",
        "url": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/m5.go.bp.v2024.1.Mm.symbols.gmt",
        "category": "genesets",
        "min_bytes": 1000000,
    },
    {
        "name": "kegg_mmu00190.txt",
        "url": "https://rest.kegg.jp/get/mmu00190",
        "category": "genesets",
        "min_bytes": 2000,
    },
    {
        "name": "kegg_mmu04512.txt",
        "url": "https://rest.kegg.jp/get/mmu04512",
        "category": "genesets",
        "min_bytes": 2000,
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_with_curl(url: str, dest: Path, user_agent: str | None = None) -> None:
    tmp = dest.with_suffix(dest.suffix + ".part")
    if tmp.exists():
        tmp.unlink()
    cmd = [
        "curl.exe",
        "-sSL",
        "--fail",
        "--retry",
        "3",
        "--retry-delay",
        "2",
        "--connect-timeout",
        "30",
        "--max-time",
        "300",
    ]
    if user_agent:
        cmd.extend(["-A", user_agent])
    cmd.extend(["-o", str(tmp), url])
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not tmp.exists() or tmp.stat().st_size == 0:
        raise RuntimeError(
            f"curl failed for {url} (rc={res.returncode}): {res.stderr.strip()}"
        )
    tmp.replace(dest)


def verify_file_structure(name: str, path: Path) -> dict[str, Any]:
    info: dict[str, Any] = {
        "size_bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }

    if name == "GSE227495_JGT_RCM_mouse.txt.gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            header_tokens = fh.readline().split()
            n_rows = 0
            bad_rows = 0
            for line in fh:
                if not line.strip():
                    continue
                n_rows += 1
                if len(line.split()) != len(header_tokens) + 1:
                    bad_rows += 1
        assert len(header_tokens) == 86, f"Expected 86 cols, got {len(header_tokens)}"
        assert n_rows == 42807, f"Expected 42807 rows, got {n_rows}"
        assert bad_rows == 0, f"Found {bad_rows} malformed rows"
        info.update({"n_rows": n_rows, "n_cols": len(header_tokens), "bad_rows": bad_rows})

    elif name in {"GSE31243_RMA.txt.gz", "GSE31243_GCRMA.txt.gz"}:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            header_tokens = fh.readline().rstrip("\r\n").split("\t")
            n_rows = sum(1 for line in fh if line.strip())
        assert len(header_tokens) == 41, f"Expected 41 header fields, got {len(header_tokens)}"
        assert n_rows == 22277, f"Expected 22277 probes, got {n_rows}"
        info.update({"n_rows": n_rows, "n_sample_cols": len(header_tokens) - 1})

    elif name == "GPL571.annot.gz":
        in_table = False
        n_rows = 0
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!platform_table_begin"):
                    in_table = True
                    _header = fh.readline()
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if in_table and line.strip():
                    n_rows += 1
        assert n_rows == 22277, f"Expected 22277 GPL571 rows, got {n_rows}"
        info.update({"n_probe_rows": n_rows})

    elif name.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            n_lines = sum(1 for _ in fh)
        assert n_lines > 0
        info.update({"n_lines": n_lines})

    elif name == "McKenzie-append.pdf":
        doc = fitz.open(path)
        n_pages = len(doc)
        doc.close()
        assert n_pages == 2, f"Expected 2 PDF pages, got {n_pages}"
        info.update({"n_pages": n_pages})

    elif name.endswith(".rpt") or name == "hgnc_complete_set.txt":
        with path.open("rt", encoding="utf-8", errors="replace") as fh:
            n_lines = sum(1 for _ in fh)
        assert n_lines > 1000
        info.update({"n_lines": n_lines})

    elif name.endswith(".gmt"):
        with path.open("rt", encoding="utf-8", errors="replace") as fh:
            n_sets = sum(1 for line in fh if line.strip())
        assert n_sets > 10
        info.update({"n_gene_sets": n_sets})

    elif name.startswith("kegg_mmu"):
        text = path.read_text(encoding="utf-8", errors="replace")
        assert "ENTRY" in text and "GENE" in text, f"Invalid KEGG entry in {name}"
        info.update({"n_lines": len(text.splitlines())})

    elif name == "PMC3431909.xml":
        text = path.read_text(encoding="utf-8", errors="replace")
        assert "TRIM63" in text and "FBXO32" in text
        info.update({"contains_trim63_fbxo32": True})

    elif name == "PMC3024241.html":
        text = path.read_text(encoding="utf-8", errors="replace")
        assert "McKenzie" in text and "116" in text
        info.update({"contains_mckenzie_116": True})

    return info


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch and verify Phase 1B data")
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-download files even if already present and valid",
    )
    args = parser.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUTS_DIR.mkdir(parents=True, exist_ok=True)

    manifest: dict[str, Any] = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "data_dir": str(DATA_DIR),
        "files": {},
    }

    for item in TARGETS:
        name = item["name"]
        dest = DATA_DIR / name
        need_download = args.force or (not dest.exists()) or (dest.stat().st_size < item["min_bytes"])
        if need_download:
            print(f"[FETCH] {name} <- {item['url']}", flush=True)
            download_with_curl(item["url"], dest, user_agent=item.get("user_agent"))
        else:
            print(f"[CACHED] {name} ({dest.stat().st_size} bytes)", flush=True)

        assert dest.stat().st_size >= item["min_bytes"], (
            f"{name} size {dest.stat().st_size} < min_bytes {item['min_bytes']}"
        )
        metrics = verify_file_structure(name, dest)
        manifest["files"][name] = {
            "category": item["category"],
            "url": item["url"],
            "local_path": str(dest),
            "downloaded_this_run": need_download,
            **metrics,
        }
        print(f"  [OK] {name}: {metrics}", flush=True)

    manifest_path = DATA_DIR / "download_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[DONE] Wrote manifest: {manifest_path}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
