#!/usr/bin/env python3
"""
Ten-Gene Hereditary Breast Cancer VUS Audit
Stage 1A: Stream and SHA-256 Lock 11-Year Longitudinal NCBI ClinVar Archives
(25 Official Semi-Annual variant_summary_YYYY-MM.txt.gz Snapshots: 2015-02 through 2026-12)
+ Full 10-Gene Submitter-Level Ledger (submission_summary.txt.gz).

CRITICAL METHODOLOGICAL FIX:
Explicitly captures RAD51D / RAD51L3-RFFL readthrough-overlapping variants
(GeneID 5892 or RAD51D token in GeneSymbol or NM_002878 transcript) while
logging naive single-symbol vs readthrough-corrected RAD51D counts for Figure S2A.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
SNAP_DIR = RAW_DIR / "clinvar_snapshots"
SNAP_DIR.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 (HereditaryBreastVUSAudit/1.0)"}

TARGET_GENES = {
    "BRCA1", "BRCA2", "PALB2", "CHEK2", "ATM",
    "RAD51C", "RAD51D", "BARD1", "TP53", "CDH1",
}
TARGET_GENE_IDS = {
    "672", "675", "79728", "11200", "472",
    "5889", "5892", "580", "7157", "999",
}
SPLIT_RE = re.compile(r"[;,:|\s]+")

# 25 official semi-annual snapshots spanning 2015-02 through 2026-12 (11.83 years)
SNAPSHOT_SPECS: list[tuple[str, str]] = [
    ("2015-02", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/2015/variant_summary_2015-02.txt.gz"),
    ("2015-06", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/2015/variant_summary_2015-06.txt.gz"),
    ("2015-12", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/2015/variant_summary_2015-12.txt.gz"),
]
for yr in range(2016, 2025):
    SNAPSHOT_SPECS.append((f"{yr}-06", f"https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/{yr}/variant_summary_{yr}-06.txt.gz"))
    SNAPSHOT_SPECS.append((f"{yr}-12", f"https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/{yr}/variant_summary_{yr}-12.txt.gz"))
for ym in ("2025-06", "2025-12", "2026-06", "2026-12"):
    SNAPSHOT_SPECS.append((ym, f"https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/variant_summary_{ym}.txt.gz"))

SUBMISSION_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/submission_summary.txt.gz"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_target_row(gene_id: str, gene_sym: str, name: str) -> tuple[bool, bool, bool]:
    """Return (matched_10gene, is_rad51d_exact_only, is_rad51d_any)."""
    gid = gene_id.strip()
    gsym = gene_sym.strip()
    tokens = {t for t in SPLIT_RE.split(gsym) if t}
    rad51d_exact = (gsym == "RAD51D")
    rad51d_any = (
        gid == "5892"
        or "RAD51D" in tokens
        or ("RAD51L3-RFFL" in gsym and ("RAD51D" in name or "NM_002878" in name))
        or "NM_002878" in name
    )
    matched = (gid in TARGET_GENE_IDS) or bool(tokens & TARGET_GENES) or rad51d_any
    return matched, rad51d_exact, rad51d_any


def stream_one_snapshot(ym: str, url: str) -> dict[str, Any]:
    out_path = SNAP_DIR / f"clinvar_10genes_{ym}.tsv.gz"
    meta_path = SNAP_DIR / f"clinvar_10genes_{ym}.meta.json"
    if out_path.exists() and meta_path.exists() and out_path.stat().st_size > 10_000:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if meta.get("local_sha256") == sha256_file(out_path):
            print(f"[SKIP] {ym} already verified ({meta['matched_rows']:,} rows)", flush=True)
            return meta

    t0 = time.time()
    last_err: Exception | None = None
    for attempt in range(1, 4):
        tmp_path = out_path.with_suffix(".tmp.gz")
        try:
            req = urllib.request.Request(url, headers=UA)
            up_hash = hashlib.sha256()
            up_bytes = 0
            total_rows = 0
            matched_rows = 0
            rad51d_exact_rows = 0
            rad51d_fixed_rows = 0
            decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
            buf = b""
            header_cols: list[str] = []
            idx_gid = idx_gsym = idx_name = -1

            with urllib.request.urlopen(req, timeout=180) as resp, gzip.open(tmp_path, "wb", compresslevel=6) as out_gz:
                while True:
                    chunk = resp.read(1 << 18)
                    if not chunk:
                        break
                    up_bytes += len(chunk)
                    up_hash.update(chunk)
                    buf += decomp.decompress(chunk)
                    lines = buf.split(b"\n")
                    buf = lines.pop()
                    for raw_line in lines:
                        if not raw_line:
                            continue
                        if not header_cols:
                            hdr_str = raw_line.decode("utf-8", errors="replace").rstrip("\r")
                            header_cols = hdr_str.split("\t")
                            clean_hdr = [c.lstrip("#") for c in header_cols]
                            idx_gid = clean_hdr.index("GeneID")
                            idx_gsym = clean_hdr.index("GeneSymbol")
                            idx_name = clean_hdr.index("Name")
                            out_gz.write((hdr_str + "\n").encode("utf-8"))
                            continue
                        total_rows += 1
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r").split("\t")
                        if len(parts) <= max(idx_gid, idx_gsym, idx_name):
                            continue
                        m, r_ex, r_fix = is_target_row(parts[idx_gid], parts[idx_gsym], parts[idx_name])
                        if m:
                            matched_rows += 1
                            if r_ex:
                                rad51d_exact_rows += 1
                            if r_fix:
                                rad51d_fixed_rows += 1
                            out_gz.write(raw_line + b"\n")
                # Flush tail
                tail = decomp.flush()
                if tail:
                    buf += tail
                if buf.strip() and header_cols:
                    total_rows += 1
                    parts = buf.decode("utf-8", errors="replace").rstrip("\r\n").split("\t")
                    if len(parts) > max(idx_gid, idx_gsym, idx_name):
                        m, r_ex, r_fix = is_target_row(parts[idx_gid], parts[idx_gsym], parts[idx_name])
                        if m:
                            matched_rows += 1
                            if r_ex:
                                rad51d_exact_rows += 1
                            if r_fix:
                                rad51d_fixed_rows += 1
                            out_gz.write(buf.rstrip(b"\r\n") + b"\n")

            if matched_rows < 500:
                raise RuntimeError(f"{ym} unexpectedly low matched_rows={matched_rows}")
            tmp_path.replace(out_path)
            meta = {
                "snapshot_ym": ym,
                "source_url": url,
                "upstream_gz_bytes": up_bytes,
                "upstream_gz_sha256": up_hash.hexdigest(),
                "local_file": str(out_path.relative_to(RAW_DIR)),
                "local_bytes": out_path.stat().st_size,
                "local_sha256": sha256_file(out_path),
                "total_clinvar_rows": total_rows,
                "matched_rows": matched_rows,
                "rad51d_exact_only_rows": rad51d_exact_rows,
                "rad51d_readthrough_fixed_rows": rad51d_fixed_rows,
                "elapsed_sec": round(time.time() - t0, 1),
            }
            meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
            print(
                f"[OK] {ym}: {up_bytes/1e6:5.1f} MB streamed in {meta['elapsed_sec']:5.1f}s -> "
                f"{matched_rows:,} 10-gene rows (RAD51D naive={rad51d_exact_rows:,} vs fixed={rad51d_fixed_rows:,})",
                flush=True,
            )
            return meta
        except Exception as exc:
            last_err = exc
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)
            print(f"[RETRY {attempt}/3] {ym}: {exc}", flush=True)
            time.sleep(3 * attempt)
    raise RuntimeError(f"Failed downloading {ym}: {last_err}")


def collect_union_variation_ids() -> set[str]:
    vids: set[str] = set()
    for ym, _ in SNAPSHOT_SPECS:
        p = SNAP_DIR / f"clinvar_10genes_{ym}.tsv.gz"
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().rstrip("\r\n").split("\t")
            clean_hdr = [c.lstrip("#") for c in hdr]
            if "VariationID" in clean_hdr:
                idx_vid = clean_hdr.index("VariationID")
            elif "VariantID" in clean_hdr:
                idx_vid = clean_hdr.index("VariantID")
            else:
                continue  # 2016-12..2017-12 snapshots omitted VariationID; covered by 2018-2026 & 2015-2016!
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) > idx_vid and parts[idx_vid]:
                    vids.add(parts[idx_vid])
    return vids


def stream_submission_summary(target_vids: set[str]) -> dict[str, Any]:
    out_path = SNAP_DIR / "submission_summary_10genes.tsv.gz"
    meta_path = SNAP_DIR / "submission_summary_10genes.meta.json"
    if out_path.exists() and meta_path.exists() and out_path.stat().st_size > 100_000:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if meta.get("local_sha256") == sha256_file(out_path):
            print(f"[SKIP] submission_summary already verified ({meta['matched_rows']:,} rows)", flush=True)
            return meta

    t0 = time.time()
    for attempt in range(1, 4):
        tmp_path = out_path.with_suffix(".tmp.gz")
        try:
            req = urllib.request.Request(SUBMISSION_URL, headers=UA)
            up_hash = hashlib.sha256()
            up_bytes = 0
            total_rows = 0
            matched_rows = 0
            decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
            buf = b""
            header_found = False

            with urllib.request.urlopen(req, timeout=300) as resp, gzip.open(tmp_path, "wb", compresslevel=6) as out_gz:
                while True:
                    chunk = resp.read(1 << 18)
                    if not chunk:
                        break
                    up_bytes += len(chunk)
                    up_hash.update(chunk)
                    buf += decomp.decompress(chunk)
                    lines = buf.split(b"\n")
                    buf = lines.pop()
                    for raw_line in lines:
                        if not raw_line:
                            continue
                        if not header_found:
                            s = raw_line.decode("utf-8", errors="replace").rstrip("\r")
                            if s.startswith("#VariationID\t") or s.startswith("VariationID\t"):
                                header_found = True
                                out_gz.write((s + "\n").encode("utf-8"))
                            continue
                        if raw_line.startswith(b"#"):
                            continue
                        total_rows += 1
                        tab_pos = raw_line.find(b"\t")
                        if tab_pos <= 0:
                            continue
                        vid = raw_line[:tab_pos].decode("ascii", errors="ignore")
                        if vid in target_vids:
                            matched_rows += 1
                            out_gz.write(raw_line + b"\n")
                tail = decomp.flush()
                if tail:
                    buf += tail
                if buf.strip() and header_found and not buf.startswith(b"#"):
                    total_rows += 1
                    tab_pos = buf.find(b"\t")
                    if tab_pos > 0 and buf[:tab_pos].decode("ascii", errors="ignore") in target_vids:
                        matched_rows += 1
                        out_gz.write(buf.rstrip(b"\r\n") + b"\n")

            if matched_rows < 50_000:
                raise RuntimeError(f"submission_summary unexpectedly low matched_rows={matched_rows}")
            tmp_path.replace(out_path)
            meta = {
                "source_url": SUBMISSION_URL,
                "upstream_gz_bytes": up_bytes,
                "upstream_gz_sha256": up_hash.hexdigest(),
                "local_file": str(out_path.relative_to(RAW_DIR)),
                "local_bytes": out_path.stat().st_size,
                "local_sha256": sha256_file(out_path),
                "total_clinvar_submissions": total_rows,
                "matched_rows": matched_rows,
                "target_variation_ids_n": len(target_vids),
                "elapsed_sec": round(time.time() - t0, 1),
            }
            meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
            print(
                f"[OK] submission_summary: {up_bytes/1e6:5.1f} MB streamed in {meta['elapsed_sec']:5.1f}s -> "
                f"{matched_rows:,} 10-gene clinical submissions",
                flush=True,
            )
            return meta
        except Exception as exc:
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)
            print(f"[RETRY {attempt}/3] submission_summary: {exc}", flush=True)
            time.sleep(5 * attempt)
    raise RuntimeError("Failed downloading submission_summary.txt.gz")


def main() -> None:
    print(f"=== Ten-Gene Hereditary Breast Cancer VUS Audit Stage 1A: Streaming {len(SNAPSHOT_SPECS)} ClinVar Snapshots (2015-02..2026-12) ===", flush=True)
    results: list[dict[str, Any]] = []
    # Run oldest-to-newest with 4 parallel workers
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(stream_one_snapshot, ym, url): ym for ym, url in SNAPSHOT_SPECS}
        for fut in as_completed(futs):
            results.append(fut.result())
    results.sort(key=lambda x: x["snapshot_ym"])

    vids = collect_union_variation_ids()
    print(f"[UNION] Unique 10-gene VariationIDs across all {len(results)} snapshots: {len(vids):,}", flush=True)
    sub_meta = stream_submission_summary(vids)

    manifest = {
        "n_snapshots": len(results),
        "date_range": [results[0]["snapshot_ym"], results[-1]["snapshot_ym"]],
        "union_variation_ids": len(vids),
        "snapshots": results,
        "submission_summary": sub_meta,
    }
    (RAW_DIR / "clinvar_longitudinal_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("[DONE] Stage 1A ClinVar longitudinal archive complete!", flush=True)


if __name__ == "__main__":
    main()
