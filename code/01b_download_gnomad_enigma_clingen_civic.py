#!/usr/bin/env python3
"""
Ten-Gene Hereditary Breast Cancer VUS Audit
Stage 1B: Download & SHA-256 Lock:
  1. gnomAD final (GRCh38, 807,162 individuals, 8 genetic ancestries + Popmax FAF95) for all 10 NCCN breast genes
  2. BRCA Exchange / ENIGMA Consortium 3-star expert-curated BRCA1/2 catalog (all ~7,496 variants + Findlay SGE flags)
  3. ClinGen Evidence Repository (eRepo) complete VCEP 3-star expert-panel classifications + ACMG evidence codes
  4. CIViC GraphQL clinical evidence items across all 10 NCCN breast susceptibility genes (PARPi/platinum actionability)
"""

from __future__ import annotations

import gzip
import hashlib
import json
import time
import urllib.request
from pathlib import Path
from typing import Any

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
GNOMAD_DIR = RAW_DIR / "gnomad_v41"
ENIGMA_DIR = RAW_DIR / "brca_exchange"
CLINGEN_DIR = RAW_DIR / "clingen_erepo"
CIVIC_DIR = RAW_DIR / "civic"
for d in (GNOMAD_DIR, ENIGMA_DIR, CLINGEN_DIR, CIVIC_DIR):
    d.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 (HereditaryBreastVUSAudit/1.0)", "Accept": "application/json"}
GENES_10 = ["BRCA1", "BRCA2", "PALB2", "CHEK2", "ATM", "RAD51C", "RAD51D", "BARD1", "TP53", "CDH1"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_gnomad_gene(gene: str) -> dict[str, Any]:
    out = GNOMAD_DIR / f"gnomad_v41_{gene}.json.gz"
    if out.exists() and out.stat().st_size > 10_000:
        with gzip.open(out, "rt", encoding="utf-8") as fh:
            obj = json.load(fh)
        vs = obj.get("variants", [])
        # Only skip if QC flags and exome/genome filters are already present
        has_qc = bool(vs) and ("flags" in vs[0]) and any(
            (v.get("exome") and "filters" in v["exome"]) or (v.get("genome") and "filters" in v["genome"])
            for v in vs[:25]
        )
        if has_qc:
            print(f"[SKIP] gnomAD final {gene}: {len(vs):,} variants (QC filters verified)", flush=True)
            return {"gene": gene, "file": str(out.relative_to(RAW_DIR)), "n_variants": len(vs), "sha256": sha256_file(out), "bytes": out.stat().st_size}

    q = f'''query {{
      gene(gene_symbol: "{gene}", reference_genome: GRCh38) {{
        gene_id symbol chrom start stop
        variants(dataset: gnomad_r4) {{
          variant_id pos ref alt hgvs hgvsc hgvsp consequence flags
          exome {{
            ac an af filters
            faf95 {{ popmax popmax_population }}
            populations {{ id ac an }}
          }}
          genome {{
            ac an af filters
            faf95 {{ popmax popmax_population }}
            populations {{ id ac an }}
          }}
        }}
      }}
    }}'''
    t0 = time.time()
    for attempt in range(1, 4):
        try:
            req = urllib.request.Request(
                "https://gnomad.broadinstitute.org/api",
                data=json.dumps({"query": q}).encode("utf-8"),
                headers={**UA, "Content-Type": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=120) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
            if "errors" in payload and not (payload.get("data") or {}).get("gene"):
                raise RuntimeError(str(payload["errors"]))
            gene_obj = payload["data"]["gene"]
            vs = gene_obj.get("variants", [])
            with gzip.open(out, "wt", encoding="utf-8", compresslevel=6) as fh:
                json.dump(gene_obj, fh)
            print(f"[OK] gnomAD final {gene:7s}: {len(vs):6,} variants in {time.time()-t0:.1f}s", flush=True)
            return {"gene": gene, "file": str(out.relative_to(RAW_DIR)), "n_variants": len(vs), "sha256": sha256_file(out), "bytes": out.stat().st_size}
        except Exception as exc:
            print(f"[RETRY {attempt}/3] gnomAD {gene}: {exc}", flush=True)
            time.sleep(4 * attempt)
    raise RuntimeError(f"gnomAD download failed for {gene}")


def fetch_brca_exchange_enigma() -> dict[str, Any]:
    out = ENIGMA_DIR / "enigma_variants_all.json.gz"
    if out.exists() and out.stat().st_size > 100_000:
        with gzip.open(out, "rt", encoding="utf-8") as fh:
            obj = json.load(fh)
        print(f"[SKIP] BRCA Exchange ENIGMA: {len(obj['data']):,} variants", flush=True)
        return {"file": str(out.relative_to(RAW_DIR)), "count": len(obj["data"]), "sha256": sha256_file(out), "bytes": out.stat().st_size}

    t0 = time.time()
    all_rows: list[dict[str, Any]] = []
    page_size = 500
    page_num = 0
    total_count = None
    while True:
        url = f"https://brcaexchange.org/backend/data/?format=json&include=Variant_in_ENIGMA&page_size={page_size}&page_num={page_num}"
        ok = False
        for attempt in range(1, 4):
            try:
                req = urllib.request.Request(url, headers=UA)
                with urllib.request.urlopen(req, timeout=60) as resp:
                    j = json.loads(resp.read().decode("utf-8"))
                if total_count is None:
                    total_count = int(j.get("count", 0))
                batch = j.get("data", [])
                all_rows.extend(batch)
                ok = True
                break
            except Exception as exc:
                print(f"[RETRY {attempt}/3] BRCA Exchange page {page_num}: {exc}", flush=True)
                time.sleep(3 * attempt)
        if not ok:
            raise RuntimeError(f"BRCA Exchange failed at page {page_num}")
        if not batch or len(all_rows) >= (total_count or 0):
            break
        page_num += 1
        time.sleep(0.25)

    with gzip.open(out, "wt", encoding="utf-8", compresslevel=6) as fh:
        json.dump({"source": "https://brcaexchange.org/backend/data/?format=json&include=Variant_in_ENIGMA", "reported_count": total_count, "downloaded_count": len(all_rows), "data": all_rows}, fh)
    print(f"[OK] BRCA Exchange ENIGMA: {len(all_rows):,}/{total_count:,} variants in {time.time()-t0:.1f}s", flush=True)
    return {"file": str(out.relative_to(RAW_DIR)), "count": len(all_rows), "reported_count": total_count, "sha256": sha256_file(out), "bytes": out.stat().st_size}


def fetch_clingen_erepo() -> dict[str, Any]:
    out_all = CLINGEN_DIR / "clingen_erepo_all.tsv.gz"
    out_10 = CLINGEN_DIR / "clingen_erepo_10genes.tsv"
    if out_all.exists() and out_10.exists() and out_all.stat().st_size > 100_000:
        n10 = sum(1 for _ in open(out_10, encoding="utf-8")) - 1
        print(f"[SKIP] ClinGen eRepo: {n10:,} 10-gene VCEP curations", flush=True)
        return {
            "all_file": str(out_all.relative_to(RAW_DIR)), "all_sha256": sha256_file(out_all), "all_bytes": out_all.stat().st_size,
            "ten_file": str(out_10.relative_to(RAW_DIR)), "ten_sha256": sha256_file(out_10), "ten_bytes": out_10.stat().st_size,
            "ten_gene_count": n10,
        }

    url = "https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabulated"
    t0 = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": UA["User-Agent"]})
    with urllib.request.urlopen(req, timeout=120) as resp:
        raw_bytes = resp.read()
    with gzip.open(out_all, "wb", compresslevel=6) as gz:
        gz.write(raw_bytes)
    text = raw_bytes.decode("utf-8", errors="replace")
    lines = text.splitlines()
    hdr = lines[0].split("\t")
    idx_gene = hdr.index("HGNC Gene Symbol")
    gset = set(GENES_10)
    matched = [lines[0]]
    by_gene: dict[str, int] = {g: 0 for g in GENES_10}
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) > idx_gene and parts[idx_gene].strip() in gset:
            matched.append(ln)
            by_gene[parts[idx_gene].strip()] += 1
    out_10.write_text("\n".join(matched) + "\n", encoding="utf-8")
    print(f"[OK] ClinGen eRepo: {len(lines)-1:,} total curations -> {len(matched)-1:,} in 10 NCCN genes ({time.time()-t0:.1f}s) | {by_gene}", flush=True)
    return {
        "all_file": str(out_all.relative_to(RAW_DIR)), "all_sha256": sha256_file(out_all), "all_bytes": out_all.stat().st_size,
        "ten_file": str(out_10.relative_to(RAW_DIR)), "ten_sha256": sha256_file(out_10), "ten_bytes": out_10.stat().st_size,
        "total_curations": len(lines) - 1, "ten_gene_count": len(matched) - 1, "by_gene": by_gene,
    }


def fetch_civic_10genes() -> dict[str, Any]:
    out = CIVIC_DIR / "civic_10genes_evidence.json.gz"
    if out.exists() and out.stat().st_size > 10_000:
        with gzip.open(out, "rt", encoding="utf-8") as fh:
            obj = json.load(fh)
        print(f"[SKIP] CIViC 10-gene evidence: {obj['total_evidence_items']:,} items", flush=True)
        return {"file": str(out.relative_to(RAW_DIR)), "total_evidence_items": obj["total_evidence_items"], "sha256": sha256_file(out), "bytes": out.stat().st_size}

    t0 = time.time()
    all_items: list[dict[str, Any]] = []
    by_gene: dict[str, int] = {}
    for g in GENES_10:
        items_g: list[dict[str, Any]] = []
        after = None
        while True:
            after_arg = f', after: "{after}"' if after else ""
            q = f'''query {{
              evidenceItems(molecularProfileName: "{g}", first: 100{after_arg}) {{
                totalCount
                pageInfo {{ hasNextPage endCursor }}
                nodes {{
                  id status evidenceLevel evidenceType evidenceDirection significance variantOrigin
                  disease {{ name doid }}
                  therapies {{ name ncitId }}
                  molecularProfile {{ id name }}
                  source {{ pmid publicationYear }}
                }}
              }}
            }}'''
            req = urllib.request.Request(
                "https://civicdb.org/api/graphql",
                data=json.dumps({"query": q}).encode("utf-8"),
                headers={**UA, "Content-Type": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=45) as resp:
                j = json.loads(resp.read().decode("utf-8"))
            conn = (j.get("data") or {}).get("evidenceItems") or {}
            nodes = conn.get("nodes") or []
            for nd in nodes:
                mp_name = ((nd.get("molecularProfile") or {}).get("name") or "")
                # Strict gene token match so RAD51C doesn't bleed into RAD51D etc.
                if mp_name.startswith(g + " ") or f" {g} " in mp_name:
                    nd["queried_gene"] = g
                    items_g.append(nd)
            pi = conn.get("pageInfo") or {}
            if not pi.get("hasNextPage") or not pi.get("endCursor") or len(items_g) >= 5000:
                break
            after = pi["endCursor"]
            time.sleep(0.15)
        by_gene[g] = len(items_g)
        all_items.extend(items_g)

    payload = {
        "source": "https://civicdb.org/api/graphql",
        "total_evidence_items": len(all_items),
        "by_gene": by_gene,
        "evidence_items": all_items,
    }
    with gzip.open(out, "wt", encoding="utf-8", compresslevel=6) as fh:
        json.dump(payload, fh)
    print(f"[OK] CIViC 10-gene evidence: {len(all_items):,} items in {time.time()-t0:.1f}s | {by_gene}", flush=True)
    return {"file": str(out.relative_to(RAW_DIR)), "total_evidence_items": len(all_items), "by_gene": by_gene, "sha256": sha256_file(out), "bytes": out.stat().st_size}


def main() -> None:
    print("=== Ten-Gene Hereditary Breast Cancer VUS Audit Stage 1B: gnomAD final + BRCA Exchange ENIGMA + ClinGen eRepo + CIViC ===", flush=True)
    gnomad_res = [fetch_gnomad_gene(g) for g in GENES_10]
    enigma_res = fetch_brca_exchange_enigma()
    clingen_res = fetch_clingen_erepo()
    civic_res = fetch_civic_10genes()

    manifest = {
        "gnomad_v41": gnomad_res,
        "brca_exchange_enigma": enigma_res,
        "clingen_erepo": clingen_res,
        "civic": civic_res,
    }
    (RAW_DIR / "ancillary_sources_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("[DONE] Stage 1B complete!", flush=True)


if __name__ == "__main__":
    main()
