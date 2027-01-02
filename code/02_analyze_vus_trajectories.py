#!/usr/bin/env python3
"""
Ten-Gene Hereditary Breast Cancer VUS Audit
Master Python + R 4.5.3 Analytical Engine:
  Axis 1: 11-Year (2015-02..2026-12, 25 Semi-Annual Snapshots) 10-Gene Germline ClinVar Census
          + RAD51D/RAD51L3-RFFL Readthrough Bug Audit (historical & live E-utilities)
  Axis 2: Strict T0-Anchored Multi-State Competing-Risk VUS Reclassification Engine
          (State 0: Persistent VUS, 1: LP/P Upgrade, 2: LB/B Downgrade, 3: Conflicting)
          + Re-Reclassification Oscillation + Multiverse (>=2-Star, Incident, Missense)
  Axis 3: Monthly Submitter-Level Resolution Panel (submission_summary_10genes.tsv.gz, 143 months)
          + Single-Lab Bulk-Upload Spike Detection -> R 4.5.3 Staggered DiD & Newey-West ITS
  Axis 4: Cross-Ancestry Genetic Testing Inequity Anchored to gnomAD final (807,162 Individuals,
          8 Ancestries) — Unbiased Population VUS Carrier Burden, Fine-Gray Ancestry Lag,
          and Immediately Actionable ClinGen BA1/BS1 'BA1/BS1 Review VUS' Clinical Re-Curation Catalog
  Axis 5: 3-Star Expert-Panel Gold-Standard External Validation (BRCA Exchange ENIGMA 7,496 +
          ClinGen eRepo 936 ACMG Evidence-Code Dissection) + CIViC Clinical Actionability
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import re
import subprocess
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
SNAP_DIR = RAW_DIR / "clinvar_snapshots"
GNOMAD_DIR = RAW_DIR / "gnomad_v41"
ENIGMA_DIR = RAW_DIR / "brca_exchange"
CLINGEN_DIR = RAW_DIR / "clingen_erepo"
CIVIC_DIR = RAW_DIR / "civic"
RES_DIR = BASE_DIR / "_WORK" / "03_results"
R_IN_DIR = RES_DIR / "r_inputs"
VER_DIR = BASE_DIR / "_WORK" / "06_verification"
for d in (RES_DIR, R_IN_DIR, VER_DIR):
    d.mkdir(parents=True, exist_ok=True)

GENES_10 = ["BRCA1", "BRCA2", "PALB2", "TP53", "CDH1", "CHEK2", "ATM", "RAD51C", "RAD51D", "BARD1"]
HIGH_PEN_GENES = {"BRCA1", "BRCA2", "PALB2", "TP53", "CDH1"}
MOD_PEN_GENES = {"CHEK2", "ATM", "RAD51C", "RAD51D", "BARD1"}
GENE_ID_TO_SYM = {
    "672": "BRCA1", "675": "BRCA2", "79728": "PALB2", "7157": "TP53", "999": "CDH1",
    "11200": "CHEK2", "472": "ATM", "5889": "RAD51C", "5892": "RAD51D", "580": "BARD1",
}
SPLIT_RE = re.compile(r"[;,:|\s]+")
ANCESTRIES_8 = ["nfe", "eas", "afr", "sas", "amr", "fin", "asj", "mid"]
CONTINENTAL_5 = ["nfe", "eas", "afr", "sas", "amr"]
FOUNDER_OTHER_3 = ["fin", "asj", "mid"]


def exact_whiffin_faf95(ac: int, an: int) -> float:
    """
    Exact Whiffin / gnomAD one-sided 95% lower Poisson Filtering Allele Frequency (FAF95;
    Whiffin et al., Genet Med 2017, PMID 28518168).
    Defined as the allele frequency f such that P(Poisson(f * AN) >= AC) = 0.05,
    which solves analytically via the Gamma quantile identity: f = Gamma^{-1}(0.05; k=AC) / AN.
    Strictly returns 0.0 for singletons (AC < 2) or low-coverage groups (AN < 200).
    """
    if ac < 2 or an < 200:
        return 0.0
    return float(stats.gamma.ppf(0.05, a=float(ac)) / float(an))

# Published ClinGen VCEP / Whiffin penetrance-calibrated Popmax FAF95 thresholds
VCEP_THRESHOLDS: dict[str, tuple[float, float, str]] = {
    "BRCA1":  (0.001, 0.0001, "ENIGMA/ClinGen BRCA1 VCEP v1.1"),
    "BRCA2":  (0.001, 0.0001, "ENIGMA/ClinGen BRCA2 VCEP v1.1"),
    "PALB2":  (0.001, 0.0001, "ClinGen HBOP PALB2 VCEP v1.0"),
    "TP53":   (0.001, 0.0003, "ClinGen TP53 VCEP v2.0"),
    "CDH1":   (0.002, 0.0010, "ClinGen CDH1 VCEP v3.1"),
    "ATM":    (0.005, 0.0005, "ClinGen HBOP ATM VCEP v1.3"),
    "CHEK2":  (0.005, 0.0005, "Whiffin/HBOP moderate-penetrance"),
    "RAD51C": (0.005, 0.0005, "Whiffin/HBOP moderate-penetrance"),
    "RAD51D": (0.005, 0.0005, "Whiffin/HBOP moderate-penetrance"),
    "BARD1":  (0.005, 0.0005, "Whiffin/HBOP moderate-penetrance"),
}

# Policy release year-months (for staggered DiD & ITS)
VCEP_RELEASE_YM = {
    "CDH1": "2018-11",
    "TP53": "2021-01",
    "ATM": "2023-07",
    "PALB2": "2023-09",
    "BRCA1": "2023-11",
    "BRCA2": "2023-11",
}
MAVE_RELEASE_YM = {
    "BRCA1": "2018-10",   # Findlay et al. Nature 2018 SGE
    "TP53": "2018-10",    # Giacomelli et al. Nat Genet 2018
    "RAD51C": "2024-09",  # Olvera-Leon et al. Cell 2024 SGE
    "BRCA2": "2025-01",   # Huang et al. Nature 2025 SGE/HDR
}

SNAPSHOT_YMS = [
    "2015-02", "2015-06", "2015-12",
    "2016-06", "2016-12", "2017-06", "2017-12", "2018-06", "2018-12",
    "2019-06", "2019-12", "2020-06", "2020-12", "2021-06", "2021-12",
    "2022-06", "2022-12", "2023-06", "2023-12", "2024-06", "2024-12",
    "2025-06", "2025-12", "2026-06", "2026-12",
]


def ym_to_months(ym: str) -> int:
    y, m = ym.split("-")
    return int(y) * 12 + int(m)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int) -> tuple[float, float, float]:
    if n <= 0:
        return 0.0, 0.0, 0.0
    p = k / n
    z = 1.959963984540054
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return p * 100.0, max(0.0, center - half) * 100.0, min(1.0, center + half) * 100.0


def map_single_gene(gene_id: str, gene_sym: str, name: str) -> tuple[str | None, bool, bool]:
    """
    Map a ClinVar row strictly to one of our 10 NCCN genes, separating multi-gene structural CNVs
    while explicitly fixing the RAD51D / RAD51L3-RFFL readthrough overlap!
    Returns (assigned_gene_or_None, is_multigene_cnv, is_rad51d_readthrough_rescued).
    """
    gid = gene_id.strip()
    gsym = gene_sym.strip()
    tokens = [t for t in SPLIT_RE.split(gsym) if t and t != "-"]
    non_rt = [t for t in tokens if t != "RAD51L3-RFFL"]

    # Explicit RAD51D readthrough rescue (covers 2015 GeneID=-1/GeneSymbol='-', 2016 'RAD51D;RAD51L3-RFFL', and 2017-2026 GeneID=5892!)
    if (
        gid == "5892"
        or ("RAD51D" in tokens and set(non_rt) == {"RAD51D"})
        or (len(non_rt) <= 1 and ("NM_002878" in name or "(RAD51D)" in name))
    ):
        rescued = (gsym != "RAD51D")
        return "RAD51D", False, rescued

    # Multi-gene structural CNV spanning unrelated genes -> exclude from single-gene germline census
    if len(set(non_rt)) > 1:
        return None, True, False

    if gid in GENE_ID_TO_SYM:
        return GENE_ID_TO_SYM[gid], False, False
    if len(non_rt) == 1 and non_rt[0] in GENES_10:
        return non_rt[0], False, False
    return None, False, False


def classify_clinsig(raw: str) -> str:
    s = (raw or "").strip().lower()
    if not s or s in ("-", "not provided", "no interpretation for the single variant", "no classification for the single variant"):
        return "None"
    if "conflicting" in s:
        return "Conflicting"
    has_p = "pathogenic" in s
    has_b = "benign" in s
    has_u = "uncertain" in s
    if has_p and not has_b and not has_u:
        return "LPP"
    if has_b and not has_p and not has_u:
        return "LBB"
    if has_u and not has_p and not has_b:
        return "VUS"
    if has_p and has_u:
        return "Conflicting"
    if has_b and has_u:
        return "Conflicting"
    return "Other"


def review_stars(raw: str) -> int:
    s = (raw or "").strip().lower()
    if "practice guideline" in s:
        return 4
    if "reviewed by expert panel" in s:
        return 3
    if "multiple submitters, no conflicts" in s:
        return 2
    if "single submitter" in s or "conflicting" in s:
        return 1
    return 0


def classify_mol_consequence(vtype: str, name: str) -> str:
    nm = name or ""
    vt = (vtype or "").lower()
    if "fs" in nm or "Ter)" in nm or "*)" in nm or re.search(r"p\.[A-Z][a-z]{2}\d+\*", nm):
        return "Truncating_LoF"
    if re.search(r"c\.\d+[+-][12](?!\d)", nm) or re.search(r"c\.-\d+[+-][12](?!\d)", nm):
        return "Splice_Canonical"
    if "(p." in nm and ("=)" in nm or re.search(r"p\.([A-Z][a-z]{2})\d+\1\)", nm)):
        return "Synonymous"
    if re.search(r"p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}\)", nm):
        return "Missense"
    if "del)" in nm or "ins)" in nm or "dup)" in nm or "delins" in nm:
        if "p." in nm and "fs" not in nm:
            return "InFrame_Indel"
        if "deletion" in vt or "duplication" in vt or "indel" in vt:
            return "Truncating_LoF"
    if re.search(r"c\.\d+[+-]\d+", nm) or "c.-" in nm or "c.*" in nm:
        return "Intronic_UTR"
    if "copy number" in vt or "deletion" in vt or "duplication" in vt:
        return "Truncating_LoF"
    return "Intronic_UTR"


def audit_rad51d_eutils_live() -> dict[str, Any]:
    """Live-verify and cache NCBI E-utilities RAD51D single_gene[prop] trap for Figure S2A."""
    out_p = RAW_DIR / "clinvar_rad51d_eutils_audit.json"
    if out_p.exists() and out_p.stat().st_size > 100:
        return json.loads(out_p.read_text(encoding="utf-8"))
    ua = {"User-Agent": "HereditaryBreastVUSAudit/1.0 (mailto:guzhangyuan1995@163.com)"}
    queries = {
        "rad51d_all_germline": "RAD51D[gene] AND germline[prop]",
        "rad51d_single_gene_trap": "RAD51D[gene] AND single_gene[prop]",
        "rad51d_all": "RAD51D[gene]",
        "rad51d_vus_all": "RAD51D[gene] AND \"clinsig vus\"[prop]",
        "rad51d_vus_single_gene_trap": "RAD51D[gene] AND single_gene[prop] AND \"clinsig vus\"[prop]",
    }
    res: dict[str, Any] = {}
    for k, q in queries.items():
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "clinvar", "term": q, "retmax": "0", "retmode": "json"})
        try:
            req = urllib.request.Request(url, headers=ua)
            with urllib.request.urlopen(req, timeout=20) as resp:
                j = json.loads(resp.read().decode("utf-8"))
            res[k] = int((j.get("esearchresult") or {}).get("count", 0))
        except Exception as exc:
            res[k] = None
            res[f"{k}_err"] = str(exc)
    out_p.write_text(json.dumps(res, indent=2), encoding="utf-8")
    return res


def parse_snapshot(ym: str) -> tuple[dict[str, dict[str, Any]], dict[str, int]]:
    """
    Parse one semi-annual ClinVar 10-gene snapshot into a deduplicated AlleleID dict
    (permanent cross-version primary key across ALL 25 snapshots 2015-02..2026-12, including
    2016-12..2017-12 where NCBI temporarily omitted VariationID; strictly single-gene germline;
    prefers GRCh38 over GRCh37).
    """
    p = SNAP_DIR / f"clinvar_10genes_{ym}.tsv.gz"
    best: dict[str, dict[str, Any]] = {}
    audit_counts = {
        "raw_rows": 0,
        "excluded_multigene_cnv": 0,
        "excluded_somatic_only": 0,
        "excluded_no_germline_sig": 0,
        "rad51d_naive_vids": 0,
        "rad51d_fixed_vids": 0,
    }
    rad51d_naive_set: set[str] = set()
    rad51d_fixed_set: set[str] = set()

    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = [c.lstrip("#") for c in fh.readline().rstrip("\r\n").split("\t")]
        idx = {c: i for i, c in enumerate(hdr)}
        i_vid = idx.get("VariationID", idx.get("VariantID", -1))
        i_aid = idx.get("AlleleID", 0)
        i_type = idx.get("Type", -1)
        i_name = idx.get("Name", -1)
        i_gid = idx.get("GeneID", -1)
        i_gsym = idx.get("GeneSymbol", -1)
        i_cs = idx.get("ClinicalSignificance", -1)
        i_rs = idx.get("ReviewStatus", -1)
        i_ns = idx.get("NumberSubmitters", -1)
        i_os = idx.get("OriginSimple", idx.get("Origin", -1))
        i_asm = idx.get("Assembly", -1)
        i_chr = idx.get("Chromosome", -1)
        i_pvcf = idx.get("PositionVCF", -1)
        i_rvcf = idx.get("ReferenceAlleleVCF", -1)
        i_avcf = idx.get("AlternateAlleleVCF", -1)
        i_start = idx.get("Start", -1)
        i_ref = idx.get("ReferenceAllele", -1)
        i_alt = idx.get("AlternateAllele", -1)
        i_le = idx.get("LastEvaluated", -1)

        for line in fh:
            audit_counts["raw_rows"] += 1
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(i_aid, i_gid, i_gsym, i_cs):
                continue
            aid = parts[i_aid].strip()
            if not aid or aid == "-":
                continue
            vid = parts[i_vid].strip() if (i_vid >= 0 and len(parts) > i_vid) else ""
            gene, is_multi, is_rt = map_single_gene(parts[i_gid], parts[i_gsym], parts[i_name] if i_name >= 0 else "")
            if is_multi:
                audit_counts["excluded_multigene_cnv"] += 1
                continue
            if gene is None:
                continue

            orig = (parts[i_os] if i_os >= 0 else "").strip().lower()
            if orig == "somatic":
                audit_counts["excluded_somatic_only"] += 1
                continue

            cs_raw = parts[i_cs] if i_cs >= 0 else ""
            state = classify_clinsig(cs_raw)
            if state == "None":
                audit_counts["excluded_no_germline_sig"] += 1
                continue

            if gene == "RAD51D":
                rad51d_fixed_set.add(aid)
                if not is_rt:
                    rad51d_naive_set.add(aid)

            asm = parts[i_asm].strip() if i_asm >= 0 else ""
            asm_rank = 2 if asm == "GRCh38" else (1 if asm == "GRCh37" else 0)
            prev = best.get(aid)
            if prev is not None and prev["asm_rank"] >= asm_rank:
                continue

            # Build GRCh38 gnomAD-compatible key chr-pos-ref-alt when available
            gkey = ""
            if asm == "GRCh38" and i_chr >= 0:
                ch = parts[i_chr].strip()
                pos = (parts[i_pvcf].strip() if i_pvcf >= 0 else "") or (parts[i_start].strip() if i_start >= 0 else "")
                ref = (parts[i_rvcf].strip() if i_rvcf >= 0 else "") or (parts[i_ref].strip() if i_ref >= 0 else "")
                alt = (parts[i_avcf].strip() if i_avcf >= 0 else "") or (parts[i_alt].strip() if i_alt >= 0 else "")
                if ch and pos and pos != "-1" and ref not in ("", "na", "-") and alt not in ("", "na", "-"):
                    gkey = f"{ch}-{pos}-{ref}-{alt}"

            ns_str = parts[i_ns].strip() if i_ns >= 0 else "0"
            n_sub = int(ns_str) if ns_str.isdigit() else 0
            best[aid] = {
                "vid": vid,
                "aid": aid,
                "gene": gene,
                "state": state,
                "cs_raw": cs_raw,
                "stars": review_stars(parts[i_rs] if i_rs >= 0 else ""),
                "n_sub": n_sub,
                "name": parts[i_name] if i_name >= 0 else "",
                "vtype": parts[i_type] if i_type >= 0 else "",
                "mol_class": classify_mol_consequence(parts[i_type] if i_type >= 0 else "", parts[i_name] if i_name >= 0 else ""),
                "asm_rank": asm_rank,
                "gkey": gkey,
                "last_eval": parts[i_le].strip() if i_le >= 0 else "",
                "rad51d_rt": is_rt,
            }

    audit_counts["rad51d_naive_vids"] = len(rad51d_naive_set)
    audit_counts["rad51d_fixed_vids"] = len(rad51d_fixed_set)
    return best, audit_counts


def load_gnomad_v41() -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    print("[AXIS 4A] Loading all 10 NCCN genes from gnomAD final (807,162 individuals, 8 ancestries, QC-PASS only)...", flush=True)
    gmap: dict[str, dict[str, Any]] = {}
    gene_counts: dict[str, int] = {}
    qc_audit = {"total_raw_variants": 0, "qc_pass_variants": 0, "qc_failed_all_datasets_excluded": 0, "qc_pass_with_flags": 0}
    for g in GENES_10:
        with gzip.open(GNOMAD_DIR / f"gnomad_v41_{g}.json.gz", "rt", encoding="utf-8") as fh:
            obj = json.load(fh)
        vs = obj.get("variants", [])
        gene_counts[g] = len(vs)
        for v in vs:
            qc_audit["total_raw_variants"] += 1
            vid = v["variant_id"]
            flags = [str(fl) for fl in (v.get("flags") or []) if fl]
            ex = v.get("exome")
            gn = v.get("genome")
            # Strictly keep ONLY QC-PASS datasets (filters == []) per ClinGen SVI rules!
            pass_srcs = []
            if isinstance(ex, dict) and len(ex.get("filters") or []) == 0:
                pass_srcs.append(ex)
            if isinstance(gn, dict) and len(gn.get("filters") or []) == 0:
                pass_srcs.append(gn)
            if not pass_srcs:
                qc_audit["qc_failed_all_datasets_excluded"] += 1
                continue

            qc_audit["qc_pass_variants"] += 1
            if flags:
                qc_audit["qc_pass_with_flags"] += 1

            ac_tot = sum(int(src.get("ac") or 0) for src in pass_srcs)
            an_tot = sum(int(src.get("an") or 0) for src in pass_srcs)
            af_tot = (ac_tot / an_tot) if an_tot > 0 else 0.0

            pop_ac: dict[str, int] = defaultdict(int)
            pop_an: dict[str, int] = defaultdict(int)
            for src in pass_srcs:
                for p in src.get("populations") or []:
                    pid = (p.get("id") or "").lower()
                    if pid in ANCESTRIES_8:
                        pop_ac[pid] += int(p.get("ac") or 0)
                        pop_an[pid] += int(p.get("an") or 0)

            pop_af = {a: (pop_ac[a] / pop_an[a]) if pop_an[a] > 0 else None for a in ANCESTRIES_8}

            # Exact Whiffin/gnomAD final joint QC-PASS one-sided 95% Poisson FAF95 per ancestry
            # Primary ClinGen SVI Popmax FAF95 is evaluated strictly across the 5 non-bottlenecked
            # continental genetic ancestry groups (NFE, EAS, AFR, SAS, AMR; excluding founder FIN/ASJ/MID).
            pop_faf95 = {a: exact_whiffin_faf95(pop_ac[a], pop_an[a]) for a in ANCESTRIES_8}

            cont_faf_cands = [(pop_faf95[a], a) for a in CONTINENTAL_5 if pop_faf95[a] > 0.0]
            if cont_faf_cands:
                cont_faf_cands.sort(key=lambda x: x[0], reverse=True)
                popmax_faf95, popmax_faf_anc = cont_faf_cands[0]
            else:
                popmax_faf95, popmax_faf_anc = 0.0, ""

            all8_faf_cands = [(pop_faf95[a], a) for a in ANCESTRIES_8 if pop_faf95[a] > 0.0]
            if all8_faf_cands:
                all8_faf_cands.sort(key=lambda x: x[0], reverse=True)
                all8_popmax_faf95, all8_popmax_faf_anc = all8_faf_cands[0]
            else:
                all8_popmax_faf95, all8_popmax_faf_anc = 0.0, ""

            # Assign highest-frequency ancestry among 8 ancestries (and continental 5) with AN >= 200 and AC >= 1
            valid_ancs = [(pop_af[a], a) for a in ANCESTRIES_8 if pop_an[a] >= 200 and pop_ac[a] >= 1]
            if valid_ancs:
                valid_ancs.sort(key=lambda x: x[0], reverse=True)
                max_af, max_anc = valid_ancs[0]
            else:
                max_af, max_anc = af_tot, "unassigned"

            valid_c5 = [(pop_af[a], a) for a in CONTINENTAL_5 if pop_an[a] >= 200 and pop_ac[a] >= 1]
            if valid_c5:
                valid_c5.sort(key=lambda x: x[0], reverse=True)
                max_af_c5, max_anc_c5 = valid_c5[0]
            else:
                max_af_c5, max_anc_c5 = af_tot, "unassigned"

            gmap[vid] = {
                "gene": g,
                "flags": flags,
                "ac": ac_tot,
                "an": an_tot,
                "af": af_tot,
                "pop_ac": dict(pop_ac),
                "pop_an": dict(pop_an),
                "pop_af": pop_af,
                "pop_faf95": pop_faf95,
                "popmax_faf95": popmax_faf95,
                "popmax_faf_anc": popmax_faf_anc,
                "all8_popmax_faf95": all8_popmax_faf95,
                "all8_popmax_faf_anc": all8_popmax_faf_anc,
                "max_af": max_af,
                "popmax_anc": max_anc,
                "max_af_c5": max_af_c5,
                "popmax_anc_c5": max_anc_c5,
            }
    summary = {
        "total_gnomad_variants_10genes": qc_audit["total_raw_variants"],
        "qc_pass_gnomad_variants_10genes": qc_audit["qc_pass_variants"],
        "qc_failed_all_datasets_excluded": qc_audit["qc_failed_all_datasets_excluded"],
        "qc_pass_with_flags": qc_audit["qc_pass_with_flags"],
        "by_gene": gene_counts,
    }
    print(f"  Loaded {len(gmap):,} QC-PASS GRCh38 gnomAD final variants across 10 genes ({qc_audit['qc_failed_all_datasets_excluded']:,} QC-failed sites excluded).", flush=True)
    return gmap, summary


def build_monthly_resolution_panel(
    snap_states: dict[str, dict[str, dict[str, Any]]],
    vid_gene: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Parse submission_summary_10genes.tsv.gz to build an exact 143-month (2015-02..2026-12)
    gene-by-month definitive-resolution velocity panel + single-lab bulk-upload spike audit!
    """
    print("[AXIS 3] Parsing submission_summary_10genes.tsv.gz for 143-month ITS/DiD & bulk-upload audit...", flush=True)
    sub_p = SNAP_DIR / "submission_summary_10genes.tsv.gz"

    # Interpolate at-risk VUS per gene-month from the 25 semi-annual snapshots
    snap_vus: dict[str, dict[int, int]] = {g: {} for g in GENES_10}
    for ym in SNAPSHOT_YMS:
        mi = ym_to_months(ym)
        cnt = Counter(r["gene"] for r in snap_states[ym].values() if r["state"] == "VUS")
        for g in GENES_10:
            snap_vus[g][mi] = cnt.get(g, 0)

    def interp_vus(gene: str, m_idx: int) -> float:
        pts = sorted(snap_vus[gene].items())
        if m_idx <= pts[0][0]:
            return float(pts[0][1])
        if m_idx >= pts[-1][0]:
            return float(pts[-1][1])
        for i in range(len(pts) - 1):
            m0, v0 = pts[i]; m1, v1 = pts[i + 1]
            if m0 <= m_idx <= m1:
                frac = (m_idx - m0) / max(m1 - m0, 1)
                return v0 + frac * (v1 - v0)
        return float(pts[-1][1])

    # Track per (gene, ym): total definitive (LP/P or LB/B) evaluations, unique resolved VUS variants,
    # submitter concentration (top-submitter share) to flag single-lab bulk-upload spikes!
    mon_re = re.compile(r"([A-Z][a-z]{2})\s+\d{1,2},\s+(20\d{2})")
    iso_re = re.compile(r"(20\d{2})-(\d{2})-\d{2}")
    MON_MAP = {"Jan": 1, "Feb": 2, "Mar": 3, "Apr": 4, "May": 5, "Jun": 6, "Jul": 7, "Aug": 8, "Sep": 9, "Oct": 10, "Nov": 11, "Dec": 12}

    # Pre-identify each ever-VUS VariationID's exact earliest VUS entry month (T0_ym) so pre-T0 submissions are excluded!
    vid_t0_ym: dict[str, str] = {}
    aid_to_vid: dict[str, str] = {}
    for ym in SNAPSHOT_YMS:
        for aid, rec in snap_states[ym].items():
            if rec["vid"]:
                aid_to_vid[aid] = rec["vid"]
    for ym in SNAPSHOT_YMS:
        for aid, rec in snap_states[ym].items():
            if rec["state"] == "VUS":
                v_id = rec["vid"] or aid_to_vid.get(aid, "")
                if v_id and v_id not in vid_t0_ym:
                    vid_t0_ym[v_id] = ym

    gm_def_vids: dict[tuple[str, str], set[str]] = defaultdict(set)
    gm_vus_res_vids: dict[tuple[str, str], set[str]] = defaultdict(set)
    gm_sub_counts: dict[tuple[str, str], Counter] = defaultdict(Counter)
    total_sub_rows = 0
    pre_t0_excluded = 0
    submitter_totals: Counter = Counter()

    with gzip.open(sub_p, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = [c.lstrip("#") for c in fh.readline().rstrip("\r\n").split("\t")]
        idx = {c: i for i, c in enumerate(hdr)}
        i_vid = idx["VariationID"]
        i_cs = idx["ClinicalSignificance"]
        i_de = idx["DateLastEvaluated"]
        i_sub = idx["Submitter"]
        i_rs = idx.get("ReviewStatus", -1)

        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(i_vid, i_cs, i_de, i_sub):
                continue
            vid = parts[i_vid].strip()
            g = vid_gene.get(vid)
            if not g:
                continue
            total_sub_rows += 1
            subm = parts[i_sub].strip()
            submitter_totals[subm] += 1
            st = classify_clinsig(parts[i_cs])
            if st not in ("LPP", "LBB"):
                continue
            de = parts[i_de].strip()
            ym = None
            m1 = mon_re.search(de)
            if m1:
                ym = f"{m1.group(2)}-{MON_MAP.get(m1.group(1), 0):02d}"
            else:
                m2 = iso_re.search(de)
                if m2:
                    ym = f"{m2.group(1)}-{m2.group(2)}"
            if not ym or ym < "2015-02" or ym > "2026-12":
                continue
            gm_def_vids[(g, ym)].add(vid)
            t0_v = vid_t0_ym.get(vid)
            if t0_v is not None:
                if ym >= t0_v:
                    gm_vus_res_vids[(g, ym)].add(vid)
                else:
                    pre_t0_excluded += 1
            gm_sub_counts[(g, ym)][subm] += 1

    # Assemble complete 10-gene x 143-month panel (2015-02..2026-12)
    all_yms: list[str] = []
    for yr in range(2015, 2027):
        for mo in range(1, 13):
            ym = f"{yr}-{mo:02d}"
            if "2015-02" <= ym <= "2026-12":
                all_yms.append(ym)

    rows = []
    for g in GENES_10:
        # Compute gene-level median monthly resolution volume for spike detection
        vols = [len(gm_vus_res_vids[(g, ym)]) for ym in all_yms]
        med_vol = max(float(np.median(vols)), 3.0)
        p95_vol = float(np.percentile(vols, 95))
        for t_idx, ym in enumerate(all_yms, start=1):
            mi = ym_to_months(ym)
            at_risk = interp_vus(g, mi)
            n_res = len(gm_vus_res_vids[(g, ym)])
            n_def = len(gm_def_vids[(g, ym)])
            sc = gm_sub_counts[(g, ym)]
            tot_s = sum(sc.values())
            top_sub, top_cnt = sc.most_common(1)[0] if sc else ("", 0)
            top_share = (top_cnt / tot_s) if tot_s > 0 else 0.0
            # Bulk single-lab upload spike: single lab >50% of assertions AND volume > max(3*median, p95)
            is_spike = int(top_share > 0.50 and n_res > max(3.0 * med_vol, p95_vol) and n_res >= 15)
            rate_1000 = (n_res / at_risk * 1000.0) if at_risk >= 20 else np.nan
            vcep_ym = VCEP_RELEASE_YM.get(g)
            mave_ym = MAVE_RELEASE_YM.get(g)
            vcep_m = ym_to_months(vcep_ym) if vcep_ym else None
            mave_m = ym_to_months(mave_ym) if mave_ym else None
            rows.append({
                "gene": g,
                "penetrance": "High" if g in HIGH_PEN_GENES else "Moderate",
                "ym": ym,
                "t_idx": t_idx,
                "at_risk_vus": round(at_risk, 1),
                "n_vus_resolved_sub": n_res,
                "n_definitive_evals": n_def,
                "res_rate_per_1000_vus_mo": round(rate_1000, 3) if np.isfinite(rate_1000) else np.nan,
                "top_submitter": top_sub,
                "top_submitter_share": round(top_share, 3),
                "is_bulk_spike_month": is_spike,
                "post_vcep_rule": int(vcep_ym is not None and ym >= vcep_ym),
                "post_mave_sge": int(mave_ym is not None and ym >= mave_ym),
                "lead12_vcep": int(vcep_m is not None and (vcep_m - 12) <= mi < vcep_m),
                "lead12_mave": int(mave_m is not None and (mave_m - 12) <= mi < mave_m),
            })

    panel_df = pd.DataFrame(rows)
    panel_df.to_csv(R_IN_DIR / "monthly_gene_resolution_panel.csv", index=False)
    top_submitters = [{"submitter": k, "n_submissions": int(v)} for k, v in submitter_totals.most_common(10)]
    audit = {
        "total_10gene_submissions_parsed": total_sub_rows,
        "pre_t0_submissions_excluded": pre_t0_excluded,
        "n_months_panel": len(all_yms),
        "n_gene_months": len(panel_df),
        "n_bulk_spike_gene_months": int(panel_df["is_bulk_spike_month"].sum()),
        "top_10_submitters": top_submitters,
    }
    print(f"  Parsed {total_sub_rows:,} clinical submissions ({pre_t0_excluded:,} pre-T0 excluded) -> {len(panel_df):,} gene-months ({audit['n_bulk_spike_gene_months']} single-lab spike months flagged).", flush=True)
    return panel_df, audit


def evaluate_expert_benchmarks(
    snap_2026: dict[str, dict[str, Any]],
    snap_2021: dict[str, dict[str, Any]],
    snap_2015: dict[str, dict[str, Any]],
    snap_2016: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """
    Axis 5: Prospective & Cross-Sectional External Validation against:
      (1) BRCA Exchange ENIGMA (5,089 unique GRCh38 BRCA1/2 3-star expert-panel variants, deduplicated
          from 7,496 API curation rows) — traced via permanent AlleleID back to strictly pre-ENIGMA
          2015-02 ClinVar 2-star & 1-star community assertions (zero expert-panel leakage!) + 2026-12 concordance!
      (2) ClinGen eRepo (936 10-gene VCEP 3-star curations + exact ACMG/AMP evidence-code dissection)
          tested prospectively against 2021-12 ClinVar 2-star community consensus!
      (3) CIViC clinical PARPi/platinum breast cancer actionability (333 10-gene items).
    """
    print("[AXIS 5] Cross-validating ClinVar consensus vs BRCA Exchange ENIGMA, ClinGen eRepo & CIViC...", flush=True)
    gkey_2026 = {r["gkey"]: r for r in snap_2026.values() if r["gkey"]}

    # 1. BRCA Exchange ENIGMA — strictly deduplicate by unique GRCh38 coordinate (5,089 unique variants!)
    with gzip.open(ENIGMA_DIR / "enigma_variants_all.json.gz", "rt", encoding="utf-8") as fh:
        ej = json.load(fh)
    coord_re = re.compile(r"chr([0-9XY]+):g\.(\d+):([ACGT]+)>([ACGT]+)", re.I)
    unique_enigma: dict[str, dict[str, Any]] = {}
    for row in ej["data"]:
        hg38 = str(row.get("Genomic_Coordinate_hg38") or "")
        m = coord_re.search(hg38)
        if m:
            gk = f"{m.group(1)}-{m.group(2)}-{m.group(3)}-{m.group(4)}"
        else:
            ch = str(row.get("Chr") or "").replace("chr", "")
            pos = str(row.get("Pos") or "")
            ref = str(row.get("Ref") or "")
            alt = str(row.get("Alt") or "")
            gk = f"{ch}-{pos}-{ref}-{alt}" if (ch and pos and ref and alt) else ""
        if gk and gk not in unique_enigma:
            unique_enigma[gk] = row

    enigma_matched_2026 = 0
    enigma_2026_eval = {"tp_lpp": 0, "fp_lpp": 0, "tn_lbb": 0, "fn_lbb": 0, "clinvar_still_vus": 0, "clinvar_conflicting": 0, "total_ge2star_definitive": 0}
    enigma_2015_2star = {"tp_lpp": 0, "fp_lpp": 0, "tn_lbb": 0, "fn_lbb": 0, "n_2star_def": 0, "was_vus_2015_resolved": 0}
    enigma_2015_1star = {"tp_lpp": 0, "fp_lpp": 0, "tn_lbb": 0, "fn_lbb": 0, "n_1star_def": 0}
    enigma_2016_2star = {"tp_lpp": 0, "fp_lpp": 0, "tn_lbb": 0, "fn_lbb": 0, "n_2star_def": 0}
    findlay_overlap = {"n_in_findlay": 0, "enigma_lpp": 0, "enigma_lbb": 0, "enigma_vus": 0}
    enigma_by_class: Counter = Counter()

    for gk, row in unique_enigma.items():
        e_sig = classify_clinsig(row.get("Clinical_significance_ENIGMA") or row.get("Pathogenicity_expert") or "")
        enigma_by_class[e_sig] += 1
        if row.get("Variant_in_Findlay_BRCA1_Ring_Function_Scores"):
            findlay_overlap["n_in_findlay"] += 1
            if e_sig == "LPP": findlay_overlap["enigma_lpp"] += 1
            elif e_sig == "LBB": findlay_overlap["enigma_lbb"] += 1
            elif e_sig == "VUS": findlay_overlap["enigma_vus"] += 1

        cv26 = gkey_2026.get(gk)
        if not cv26:
            continue
        enigma_matched_2026 += 1
        aid = cv26["aid"]

        if e_sig in ("LPP", "LBB"):
            if cv26["state"] == "VUS":
                enigma_2026_eval["clinvar_still_vus"] += 1
            elif cv26["state"] == "Conflicting":
                enigma_2026_eval["clinvar_conflicting"] += 1
            elif cv26["stars"] >= 2 and cv26["state"] in ("LPP", "LBB"):
                enigma_2026_eval["total_ge2star_definitive"] += 1
                if cv26["state"] == "LPP" and e_sig == "LPP": enigma_2026_eval["tp_lpp"] += 1
                elif cv26["state"] == "LPP" and e_sig == "LBB": enigma_2026_eval["fp_lpp"] += 1
                elif cv26["state"] == "LBB" and e_sig == "LBB": enigma_2026_eval["tn_lbb"] += 1
                elif cv26["state"] == "LBB" and e_sig == "LPP": enigma_2026_eval["fn_lbb"] += 1

            # Strictly pre-ENIGMA-promotion 2015-02 ClinVar community validation via permanent AlleleID!
            cv15 = snap_2015.get(aid)
            if cv15:
                if cv15["state"] == "VUS":
                    enigma_2015_2star["was_vus_2015_resolved"] += 1
                elif cv15["stars"] == 2 and cv15["state"] in ("LPP", "LBB"):
                    enigma_2015_2star["n_2star_def"] += 1
                    if cv15["state"] == "LPP" and e_sig == "LPP": enigma_2015_2star["tp_lpp"] += 1
                    elif cv15["state"] == "LPP" and e_sig == "LBB": enigma_2015_2star["fp_lpp"] += 1
                    elif cv15["state"] == "LBB" and e_sig == "LBB": enigma_2015_2star["tn_lbb"] += 1
                    elif cv15["state"] == "LBB" and e_sig == "LPP": enigma_2015_2star["fn_lbb"] += 1
                elif cv15["stars"] == 1 and cv15["state"] in ("LPP", "LBB"):
                    enigma_2015_1star["n_1star_def"] += 1
                    if cv15["state"] == "LPP" and e_sig == "LPP": enigma_2015_1star["tp_lpp"] += 1
                    elif cv15["state"] == "LPP" and e_sig == "LBB": enigma_2015_1star["fp_lpp"] += 1
                    elif cv15["state"] == "LBB" and e_sig == "LBB": enigma_2015_1star["tn_lbb"] += 1
                    elif cv15["state"] == "LBB" and e_sig == "LPP": enigma_2015_1star["fn_lbb"] += 1

            cv16 = snap_2016.get(aid)
            if cv16 and cv16["stars"] == 2 and cv16["state"] in ("LPP", "LBB"):
                enigma_2016_2star["n_2star_def"] += 1
                if cv16["state"] == "LPP" and e_sig == "LPP": enigma_2016_2star["tp_lpp"] += 1
                elif cv16["state"] == "LPP" and e_sig == "LBB": enigma_2016_2star["fp_lpp"] += 1
                elif cv16["state"] == "LBB" and e_sig == "LBB": enigma_2016_2star["tn_lbb"] += 1
                elif cv16["state"] == "LBB" and e_sig == "LPP": enigma_2016_2star["fn_lbb"] += 1

    def _metrics(d: dict[str, int]) -> dict[str, Any]:
        tp, fp, tn, fn = d["tp_lpp"], d["fp_lpp"], d["tn_lbb"], d["fn_lbb"]
        tot = tp + fp + tn + fn
        return {
            **d,
            "concordance_pct": round((tp + tn) / tot * 100.0, 2) if tot else None,
            "ppv_lpp_pct": round(tp / (tp + fp) * 100.0, 2) if (tp + fp) else None,
            "npv_lbb_pct": round(tn / (tn + fn) * 100.0, 2) if (tn + fn) else None,
        }

    # 2. ClinGen eRepo (936 10-gene VCEP 3-star curations + ACMG evidence-code dissection!)
    erepo_rows = list(csv.DictReader(open(CLINGEN_DIR / "clingen_erepo_10genes.tsv", encoding="utf-8"), delimiter="\t"))
    erepo_by_gene: dict[str, Counter] = defaultdict(Counter)
    codes_lpp: Counter = Counter()
    codes_lbb: Counter = Counter()
    codes_vus: Counter = Counter()
    erepo_2021_2star = {"tp_lpp": 0, "fp_lpp": 0, "tn_lbb": 0, "fn_lbb": 0, "n_2star_def": 0, "was_vus_in_2021_resolved_by_vcep": 0}
    erepo_2021_1star = {"tp_lpp": 0, "fp_lpp": 0, "tn_lbb": 0, "fn_lbb": 0, "n_1star_def": 0}

    vid_2021 = {r["vid"]: r for r in snap_2021.values() if r["vid"]}
    for r in erepo_rows:
        if (r.get("Retracted") or "").lower() == "true":
            continue
        g = r["HGNC Gene Symbol"].strip()
        ass = classify_clinsig(r["Assertion"])
        erepo_by_gene[g][ass] += 1
        met_codes = [c.strip().split("_")[0] for c in (r.get("Applied Evidence Codes (Met)") or "").split(",") if c.strip()]
        for c in set(met_codes):
            if ass == "LPP": codes_lpp[c] += 1
            elif ass == "LBB": codes_lbb[c] += 1
            elif ass == "VUS": codes_vus[c] += 1

        vid = (r.get("ClinVar Variation Id") or "").strip()
        cv21 = vid_2021.get(vid)
        if cv21 and ass in ("LPP", "LBB"):
            if cv21["state"] == "VUS":
                erepo_2021_2star["was_vus_in_2021_resolved_by_vcep"] += 1
            elif cv21["stars"] == 2 and cv21["state"] in ("LPP", "LBB"):
                erepo_2021_2star["n_2star_def"] += 1
                if cv21["state"] == "LPP" and ass == "LPP": erepo_2021_2star["tp_lpp"] += 1
                elif cv21["state"] == "LPP" and ass == "LBB": erepo_2021_2star["fp_lpp"] += 1
                elif cv21["state"] == "LBB" and ass == "LBB": erepo_2021_2star["tn_lbb"] += 1
                elif cv21["state"] == "LBB" and ass == "LPP": erepo_2021_2star["fn_lbb"] += 1
            elif cv21["stars"] == 1 and cv21["state"] in ("LPP", "LBB"):
                erepo_2021_1star["n_1star_def"] += 1
                if cv21["state"] == "LPP" and ass == "LPP": erepo_2021_1star["tp_lpp"] += 1
                elif cv21["state"] == "LPP" and ass == "LBB": erepo_2021_1star["fp_lpp"] += 1
                elif cv21["state"] == "LBB" and ass == "LBB": erepo_2021_1star["tn_lbb"] += 1
                elif cv21["state"] == "LBB" and ass == "LPP": erepo_2021_1star["fn_lbb"] += 1

    # 3. CIViC clinical actionability (PARPi / platinum / breast cancer evidence items)
    with gzip.open(CIVIC_DIR / "civic_10genes_evidence.json.gz", "rt", encoding="utf-8") as fh:
        cj = json.load(fh)
    parpi_kw = ("olaparib", "talazoparib", "rucaparib", "niraparib", "veliparib", "parp")
    plat_kw = ("cisplatin", "carboplatin", "platinum")
    civic_summary: dict[str, Any] = {"total_items_10genes": cj["total_evidence_items"], "by_gene": {}}
    for g in GENES_10:
        its_g = [x for x in cj["evidence_items"] if x["queried_gene"] == g]
        n_parpi = sum(1 for x in its_g if any(k in (x.get("therapies") or "").lower() for k in parpi_kw))
        n_plat = sum(1 for x in its_g if any(k in (x.get("therapies") or "").lower() for k in plat_kw))
        n_bc = sum(1 for x in its_g if "breast" in (x.get("disease") or "").lower())
        civic_summary["by_gene"][g] = {"total": len(its_g), "parpi_items": n_parpi, "platinum_items": n_plat, "breast_cancer_items": n_bc}

    return {
        "brca_exchange_enigma": {
            "raw_api_rows": len(ej["data"]),
            "total_unique_enigma_variants": len(unique_enigma),
            "by_enigma_class": dict(enigma_by_class),
            "matched_clinvar_2026_grch38": enigma_matched_2026,
            "clinvar_2026_ge2star_vs_enigma": _metrics(enigma_2026_eval),
            "clinvar_2015_2star_pre_enigma_vs_enigma": _metrics(enigma_2015_2star),
            "clinvar_2015_1star_pre_enigma_vs_enigma": _metrics(enigma_2015_1star),
            "clinvar_2016_2star_pre_enigma_vs_enigma": _metrics(enigma_2016_2star),
            "findlay_sge_overlap": findlay_overlap,
        },
        "clingen_erepo": {
            "total_10gene_curations": sum(sum(c.values()) for c in erepo_by_gene.values()),
            "by_gene": {g: dict(erepo_by_gene[g]) for g in GENES_10},
            "clinvar_2021_2star_community_vs_erepo": _metrics(erepo_2021_2star),
            "clinvar_2021_1star_community_vs_erepo": _metrics(erepo_2021_1star),
            "top_acmg_codes_lpp": [{"code": k, "n": int(v)} for k, v in codes_lpp.most_common(12)],
            "top_acmg_codes_lbb": [{"code": k, "n": int(v)} for k, v in codes_lbb.most_common(12)],
            "top_acmg_codes_vus": [{"code": k, "n": int(v)} for k, v in codes_vus.most_common(10)],
        },
        "civic_actionability": civic_summary,
    }


def main() -> None:
    print("=== Ten-Gene Hereditary Breast Cancer VUS Audit Master Analytical Engine (Python 3.10 + R 4.5.3) ===", flush=True)

    # Live RAD51D E-utilities trap audit
    rad51d_eutils = audit_rad51d_eutils_live()

    # AXIS 1: Parse all 25 semi-annual ClinVar snapshots (2015-02 through 2026-12)
    print("[AXIS 1] Parsing all 25 official semi-annual ClinVar snapshots (2015-02..2026-12)...", flush=True)
    snap_states: dict[str, dict[str, dict[str, Any]]] = {}
    snap_growth: list[dict[str, Any]] = []
    rad51d_time_audit: list[dict[str, Any]] = []
    vid_gene: dict[str, str] = {}

    for ym in SNAPSHOT_YMS:
        st_map, aud = parse_snapshot(ym)
        snap_states[ym] = st_map
        for aid, rec in st_map.items():
            if rec["vid"]:
                vid_gene[rec["vid"]] = rec["gene"]
        c_state = Counter(r["state"] for r in st_map.values())
        c_high = Counter(r["state"] for r in st_map.values() if r["gene"] in HIGH_PEN_GENES)
        c_mod = Counter(r["state"] for r in st_map.values() if r["gene"] in MOD_PEN_GENES)
        n_tot = len(st_map)
        n_vus = c_state["VUS"]
        n_high = sum(c_high.values()); n_mod = sum(c_mod.values())
        snap_growth.append({
            "ym": ym,
            "total": n_tot,
            "vus": n_vus,
            "vus_pct": round(n_vus / max(n_tot, 1) * 100.0, 2),
            "lpp": c_state["LPP"],
            "lbb": c_state["LBB"],
            "conflicting": c_state["Conflicting"],
            "high_pen_total": n_high,
            "high_pen_vus": c_high["VUS"],
            "high_pen_vus_pct": round(c_high["VUS"] / max(n_high, 1) * 100.0, 2),
            "mod_pen_total": n_mod,
            "mod_pen_vus": c_mod["VUS"],
            "mod_pen_vus_pct": round(c_mod["VUS"] / max(n_mod, 1) * 100.0, 2),
            "excluded_somatic_only": aud["excluded_somatic_only"],
            "excluded_multigene_cnv": aud["excluded_multigene_cnv"],
        })
        miss_pct = round((1.0 - aud["rad51d_naive_vids"] / max(aud["rad51d_fixed_vids"], 1)) * 100.0, 2)
        rad51d_time_audit.append({
            "ym": ym,
            "naive_single_symbol_vids": aud["rad51d_naive_vids"],
            "readthrough_fixed_vids": aud["rad51d_fixed_vids"],
            "pct_missed_by_naive": miss_pct,
        })

    # Live 2026-12 10-Gene Census Table (Table 1)
    s26 = snap_states["2026-12"]
    census_2026: dict[str, Any] = {}
    for g in GENES_10:
        recs = [r for r in s26.values() if r["gene"] == g]
        n = len(recs)
        cs = Counter(r["state"] for r in recs)
        mc = Counter(r["mol_class"] for r in recs if r["state"] == "VUS")
        st_cnt = Counter(r["stars"] for r in recs)
        vus_p, vus_lo, vus_hi = wilson_ci(cs["VUS"], n)
        census_2026[g] = {
            "penetrance": "High" if g in HIGH_PEN_GENES else "Moderate",
            "total": n,
            "vus": cs["VUS"],
            "vus_pct": round(vus_p, 2),
            "vus_ci": [round(vus_lo, 2), round(vus_hi, 2)],
            "lpp": cs["LPP"],
            "lpp_pct": round(cs["LPP"] / max(n, 1) * 100.0, 2),
            "lbb": cs["LBB"],
            "lbb_pct": round(cs["LBB"] / max(n, 1) * 100.0, 2),
            "conflicting": cs["Conflicting"],
            "conf_pct": round(cs["Conflicting"] / max(n, 1) * 100.0, 2),
            "star_3plus": st_cnt[3] + st_cnt[4],
            "star_3plus_pct": round((st_cnt[3] + st_cnt[4]) / max(n, 1) * 100.0, 2),
            "star_2": st_cnt[2],
            "vus_missense_pct": round(mc["Missense"] / max(cs["VUS"], 1) * 100.0, 1),
            "vus_synonymous_pct": round(mc["Synonymous"] / max(cs["VUS"], 1) * 100.0, 1),
            "vus_intronic_utr_pct": round(mc["Intronic_UTR"] / max(cs["VUS"], 1) * 100.0, 1),
            "vus_splice_lof_pct": round((mc["Splice_Canonical"] + mc["Truncating_LoF"]) / max(cs["VUS"], 1) * 100.0, 1),
        }

    tot_26 = len(s26)
    vus_26 = sum(1 for r in s26.values() if r["state"] == "VUS")
    print(f"  2026-12 Single-Gene Germline Census: N={tot_26:,} variants, VUS={vus_26:,} ({vus_26/tot_26*100:.1f}%)", flush=True)

    # Load gnomAD final BEFORE Axis 2 so every VUS in competing-risk cohort carries its exact gnomAD final Popmax ancestry!
    gnomad_map, gnomad_summary = load_gnomad_v41()

    # AXIS 2: Strict T0-Anchored Competing-Risk Multi-State VUS Trajectory Table
    print("[AXIS 2] Reconstructing strict T0-anchored 11-year VUS multi-state trajectories...", flush=True)
    # Build per-VariationID chronological trajectory across 25 snapshots
    vid_hist: dict[str, list[tuple[str, str, int]]] = defaultdict(list)
    vid_meta: dict[str, dict[str, Any]] = {}
    for ym in SNAPSHOT_YMS:
        for vid, r in snap_states[ym].items():
            vid_hist[vid].append((ym, r["state"], r["stars"]))
            # Keep latest metadata (best GRCh38 gkey!)
            prev_m = vid_meta.get(vid)
            if prev_m is None:
                vid_meta[vid] = dict(r)
            else:
                if r["gkey"]:
                    prev_m["gkey"] = r["gkey"]
                prev_m["max_stars"] = max(prev_m.get("max_stars", prev_m["stars"]), r["stars"])
                prev_m["final_state"] = r["state"]
                prev_m["final_ym"] = ym

    cr_rows: list[dict[str, Any]] = []
    sankey_counts: Counter = Counter()
    conflict_resolution_audit = {
        "n_first_exit_conflicting": 0,
        "conf_later_lpp": 0,
        "conf_later_lbb": 0,
        "conf_still_conflicting_2026": 0,
        "conf_reverted_vus_2026": 0,
    }
    oscillation_stats = {"n_ever_transitioned": 0, "n_oscillated_any": 0, "n_severe_lpp_lbb_flip": 0, "n_lpp_reverted_vus_or_lbb": 0, "n_excluded_2026_12_zero_fu": 0}
    end_ym_m = ym_to_months("2026-12")

    for vid, traj in vid_hist.items():
        # Find exact T0 = first snapshot where state == "VUS"
        t0_idx = None
        for i, (ym, st, _) in enumerate(traj):
            if st == "VUS":
                t0_idx = i
                break
        if t0_idx is None:
            continue
        t0_ym = traj[t0_idx][0]
        if t0_ym == "2026-12":
            oscillation_stats["n_excluded_2026_12_zero_fu"] += 1
            continue

        t0_m = ym_to_months(t0_ym)
        event_state = 0  # Primary First-Exit 4-State: 0=Persistent VUS, 1=LPP, 2=LBB, 3=Conflicting
        event_m = end_ym_m
        ever_def_state = 0  # Secondary Ever-Definitive 3-State: 0=Never Definitive, 1=Ever LP/P, 2=Ever LB/B
        ever_def_m = end_ym_m
        post_states: list[str] = []
        for ym, st, _ in traj[t0_idx + 1:]:
            post_states.append(st)
            if event_state == 0 and st in ("LPP", "LBB", "Conflicting"):
                event_state = 1 if st == "LPP" else (2 if st == "LBB" else 3)
                event_m = ym_to_months(ym)
            if ever_def_state == 0 and st in ("LPP", "LBB"):
                ever_def_state = 1 if st == "LPP" else 2
                ever_def_m = ym_to_months(ym)

        # Final 2026-12 state for Sankey flow & post-conflict fate audit
        final_st = traj[-1][1]
        sankey_counts[final_st] += 1
        if event_state == 3:
            conflict_resolution_audit["n_first_exit_conflicting"] += 1
            if final_st == "LPP":
                conflict_resolution_audit["conf_later_lpp"] += 1
            elif final_st == "LBB":
                conflict_resolution_audit["conf_later_lbb"] += 1
            elif final_st == "Conflicting":
                conflict_resolution_audit["conf_still_conflicting_2026"] += 1
            elif final_st == "VUS":
                conflict_resolution_audit["conf_reverted_vus_2026"] += 1

        # Oscillation audit (any state reversal after leaving VUS!)
        if event_state != 0:
            oscillation_stats["n_ever_transitioned"] += 1
            uniq_seq = []
            for st in post_states:
                if not uniq_seq or uniq_seq[-1] != st:
                    uniq_seq.append(st)
            # Strip leading VUS before first exit
            while uniq_seq and uniq_seq[0] == "VUS":
                uniq_seq.pop(0)
            if len(uniq_seq) >= 2:
                oscillation_stats["n_oscillated_any"] += 1
            if "LPP" in uniq_seq and "LBB" in uniq_seq:
                oscillation_stats["n_severe_lpp_lbb_flip"] += 1
            if "LPP" in uniq_seq and uniq_seq[-1] in ("VUS", "LBB", "Conflicting"):
                oscillation_stats["n_lpp_reverted_vus_or_lbb"] += 1

        meta = vid_meta[vid]
        g = meta["gene"]
        gk = meta.get("gkey", "")
        gm = gnomad_map.get(gk) if gk else None
        time_yr = max((event_m - t0_m) / 12.0, 0.25)
        ever_def_time_yr = max((ever_def_m - t0_m) / 12.0, 0.25)
        cr_rows.append({
            "vid": vid,
            "gene": g,
            "penetrance": "High" if g in HIGH_PEN_GENES else "Moderate",
            "t0_ym": t0_ym,
            "entry_year": int(t0_ym[:4]) + (int(t0_ym[5:]) - 1) / 12.0,
            "is_incident": int(t0_ym > "2015-02"),
            "time_yr": round(time_yr, 4),
            "event_state": event_state,
            "ever_def_time_yr": round(ever_def_time_yr, 4),
            "ever_def_state": ever_def_state,
            "final_state_2026": final_st,
            "mol_class": meta["mol_class"],
            "max_stars": meta.get("max_stars", meta["stars"]),
            "in_gnomad_v41": int(gm is not None),
            "popmax_anc": gm["popmax_anc"] if gm else "not_in_gnomad",
            "popmax_anc_c5": gm["popmax_anc_c5"] if gm else "not_in_gnomad",
            "popmax_af": round(gm["max_af"], 8) if gm else 0.0,
            "popmax_faf95": round(gm["popmax_faf95"], 8) if gm else 0.0,
        })

    cr_df = pd.DataFrame(cr_rows)
    cr_df.to_csv(R_IN_DIR / "vus_competing_risks.csv", index=False)
    print(
        f"  Longitudinal VUS cohort (T0 <= 2026-06): N={len(cr_df):,} | "
        f"LP/P={(cr_df['event_state']==1).sum():,}, LB/B={(cr_df['event_state']==2).sum():,}, "
        f"Conf={(cr_df['event_state']==3).sum():,}, Persistent={(cr_df['event_state']==0).sum():,} | "
        f"Oscillated={oscillation_stats['n_oscillated_any']:,}",
        flush=True,
    )

    # AXIS 3: Monthly Submitter-Level Resolution Panel (submission_summary_10genes.tsv.gz)
    panel_df, sub_audit = build_monthly_resolution_panel(snap_states, vid_gene)

    # AXIS 4B: gnomAD final Cross-Ancestry Population VUS Carrier Burden & BA1/BS1 Review VUS BA1/BS1 Catalog!
    print("[AXIS 4B] Computing 8-ancestry unbiased VUS carrier burden & ClinGen BA1/BS1 'BA1/BS1 Review VUS' catalog...", flush=True)
    vus_26_recs = [r for r in s26.values() if r["state"] == "VUS"]
    conf_26_recs = [r for r in s26.values() if r["state"] == "Conflicting"]

    # Carrier burden per 1,000 individuals across 8 ancestries (All 10 genes, High-Pen 5, Mod-Pen 5, per gene)
    burden_all = {a: 0.0 for a in ANCESTRIES_8}
    burden_high = {a: 0.0 for a in ANCESTRIES_8}
    burden_mod = {a: 0.0 for a in ANCESTRIES_8}
    burden_by_gene: dict[str, dict[str, float]] = {g: {a: 0.0 for a in ANCESTRIES_8} for g in GENES_10}
    prob_none_all = {a: 1.0 for a in ANCESTRIES_8}
    vus_26_in_gnomad = 0
    vus_26_by_popmax_anc: Counter = Counter()
    vus_26_by_popmax_anc_c5: Counter = Counter()

    ba1_bs1_rows: list[dict[str, Any]] = []
    ba1_bs1_sens = {
        "vcep_ba1": 0, "vcep_bs1_only": 0, "vcep_any_ba1_bs1": 0,
        "all8_incl_founder_ba1_bs1": 0,
        "strict_01_001": 0, "conservative_05_01": 0,
        "conflicting_ba1": 0, "conflicting_bs1_only": 0, "conflicting_ba1_bs1": 0,
    }
    conf_ba1_bs1_by_gene: Counter = Counter()
    conf_ba1_bs1_by_anc: Counter = Counter()

    for r in vus_26_recs:
        gm = gnomad_map.get(r["gkey"]) if r["gkey"] else None
        if not gm:
            continue
        vus_26_in_gnomad += 1
        vus_26_by_popmax_anc[gm["popmax_anc"]] += 1
        if gm["popmax_anc_c5"] in CONTINENTAL_5:
            vus_26_by_popmax_anc_c5[gm["popmax_anc_c5"]] += 1
        g = r["gene"]
        is_hi = g in HIGH_PEN_GENES
        for a in ANCESTRIES_8:
            af_a = gm["pop_af"].get(a, 0.0)
            if af_a > 0:
                het_rate = 2.0 * af_a * (1.0 - af_a) + af_a * af_a
                burden_all[a] += het_rate * 1000.0
                burden_by_gene[g][a] += het_rate * 1000.0
                if is_hi:
                    burden_high[a] += het_rate * 1000.0
                else:
                    burden_mod[a] += het_rate * 1000.0
                prob_none_all[a] *= max(0.0, 1.0 - het_rate)

        faf = gm["popmax_faf95"]
        ba1_th, bs1_th, rule_src = VCEP_THRESHOLDS[g]
        if gm["all8_popmax_faf95"] >= bs1_th:
            ba1_bs1_sens["all8_incl_founder_ba1_bs1"] += 1
        if faf >= 0.0001:
            ba1_bs1_sens["strict_01_001"] += 1
        if faf >= 0.001:
            ba1_bs1_sens["conservative_05_01"] += 1
        if faf >= bs1_th:
            rule_triggered = "BA1 (Standalone Benign)" if faf >= ba1_th else "BS1 (Strong Benign)"
            if faf >= ba1_th:
                ba1_bs1_sens["vcep_ba1"] += 1
            else:
                ba1_bs1_sens["vcep_bs1_only"] += 1
            ba1_bs1_sens["vcep_any_ba1_bs1"] += 1
            drv_anc = gm["popmax_faf_anc"] or gm["popmax_anc_c5"]
            ba1_bs1_rows.append({
                "gene": g,
                "penetrance": "High" if is_hi else "Moderate",
                "variation_id": r["vid"],
                "grch38_id": r["gkey"],
                "hgvs_name": r["name"],
                "clinvar_2026_state": "VUS",
                "clinvar_stars": r["stars"],
                "n_submitters": r["n_sub"],
                "mol_class": r["mol_class"],
                "gnomad_qc_flags": ",".join(gm["flags"]) if gm["flags"] else "None",
                "popmax_ancestry": drv_anc,
                "popmax_ac": int(gm["pop_ac"].get(drv_anc, 0)),
                "popmax_an": int(gm["pop_an"].get(drv_anc, 0)),
                "popmax_af": round(gm["pop_af"].get(drv_anc, 0.0), 6),
                "popmax_faf95": round(faf, 6),
                "nfe_af": round(gm["pop_af"].get("nfe", 0.0), 6),
                "eas_af": round(gm["pop_af"].get("eas", 0.0), 6),
                "afr_af": round(gm["pop_af"].get("afr", 0.0), 6),
                "sas_af": round(gm["pop_af"].get("sas", 0.0), 6),
                "amr_af": round(gm["pop_af"].get("amr", 0.0), 6),
                "ba1_threshold": ba1_th,
                "bs1_threshold": bs1_th,
                "acmg_rule_triggered": rule_triggered,
                "vcep_source": rule_src,
                "is_non_nfe_driven": int(drv_anc != "nfe"),
            })

    # Also evaluate 2026-12 Conflicting variants passing ClinGen VCEP BA1/BS1
    for r in conf_26_recs:
        gm = gnomad_map.get(r["gkey"]) if r["gkey"] else None
        if not gm:
            continue
        ba1_th, bs1_th, _ = VCEP_THRESHOLDS[r["gene"]]
        faf = gm["popmax_faf95"]
        if faf >= bs1_th:
            ba1_bs1_sens["conflicting_ba1_bs1"] += 1
            if faf >= ba1_th:
                ba1_bs1_sens["conflicting_ba1"] += 1
            else:
                ba1_bs1_sens["conflicting_bs1_only"] += 1
            conf_ba1_bs1_by_gene[r["gene"]] += 1
            conf_ba1_bs1_by_anc[gm["popmax_faf_anc"]] += 1

    ba1_bs1_df = pd.DataFrame(ba1_bs1_rows).sort_values(["acmg_rule_triggered", "popmax_faf95"], ascending=[True, False]) if ba1_bs1_rows else pd.DataFrame()
    ba1_bs1_df.to_csv(RES_DIR / "ba1_bs1_pure_vus_review_catalog.csv", index=False)

    # Summarize BA1/BS1 Review VUS by gene and by driving ancestry
    z_by_gene = ba1_bs1_df.groupby("gene").size().to_dict() if len(ba1_bs1_df) else {}
    z_by_anc = ba1_bs1_df.groupby("popmax_ancestry").size().to_dict() if len(ba1_bs1_df) else {}
    z_non_nfe_n = int(ba1_bs1_df["is_non_nfe_driven"].sum()) if len(ba1_bs1_df) else 0
    z_non_nfe_pct = round(z_non_nfe_n / max(len(ba1_bs1_df), 1) * 100.0, 1)

    # Carrier burden ratio table (vs NFE reference!)
    nfe_b_all = max(burden_all["nfe"], 1e-9)
    nfe_b_hi = max(burden_high["nfe"], 1e-9)
    nfe_b_mo = max(burden_mod["nfe"], 1e-9)
    ancestry_equity_table = {}
    for a in ANCESTRIES_8:
        ancestry_equity_table[a] = {
            "vus_carrier_per_1000_all10": round(burden_all[a], 2),
            "at_least_1_vus_prob_pct": round((1.0 - prob_none_all[a]) * 100.0, 2),
            "ratio_vs_nfe_all10": round(burden_all[a] / nfe_b_all, 2),
            "vus_carrier_per_1000_high5": round(burden_high[a], 2),
            "ratio_vs_nfe_high5": round(burden_high[a] / nfe_b_hi, 2),
            "vus_carrier_per_1000_mod5": round(burden_mod[a], 2),
            "ratio_vs_nfe_mod5": round(burden_mod[a] / nfe_b_mo, 2),
            "n_vus_popmax_in_anc": int(vus_26_by_popmax_anc.get(a, 0)),
            "n_ba1_bs1_pure_vus_driven_by_anc": int(z_by_anc.get(a, 0)),
            "ba1_bs1_rate_pct_of_anc_vus": round(int(z_by_anc.get(a, 0)) / max(int(vus_26_by_popmax_anc.get(a, 0)), 1) * 100.0, 2),
        }

    # Exact Fisher test comparing non-NFE vs NFE BA1/BS1 Review VUS fraction strictly within the 5 continental ancestries!
    n_c5_tot = sum(vus_26_by_popmax_anc_c5.values())
    n_nfe_vus = int(vus_26_by_popmax_anc_c5.get("nfe", 0))
    n_nfe_z = int(z_by_anc.get("nfe", 0))
    n_non_vus = n_c5_tot - n_nfe_vus
    n_non_z = z_non_nfe_n
    or_z_nonnfe, p_z_nonnfe = stats.fisher_exact([[n_non_z, max(n_non_vus - n_non_z, 0)], [n_nfe_z, max(n_nfe_vus - n_nfe_z, 0)]])
    # Haldane-Anscombe corrected OR when n_nfe_z == 0 (for clean finite reporting alongside exact Fisher P!)
    or_z_haldane = ((n_non_z + 0.5) * (max(n_nfe_vus - n_nfe_z, 0) + 0.5)) / ((max(n_non_vus - n_non_z, 0) + 0.5) * (n_nfe_z + 0.5))

    print(
        f"  2026 VUS mapped to gnomAD final: {vus_26_in_gnomad:,}/{len(vus_26_recs):,} | "
        f"BA1/BS1 Review VUS (VCEP BA1/BS1): {len(ba1_bs1_df):,} (BA1={ba1_bs1_sens['vcep_ba1']}, BS1={ba1_bs1_sens['vcep_bs1_only']}, "
        f"non-NFE-driven={z_non_nfe_pct:.1f}%, OR={or_z_nonnfe:.2f}, P={p_z_nonnfe:.2e})",
        flush=True,
    )

    # AXIS 5: External Validation (ENIGMA + ClinGen eRepo + CIViC)
    expert_val = evaluate_expert_benchmarks(snap_states["2026-12"], snap_states["2021-12"], snap_states["2015-02"], snap_states["2016-06"])

    # RUN R 4.5.3 ENGINE (Aalen-Johansen, Fine-Gray, Gray's Test, DiD & Newey-West ITS!)
    print("[R 4.5.3] Executing 02b_r_mstate_its.R (Aalen-Johansen CIF, Fine-Gray crr, DiD & Newey-West ITS)...", flush=True)
    env = os.environ.copy()
    env["R_LIBS_USER"] = ""
    proc = subprocess.run(["/opt/homebrew/bin/Rscript", str(BASE_DIR / "_WORK/02_code/02b_r_mstate_its.R"), str(RES_DIR)], env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        print("R STDERR:", proc.stderr)
        raise RuntimeError(f"R engine failed: {proc.stderr}")
    print(" ", proc.stdout.strip(), flush=True)
    r_out = json.loads((RES_DIR / "r_mstate_its_results.json").read_text(encoding="utf-8"))

    # Compute clinical upgrade-to-downgrade ratios & recommended re-contact cadence intervals (Figure 5)
    clinical_impact: dict[str, Any] = {}
    for g in GENES_10:
        gj = r_out["by_gene_aj"][g]
        yr5_lpp = gj["yr_5"]["LPP"]["cif_pct"]
        yr5_lbb = gj["yr_5"]["LBB"]["cif_pct"]
        yr10_lpp = gj["yr_10"]["LPP"]["cif_pct"]
        yr10_lbb = gj["yr_10"]["LBB"]["cif_pct"]
        n_lpp = gj["n_lpp"]; n_lbb = gj["n_lbb"]
        upg_share_def = round(n_lpp / max(n_lpp + n_lbb, 1) * 100.0, 1)
        # Annualized upgrade hazard per 1,000 VUS-years
        sub_g = cr_df[cr_df["gene"] == g]
        vus_yrs = float(sub_g["time_yr"].sum())
        ann_upg_1000 = round(n_lpp / max(vus_yrs, 1.0) * 1000.0, 2)
        ann_res_1000 = round((n_lpp + n_lbb) / max(vus_yrs, 1.0) * 1000.0, 2)
        # Re-contact cadence based on 5-yr actionable upgrade CIF & penetrance actionability
        if g in HIGH_PEN_GENES and yr5_lpp >= 1.5:
            cadence = "Every 12–18 months (Active RRM/RRSO/PARPi trigger)"
        elif g in HIGH_PEN_GENES:
            cadence = "Every 18–24 months (High-penetrance surgical/PARPi)"
        else:
            cadence = "Every 24–36 months (MRI surveillance / ovarian risk)"
        clinical_impact[g] = {
            "penetrance": "High" if g in HIGH_PEN_GENES else "Moderate",
            "n_tracked_vus": int(gj["n"]),
            "n_upgraded_lpp": int(n_lpp),
            "n_downgraded_lbb": int(n_lbb),
            "upgrade_share_of_definitive_pct": upg_share_def,
            "downgrade_share_of_definitive_pct": round(100.0 - upg_share_def, 1),
            "yr5_lpp_cif_pct": yr5_lpp,
            "yr5_lbb_cif_pct": yr5_lbb,
            "yr10_lpp_cif_pct": yr10_lpp,
            "yr10_lbb_cif_pct": yr10_lbb,
            "annual_upgrade_per_1000_vus_yr": ann_upg_1000,
            "annual_resolution_per_1000_vus_yr": ann_res_1000,
            "ba1_bs1_pure_vus_count": int(z_by_gene.get(g, 0)),
            "recommended_recontact_cadence": cadence,
        }

    # Build SHA-256 manifest for ALL raw files in _WORK/01_raw_data/
    raw_files = sorted(p for p in RAW_DIR.rglob("*") if p.is_file() and p.name not in ("SHA256SUMS.txt", "raw_data_sha256.json", ".DS_Store"))
    sha_map = {}
    sha_lines = []
    tot_raw_bytes = 0
    for rf in raw_files:
        rel = str(rf.relative_to(RAW_DIR))
        h = sha256_file(rf)
        sz = rf.stat().st_size
        tot_raw_bytes += sz
        sha_map[rel] = {"sha256": h, "bytes": sz}
        sha_lines.append(f"{h}  {rel}")
    (RAW_DIR / "SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n", encoding="utf-8")
    (VER_DIR / "raw_data_sha256.json").write_text(json.dumps(sha_map, indent=2), encoding="utf-8")
    (RES_DIR / "raw_data_sha256.json").write_text(json.dumps(sha_map, indent=2), encoding="utf-8")

    # Lock Python requirements
    pip_out = subprocess.run([os.sys.executable, "-m", "pip", "freeze"], capture_output=True, text=True).stdout
    (RES_DIR / "python_requirements.lock").write_text(pip_out, encoding="utf-8")

    # Freeze master_results.json!
    master = {
        "study_id": "Ten-Gene Hereditary Breast Cancer VUS Audit",
        "provenance": {
            "n_raw_files_locked": len(raw_files),
            "total_raw_bytes": tot_raw_bytes,
            "n_clinvar_semiannual_snapshots": len(SNAPSHOT_YMS),
            "snapshot_date_range": [SNAPSHOT_YMS[0], SNAPSHOT_YMS[-1]],
            "gnomad_v41_summary": gnomad_summary,
            "submission_summary_audit": sub_audit,
        },
        "census_2026_12": {
            "total_single_gene_germline": tot_26,
            "total_vus": vus_26,
            "total_vus_pct": round(vus_26 / max(tot_26, 1) * 100.0, 2),
            "total_lpp": sum(1 for r in s26.values() if r["state"] == "LPP"),
            "total_lbb": sum(1 for r in s26.values() if r["state"] == "LBB"),
            "total_conflicting": sum(1 for r in s26.values() if r["state"] == "Conflicting"),
            "by_gene": census_2026,
            "longitudinal_growth_25_snapshots": snap_growth,
            "rad51d_readthrough_time_audit": rad51d_time_audit,
            "rad51d_live_eutils_audit": rad51d_eutils,
        },
        "longitudinal_vus_trajectories": {
            "n_tracked_vus_cohort": int(len(cr_df)),
            "n_incident_vus": int((cr_df["is_incident"] == 1).sum()),
            "n_prevalent_2015_02_vus": int((cr_df["is_incident"] == 0).sum()),
            "final_2026_sankey_counts": dict(sankey_counts),
            "conflict_resolution_audit": conflict_resolution_audit,
            "oscillation_audit": oscillation_stats,
            "clinical_impact_by_gene": clinical_impact,
        },
        "cross_ancestry_gnomad_v41": {
            "vus_2026_mapped_to_gnomad": vus_26_in_gnomad,
            "vus_2026_mapped_pct": round(vus_26_in_gnomad / max(len(vus_26_recs), 1) * 100.0, 2),
            "ancestry_equity_table": ancestry_equity_table,
            "burden_by_gene_and_ancestry": {g: {a: round(v, 2) for a, v in d.items()} for g, d in burden_by_gene.items()},
            "ba1_bs1_review_summary": {
                "total_vcep_ba1_bs1": len(ba1_bs1_df),
                **ba1_bs1_sens,
                "by_gene": {g: int(z_by_gene.get(g, 0)) for g in GENES_10},
                "by_ancestry": {k: int(v) for k, v in z_by_anc.items()},
                "conflicting_by_gene": {g: int(conf_ba1_bs1_by_gene.get(g, 0)) for g in GENES_10},
                "conflicting_by_ancestry": {k: int(v) for k, v in conf_ba1_bs1_by_anc.items()},
                "non_nfe_driven_n": z_non_nfe_n,
                "non_nfe_driven_pct": z_non_nfe_pct,
                "fisher_c5_nfe_denom": n_nfe_vus,
                "fisher_c5_non_nfe_denom": n_non_vus,
                "fisher_non_nfe_vs_nfe_or": round(float(or_z_nonnfe), 2) if math.isfinite(or_z_nonnfe) else None,
                "fisher_non_nfe_vs_nfe_or_haldane": round(float(or_z_haldane), 2),
                "fisher_non_nfe_vs_nfe_p": float(p_z_nonnfe),
                "top_25_ba1_bs1_pure_vus": ba1_bs1_df.head(25).to_dict(orient="records") if len(ba1_bs1_df) else [],
            },
        },
        "expert_panel_external_validation": expert_val,
        "r_mstate_and_its": r_out,
    }
    (RES_DIR / "master_results.json").write_text(json.dumps(master, indent=2), encoding="utf-8")

    # Print crisp console digest
    print("\n================ TEN-GENE HEREDITARY BREAST CANCER VUS AUDIT EMPIRICAL SUMMARY ================")
    print(f"Raw Public Files Locked: {len(raw_files)} ({tot_raw_bytes/1e6:.2f} MB)")
    print(f"2026-12 10-Gene Germline Census: N={tot_26:,} | VUS={vus_26:,} ({vus_26/tot_26*100:.1f}%) | LP/P={master['census_2026_12']['total_lpp']:,} | LB/B={master['census_2026_12']['total_lbb']:,} | Conf={master['census_2026_12']['total_conflicting']:,}")
    ov = r_out["overall_aj"]
    print(f"Aalen-Johansen Overall (N={ov['n']:,} tracked VUS): 5-yr LP/P={ov['yr_5']['LPP']['cif_pct']}% | LB/B={ov['yr_5']['LBB']['cif_pct']}% | Conf={ov['yr_5']['Conf']['cif_pct']}% || 10-yr LP/P={ov['yr_10']['LPP']['cif_pct']}% | LB/B={ov['yr_10']['LBB']['cif_pct']}% | Conf={ov['yr_10']['Conf']['cif_pct']}%")
    hp = r_out["by_penetrance_aj"]["High"]; mp = r_out["by_penetrance_aj"]["Moderate"]
    print(f"  High-Pen 10-yr: LP/P={hp['yr_10']['LPP']['cif_pct']}%, LB/B={hp['yr_10']['LBB']['cif_pct']}% | Mod-Pen 10-yr: LP/P={mp['yr_10']['LPP']['cif_pct']}%, LB/B={mp['yr_10']['LBB']['cif_pct']}% (Gray LPP P={r_out['gray_test_penetrance']['lpp_p']:.2e}, LBB P={r_out['gray_test_penetrance']['lbb_p']:.2e})")
    for a in ["nfe", "eas", "afr", "sas", "amr", "mid"]:
        ae = ancestry_equity_table[a]
        print(f"  gnomAD final {a.upper():3s}: VUS carrier={ae['vus_carrier_per_1000_all10']:6.1f}/1,000 ({ae['ratio_vs_nfe_all10']:.2f}x NFE) | BA1/BS1 Review VUS={ae['n_ba1_bs1_pure_vus_driven_by_anc']:3d} ({ae['ba1_bs1_rate_pct_of_anc_vus']:.1f}%)")
    if "fine_gray_ancestry" in r_out:
        fg_a = r_out["fine_gray_ancestry"]["definitive_res_adj"]
        print("  Fine-Gray Adj. Definitive Resolution sHR vs NFE:", {k: (v["shr"], round(v["p"], 4)) for k, v in fg_a.items() if k.startswith("anc_")})
    if "did_and_its" in r_out:
        print("  TWFE DiD (Cluster / HC3):", r_out["did_and_its"]["twfe_did_all_cluster"], r_out["did_and_its"]["twfe_did_all_hc3"])
    print("  ENIGMA 2015 pre-expert 2-star concordance:", expert_val["brca_exchange_enigma"]["clinvar_2015_2star_pre_enigma_vs_enigma"])
    print("  ENIGMA 2015 pre-expert 1-star concordance:", expert_val["brca_exchange_enigma"]["clinvar_2015_1star_pre_enigma_vs_enigma"])
    print("  ClinGen eRepo 2021 2-star concordance:", expert_val["clingen_erepo"]["clinvar_2021_2star_community_vs_erepo"])
    if "ever_def_overall_aj" in r_out:
        ed = r_out["ever_def_overall_aj"]
        print(f"  Ever-Definitive Aalen-Johansen (N={ed['n']:,}): 5-yr LP/P={ed['yr_5']['LPP']['cif_pct']}%, LB/B={ed['yr_5']['LBB']['cif_pct']}% | 10-yr LP/P={ed['yr_10']['LPP']['cif_pct']}%, LB/B={ed['yr_10']['LBB']['cif_pct']}% (Resolved={ed['yr_10']['Resolved_pct']}%)")
    if "fine_gray_ever_def_ancestry" in r_out:
        print("  Fine-Gray Ever-Definitive Adj sHR vs NFE:", {k: (v["shr"], round(v["p"], 4)) for k, v in r_out["fine_gray_ever_def_ancestry"]["definitive_res_adj"].items() if k.startswith("anc_")})


if __name__ == "__main__":
    main()
