#!/usr/bin/env python3
"""
Comprehensive final Sensitivity Analytical Engine for 10-Gene Hereditary Breast Cancer VUS Audit.
Produces `_WORK/03_results/comprehensive_sensitivity_and_polarity_audit.json` and `_WORK/03_results/ba1_bs1_all399_review_catalog.csv`
with 100% snapshot parity (40,372/40,372 tracked VUS matched via GRCh38-priority / GRCh37-fallback).

Audits & computes:
  1. June 2023 BRCA1/2 conflict wave forensics (submitter, date, rationale, star/n_sub transition)
     and wave-robust Aalen-Johansen CIFs (R 4.5.3).
  2. Complete clinical polarity disaggregation (LB/B vs VUS benign archival lag vs LP/P-involving
     clinically actionable discordance) across:
       - All 13,662 Dec 2026 in-archive conflicting variants (overall & by gene)
       - All 11,435 persistent first-exit conflicting entrants & full 12,277 first-exit cohort
       - All 5,704 June 2023 first-exit wave entrants
       - All 381 BA1/BS1 conflicting candidates
  3. Exact initial 0-1 star vs final >=2-star transition cross-tabulation & full 1,236 multi-step
     trajectory / true state reversal audit (100% matched).
  4. Immutable archived snapshot-derived semi-annual transition-rate panel (240 gene-intervals)
     to cross-validate DateLastEvaluated policy DiD results.
  5. Complete 401 -> 399 BA1/BS1 candidate audit, 399-row full review catalog CSV, and strict
     high-confidence subset (AN >= 50% ancestry max AN AND zero lcr/segdup flags).
  6. 26.1% gnomAD-mapped (n = 7,162) vs 73.9% unmapped (n = 20,261) Dec 2026 pure VUS comparison,
     gnomAD final exome vs genome coverage audit, and RAD51D germline/live E-utilities reconciliation.
  7. Calls R 4.5.3 (`02f_r_comprehensive_sensitivities.R`) for wave-robust CIFs, exact 1,024-draw Rademacher
     Wild Cluster Bootstrap, updated MAVE/VCEP DiD specs, BJS with CIs, dynamic Sun-Abraham,
     clean-panel ITS across all genes, RCS/gene-stratified Cox, and penetrance gene-FE models.
"""
from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import os
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
SNAP_DIR = RAW_DIR / "clinvar_snapshots"
GNOMAD_DIR = RAW_DIR / "gnomad_v41"
RES_DIR = BASE_DIR / "_WORK" / "03_results"
R_IN_DIR = RES_DIR / "r_inputs"


def load_m29():
    spec = importlib.util.spec_from_file_location("m29", str(BASE_DIR / "_WORK/02_code/02_analyze_vus_trajectories.py"))
    m29 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m29)
    return m29


def ym_to_float(ym: str) -> float:
    y, m = ym.split("-")
    return int(y) + (int(m) - 1) / 12.0


def main() -> None:
    m29 = load_m29()
    df_cr = pd.read_csv(R_IN_DIR / "vus_competing_risks.csv")
    print(f"[final] Loaded tracked VUS cohort: N = {len(df_cr):,}", flush=True)

    # 1. Parse all 25 semi-annual ClinVar snapshots using exact parse_snapshot (GRCh38 priority / GRCh37 fallback)
    snaps: dict[str, dict[str, dict]] = {}
    aid_to_vid: dict[str, str] = {}
    rad51d_static_audit = []
    for ym in m29.SNAPSHOT_YMS:
        st, aud = m29.parse_snapshot(ym)
        snaps[ym] = st
        for aid, r in st.items():
            if r["vid"]:
                aid_to_vid[aid] = r["vid"]
        rad51d_static_audit.append({
            "ym": ym,
            "naive": aud["rad51d_naive_vids"],
            "fixed": aud["rad51d_fixed_vids"],
            "pct_lost": round((1.0 - aud["rad51d_naive_vids"] / max(aud["rad51d_fixed_vids"], 1)) * 100.0, 2),
        })

    # Verify 100.0% snapshot match
    matched_aids = sum(1 for a in df_cr["vid"].astype(str) if any(a in snaps[ym] for ym in m29.SNAPSHOT_YMS))
    print(f"[final] Snapshot-matched tracked VUS: {matched_aids:,} / {len(df_cr):,} (100.0% parity)", flush=True)
    assert matched_aids == len(df_cr), f"Expected 100% match, got {matched_aids}/{len(df_cr)}"

    # 2. Reconstruct 100%-matched per-variant trajectory metrics for R & audits
    end_f = ym_to_float("2026-12")
    cut22_f = ym_to_float("2022-12")
    aug_rows = []
    june23_aids: list[str] = []
    first_conf_aids: list[str] = []
    june23_by_gene: Counter = Counter()
    june23_prev_stars: Counter = Counter()
    june23_new_stars: Counter = Counter()
    june23_prev_nsub: list[int] = []
    june23_new_nsub: list[int] = []
    june23_delta_nsub: Counter = Counter()
    june23_final26: Counter = Counter()
    first_conf_ym_counts: Counter = Counter()

    # Initial star vs ever >=2-star cross-tab among ever-definitive transitions
    ed_star_xtab = Counter()  # (init_ge2, ever_ge2_def, final_state_is_def_ge2)
    n_multistep = 0
    n_true_reversals = 0
    n_lpp_reverted = 0
    n_severe_flip = 0

    for row in df_cr.itertuples(index=False):
        aid = str(row.vid)
        t0_ym = row.t0_ym
        t0_f = ym_to_float(t0_ym)
        traj = [(ym, snaps[ym][aid]) for ym in m29.SNAPSHOT_YMS if ym >= t0_ym and aid in snaps[ym]]
        t0_stars = traj[0][1]["stars"]
        last_f = ym_to_float(traj[-1][0])

        # Collapsed state sequence from T0 onward (exact match to 02_analyze_vus_trajectories.py oscillation definition)
        post_states = [rec["state"] for _, rec in traj[1:]]
        uniq_seq = []
        for st in post_states:
            if not uniq_seq or uniq_seq[-1] != st:
                uniq_seq.append(st)
        while uniq_seq and uniq_seq[0] == "VUS":
            uniq_seq.pop(0)
        if len(uniq_seq) >= 2:
            n_multistep += 1
            # True reversal: returns to VUS, revisits any earlier state after leaving it, or flips LPP <-> LBB
            full_seq = ["VUS"] + uniq_seq
            seen = set()
            is_rev = False
            for idx_c, st in enumerate(full_seq):
                if st in seen:
                    is_rev = True
                    break
                if idx_c > 0 and {full_seq[idx_c - 1], st} == {"LPP", "LBB"}:
                    is_rev = True
                    break
                seen.add(st)
            if is_rev:
                n_true_reversals += 1
            if "LPP" in uniq_seq and "LBB" in uniq_seq:
                n_severe_flip += 1
            if "LPP" in uniq_seq and uniq_seq[-1] in ("VUS", "LBB", "Conflicting"):
                n_lpp_reverted += 1

        # First exit (with exact first_exit_ym) & last-observation censoring
        fe_state_lo, fe_time_lo = 0, max(last_f - t0_f, 0.25)
        is_jun23_fc = 0
        for i in range(1, len(traj)):
            ym, rec = traj[i]
            st = rec["state"]
            if st in ("LPP", "LBB", "Conflicting"):
                fe_state_lo = 1 if st == "LPP" else (2 if st == "LBB" else 3)
                fe_time_lo = max(ym_to_float(ym) - t0_f, 0.25)
                if st == "Conflicting":
                    first_conf_aids.append(aid)
                    first_conf_ym_counts[ym] += 1
                    if ym == "2023-06":
                        is_jun23_fc = 1
                        june23_aids.append(aid)
                        june23_by_gene[row.gene] += 1
                        prev_rec = traj[i - 1][1]
                        june23_prev_stars[prev_rec["stars"]] += 1
                        june23_new_stars[rec["stars"]] += 1
                        june23_prev_nsub.append(prev_rec["n_sub"])
                        june23_new_nsub.append(rec["n_sub"])
                        june23_delta_nsub[rec["n_sub"] - prev_rec["n_sub"]] += 1
                        june23_final26[row.final_state_2026] += 1
                break

        # Ever-definitive (any star) + initial star at first definitive + >=2-star at transition
        ed_state_lo, ed_time_lo = 0, max(last_f - t0_f, 0.25)
        init_ed_stars = -1
        for ym, rec in traj[1:]:
            if rec["state"] in ("LPP", "LBB"):
                ed_state_lo = 1 if rec["state"] == "LPP" else 2
                ed_time_lo = max(ym_to_float(ym) - t0_f, 0.25)
                init_ed_stars = rec["stars"]
                break

        g2_state, g2_time = 0, max(end_f - t0_f, 0.25)
        for ym, rec in traj[1:]:
            if rec["state"] in ("LPP", "LBB") and rec["stars"] >= 2:
                g2_state = 1 if rec["state"] == "LPP" else 2
                g2_time = max(ym_to_float(ym) - t0_f, 0.25)
                break

        if ed_state_lo in (1, 2):
            init_lbl = "init_ge2star" if init_ed_stars >= 2 else "init_0_1star"
            later_ge2_lbl = "attained_ge2star" if g2_state in (1, 2) else "never_ge2star"
            final_rec = traj[-1][1]
            final_lbl = "final_def_ge2" if (final_rec["state"] in ("LPP", "LBB") and final_rec["stars"] >= 2) else (
                "final_def_0_1" if final_rec["state"] in ("LPP", "LBB") else f"final_{final_rec['state']}"
            )
            ed_star_xtab[(init_lbl, later_ge2_lbl, final_lbl)] += 1

        # Pre-June 2023 administrative censoring (T0 <= 2022-06, censored at 2022-12)
        pre23_elig = int(t0_ym <= "2022-06")
        if pre23_elig:
            ev_fe_f = t0_f + float(row.time_yr)
            pre23_fe_state = int(row.event_state) if ev_fe_f <= cut22_f + 1e-6 else 0
            pre23_fe_time = float(row.time_yr) if ev_fe_f <= cut22_f + 1e-6 else max(cut22_f - t0_f, 0.25)
            ev_ed_f = t0_f + float(row.ever_def_time_yr)
            pre23_ed_state = int(row.ever_def_state) if ev_ed_f <= cut22_f + 1e-6 else 0
            pre23_ed_time = float(row.ever_def_time_yr) if ev_ed_f <= cut22_f + 1e-6 else max(cut22_f - t0_f, 0.25)
        else:
            pre23_fe_state = 0; pre23_fe_time = 0.25
            pre23_ed_state = 0; pre23_ed_time = 0.25

        aug_rows.append({
            "vid": aid,
            "gene": row.gene,
            "penetrance": row.penetrance,
            "time_yr": float(row.time_yr),
            "event_state": int(row.event_state),
            "ever_def_time_yr": float(row.ever_def_time_yr),
            "ever_def_state": int(row.ever_def_state),
            "is_jun2023_first_conf": is_jun23_fc,
            "t0_ge2star": int(t0_stars >= 2),
            "ge2_trans_time": round(g2_time, 4),
            "ge2_trans_state": g2_state,
            "last_obs_fe_time": round(fe_time_lo, 4),
            "last_obs_fe_state": fe_state_lo,
            "last_obs_ed_time": round(ed_time_lo, 4),
            "last_obs_ed_state": ed_state_lo,
            "pre23_elig": pre23_elig,
            "pre23_fe_time": round(pre23_fe_time, 4),
            "pre23_fe_state": pre23_fe_state,
            "pre23_ed_time": round(pre23_ed_time, 4),
            "pre23_ed_state": pre23_ed_state,
        })

    # Summarize initial star vs later >=2-star cross-tab
    xtab_summary = {
        "total_ever_def": sum(ed_star_xtab.values()),
        "init_ge2star_total": sum(v for k, v in ed_star_xtab.items() if k[0] == "init_ge2star"),
        "init_0_1star_total": sum(v for k, v in ed_star_xtab.items() if k[0] == "init_0_1star"),
        "init_0_1star_later_upgraded_to_ge2star": sum(v for k, v in ed_star_xtab.items() if k[0] == "init_0_1star" and k[1] == "attained_ge2star"),
        "init_0_1star_never_ge2star": sum(v for k, v in ed_star_xtab.items() if k[0] == "init_0_1star" and k[1] == "never_ge2star"),
        "total_attained_ge2star_def": sum(v for k, v in ed_star_xtab.items() if k[1] == "attained_ge2star"),
        "cells": {"|".join(k): v for k, v in sorted(ed_star_xtab.items())},
    }
    xtab_summary["pct_init_0_1star"] = round(xtab_summary["init_0_1star_total"] / max(xtab_summary["total_ever_def"], 1) * 100.0, 1)
    xtab_summary["pct_init_0_1star_later_ge2star"] = round(xtab_summary["init_0_1star_later_upgraded_to_ge2star"] / max(xtab_summary["init_0_1star_total"], 1) * 100.0, 1)
    xtab_summary["pct_ever_def_never_ge2star"] = round(xtab_summary["init_0_1star_never_ge2star"] / max(xtab_summary["total_ever_def"], 1) * 100.0, 1)
    print(f"[final] Star xtab: total_ever_def={xtab_summary['total_ever_def']} | init 0-1*={xtab_summary['init_0_1star_total']} ({xtab_summary['pct_init_0_1star']}%) | later upgraded to >=2*={xtab_summary['init_0_1star_later_upgraded_to_ge2star']} ({xtab_summary['pct_init_0_1star_later_ge2star']}%) | never >=2*={xtab_summary['init_0_1star_never_ge2star']} ({xtab_summary['pct_ever_def_never_ge2star']}%)", flush=True)
    print(f"[final] Multi-step={n_multistep} (100% matched!), true_reversals={n_true_reversals}, lpp_reverted={n_lpp_reverted}, severe_flip={n_severe_flip}", flush=True)

    # 3. Immutable Archived Snapshot-Derived Semi-Annual Transition Rate Panel (240 gene-intervals)
    snap_panel_rows = []
    for i in range(1, len(m29.SNAPSHOT_YMS)):
        ym_prev = m29.SNAPSHOT_YMS[i - 1]
        ym_curr = m29.SNAPSHOT_YMS[i]
        s_prev = snaps[ym_prev]
        s_curr = snaps[ym_curr]
        for g in m29.GENES_10:
            vus_prev = [aid for aid, r in s_prev.items() if r["gene"] == g and r["state"] == "VUS"]
            n_risk = len(vus_prev)
            n_def = 0
            n_ge2_def = 0
            n_conf = 0
            for aid in vus_prev:
                rc = s_curr.get(aid)
                if not rc:
                    continue
                if rc["state"] in ("LPP", "LBB"):
                    n_def += 1
                    if rc["stars"] >= 2:
                        n_ge2_def += 1
                elif rc["state"] == "Conflicting":
                    n_conf += 1
            snap_panel_rows.append({
                "gene": g,
                "ym_prev": ym_prev,
                "ym": ym_curr,
                "at_risk_vus": n_risk,
                "n_def": n_def,
                "n_ge2_def": n_ge2_def,
                "n_conf": n_conf,
                "def_rate_per_1000": round(n_def / max(n_risk, 1) * 1000.0, 4) if n_risk >= 20 else np.nan,
                "ge2_def_rate_per_1000": round(n_ge2_def / max(n_risk, 1) * 1000.0, 4) if n_risk >= 20 else np.nan,
                "conf_rate_per_1000": round(n_conf / max(n_risk, 1) * 1000.0, 4) if n_risk >= 20 else np.nan,
            })

    # 4. Complete Clinical Polarity Disaggregation via submission_summary_10genes.tsv.gz
    s26 = snaps["2026-12"]
    conf26_aids = {aid: r for aid, r in s26.items() if r["state"] == "Conflicting"}
    conf26_vids = {r["vid"] for r in conf26_aids.values() if r["vid"]}
    first_conf_aid_set = set(first_conf_aids)
    still_conf_aid_set = set(df_cr[(df_cr["event_state"] == 3) & (df_cr["final_state_2026"] == "Conflicting")]["vid"].astype(str))
    june23_aid_set = set(june23_aids)

    all_target_vids = conf26_vids | {aid_to_vid[a] for a in first_conf_aid_set if a in aid_to_vid}

    sub_contrib_states: dict[str, set[str]] = defaultdict(set)
    sub_all_states: dict[str, set[str]] = defaultdict(set)
    uw_mar23_vids: set[str] = set()
    june23_vids = {aid_to_vid[a] for a in june23_aid_set if a in aid_to_vid}
    june23_lbb_labs = Counter()
    june23_vus_labs = Counter()
    uw_mar23_total_rows = 0

    with gzip.open(SNAP_DIR / "submission_summary_10genes.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
        hdr = [c.lstrip("#") for c in f.readline().rstrip("\r\n").split("\t")]
        idx = {c: i for i, c in enumerate(hdr)}
        for line in f:
            p = line.rstrip("\r\n").split("\t")
            if len(p) <= idx["ContributesToAggregateClassification"]:
                continue
            vid = p[idx["VariationID"]].strip()
            subm = p[idx["Submitter"]].strip()
            dt = p[idx["DateLastEvaluated"]].strip()
            st = m29.classify_clinsig(p[idx["ClinicalSignificance"]])
            contrib = p[idx["ContributesToAggregateClassification"]].strip().lower()
            if "University of Washington" in subm and dt == "Mar 23, 2023" and st == "LBB":
                uw_mar23_total_rows += 1
                uw_mar23_vids.add(vid)
            if vid not in all_target_vids:
                continue
            if st in ("LPP", "LBB", "VUS"):
                sub_all_states[vid].add(st)
                if contrib == "yes":
                    sub_contrib_states[vid].add(st)
            if vid in june23_vids and contrib == "yes":
                if st == "LBB":
                    june23_lbb_labs[subm] += 1
                elif st == "VUS":
                    june23_vus_labs[subm] += 1

    def get_polarity(vid: str) -> str:
        sts = sub_contrib_states.get(vid) or sub_all_states.get(vid) or set()
        hp, hb, hu = "LPP" in sts, "LBB" in sts, "VUS" in sts
        if hp and hb and hu:
            return "LP/P_vs_LB/B_vs_VUS"
        if hp and hb:
            return "LP/P_vs_LB/B"
        if hp and hu:
            return "LP/P_vs_VUS"
        if hb and hu:
            return "LB/B_vs_VUS"
        return "SingleClass_or_Other"

    def summarize_polarity_by_aids(aid_list: list[str], gene_map: dict[str, str]) -> dict:
        c = Counter()
        by_gene = {g: Counter() for g in m29.GENES_10}
        for a in aid_list:
            v = aid_to_vid.get(a, "")
            pol = get_polarity(v) if v else "SingleClass_or_Other"
            c[pol] += 1
            g = gene_map.get(a, "")
            if g in by_gene:
                by_gene[g][pol] += 1
        tot = len(aid_list)
        benign_lag = c["LB/B_vs_VUS"]
        lpp_vus = c["LP/P_vs_VUS"]
        lpp_lbb = c["LP/P_vs_LB/B"] + c["LP/P_vs_LB/B_vs_VUS"]
        lpp_any = lpp_vus + lpp_lbb
        return {
            "total": tot,
            "benign_lag_LBB_vs_VUS": benign_lag,
            "benign_lag_pct": round(benign_lag / max(tot, 1) * 100.0, 2),
            "actionable_any_LPP": lpp_any,
            "actionable_any_LPP_pct": round(lpp_any / max(tot, 1) * 100.0, 2),
            "LPP_vs_VUS": lpp_vus,
            "LPP_vs_VUS_pct": round(lpp_vus / max(tot, 1) * 100.0, 2),
            "LPP_vs_LBB_direct_or_3way": lpp_lbb,
            "LPP_vs_LBB_only": c["LP/P_vs_LB/B"],
            "LPP_vs_LBB_vs_VUS": c["LP/P_vs_LB/B_vs_VUS"],
            "other_or_nonconf_sub": c["SingleClass_or_Other"],
            "by_gene": {
                g: {
                    "total": sum(by_gene[g].values()),
                    "LB/B_vs_VUS": by_gene[g]["LB/B_vs_VUS"],
                    "any_LP/P": by_gene[g]["LP/P_vs_VUS"] + by_gene[g]["LP/P_vs_LB/B"] + by_gene[g]["LP/P_vs_LB/B_vs_VUS"],
                    "LP/P_vs_VUS": by_gene[g]["LP/P_vs_VUS"],
                    "LP/P_vs_LB/B_or_3way": by_gene[g]["LP/P_vs_LB/B"] + by_gene[g]["LP/P_vs_LB/B_vs_VUS"],
                }
                for g in m29.GENES_10
            },
        }

    aid_gene_26 = {a: r["gene"] for a, r in s26.items()}
    aid_gene_cr = dict(zip(df_cr["vid"].astype(str), df_cr["gene"].astype(str)))

    pol_dec26_all = summarize_polarity_by_aids(list(conf26_aids.keys()), aid_gene_26)
    pol_still_conf_11435 = summarize_polarity_by_aids(list(still_conf_aid_set), aid_gene_cr)
    pol_june23_wave = summarize_polarity_by_aids(june23_aids, aid_gene_cr)

    # Full 12,277 first-exit conflicting entrants clean mutually exclusive partition
    fc_df = df_cr[df_cr["event_state"] == 3]
    fc_partition = {
        "total_first_exit_conflicting": len(fc_df),
        "still_conflicting_2026_total": int((fc_df["final_state_2026"] == "Conflicting").sum()),
        "still_conflicting_benign_lag_LBB_vs_VUS": pol_still_conf_11435["benign_lag_LBB_vs_VUS"],
        "still_conflicting_actionable_any_LPP": pol_still_conf_11435["actionable_any_LPP"],
        "still_conflicting_LPP_vs_VUS": pol_still_conf_11435["LPP_vs_VUS"],
        "still_conflicting_LPP_vs_LBB_3way": pol_still_conf_11435["LPP_vs_LBB_direct_or_3way"],
        "still_conflicting_other_edge": pol_still_conf_11435["other_or_nonconf_sub"],
        "reverted_to_pure_VUS_2026": int((fc_df["final_state_2026"] == "VUS").sum()),
        "resolved_to_LBB_2026": int((fc_df["final_state_2026"] == "LBB").sum()),
        "resolved_to_LPP_2026": int((fc_df["final_state_2026"] == "LPP").sum()),
    }

    # 5. Complete 401 -> 399 BA1/BS1 Audit, 399-row Catalog CSV, Strict High-Confidence Subset, & Mapped vs Unmapped VUS
    gmap, _ = m29.load_gnomad_v41()
    # Compute max AN per ancestry and exome vs genome max AN
    anc_max_an = Counter()
    anc_ex_max = Counter()
    anc_gn_max = Counter()
    anc_med_an_lists: dict[str, list[int]] = {a: [] for a in m29.ANCESTRIES_8}
    qc_failed_ba1_bs1 = []
    vus_conf_26_by_gkey = {r["gkey"]: r for r in s26.values() if r["state"] in ("VUS", "Conflicting") and r["gkey"]}

    for g in m29.GENES_10:
        with gzip.open(GNOMAD_DIR / f"gnomad_v41_{g}.json.gz", "rt", encoding="utf-8") as fh:
            obj = json.load(fh)
        for v in obj.get("variants", []):
            vid_g = v["variant_id"]
            ex = v.get("exome"); gn = v.get("genome")
            ex_p = isinstance(ex, dict) and len(ex.get("filters") or []) == 0
            gn_p = isinstance(gn, dict) and len(gn.get("filters") or []) == 0
            if ex_p:
                for p in ex.get("populations") or []:
                    pid = (p.get("id") or "").lower()
                    if pid in m29.ANCESTRIES_8:
                        anc_ex_max[pid] = max(anc_ex_max[pid], int(p.get("an") or 0))
            if gn_p:
                for p in gn.get("populations") or []:
                    pid = (p.get("id") or "").lower()
                    if pid in m29.ANCESTRIES_8:
                        anc_gn_max[pid] = max(anc_gn_max[pid], int(p.get("an") or 0))
            if ex_p or gn_p:
                pan = Counter()
                for s in ([ex] if ex_p else []) + ([gn] if gn_p else []):
                    for p in s.get("populations") or []:
                        pid = (p.get("id") or "").lower()
                        if pid in m29.ANCESTRIES_8:
                            pan[pid] += int(p.get("an") or 0)
                for a in m29.ANCESTRIES_8:
                    if pan[a] > 0:
                        anc_max_an[a] = max(anc_max_an[a], pan[a])
                        anc_med_an_lists[a].append(pan[a])
            else:
                rec = vus_conf_26_by_gkey.get(vid_g)
                if rec:
                    pac, pan = Counter(), Counter()
                    for s in ([ex] if isinstance(ex, dict) else []) + ([gn] if isinstance(gn, dict) else []):
                        for p in s.get("populations") or []:
                            pid = (p.get("id") or "").lower()
                            if pid in m29.ANCESTRIES_8:
                                pac[pid] += int(p.get("ac") or 0)
                                pan[pid] += int(p.get("an") or 0)
                    cands = sorted([(m29.exact_whiffin_faf95(pac[a], pan[a]), a, pac[a], pan[a]) for a in m29.CONTINENTAL_5], reverse=True)
                    ba1_th, bs1_th, _ = m29.VCEP_THRESHOLDS[rec["gene"]]
                    if cands[0][0] >= bs1_th:
                        qc_failed_ba1_bs1.append({
                            "gene": rec["gene"],
                            "state": rec["state"],
                            "hgvs": rec["name"],
                            "grch38_id": vid_g,
                            "popmax_anc": cands[0][1],
                            "ac": cands[0][2],
                            "an": cands[0][3],
                            "faf95_pct": round(cands[0][0] * 100.0, 4),
                            "exome_filters": ex.get("filters") if isinstance(ex, dict) else None,
                            "genome_filters": gn.get("filters") if isinstance(gn, dict) else None,
                        })

    # Build complete 399-row QC-PASS catalog
    all399_rows = []
    for r in s26.values():
        if r["state"] not in ("VUS", "Conflicting"):
            continue
        gm = gmap.get(r["gkey"]) if r["gkey"] else None
        if not gm:
            continue
        ba1_th, bs1_th, rule_src = m29.VCEP_THRESHOLDS[r["gene"]]
        faf = gm["popmax_faf95"]
        if faf < bs1_th:
            continue
        anc = gm["popmax_faf_anc"] or gm["popmax_anc_c5"]
        ac = int(gm["pop_ac"].get(anc, 0))
        an = int(gm["pop_an"].get(anc, 0))
        cov_pct = round(an / max(anc_max_an[anc], 1) * 100.0, 1)
        flags = gm["flags"]
        has_lcr_segdup = any(fl in ("lcr", "segdup") for fl in flags)
        strict_pass = (not has_lcr_segdup) and (an >= 0.50 * anc_max_an[anc])
        pol = "Pure VUS" if r["state"] == "VUS" else get_polarity(r["vid"])
        all399_rows.append({
            "gene": r["gene"],
            "penetrance": "High" if r["gene"] in m29.HIGH_PEN_GENES else "Moderate",
            "variation_id": r["vid"],
            "grch38_id": r["gkey"],
            "hgvs_name": r["name"],
            "clinvar_2026_state": r["state"],
            "conflict_polarity": pol,
            "clinvar_stars": r["stars"],
            "n_submitters": r["n_sub"],
            "mol_class": r["mol_class"],
            "gnomad_qc_flags": ",".join(flags) if flags else "None",
            "popmax_ancestry": anc,
            "popmax_ac": ac,
            "popmax_an": an,
            "popmax_an_pct_of_max": cov_pct,
            "popmax_af": round(gm["pop_af"].get(anc, 0.0) or 0.0, 6),
            "popmax_faf95": round(faf, 6),
            "nfe_af": round(gm["pop_af"].get("nfe", 0.0) or 0.0, 6),
            "ba1_threshold": ba1_th,
            "bs1_threshold": bs1_th,
            "acmg_rule_triggered": "BA1" if faf >= ba1_th else "BS1",
            "vcep_source": rule_src,
            "is_non_nfe_driven": int(anc != "nfe"),
            "strict_high_conf_pass": int(strict_pass),
        })

    df_399 = pd.DataFrame(all399_rows).sort_values(
        ["clinvar_2026_state", "acmg_rule_triggered", "popmax_faf95"],
        ascending=[False, True, False],  # VUS before Conflicting, BA1 before BS1, high FAF95 first
    )
    df_399.to_csv(RES_DIR / "ba1_bs1_all399_review_catalog.csv", index=False)
    df_18 = df_399[df_399["clinvar_2026_state"] == "VUS"]
    df_18.to_csv(RES_DIR / "ba1_bs1_pure_vus_review_catalog.csv", index=False)
    df_381 = df_399[df_399["clinvar_2026_state"] == "Conflicting"]

    ba1_bs1_audit = {
        "initial_hits_before_qc_filter": len(df_399) + len(qc_failed_ba1_bs1),
        "qc_failed_excluded_count": len(qc_failed_ba1_bs1),
        "qc_failed_excluded_sites": qc_failed_ba1_bs1,
        "qc_pass_total": len(df_399),
        "qc_pass_pure_vus": len(df_18),
        "qc_pass_conflicting": len(df_381),
        "qc_pass_non_nfe_total": int(df_399["is_non_nfe_driven"].sum()),
        "qc_pass_non_nfe_pct": round(df_399["is_non_nfe_driven"].mean() * 100.0, 1),
        "conflicting_381_polarity": df_381["conflict_polarity"].value_counts().to_dict(),
        "conflicting_381_lpp_rows": df_381[df_381["conflict_polarity"].str.startswith("LP/P")][
            ["gene", "variation_id", "hgvs_name", "conflict_polarity", "popmax_ancestry", "popmax_faf95", "acmg_rule_triggered"]
        ].to_dict(orient="records"),
        "strict_high_conf_total": int(df_399["strict_high_conf_pass"].sum()),
        "strict_high_conf_pct": round(df_399["strict_high_conf_pass"].mean() * 100.0, 1),
        "strict_high_conf_pure_vus": int(df_18["strict_high_conf_pass"].sum()),
        "strict_high_conf_pure_vus_non_nfe": int(df_18[df_18["strict_high_conf_pass"] == 1]["is_non_nfe_driven"].sum()),
        "strict_high_conf_pure_vus_ba1": int(((df_18["strict_high_conf_pass"] == 1) & (df_18["acmg_rule_triggered"] == "BA1")).sum()),
        "strict_high_conf_pure_vus_bs1": int(((df_18["strict_high_conf_pass"] == 1) & (df_18["acmg_rule_triggered"] == "BS1")).sum()),
        "strict_high_conf_conflicting": int(df_381["strict_high_conf_pass"].sum()),
        "strict_high_conf_conflicting_non_nfe": int(df_381[df_381["strict_high_conf_pass"] == 1]["is_non_nfe_driven"].sum()),
        "strict_dropped_pure_vus": df_18[df_18["strict_high_conf_pass"] == 0][
            ["gene", "variation_id", "hgvs_name", "popmax_ancestry", "popmax_ac", "popmax_an", "popmax_an_pct_of_max", "gnomad_qc_flags", "acmg_rule_triggered"]
        ].to_dict(orient="records"),
        "strict_dropped_conflicting_count": int((df_381["strict_high_conf_pass"] == 0).sum()),
        "strict_dropped_conflicting_flags": df_381[df_381["strict_high_conf_pass"] == 0]["gnomad_qc_flags"].value_counts().to_dict(),
    }

    # 6. 26.1% gnomAD-mapped (n=7,162) vs 73.9% unmapped (n=20,261) Dec 2026 pure VUS comparison
    vus26_all = [r for r in s26.values() if r["state"] == "VUS"]
    mapped_v = [r for r in vus26_all if r["gkey"] and r["gkey"] in gmap]
    unmapped_v = [r for r in vus26_all if not (r["gkey"] and r["gkey"] in gmap)]

    def summarize_vus_group(recs: list[dict]) -> dict:
        n = len(recs)
        hi = sum(1 for r in recs if r["gene"] in m29.HIGH_PEN_GENES)
        mc = Counter(r["mol_class"] for r in recs)
        st = Counter(r["stars"] for r in recs)
        nsub = [r["n_sub"] for r in recs]
        return {
            "n": n,
            "high_pen_n": hi,
            "high_pen_pct": round(hi / max(n, 1) * 100.0, 1),
            "missense_n": mc["Missense"],
            "missense_pct": round(mc["Missense"] / max(n, 1) * 100.0, 1),
            "intronic_utr_pct": round(mc["Intronic_UTR"] / max(n, 1) * 100.0, 1),
            "inframe_indel_pct": round(mc["InFrame_Indel"] / max(n, 1) * 100.0, 1),
            "trunc_splice_pct": round((mc["Truncating_LoF"] + mc["Splice_Canonical"]) / max(n, 1) * 100.0, 1),
            "synonymous_pct": round(mc["Synonymous"] / max(n, 1) * 100.0, 1),
            "ge2star_n": st[2] + st[3] + st[4],
            "ge2star_pct": round((st[2] + st[3] + st[4]) / max(n, 1) * 100.0, 1),
            "median_submitters": float(np.median(nsub)),
            "mean_submitters": round(float(np.mean(nsub)), 2),
        }

    # Also compare tracked cohort mapped (in_gnomad_v41==1) vs unmapped (in_gnomad_v41==0)
    cr_m = df_cr[df_cr["in_gnomad_v41"] == 1]
    cr_u = df_cr[df_cr["in_gnomad_v41"] == 0]
    mapped_vs_unmapped = {
        "dec2026_pure_vus_mapped": summarize_vus_group(mapped_v),
        "dec2026_pure_vus_unmapped": summarize_vus_group(unmapped_v),
        "dec2026_high_pen_fisher_p": float(stats.fisher_exact([
            [sum(1 for r in mapped_v if r["gene"] in m29.HIGH_PEN_GENES), sum(1 for r in mapped_v if r["gene"] not in m29.HIGH_PEN_GENES)],
            [sum(1 for r in unmapped_v if r["gene"] in m29.HIGH_PEN_GENES), sum(1 for r in unmapped_v if r["gene"] not in m29.HIGH_PEN_GENES)],
        ])[1]),
        "dec2026_ge2star_fisher_p": float(stats.fisher_exact([
            [sum(1 for r in mapped_v if r["stars"] >= 2), sum(1 for r in mapped_v if r["stars"] < 2)],
            [sum(1 for r in unmapped_v if r["stars"] >= 2), sum(1 for r in unmapped_v if r["stars"] < 2)],
        ])[1]),
        "tracked_cohort_mapped_n": int(len(cr_m)),
        "tracked_cohort_mapped_pct": round(len(cr_m) / len(df_cr) * 100.0, 1),
        "tracked_cohort_mapped_mean_entry_yr": round(float(cr_m["entry_year"].mean()), 2),
        "tracked_cohort_unmapped_mean_entry_yr": round(float(cr_u["entry_year"].mean()), 2),
        "tracked_cohort_mapped_ever_def_pct": round(float(cr_m["ever_def_state"].isin([1, 2]).mean() * 100.0), 2),
        "tracked_cohort_unmapped_ever_def_pct": round(float(cr_u["ever_def_state"].isin([1, 2]).mean() * 100.0), 2),
        "tracked_cohort_mapped_first_conf_pct": round(float((cr_m["event_state"] == 3).mean() * 100.0), 2),
        "tracked_cohort_unmapped_first_conf_pct": round(float((cr_u["event_state"] == 3).mean() * 100.0), 2),
    }

    # gnomAD exome vs genome breakdown
    gnomad_exome_genome = {
        a: {
            "exome_indiv": int(anc_ex_max[a] // 2),
            "genome_indiv": int(anc_gn_max[a] // 2),
            "combined_indiv": int(anc_max_an[a] // 2),
            "max_an": int(anc_max_an[a]),
            "median_an": int(np.median(anc_med_an_lists[a])),
        }
        for a in m29.ANCESTRIES_8
    }

    # 7. Run R 4.5.3 Comprehensive Engine (`02f_r_comprehensive_sensitivities.R`)
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        pd.DataFrame(aug_rows).to_csv(td_p / "cohort_augmented.csv", index=False)
        pd.DataFrame(snap_panel_rows).to_csv(td_p / "snapshot_transition_panel.csv", index=False)
        r_out_p = td_p / "r_comprehensive_out.json"
        env = os.environ.copy()
        env["R_LIBS_USER"] = ""
        print("[final] Executing R 4.5.3 comprehensive sensitivity engine (02f_r_comprehensive_sensitivities.R)...", flush=True)
        proc = subprocess.run(
            ["/opt/homebrew/bin/Rscript", str(BASE_DIR / "_WORK/02_code/02f_r_comprehensive_sensitivities.R"), str(RES_DIR), str(td_p), str(r_out_p)],
            env=env, capture_output=True, text=True,
        )
        if proc.returncode != 0:
            print("R STDOUT:", proc.stdout)
            print("R STDERR:", proc.stderr)
            raise RuntimeError(f"02f_r_comprehensive_sensitivities.R failed with exit {proc.returncode}")
        print(proc.stdout.strip(), flush=True)
        r_v51 = json.loads(r_out_p.read_text(encoding="utf-8"))

    # Assemble & save unified final JSON
    out = {
        "schema_version": "final-comprehensive-sensitivity",
        "snapshot_match_parity": {"matched": matched_aids, "total": len(df_cr), "pct": 100.0},
        "june_2023_wave_forensics": {
            "n_june2023_first_conf": len(june23_aids),
            "n_total_first_conf": len(first_conf_aids),
            "pct_of_first_conf": round(len(june23_aids) / max(len(first_conf_aids), 1) * 100.0, 2),
            "brca1_plus_brca2_n": june23_by_gene["BRCA1"] + june23_by_gene["BRCA2"],
            "brca1_plus_brca2_pct": round((june23_by_gene["BRCA1"] + june23_by_gene["BRCA2"]) / max(len(june23_aids), 1) * 100.0, 2),
            "by_gene": dict(june23_by_gene),
            "top_snapshot_waves": first_conf_ym_counts.most_common(8),
            "prev_stars": dict(june23_prev_stars),
            "new_stars": dict(june23_new_stars),
            "prev_nsub_median": float(np.median(june23_prev_nsub)),
            "new_nsub_median": float(np.median(june23_new_nsub)),
            "prev_nsub_mean": round(float(np.mean(june23_prev_nsub)), 2),
            "new_nsub_mean": round(float(np.mean(june23_new_nsub)), 2),
            "delta_nsub_top": june23_delta_nsub.most_common(5),
            "final_2026_state": dict(june23_final26),
            "still_conf_2026_pct": round(june23_final26["Conflicting"] / max(len(june23_aids), 1) * 100.0, 2),
            "uw_dlm_mar23_2023_total_lbb_rows": uw_mar23_total_rows,
            "uw_dlm_mar23_2023_on_june23_wave": len(june23_vids & uw_mar23_vids),
            "uw_dlm_mar23_2023_share_of_wave_pct": round(len(june23_vids & uw_mar23_vids) / max(len(june23_aids), 1) * 100.0, 2),
            "top_lbb_submitters": june23_lbb_labs.most_common(6),
            "top_vus_submitters": june23_vus_labs.most_common(8),
        },
        "conflict_polarity_disaggregation": {
            "dec2026_all_conflicting_13662": pol_dec26_all,
            "first_exit_still_conf_11435": pol_still_conf_11435,
            "first_exit_12277_mutually_exclusive_partition": fc_partition,
            "june2023_wave_5704": pol_june23_wave,
        },
        "star_transition_crosstab_100pct": xtab_summary,
        "oscillation_100pct": {
            "n_multistep_transitions": n_multistep,
            "n_true_state_reversals": n_true_reversals,
            "pct_true_reversals_of_multistep": round(n_true_reversals / max(n_multistep, 1) * 100.0, 1),
            "n_lpp_reverted": n_lpp_reverted,
            "n_severe_lpp_lbb_flip": n_severe_flip,
        },
        "ba1_bs1_audit": ba1_bs1_audit,
        "mapped_vs_unmapped_vus": mapped_vs_unmapped,
        "gnomad_exome_genome_coverage": gnomad_exome_genome,
        "rad51d_static_tsv_audit": rad51d_static_audit,
        "r_v51": r_v51,
    }

    out_p = RES_DIR / "comprehensive_sensitivity_and_polarity_audit.json"
    out_p.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[final] Wrote {out_p} and ba1_bs1_all399_review_catalog.csv cleanly.", flush=True)


if __name__ == "__main__":
    main()
