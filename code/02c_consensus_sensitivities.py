#!/usr/bin/env python3
"""
Ten-Gene Hereditary Breast Cancer VUS Audit — Consensus & Sensitivity Consensus, Horizon, Submission-Activity & BA1/BS1 Sensitivity Audit
Computes exact reproducible metrics across all 40,372 tracked VUS from frozen 25 snapshots & r_inputs.
"""
import os, gzip, json
from datetime import datetime
from collections import Counter, defaultdict
import numpy as np
import pandas as pd

BASE = "."
RAW = os.path.join(BASE, "_WORK", "01_raw_data")
SNAP_DIR = os.path.join(RAW, "clinvar_snapshots")
RES = os.path.join(BASE, "_WORK", "03_results")
R_IN = os.path.join(RES, "r_inputs")

M = json.load(open(os.path.join(RES, "master_results.json"), encoding="utf-8"))
R = json.load(open(os.path.join(RES, "r_mstate_its_results.json"), encoding="utf-8"))

SNAPSHOT_YMS = sorted([
    fn.replace("clinvar_10genes_", "").replace(".tsv.gz", "")
    for fn in os.listdir(SNAP_DIR)
    if fn.startswith("clinvar_10genes_") and fn.endswith(".tsv.gz")
])

def ym_to_float(ym):
    y, m = ym.split("-")
    return int(y) + (int(m) - 1) / 12.0

def review_stars(raw):
    s = (raw or "").strip().lower()
    if "practice guideline" in s:
        return 4
    if "reviewed by expert panel" in s:
        return 3
    if "criteria provided, multiple submitters, no conflicts" in s:
        return 2
    if "criteria provided, single submitter" in s or "criteria provided, conflicting" in s:
        return 1
    return 0

def map_state(clinsig):
    s = (clinsig or "").strip().lower()
    if "conflicting" in s:
        return "Conf"
    if "uncertain significance" in s:
        return "VUS"
    if "pathogenic" in s and "benign" not in s:
        return "LPP"
    if "benign" in s and "pathogenic" not in s:
        return "LBB"
    return "Other"

def aalen_johansen_10yr(times, states, target_t=10.0):
    arr_t = np.asarray(times, dtype=float)
    arr_s = np.asarray(states, dtype=int)
    uniq_t = np.sort(np.unique(arr_t[arr_t <= target_t + 1e-9]))
    S_prev = 1.0
    cif = {1: 0.0, 2: 0.0, 3: 0.0}
    for t in uniq_t:
        at_risk = np.sum(arr_t >= t - 1e-12)
        if at_risk <= 0:
            break
        ev_tot = 0
        for k in (1, 2, 3):
            dk = np.sum((np.abs(arr_t - t) < 1e-12) & (arr_s == k))
            if dk > 0:
                cif[k] += S_prev * (dk / at_risk)
                ev_tot += dk
        S_prev *= (1.0 - ev_tot / at_risk)
    return {k: round(v * 100.0, 2) for k, v in cif.items()}

# 1. Scan all 25 snapshots using 02_analyze_hbca.parse_snapshot (100% GRCh38-priority / GRCh37-fallback & clinsig parity)
import importlib.util
spec_m29 = importlib.util.spec_from_file_location("m29", os.path.join(BASE, "_WORK", "02_code", "02_analyze_vus_trajectories.py"))
m29 = importlib.util.module_from_spec(spec_m29)
spec_m29.loader.exec_module(m29)

df_cr = pd.read_csv(os.path.join(R_IN, "vus_competing_risks.csv"))
cohort_vids = set(df_cr["vid"].astype(str))
hist = defaultdict(dict)  # allele_id -> {ym: (state, stars)}
varid_to_allele = {}

for ym in SNAPSHOT_YMS:
    st_map, _ = m29.parse_snapshot(ym)
    for aid, rec in st_map.items():
        if aid in cohort_vids:
            st = "Conf" if rec["state"] == "Conflicting" else rec["state"]
            hist[aid][ym] = (st, rec["stars"])
            if rec["vid"]:
                varid_to_allele[rec["vid"]] = aid

print(f"[Sensitivity] Matched {len(hist):,} / {len(df_cr):,} tracked VUS across {len(SNAPSHOT_YMS)} snapshots")

t0_ge2_mask = []
last_obs_times, last_obs_first_states = [], []
last_obs_ever_times, last_obs_ever_states = [], []
ge2_trans_times, ge2_trans_states = [], []
n_ever_def_01star = n_ever_def_ge2star = n_ever_def_total = 0
n_true_reversals = n_multistep_transitions = 0
n_june2023_first_conf = n_total_first_conf = 0
june2023_by_gene = Counter()
end_ym_f = ym_to_float("2026-12")

for row in df_cr.itertuples(index=False):
    vid = str(row.vid)
    hmap = hist.get(vid, {})
    h = [(ym, hmap[ym][0], hmap[ym][1]) for ym in sorted(hmap.keys())]
    if not h:
        t0_ge2_mask.append(False)
        last_obs_times.append(float(row.time_yr))
        last_obs_first_states.append(int(row.event_state))
        last_obs_ever_times.append(float(row.ever_def_time_yr))
        last_obs_ever_states.append(int(row.ever_def_state))
        ge2_trans_times.append(float(row.ever_def_time_yr))
        ge2_trans_states.append(0)
        continue

    t0_idx = next((i for i, x in enumerate(h) if x[0] >= row.t0_ym), 0)
    t0_f = ym_to_float(h[t0_idx][0])
    t0_stars = h[t0_idx][2]
    t0_ge2_mask.append(t0_stars >= 2)
    last_f = ym_to_float(h[-1][0])

    # State sequence from T0 onward (collapsed consecutive identical states)
    seq = [x[1] for x in h[t0_idx:]]
    collapsed = [seq[0]]
    for st in seq[1:]:
        if st != collapsed[-1]:
            collapsed.append(st)
    if len(collapsed) >= 3:
        n_multistep_transitions += 1
        seen, rev = set(), False
        for idx_c, st in enumerate(collapsed):
            if st in seen:
                rev = True
                break
            if idx_c > 0 and {collapsed[idx_c - 1], st} == {"LPP", "LBB"}:
                rev = True
                break
            seen.add(st)
        if rev:
            n_true_reversals += 1

    # First exit with last-observation censoring
    f_state, f_time = 0, max(last_f - t0_f, 0.01)
    for ym, st, stars in h[t0_idx + 1:]:
        if st in ("LPP", "LBB", "Conf"):
            f_state = {"LPP": 1, "LBB": 2, "Conf": 3}[st]
            f_time = max(ym_to_float(ym) - t0_f, 0.01)
            if st == "Conf":
                n_total_first_conf += 1
                if ym == "2023-06":
                    n_june2023_first_conf += 1
                    june2023_by_gene[row.gene] += 1
            break
    last_obs_times.append(f_time)
    last_obs_first_states.append(f_state)

    # Ever-definitive (any star) AND star level at first definitive transition
    ed_state, ed_time, ed_stars = 0, max(last_f - t0_f, 0.01), 0
    for ym, st, stars in h[t0_idx + 1:]:
        if st in ("LPP", "LBB"):
            ed_state = 1 if st == "LPP" else 2
            ed_time = max(ym_to_float(ym) - t0_f, 0.01)
            ed_stars = stars
            break
    last_obs_ever_times.append(ed_time)
    last_obs_ever_states.append(ed_state)
    if ed_state in (1, 2):
        n_ever_def_total += 1
        if ed_stars >= 2:
            n_ever_def_ge2star += 1
        else:
            n_ever_def_01star += 1

    # >=2-star consensus at transition (admin censored at 2026-12 like primary AJ)
    g2_state, g2_time = 0, max(end_ym_f - t0_f, 0.01)
    for ym, st, stars in h[t0_idx + 1:]:
        if st in ("LPP", "LBB") and stars >= 2:
            g2_state = 1 if st == "LPP" else 2
            g2_time = max(ym_to_float(ym) - t0_f, 0.01)
            break
    ge2_trans_times.append(g2_time)
    ge2_trans_states.append(g2_state)

aj_ge2_trans = aalen_johansen_10yr(ge2_trans_times, ge2_trans_states, 10.0)
aj_last_obs_first = aalen_johansen_10yr(last_obs_times, last_obs_first_states, 10.0)
aj_last_obs_ever = aalen_johansen_10yr(last_obs_ever_times, last_obs_ever_states, 10.0)

t0_ge2_arr = np.asarray(t0_ge2_mask, dtype=bool)
df_t0_ge2 = df_cr[t0_ge2_arr]
aj_t0_ge2_first = aalen_johansen_10yr(df_t0_ge2["time_yr"].values, df_t0_ge2["event_state"].values, 10.0)
aj_t0_ge2_ever = aalen_johansen_10yr(df_t0_ge2["ever_def_time_yr"].values, df_t0_ge2["ever_def_state"].values, 10.0)

# 2. Monthly submission-level panel vs aggregate ClinVar definitive resolution audit
df_m = pd.read_csv(os.path.join(R_IN, "monthly_gene_resolution_panel.csv"))
total_sub_vmonths = int(df_m["n_vus_resolved_sub"].sum())
ever_def_vids = set(df_cr[df_cr["ever_def_state"].isin([1, 2])]["vid"].astype(str))
t0_by_vid = dict(zip(df_cr["vid"].astype(str), df_cr["t0_ym"].astype(str)))
sub_p = os.path.join(SNAP_DIR, "submission_summary_10genes.tsv.gz")
sub_def_vids = set()
seen_vm = set()
sub_def_vmonths_nondef = 0
with gzip.open(sub_p, "rt", encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        var_id, cs, dt = parts[0], parts[1], parts[2]
        vid = varid_to_allele.get(var_id)
        if not vid or vid not in cohort_vids:
            continue
        st = map_state(cs)
        if st not in ("LPP", "LBB") or dt in ("-", "", "na"):
            continue
        try:
            ym = datetime.strptime(dt.strip(), "%b %d, %Y").strftime("%Y-%m")
        except Exception:
            continue
        if ym >= t0_by_vid[vid] and "2015-02" <= ym <= "2026-12":
            sub_def_vids.add(vid)
            if (vid, ym) not in seen_vm:
                seen_vm.add((vid, ym))
                if vid not in ever_def_vids:
                    sub_def_vmonths_nondef += 1

# 3. 399 BA1/BS1 candidates & 18 pure VUS NFE verification
z_df = pd.read_csv(os.path.join(RES, "ba1_bs1_pure_vus_review_catalog.csv"))
z_sum = M["cross_ancestry_gnomad_v41"]["ba1_bs1_review_summary"]
vcep_genes = {"BRCA1", "BRCA2", "TP53", "PALB2", "ATM", "CDH1"}
mod_genes = {"BARD1", "CHEK2", "RAD51C", "RAD51D"}
n_vcep_cand = sum(int(z_sum["conflicting_by_gene"].get(g, 0)) for g in vcep_genes) + int(z_df["gene"].isin(vcep_genes).sum())
n_mod_cand = sum(int(z_sum["conflicting_by_gene"].get(g, 0)) for g in mod_genes) + int(z_df["gene"].isin(mod_genes).sum())
n_pure_excl_non_nfe = int((z_df["nfe_af"] < z_df["bs1_threshold"]).sum())
nfe_exceed_rows = z_df[z_df["nfe_af"] >= z_df["bs1_threshold"]][["gene", "hgvs_name", "popmax_ancestry", "popmax_af", "nfe_af", "bs1_threshold"]].to_dict(orient="records")

# 4. Quadratic log10(AF) ancestry sensitivity (Cox cause-specific ever-definitive HR across 5 ancestries)
from lifelines import CoxPHFitter
df_anc = df_cr[df_cr["popmax_anc_c5"].isin(["nfe", "afr", "eas", "sas", "amr"]) & (df_cr["popmax_af"] > 0)].copy()
df_anc["ev_def"] = df_anc["ever_def_state"].isin([1, 2]).astype(int)
df_anc["log10_af"] = np.log10(df_anc["popmax_af"].clip(lower=1e-7))
df_anc["log10_af_sq"] = df_anc["log10_af"] ** 2
for a in ("afr", "eas", "sas", "amr"):
    df_anc[f"anc_{a}"] = (df_anc["popmax_anc_c5"] == a).astype(int)
df_anc["high_pen"] = (df_anc["penetrance"] == "High").astype(int)
df_anc["is_missense"] = (df_anc["mol_class"] == "Missense").astype(int)
cph = CoxPHFitter()
cph.fit(df_anc[["ever_def_time_yr", "ev_def", "anc_afr", "anc_eas", "anc_sas", "anc_amr", "log10_af", "log10_af_sq", "high_pen", "is_missense"]],
        duration_col="ever_def_time_yr", event_col="ev_def")
quad_hrs = {a: {"HR": round(float(np.exp(cph.params_[f"anc_{a}"])), 2), "p": float(cph.summary.loc[f"anc_{a}", "p"])} for a in ("afr", "eas", "sas", "amr")}

out = {
    "n_cohort": len(df_cr),
    "n_matched_snapshots": len(hist),
    "ge2star_at_transition_10yr_cif": {
        "LPP_pct": aj_ge2_trans[1],
        "LBB_pct": aj_ge2_trans[2],
        "Resolved_pct": round(aj_ge2_trans[1] + aj_ge2_trans[2], 2),
        "n_ever_def_total": n_ever_def_total,
        "n_ever_def_ge2star": n_ever_def_ge2star,
        "n_ever_def_01star": n_ever_def_01star,
        "pct_ever_def_01star": round(100.0 * n_ever_def_01star / max(n_ever_def_total, 1), 1),
    },
    "baseline_t0_ge2star_subset": {
        "n_t0_ge2star": int(t0_ge2_arr.sum()),
        "n_future_max_ge2star": int((df_cr["max_stars"] >= 2).sum()),
        "first_exit_10yr": aj_t0_ge2_first,
        "ever_def_10yr": {**aj_t0_ge2_ever, "Resolved_pct": round(aj_t0_ge2_ever[1] + aj_t0_ge2_ever[2], 2)},
    },
    "last_observation_censoring_10yr": {
        "first_exit_Conf_pct": aj_last_obs_first[3],
        "ever_def_Resolved_pct": round(aj_last_obs_ever[1] + aj_last_obs_ever[2], 2),
    },
    "june_2023_conflict_wave": {
        "n_june2023_first_conf": n_june2023_first_conf,
        "n_total_first_conf": n_total_first_conf,
        "pct_of_first_conf": round(100.0 * n_june2023_first_conf / max(n_total_first_conf, 1), 1),
        "by_gene": dict(june2023_by_gene),
    },
    "oscillation_decomposition": {
        "n_multistep_transitions_ge2_changes": n_multistep_transitions,
        "n_true_state_reversals": n_true_reversals,
    },
    "monthly_submission_activity_audit": {
        "panel_sum_variant_months": total_sub_vmonths,
        "unique_cohort_variants_with_def_sub": len(sub_def_vids),
        "reconstructed_variant_months": len(seen_vm),
        "pct_vmonths_not_aggregate_definitive": round(100.0 * sub_def_vmonths_nondef / max(len(seen_vm), 1), 1),
    },
    "ba1_bs1_399_breakdown": {
        "total": int(z_sum["total_vcep_ba1_bs1"]) + int(z_sum["conflicting_ba1_bs1"]),
        "pure_vus": int(z_sum["total_vcep_ba1_bs1"]),
        "conflicting": int(z_sum["conflicting_ba1_bs1"]),
        "ba1_total": int(z_sum["vcep_ba1"]) + int(z_sum["conflicting_ba1"]),
        "bs1_total": int(z_sum["vcep_bs1_only"]) + int(z_sum["conflicting_bs1_only"]),
        "vcep_6genes_count": n_vcep_cand,
        "moderate_4genes_exploratory_count": n_mod_cand,
        "pure18_popmax_non_nfe": int(z_df["is_non_nfe_driven"].sum()),
        "pure18_exclusively_non_nfe": n_pure_excl_non_nfe,
        "pure18_nfe_also_exceeds_bs1": nfe_exceed_rows,
    },
    "quadratic_af_ancestry_sensitivity": quad_hrs,
    "brca2_its": R["did_and_its"].get("its_brca2_vcep2023", {}),
}

out_p = os.path.join(RES, "consensus_sensitivities.json")
json.dump(out, open(out_p, "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print(json.dumps(out, indent=2, ensure_ascii=False))
