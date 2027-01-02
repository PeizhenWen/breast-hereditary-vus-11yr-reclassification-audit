#!/usr/bin/env python3
"""
Ten-Gene Hereditary Breast Cancer VUS Audit — Temporal Benchmarking and Horizon Verification & Sensitivity Suite (final)
Computes exact reproducible metrics for:
  - Check-2: Numbers at risk (0/1/3/5/10y), R survfit 95% CIs (combined ever-def & >=2-star at transition),
            10-yr potential follow-up cohort (T0 <= 2016-12), and pre-June-2023 censoring sensitivity.
  - Check-4: Variant-specific ClinGen eRepo Approval/Published Date precedence, exact Clopper-Pearson
            95% CIs for ENIGMA/eRepo benchmarks, and Fisher exact test (2-star vs 1-star eRepo).
  - Check-5/6: Late-2026 reporting-lag truncation sensitivity (<=2026-06) for TWFE & cohort-weighted
               Sun-Abraham DiD, plus controlled ITS slope contrasts (gene - parallel control).
  - Check-9/10: gnomAD final per-ancestry median/max AN, CDH1 c.48+63T>C NFE AC/AN/FAF95, and exact
               451-variant reconciliation between 7,162 mapped pure VUS and 6,711 five-continental VUS.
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

BASE = Path(".")
RAW = BASE / "_WORK" / "01_raw_data"
SNAP_DIR = RAW / "clinvar_snapshots"
RES = BASE / "_WORK" / "03_results"
R_IN = RES / "r_inputs"
OUT_JSON = RES / "temporal_benchmark_and_horizon_sensitivities.json"


def ym_to_float(ym: str) -> float:
    y, m = ym.split("-")
    return int(y) + (int(m) - 1) / 12.0


def cp_ci(k: int, n: int) -> dict:
    lo = float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0
    hi = float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0
    return {
        "k": k, "n": n,
        "pct": round(k / n * 100.0, 2),
        "ci_low_pct": round(lo * 100.0, 2),
        "ci_high_pct": round(hi * 100.0, 2),
    }


def aj_cif(times, states, target_t: float = 10.0) -> dict:
    arr_t = np.asarray(times, dtype=float)
    arr_s = np.asarray(states, dtype=int)
    uniq_t = np.sort(np.unique(arr_t[arr_t <= target_t + 1e-9]))
    S_prev = 1.0
    cif = {1: 0.0, 2: 0.0, 3: 0.0}
    for t in uniq_t:
        n_risk = np.sum(arr_t >= t - 1e-12)
        if n_risk <= 0:
            break
        ev_tot = 0
        for k in (1, 2, 3):
            dk = np.sum((np.abs(arr_t - t) < 1e-12) & (arr_s == k))
            if dk > 0:
                cif[k] += S_prev * (dk / n_risk)
                ev_tot += dk
        S_prev *= (1.0 - ev_tot / n_risk)
    return {
        "LPP_pct": round(float(cif[1]) * 100.0, 2),
        "LBB_pct": round(float(cif[2]) * 100.0, 2),
        "Conf_pct": round(float(cif[3]) * 100.0, 2),
        "Resolved_pct": round(float(cif[1] + cif[2]) * 100.0, 2),
    }


def load_m29():
    spec = importlib.util.spec_from_file_location("m29", str(BASE / "_WORK/02_code/02_analyze_vus_trajectories.py"))
    m29 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m29)
    return m29


def main() -> None:
    m29 = load_m29()
    df = pd.read_csv(R_IN / "vus_competing_risks.csv")

    # 1. Check-2: Numbers at risk + 10-yr eligible cohort + pre-June-2023 censoring
    n_at_risk = {
        "overall_first_exit": {str(t): int((df["time_yr"] >= t - 1e-9).sum()) for t in (0, 1, 3, 5, 10)},
        "overall_ever_def": {str(t): int((df["ever_def_time_yr"] >= t - 1e-9).sum()) for t in (0, 1, 3, 5, 10)},
    }
    for tier in ("High", "Moderate"):
        sub = df[df["penetrance"] == tier]
        n_at_risk[f"{tier.lower()}_first_exit"] = {str(t): int((sub["time_yr"] >= t - 1e-9).sum()) for t in (0, 5, 10)}
        n_at_risk[f"{tier.lower()}_ever_def"] = {str(t): int((sub["ever_def_time_yr"] >= t - 1e-9).sum()) for t in (0, 5, 10)}

    df_10yr = df[df["t0_ym"] <= "2016-12"]
    df_inc_10yr = df[(df["t0_ym"] >= "2015-06") & (df["t0_ym"] <= "2016-12")]

    t0_f = df["t0_ym"].map(ym_to_float).values
    ev_t_f = t0_f + df["time_yr"].values
    cut_f = ym_to_float("2022-12")
    elig = t0_f < cut_f
    t_pre = np.where(ev_t_f <= cut_f + 1e-6, df["time_yr"].values, cut_f - t0_f)
    s_pre = np.where(ev_t_f <= cut_f + 1e-6, df["event_state"].values, 0)
    pre23 = {
        "n_eligible": int(elig.sum()),
        "overall_5yr_fe": aj_cif(t_pre[elig], s_pre[elig], 5.0),
    }
    for tier in ("High", "Moderate"):
        m = elig & (df["penetrance"].values == tier)
        pre23[f"{tier.lower()}_n"] = int(m.sum())
        pre23[f"{tier.lower()}_5yr_fe"] = aj_cif(t_pre[m], s_pre[m], 5.0)

    # Also compute exact >=2-star at transition event table to feed R survfit for exact Greenwood 95% CI!
    snap_yms = sorted(
        fn.replace("clinvar_10genes_", "").replace(".tsv.gz", "")
        for fn in os.listdir(SNAP_DIR)
        if fn.startswith("clinvar_10genes_") and fn.endswith(".tsv.gz")
    )
    cohort_vids = set(df["vid"].astype(str))
    hist: dict[str, dict[str, tuple[str, int]]] = defaultdict(dict)

    def review_stars(raw: str) -> int:
        s = (raw or "").strip().lower()
        if "practice guideline" in s: return 4
        if "reviewed by expert panel" in s: return 3
        if "criteria provided, multiple submitters, no conflicts" in s: return 2
        if "criteria provided, single submitter" in s or "criteria provided, conflicting" in s: return 1
        return 0

    def map_state(clinsig: str) -> str:
        s = (clinsig or "").strip().lower()
        if "conflicting" in s: return "Conf"
        if "uncertain significance" in s: return "VUS"
        if "pathogenic" in s and "benign" not in s: return "LPP"
        if "benign" in s and "pathogenic" not in s: return "LBB"
        return "Other"

    for ym in snap_yms:
        st_map, _ = m29.parse_snapshot(ym)
        for aid, rec in st_map.items():
            if aid in cohort_vids:
                st = "Conf" if rec["state"] == "Conflicting" else rec["state"]
                hist[aid][ym] = (st, rec["stars"])

    end_f = ym_to_float("2026-12")
    g2_rows = []
    for row in df.itertuples(index=False):
        vid = str(row.vid)
        hmap = hist.get(vid, {})
        h = [(ym, hmap[ym][0], hmap[ym][1]) for ym in sorted(hmap.keys())]
        if not h:
            g2_rows.append((float(row.ever_def_time_yr), 0))
            continue
        t0_idx = next((i for i, x in enumerate(h) if x[0] >= row.t0_ym), 0)
        t0_v = ym_to_float(h[t0_idx][0])
        st_out, tm_out = 0, max(end_f - t0_v, 0.01)
        for ym, st, stars in h[t0_idx + 1:]:
            if st in ("LPP", "LBB") and stars >= 2:
                st_out = 1 if st == "LPP" else 2
                tm_out = max(ym_to_float(ym) - t0_v, 0.01)
                break
        g2_rows.append((tm_out, st_out))

    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as tf:
        g2_csv = tf.name
        w = csv.writer(tf)
        w.writerow(["time_yr", "state"])
        w.writerows(g2_rows)

    r_code = f'''
suppressPackageStartupMessages({{ library(survival); library(sandwich); library(lmtest); library(jsonlite) }})
rin <- "{R_IN}"
df <- read.csv(file.path(rin, "vus_competing_risks.csv"), stringsAsFactors=FALSE)
df <- df[is.finite(df$time_yr) & df$time_yr > 0, ]
df$ever_def_any <- ifelse(df$ever_def_state %in% c(1, 2), 1, 0)
fc <- survfit(Surv(ever_def_time_yr, ever_def_any) ~ 1, data=df)
smc <- summary(fc, times=c(5, 10), extend=TRUE)

g2 <- read.csv("{g2_csv}", stringsAsFactors=FALSE)
g2$any_def <- ifelse(g2$state %in% c(1, 2), 1, 0)
fg2_any <- survfit(Surv(time_yr, any_def) ~ 1, data=g2)
sg2_any <- summary(fg2_any, times=c(5, 10), extend=TRUE)
g2_fac <- factor(g2$state, levels=c(0,1,2), labels=c("cens","LPP","LBB"))
fg2_ms <- survfit(Surv(time_yr, g2_fac) ~ 1, data=g2)
sg2_ms <- summary(fg2_ms, times=c(5, 10), extend=TRUE)

its <- read.csv(file.path(rin, "monthly_gene_resolution_panel.csv"), stringsAsFactors=FALSE)
its <- its[is.finite(its$res_rate_per_1000_vus_mo) & its$at_risk_vus >= 50, ]

fit_twfe <- function(dat) {{
  dat$gene_f <- factor(dat$gene); dat$ym_f <- factor(dat$ym)
  f <- lm(res_rate_per_1000_vus_mo ~ post_vcep_rule + post_mave_sge + gene_f + ym_f, data=dat)
  vc <- vcovCL(f, cluster = ~ gene_f, type="HC1")
  ct <- coeftest(f, vcov.=vc, df=9); ci <- confint(ct)
  list(
    n = nrow(dat),
    vcep = list(est=round(ct["post_vcep_rule",1],3), ci_low=round(ci["post_vcep_rule",1],3), ci_high=round(ci["post_vcep_rule",2],3), p=ct["post_vcep_rule",4]),
    mave = list(est=round(ct["post_mave_sge",1],3), ci_low=round(ci["post_mave_sge",1],3), ci_high=round(ci["post_mave_sge",2],3), p=ct["post_mave_sge",4])
  )
}}

fit_sa <- function(dat) {{
  dat$gene_f <- factor(dat$gene); dat$ym_f <- factor(dat$ym)
  vcep_cohs <- list(c1=c("CDH1"), c2=c("TP53"), c3=c("ATM"), c4=c("PALB2"), c5=c("BRCA1","BRCA2"))
  mave_cohs <- list(m1=c("BRCA1","TP53"), m2=c("RAD51C"), m3=c("BRCA2"))
  v_vars <- c(); v_w <- c()
  for (nm in names(vcep_cohs)) {{ v <- paste0("v_", nm); dat[[v]] <- as.numeric(dat$gene %in% vcep_cohs[[nm]] & dat$post_vcep_rule == 1); v_vars <- c(v_vars, v); v_w <- c(v_w, sum(dat[[v]])) }}
  v_w <- v_w / sum(v_w)
  fv <- lm(as.formula(paste("res_rate_per_1000_vus_mo ~", paste(c(v_vars, "post_mave_sge", "gene_f", "ym_f"), collapse=" + "))), data=dat)
  vcv <- vcovCL(fv, cluster = ~ gene_f, type="HC1")
  ev <- sum(v_w * coef(fv)[v_vars]); sev <- sqrt(as.numeric(t(v_w) %*% vcv[v_vars, v_vars] %*% v_w))
  pv <- 2 * pt(-abs(ev / sev), df=9)

  m_vars <- c(); m_w <- c()
  for (nm in names(mave_cohs)) {{ v <- paste0("m_", nm); dat[[v]] <- as.numeric(dat$gene %in% mave_cohs[[nm]] & dat$post_mave_sge == 1); m_vars <- c(m_vars, v); m_w <- c(m_w, sum(dat[[v]])) }}
  m_w <- m_w / sum(m_w)
  fm <- lm(as.formula(paste("res_rate_per_1000_vus_mo ~", paste(c(m_vars, "post_vcep_rule", "gene_f", "ym_f"), collapse=" + "))), data=dat)
  vcm <- vcovCL(fm, cluster = ~ gene_f, type="HC1")
  em <- sum(m_w * coef(fm)[m_vars]); sem <- sqrt(as.numeric(t(m_w) %*% vcm[m_vars, m_vars] %*% m_w))
  pm <- 2 * pt(-abs(em / sem), df=9)
  tcrit <- qt(0.975, df=9)
  list(
    n = nrow(dat),
    vcep = list(est=round(ev,3), ci_low=round(ev-tcrit*sev,3), ci_high=round(ev+tcrit*sev,3), p=pv),
    mave = list(est=round(em,3), ci_low=round(em-tcrit*sem,3), ci_high=round(em+tcrit*sem,3), p=pm)
  )
}}

its_full <- read.csv(file.path(rin, "monthly_gene_resolution_panel.csv"), stringsAsFactors=FALSE)
ctrl_df <- aggregate(res_rate_per_1000_vus_mo ~ ym + t_idx, data=its_full[its_full$gene %in% c("CHEK2","RAD51D","BARD1"), ], FUN=mean, na.rm=TRUE)
names(ctrl_df)[3] <- "ctrl_rate"
fit_cits <- function(g, cut_ym) {{
  gd <- its_full[its_full$gene == g, c("ym", "t_idx", "res_rate_per_1000_vus_mo")]
  m <- merge(gd, ctrl_df, by=c("ym", "t_idx")); m <- m[order(m$t_idx), ]
  m$diff_rate <- m$res_rate_per_1000_vus_mo - m$ctrl_rate
  t_cut <- min(m$t_idx[m$ym >= cut_ym])
  m$post <- as.numeric(m$t_idx >= t_cut); m$t_post <- pmax(0, m$t_idx - t_cut)
  f <- lm(diff_rate ~ t_idx + post + t_post, data=m)
  vc <- NeweyWest(f, lag=3, prewhite=FALSE)
  ct <- coeftest(f, vcov.=vc); ci <- confint(ct)
  list(est=round(ct["t_post",1],3), ci_low=round(ci["t_post",1],3), ci_high=round(ci["t_post",2],3), p=ct["t_post",4])
}}

i_lpp <- which(fg2_ms$states == "LPP"); i_lbb <- which(fg2_ms$states == "LBB")
res_r <- list(
  ever_def_combined_ci = list(
    yr5 = list(n_risk=smc$n.risk[1], cif_pct=round((1-smc$surv[1])*100,2), ci_low_pct=round((1-smc$upper[1])*100,2), ci_high_pct=round((1-smc$lower[1])*100,2)),
    yr10 = list(n_risk=smc$n.risk[2], cif_pct=round((1-smc$surv[2])*100,2), ci_low_pct=round((1-smc$upper[2])*100,2), ci_high_pct=round((1-smc$lower[2])*100,2))
  ),
  ge2star_at_transition_ci = list(
    yr10_combined = list(n_risk=sg2_any$n.risk[2], cif_pct=round((1-sg2_any$surv[2])*100,2), ci_low_pct=round((1-sg2_any$upper[2])*100,2), ci_high_pct=round((1-sg2_any$lower[2])*100,2)),
    yr10_lpp = list(cif_pct=round(as.numeric(sg2_ms$pstate[2, i_lpp])*100,2), ci_low_pct=round(max(0,as.numeric(sg2_ms$lower[2, i_lpp]))*100,2), ci_high_pct=round(min(1,as.numeric(sg2_ms$upper[2, i_lpp]))*100,2)),
    yr10_lbb = list(cif_pct=round(as.numeric(sg2_ms$pstate[2, i_lbb])*100,2), ci_low_pct=round(max(0,as.numeric(sg2_ms$lower[2, i_lbb]))*100,2), ci_high_pct=round(min(1,as.numeric(sg2_ms$upper[2, i_lbb]))*100,2))
  ),
  lag_trunc_2026_06 = list(
    twfe_all = fit_twfe(its[its$ym <= "2026-06", ]),
    twfe_nospike = fit_twfe(its[its$ym <= "2026-06" & its$is_bulk_spike_month == 0, ]),
    sa_nospike = fit_sa(its[its$ym <= "2026-06" & its$is_bulk_spike_month == 0, ])
  ),
  controlled_its_slope_diff = list(
    BRCA1_2018 = fit_cits("BRCA1", "2018-10"),
    CDH1_2018  = fit_cits("CDH1", "2018-11"),
    TP53_2021  = fit_cits("TP53", "2021-01"),
    BRCA2_2023 = fit_cits("BRCA2", "2023-11")
  )
)
cat(toJSON(res_r, auto_unbox=TRUE))
'''
    env = os.environ.copy()
    env["R_LIBS_USER"] = ""
    proc = subprocess.run(["/opt/homebrew/bin/Rscript", "-e", r_code], env=env, capture_output=True, text=True, check=True)
    os.unlink(g2_csv)
    r_res = json.loads(proc.stdout)

    # 2. Check-4: Exact eRepo Approval Date precedence & ENIGMA/eRepo CIs
    s21, _ = m29.parse_snapshot("2021-12")
    vid21 = {r["vid"]: r for r in s21.values() if r["vid"]}
    erows = list(csv.DictReader(open(RAW / "clingen_erepo/clingen_erepo_10genes.tsv", encoding="utf-8"), delimiter="\t"))
    erepo_dates = {}
    for st_t in (2, 1):
        app_dts, pub_dts = [], []
        n_tot = n_post_app = n_conc = 0
        for r in erows:
            if (r.get("Retracted") or "").lower() == "true": continue
            ass = m29.classify_clinsig(r["Assertion"])
            if ass not in ("LPP", "LBB"): continue
            cv = vid21.get((r.get("ClinVar Variation Id") or "").strip())
            if not cv or cv["stars"] != st_t or cv["state"] not in ("LPP", "LBB"): continue
            n_tot += 1
            if cv["state"] == ass: n_conc += 1
            ad = (r.get("Approval Date") or "")[:10]
            app_dts.append(ad)
            pub_dts.append((r.get("Published Date") or "")[:10])
            if ad > "2021-12-31": n_post_app += 1
        erepo_dates[f"star_{st_t}"] = {
            "concordant": n_conc, "total": n_tot,
            "strictly_post_2021_approval": n_post_app,
            "min_approval_date": min(app_dts), "max_approval_date": max(app_dts),
            "min_published_date": min(pub_dts),
        }
    vus_app = []
    for r in erows:
        if (r.get("Retracted") or "").lower() == "true": continue
        ass = m29.classify_clinsig(r["Assertion"])
        cv = vid21.get((r.get("ClinVar Variation Id") or "").strip())
        if cv and ass in ("LPP", "LBB") and cv["state"] == "VUS":
            vus_app.append((r.get("Approval Date") or "")[:10])
    erepo_dates["vus_resolved_from_2021"] = {
        "n": len(vus_app), "strictly_post_2021_approval": sum(d > "2021-12-31" for d in vus_app),
        "min_approval_date": min(vus_app),
    }

    _, p_2vs1 = stats.fisher_exact([[106, 1], [20, 1]])
    val_cis = {
        "enigma_jun2016_2star_strict_pre": cp_ci(256, 256),
        "enigma_jun2016_2star_all": cp_ci(325, 325),
        "enigma_feb2015_1star_strict_pre": cp_ci(814, 814),
        "enigma_feb2015_1star_all": cp_ci(817, 817),
        "erepo_dec2021_2star_overall": cp_ci(106, 107),
        "erepo_dec2021_2star_ppv": cp_ci(89, 89),
        "erepo_dec2021_2star_npv": cp_ci(17, 18),
        "erepo_dec2021_1star_overall": cp_ci(20, 21),
        "erepo_2star_vs_1star_fisher_p": round(float(p_2vs1), 4),
    }

    # 3. Check-9 & Check-10: gnomAD AN, CDH1 NFE AC/AN/FAF95, 7162 vs 6711
    ANC8 = ["nfe", "eas", "afr", "sas", "amr", "fin", "asj", "mid"]
    C5 = ["nfe", "eas", "afr", "sas", "amr"]
    max_an = {a: 0 for a in ANC8}
    med_ans: dict[str, list[int]] = {a: [] for a in ANC8}
    gmap = {}
    for fn in sorted(os.listdir(RAW / "gnomad_v41")):
        if not fn.endswith(".json.gz"): continue
        with gzip.open(RAW / "gnomad_v41" / fn, "rt") as f:
            obj = json.load(f)
        for v in obj.get("variants", []):
            srcs = [s for s in (v.get("exome"), v.get("genome")) if isinstance(s, dict) and len(s.get("filters") or []) == 0]
            if not srcs: continue
            pac, pan = Counter(), Counter()
            for s in srcs:
                for p in s.get("populations") or []:
                    pid = (p.get("id") or "").lower()
                    if pid in ANC8:
                        pac[pid] += int(p.get("ac") or 0)
                        pan[pid] += int(p.get("an") or 0)
            for a in ANC8:
                if pan[a] > max_an[a]: max_an[a] = pan[a]
                if pan[a] > 0: med_ans[a].append(pan[a])
            gmap[v["variant_id"]] = (dict(pac), dict(pan))

    anc_coverage = {
        a: {"max_an": int(max_an[a]), "approx_n_indiv": int(max_an[a] // 2), "median_an": int(np.median(med_ans[a]))}
        for a in ANC8
    }
    pac_c, pan_c = gmap["16-68737526-T-C"]
    nfe_ac, nfe_an = pac_c["nfe"], pan_c["nfe"]
    cdh1_nfe = {
        "variant_id": "16-68737526-T-C",
        "hgvs": "NM_004360.5(CDH1):c.48+63T>C",
        "afr_ac": pac_c["afr"], "afr_an": pan_c["afr"],
        "afr_af_pct": round(pac_c["afr"] / pan_c["afr"] * 100.0, 4),
        "afr_faf95_pct": round(float(stats.gamma.ppf(0.05, a=float(pac_c["afr"])) / float(pan_c["afr"])) * 100.0, 4),
        "nfe_ac": nfe_ac, "nfe_an": nfe_an,
        "nfe_af_pct": round(nfe_ac / nfe_an * 100.0, 4),
        "nfe_faf95_pct": round(float(stats.gamma.ppf(0.05, a=float(nfe_ac)) / float(nfe_an)) * 100.0, 4),
        "cdh1_bs1_pct": 0.1000,
    }

    s26, _ = m29.parse_snapshot("2026-12")
    vus26 = [r for r in s26.values() if r["state"] == "VUS"]
    c_in = c_c5 = c_only_fnd = c_other = ties_af = 0
    for r in vus26:
        gk = r["gkey"]
        if not gk or gk not in gmap: continue
        c_in += 1
        pac, pan = gmap[gk]
        vc5 = [(pac.get(a, 0) / pan.get(a, 1), a) for a in C5 if pan.get(a, 0) >= 200 and pac.get(a, 0) >= 1]
        if vc5:
            c_c5 += 1
            mx = max(x[0] for x in vc5)
            if sum(1 for x in vc5 if abs(x[0] - mx) < 1e-12) > 1:
                ties_af += 1
        else:
            if any(pan.get(a, 0) >= 200 and pac.get(a, 0) >= 1 for a in ("fin", "asj", "mid")):
                c_only_fnd += 1
            else:
                c_other += 1

    out = {
        "n_at_risk": n_at_risk,
        "ten_yr_potential_fu_cohort": {
            "all_t0_le_2016_12": {
                "n": len(df_10yr),
                "n_prevalent": int((df_10yr["t0_ym"] == "2015-02").sum()),
                "n_incident": len(df_inc_10yr),
                "fe_10yr": aj_cif(df_10yr["time_yr"], df_10yr["event_state"], 10.0),
                "ed_10yr": aj_cif(df_10yr["ever_def_time_yr"], df_10yr["ever_def_state"], 10.0),
            },
            "incident_2015_06_to_2016_12": {
                "n": len(df_inc_10yr),
                "fe_10yr": aj_cif(df_inc_10yr["time_yr"], df_inc_10yr["event_state"], 10.0),
                "ed_10yr": aj_cif(df_inc_10yr["ever_def_time_yr"], df_inc_10yr["ever_def_state"], 10.0),
            },
        },
        "pre_june_2023_censor_sensitivity": pre23,
        "r_verified_cis_and_policy": r_res,
        "erepo_temporal_precedence": erepo_dates,
        "external_validation_cis": val_cis,
        "gnomad_ancestry_coverage": anc_coverage,
        "cdh1_c48_63_nfe_audit": cdh1_nfe,
        "pure_vus_7162_to_6711_reconciliation": {
            "mapped_qc_pass_pure_vus": c_in,
            "valid_c5_popmax": c_c5,
            "excluded_from_c5": c_in - c_c5,
            "founder_only_fin_asj_mid": c_only_fnd,
            "other_remaining_or_c5_an_lt_200": c_other,
            "c5_af_ties": ties_af,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("WROTE:", OUT_JSON)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
