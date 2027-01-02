#!/usr/bin/env Rscript
# R 4.5.3 Statistical Engine for Ten-Gene Hereditary Breast Cancer VUS Audit:
#   1. Competing-Risk Multi-State Aalen-Johansen Cumulative Incidence Functions (survival::survfit)
#      at 1, 3, 5, and 10 years (State 0: Persistent VUS, 1: LP/P Upgrade, 2: LB/B Downgrade, 3: Conflicting)
#      overall, by penetrance tier, by gene, by molecular consequence, by >=2-star / incident sensitivities,
#      and by gnomAD final Popmax genetic ancestry!
#   2. Fine-Gray Competing-Risk Subdistribution Hazard Ratios (cmprsk::crr) + Gray's Test (cmprsk::cuminc)
#      for penetrance tier, molecular type, and cross-ancestry VUS resolution disparity (EAS/AFR/SAS/AMR vs NFE).
#   3. Newey-West Autocorrelation-Consistent Interrupted Time-Series (ITS) & Cluster-Robust
#      Difference-in-Differences (DiD) evaluating ClinGen VCEP & MAVE/SGE acceleration vs parallel control genes,
#      plus spike-excluded sensitivity (removing top single-lab bulk-upload months).

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(sandwich)
  library(lmtest)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else file.path(dirname(getwd()), "03_results")
in_dir <- file.path(res_dir, "r_inputs")

writeLines(capture.output(sessionInfo()), file.path(res_dir, "r_session_info.txt"))

out <- list()

# Helper: extract Aalen-Johansen CIF (State 1=LP/P, 2=LB/B, 3=Conflicting) at fixed year horizons
extract_aj_cif <- function(df_sub, horizons = c(1, 3, 5, 10)) {
  if (nrow(df_sub) < 10) return(NULL)
  st_fac <- factor(df_sub$event_state, levels = c(0, 1, 2, 3), labels = c("cens", "LPP", "LBB", "Conf"))
  fit <- survfit(Surv(time_yr, st_fac) ~ 1, data = df_sub)
  sm <- summary(fit, times = horizons, extend = TRUE)
  res <- list(
    n = nrow(df_sub),
    n_lpp = sum(df_sub$event_state == 1),
    n_lbb = sum(df_sub$event_state == 2),
    n_conf = sum(df_sub$event_state == 3),
    n_pers = sum(df_sub$event_state == 0)
  )
  # Column indices for states in sm$pstate
  st_names <- fit$states
  for (i in seq_along(horizons)) {
    h_lbl <- paste0("yr_", horizons[i])
    row_out <- list()
    for (sn in c("LPP", "LBB", "Conf")) {
      col_i <- which(st_names == sn)
      if (length(col_i) == 1) {
        p_val <- as.numeric(sm$pstate[i, col_i])
        lo_val <- as.numeric(sm$lower[i, col_i])
        hi_val <- as.numeric(sm$upper[i, col_i])
        row_out[[sn]] <- list(
          cif_pct = round(p_val * 100.0, 2),
          ci_low_pct = round(max(0, lo_val) * 100.0, 2),
          ci_high_pct = round(min(1, hi_val) * 100.0, 2)
        )
      }
    }
    # Resolved = LPP + LBB
    p_res <- (row_out$LPP$cif_pct %||% 0) + (row_out$LBB$cif_pct %||% 0)
    row_out$Resolved_pct <- round(p_res, 2)
    row_out$Persistent_pct <- round(max(0, 100.0 - p_res - (row_out$Conf$cif_pct %||% 0)), 2)
    res[[h_lbl]] <- row_out
  }
  # Also compute smooth yearly curve 0..11 years for Figure 2A
  yr_grid <- seq(0, 11, by = 0.5)
  sm_g <- summary(fit, times = yr_grid, extend = TRUE)
  curve_df <- list()
  for (j in seq_along(yr_grid)) {
    i_lpp <- which(st_names == "LPP"); i_lbb <- which(st_names == "LBB"); i_cnf <- which(st_names == "Conf")
    curve_df[[j]] <- list(
      yr = yr_grid[j],
      lpp_pct = if (length(i_lpp) == 1) round(as.numeric(sm_g$pstate[j, i_lpp]) * 100, 2) else 0,
      lpp_lo  = if (length(i_lpp) == 1) round(max(0, as.numeric(sm_g$lower[j, i_lpp])) * 100, 2) else 0,
      lpp_hi  = if (length(i_lpp) == 1) round(min(1, as.numeric(sm_g$upper[j, i_lpp])) * 100, 2) else 0,
      lbb_pct = if (length(i_lbb) == 1) round(as.numeric(sm_g$pstate[j, i_lbb]) * 100, 2) else 0,
      lbb_lo  = if (length(i_lbb) == 1) round(max(0, as.numeric(sm_g$lower[j, i_lbb])) * 100, 2) else 0,
      lbb_hi  = if (length(i_lbb) == 1) round(min(1, as.numeric(sm_g$upper[j, i_lbb])) * 100, 2) else 0,
      conf_pct = if (length(i_cnf) == 1) round(as.numeric(sm_g$pstate[j, i_cnf]) * 100, 2) else 0
    )
  }
  res$curve <- curve_df
  res
}

# Helper 2: Secondary Ever-Definitive 3-State Aalen-Johansen CIF (0=Unresolved, 1=Ever LP/P, 2=Ever LB/B)
extract_aj_ever_def <- function(df_sub, horizons = c(1, 3, 5, 10)) {
  if (nrow(df_sub) < 10) return(NULL)
  st_fac <- factor(df_sub$ever_def_state, levels = c(0, 1, 2), labels = c("cens", "LPP", "LBB"))
  fit <- survfit(Surv(ever_def_time_yr, st_fac) ~ 1, data = df_sub)
  sm <- summary(fit, times = horizons, extend = TRUE)
  res <- list(
    n = nrow(df_sub),
    n_lpp = sum(df_sub$ever_def_state == 1),
    n_lbb = sum(df_sub$ever_def_state == 2),
    n_unres = sum(df_sub$ever_def_state == 0)
  )
  st_names <- fit$states
  for (i in seq_along(horizons)) {
    h_lbl <- paste0("yr_", horizons[i])
    row_out <- list()
    for (sn in c("LPP", "LBB")) {
      col_i <- which(st_names == sn)
      if (length(col_i) == 1) {
        p_val <- as.numeric(sm$pstate[i, col_i])
        lo_val <- as.numeric(sm$lower[i, col_i])
        hi_val <- as.numeric(sm$upper[i, col_i])
        row_out[[sn]] <- list(
          cif_pct = round(p_val * 100.0, 2),
          ci_low_pct = round(max(0, lo_val) * 100.0, 2),
          ci_high_pct = round(min(1, hi_val) * 100.0, 2)
        )
      }
    }
    p_res <- (row_out$LPP$cif_pct %||% 0) + (row_out$LBB$cif_pct %||% 0)
    row_out$Resolved_pct <- round(p_res, 2)
    res[[h_lbl]] <- row_out
  }
  res
}

`%||%` <- function(a, b) if (!is.null(a) && is.finite(a)) a else b

# ---------------------------------------------------------------------------
# 1. Load Strict T0 Competing-Risk VUS Cohort
# ---------------------------------------------------------------------------
df <- read.csv(file.path(in_dir, "vus_competing_risks.csv"), stringsAsFactors = FALSE)
df <- df[is.finite(df$time_yr) & df$time_yr > 0, ]

out$overall_aj <- extract_aj_cif(df)
out$incident_only_aj <- extract_aj_cif(df[df$is_incident == 1, ])
out$ge2star_aj <- extract_aj_cif(df[df$max_stars >= 2, ])
out$missense_only_aj <- extract_aj_cif(df[df$mol_class == "Missense", ])

# Secondary Endpoint: Ever-Definitive Resolution (allowing transient Conflicting intermediate state!)
out$ever_def_overall_aj <- extract_aj_ever_def(df)
out$ever_def_by_penetrance_aj <- list(
  High = extract_aj_ever_def(df[df$penetrance == "High", ]),
  Moderate = extract_aj_ever_def(df[df$penetrance == "Moderate", ])
)
out$ever_def_by_gene_aj <- list()
for (g in c("BRCA1", "BRCA2", "PALB2", "TP53", "CDH1", "CHEK2", "ATM", "RAD51C", "RAD51D", "BARD1")) {
  out$ever_def_by_gene_aj[[g]] <- extract_aj_ever_def(df[df$gene == g, ])
}
ci_pen_ed <- cmprsk::cuminc(ftime = df$ever_def_time_yr, fstatus = df$ever_def_state, group = df$penetrance, cencode = 0)
out$gray_test_ever_def_penetrance <- list(
  lpp_p = as.numeric(ci_pen_ed$Tests["1", "pv"]),
  lbb_p = as.numeric(ci_pen_ed$Tests["2", "pv"])
)

out$by_penetrance_aj <- list(
  High = extract_aj_cif(df[df$penetrance == "High", ]),
  Moderate = extract_aj_cif(df[df$penetrance == "Moderate", ])
)

genes_order <- c("BRCA1", "BRCA2", "PALB2", "TP53", "CDH1", "CHEK2", "ATM", "RAD51C", "RAD51D", "BARD1")
out$by_gene_aj <- list()
for (g in genes_order) {
  out$by_gene_aj[[g]] <- extract_aj_cif(df[df$gene == g, ])
}

out$by_mol_class_aj <- list()
for (mc in c("Missense", "Synonymous", "Splice_Canonical", "Truncating_LoF", "InFrame_Indel", "Intronic_UTR")) {
  sub_m <- df[df$mol_class == mc, ]
  if (nrow(sub_m) >= 20) out$by_mol_class_aj[[mc]] <- extract_aj_cif(sub_m)
}

# Gray's test: High vs Moderate penetrance
ci_pen <- cmprsk::cuminc(ftime = df$time_yr, fstatus = df$event_state, group = df$penetrance, cencode = 0)
out$gray_test_penetrance <- list(
  lpp_p = as.numeric(ci_pen$Tests["1", "pv"]),
  lbb_p = as.numeric(ci_pen$Tests["2", "pv"]),
  conf_p = as.numeric(ci_pen$Tests["3", "pv"])
)

# Fine-Gray competing-risk regressions (cmprsk::crr)
run_fg <- function(sub_df, cov_mat, failcode) {
  if (sum(sub_df$event_state == failcode) < 15) return(NULL)
  fit <- tryCatch(cmprsk::crr(ftime = sub_df$time_yr, fstatus = sub_df$event_state, cov1 = cov_mat, failcode = failcode, cencode = 0),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  sm <- summary(fit)
  cf <- sm$coef
  ci <- sm$conf.int
  res <- list(n = nrow(sub_df), events = sum(sub_df$event_state == failcode), terms = list())
  for (rn in rownames(cf)) {
    res$terms[[rn]] <- list(
      shr = round(as.numeric(ci[rn, "exp(coef)"]), 3),
      ci_low = round(as.numeric(ci[rn, "2.5%"]), 3),
      ci_high = round(as.numeric(ci[rn, "97.5%"]), 3),
      p = as.numeric(cf[rn, "p-value"])
    )
  }
  res
}

# Model A: High vs Moderate Penetrance (full molecular-class adjustment + entry year + gnomAD presence)
df$is_high_pen <- as.numeric(df$penetrance == "High")
df$is_syn <- as.numeric(df$mol_class == "Synonymous")
df$is_splice_lof <- as.numeric(df$mol_class %in% c("Splice_Canonical", "Truncating_LoF"))
df$is_intronic <- as.numeric(df$mol_class == "Intronic_UTR")
df$is_inframe <- as.numeric(df$mol_class == "InFrame_Indel")
df$in_gnomad <- as.numeric(df$in_gnomad_v41 == 1)
df$entry_yr_c <- df$entry_year - 2019.0
X_pen <- as.matrix(df[, c("is_high_pen", "is_syn", "is_splice_lof", "is_intronic", "is_inframe", "in_gnomad", "entry_yr_c")])
out$fine_gray_penetrance <- list(
  upgrade_lpp = run_fg(df, X_pen, 1),
  downgrade_lbb = run_fg(df, X_pen, 2),
  conflicting = run_fg(df, X_pen, 3)
)

# Model B: Cross-Ancestry VUS Resolution Disparity (among gnomAD final-observed VUS with defined Popmax ancestry!)
df_anc <- df[df$popmax_anc %in% c("nfe", "eas", "afr", "sas", "amr", "fin", "asj", "mid"), ]
out$by_ancestry_aj <- list()
for (anc in c("nfe", "eas", "afr", "sas", "amr", "fin", "asj", "mid")) {
  sub_a <- df_anc[df_anc$popmax_anc == anc, ]
  if (nrow(sub_a) >= 20) out$by_ancestry_aj[[anc]] <- extract_aj_cif(sub_a)
}

# Gray's test across major 5 ancestries (NFE, EAS, AFR, SAS, AMR)
df_anc5 <- df_anc[df_anc$popmax_anc %in% c("nfe", "eas", "afr", "sas", "amr"), ]
if (nrow(df_anc5) >= 100) {
  ci_anc <- cmprsk::cuminc(ftime = df_anc5$time_yr, fstatus = df_anc5$event_state, group = df_anc5$popmax_anc, cencode = 0)
  out$gray_test_ancestry5 <- list(
    lpp_p = if ("1" %in% rownames(ci_anc$Tests)) as.numeric(ci_anc$Tests["1", "pv"]) else NA_real_,
    lbb_p = if ("2" %in% rownames(ci_anc$Tests)) as.numeric(ci_anc$Tests["2", "pv"]) else NA_real_,
    conf_p = if ("3" %in% rownames(ci_anc$Tests)) as.numeric(ci_anc$Tests["3", "pv"]) else NA_real_
  )
  # Fine-Gray / Cox sHR (EAS, AFR, SAS, AMR vs NFE reference, FULL molecular-class adjustment including is_intronic & is_inframe!)
  df_anc5$anc_eas <- as.numeric(df_anc5$popmax_anc == "eas")
  df_anc5$anc_afr <- as.numeric(df_anc5$popmax_anc == "afr")
  df_anc5$anc_sas <- as.numeric(df_anc5$popmax_anc == "sas")
  df_anc5$anc_amr <- as.numeric(df_anc5$popmax_anc == "amr")
  df_anc5$log10_popmax_af <- log10(pmax(df_anc5$popmax_af, 1e-7))
  X_anc_crude <- as.matrix(df_anc5[, c("anc_eas", "anc_afr", "anc_sas", "anc_amr")])
  X_anc_adj <- as.matrix(df_anc5[, c("anc_eas", "anc_afr", "anc_sas", "anc_amr", "is_high_pen", "is_syn", "is_splice_lof", "is_intronic", "is_inframe", "log10_popmax_af", "entry_yr_c")])
  # Also combined Definitive Resolution (event_def: 1 = LPP or LBB, 2 = Conflicting)
  df_anc5$event_def <- ifelse(df_anc5$event_state %in% c(1, 2), 1, ifelse(df_anc5$event_state == 3, 2, 0))
  fit_def_crude <- cmprsk::crr(ftime = df_anc5$time_yr, fstatus = df_anc5$event_def, cov1 = X_anc_crude, failcode = 1, cencode = 0)
  fit_def_adj   <- cmprsk::crr(ftime = df_anc5$time_yr, fstatus = df_anc5$event_def, cov1 = X_anc_adj, failcode = 1, cencode = 0)
  pack_crr <- function(f) {
    sm <- summary(f); cf <- sm$coef; ci <- sm$conf.int
    res <- list()
    for (rn in rownames(cf)) res[[rn]] <- list(shr = round(as.numeric(ci[rn, "exp(coef)"]), 3), ci_low = round(as.numeric(ci[rn, "2.5%"]), 3), ci_high = round(as.numeric(ci[rn, "97.5%"]), 3), p = as.numeric(cf[rn, "p-value"]))
    res
  }
  out$fine_gray_ancestry <- list(
    n = nrow(df_anc5),
    downgrade_lbb_crude = run_fg(df_anc5, X_anc_crude, 2),
    downgrade_lbb_adj   = run_fg(df_anc5, X_anc_adj, 2),
    upgrade_lpp_adj     = run_fg(df_anc5, X_anc_adj, 1),
    definitive_res_crude = pack_crr(fit_def_crude),
    definitive_res_adj   = pack_crr(fit_def_adj)
  )

  # Secondary Ever-Definitive Cross-Ancestry Models (FULL molecular-class adjustment!)
  # Note: binary pooled ever_def_bin (0/1, no competing state) reduces to multivariable Cox PH;
  # we also compute true competing-risk Fine-Gray models for LB/B (failcode=2) & LP/P (failcode=1)!
  df_anc5$ever_def_bin <- ifelse(df_anc5$ever_def_state %in% c(1, 2), 1, 0)
  fit_ed_crude <- cmprsk::crr(ftime = df_anc5$ever_def_time_yr, fstatus = df_anc5$ever_def_bin, cov1 = X_anc_crude, failcode = 1, cencode = 0)
  fit_ed_adj   <- cmprsk::crr(ftime = df_anc5$ever_def_time_yr, fstatus = df_anc5$ever_def_bin, cov1 = X_anc_adj, failcode = 1, cencode = 0)
  fit_ed_lbb   <- cmprsk::crr(ftime = df_anc5$ever_def_time_yr, fstatus = df_anc5$ever_def_state, cov1 = X_anc_adj, failcode = 2, cencode = 0)
  fit_ed_lpp   <- cmprsk::crr(ftime = df_anc5$ever_def_time_yr, fstatus = df_anc5$ever_def_state, cov1 = X_anc_adj, failcode = 1, cencode = 0)
  out$ever_def_by_ancestry_aj <- list()
  for (anc in c("nfe", "eas", "afr", "sas", "amr", "fin", "asj", "mid")) {
    sub_a <- df_anc[df_anc$popmax_anc == anc, ]
    if (nrow(sub_a) >= 20) out$ever_def_by_ancestry_aj[[anc]] <- extract_aj_ever_def(sub_a)
  }
  out$fine_gray_ever_def_ancestry <- list(
    n = nrow(df_anc5),
    events_def = sum(df_anc5$ever_def_bin == 1),
    events_lbb = sum(df_anc5$ever_def_state == 2),
    events_lpp = sum(df_anc5$ever_def_state == 1),
    definitive_res_crude = pack_crr(fit_ed_crude),
    definitive_res_adj   = pack_crr(fit_ed_adj),
    downgrade_lbb_adj    = pack_crr(fit_ed_lbb),
    upgrade_lpp_adj      = pack_crr(fit_ed_lpp)
  )
}

# ---------------------------------------------------------------------------
# 2. Quasi-Experimental Difference-in-Differences (DiD) & Segmented ITS
#    Evaluating ClinGen VCEP & MAVE/SGE Policy Releases on Monthly Resolution Velocity
# ---------------------------------------------------------------------------
its_path <- file.path(in_dir, "monthly_gene_resolution_panel.csv")
if (file.exists(its_path)) {
  its <- read.csv(its_path, stringsAsFactors = FALSE)
  its <- its[is.finite(its$res_rate_per_1000_vus_mo) & its$at_risk_vus >= 50, ]
  its$gene_f <- factor(its$gene)
  its$ym_f <- factor(its$ym)

  # A. Two-Way Fixed-Effects Staggered DiD (Gene FE + Month FE, small-cluster t(df = k-1 = 9) + HC3!)
  fit_did_all <- lm(res_rate_per_1000_vus_mo ~ post_vcep_rule + post_mave_sge + gene_f + ym_f, data = its)
  vc_cl <- sandwich::vcovCL(fit_did_all, cluster = ~ gene_f, type = "HC1")
  ct_all <- lmtest::coeftest(fit_did_all, vcov. = vc_cl, df = 9)

  # Spike-excluded sensitivity (removing top single-lab bulk-upload months!)
  its_nospike <- its[its$is_bulk_spike_month == 0, ]
  fit_did_ns <- lm(res_rate_per_1000_vus_mo ~ post_vcep_rule + post_mave_sge + gene_f + ym_f, data = its_nospike)
  vc_ns <- sandwich::vcovCL(fit_did_ns, cluster = ~ gene_f, type = "HC1")
  ct_ns <- lmtest::coeftest(fit_did_ns, vcov. = vc_ns, df = 9)

  # 12-Month Pre-Trend Parallel-Trends Lead Test (No-Spike Clean Panel, small-cluster df=9 + HC3!)
  fit_lead <- lm(res_rate_per_1000_vus_mo ~ post_vcep_rule + post_mave_sge + lead12_vcep + lead12_mave + gene_f + ym_f, data = its_nospike)
  vc_lead <- sandwich::vcovCL(fit_lead, cluster = ~ gene_f, type = "HC1")
  ct_lead_cl <- lmtest::coeftest(fit_lead, vcov. = vc_lead, df = 9)
  ct_lead_hc3 <- lmtest::coeftest(fit_lead, vcov. = sandwich::vcovHC(fit_lead, type = "HC3"))

  # Also HC3 heteroskedasticity-consistent SE
  ct_all_hc3 <- lmtest::coeftest(fit_did_all, vcov. = sandwich::vcovHC(fit_did_all, type = "HC3"))
  ct_ns_hc3  <- lmtest::coeftest(fit_did_ns, vcov. = sandwich::vcovHC(fit_did_ns, type = "HC3"))

  pack_term <- function(ct, nm, crit = 1.96) {
    if (!(nm %in% rownames(ct))) return(NULL)
    est <- as.numeric(ct[nm, "Estimate"]); se <- as.numeric(ct[nm, "Std. Error"]); pv <- as.numeric(ct[nm, "Pr(>|t|)"])
    list(est = round(est, 3), se = round(se, 3), ci_low = round(est - crit * se, 3), ci_high = round(est + crit * se, 3), p = pv)
  }
  t_crit_df9 <- qt(0.975, df = 9)

  # B. Gene-Specific Segmented ITS with Newey-West HAC SE (lag=3) for BRCA1 (Findlay SGE Oct 2018), TP53 (MAVE/VCEP), CDH1 (VCEP Nov 2018) vs BARD1/CHEK2/RAD51D pooled control!
  run_its_gene <- function(sub_g, shock_t) {
    sub_g <- sub_g[order(sub_g$t_idx), ]
    sub_g$post <- as.numeric(sub_g$t_idx >= shock_t)
    sub_g$time_after <- pmax(0, sub_g$t_idx - shock_t)
    m <- lm(res_rate_per_1000_vus_mo ~ t_idx + post + time_after, data = sub_g)
    ct_nw <- lmtest::coeftest(m, vcov. = sandwich::NeweyWest(m, lag = 3, prewhite = FALSE))
    list(
      n_months = nrow(sub_g),
      pre_mean = round(mean(sub_g$res_rate_per_1000_vus_mo[sub_g$post == 0], na.rm = TRUE), 2),
      post_mean = round(mean(sub_g$res_rate_per_1000_vus_mo[sub_g$post == 1], na.rm = TRUE), 2),
      level_change = pack_term(ct_nw, "post"),
      slope_change = pack_term(ct_nw, "time_after")
    )
  }

  ctrl_df <- aggregate(res_rate_per_1000_vus_mo ~ t_idx, data = its[its$gene %in% c("BARD1", "CHEK2", "RAD51D"), ], FUN = mean)
  out$did_and_its <- list(
    n_gene_months_all = nrow(its),
    n_gene_months_nospike = nrow(its_nospike),
    cluster_df = 9,
    twfe_did_all_cluster = list(vcep = pack_term(ct_all, "post_vcep_rule", t_crit_df9), mave = pack_term(ct_all, "post_mave_sge", t_crit_df9)),
    twfe_did_all_hc3     = list(vcep = pack_term(ct_all_hc3, "post_vcep_rule"), mave = pack_term(ct_all_hc3, "post_mave_sge")),
    twfe_did_nospike_cluster = list(vcep = pack_term(ct_ns, "post_vcep_rule", t_crit_df9), mave = pack_term(ct_ns, "post_mave_sge", t_crit_df9)),
    twfe_did_nospike_hc3     = list(vcep = pack_term(ct_ns_hc3, "post_vcep_rule"), mave = pack_term(ct_ns_hc3, "post_mave_sge")),
    pretrend_lead12_nospike = list(
      cluster_df9 = list(lead12_vcep = pack_term(ct_lead_cl, "lead12_vcep", t_crit_df9), lead12_mave = pack_term(ct_lead_cl, "lead12_mave", t_crit_df9)),
      hc3 = list(lead12_vcep = pack_term(ct_lead_hc3, "lead12_vcep"), lead12_mave = pack_term(ct_lead_hc3, "lead12_mave"))
    ),
    its_brca1_sge2018  = run_its_gene(its[its$gene == "BRCA1", ], 45),
    its_cdh1_vcep2018  = run_its_gene(its[its$gene == "CDH1", ], 46),
    its_tp53_vcep2021  = run_its_gene(its[its$gene == "TP53", ], 72),
    its_brca2_vcep2023 = run_its_gene(its[its$gene == "BRCA2", ], 106),
    its_ctrl_2018      = run_its_gene(ctrl_df, 45),
    its_ctrl_2021      = run_its_gene(ctrl_df, 72)
  )
}

writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = 6), file.path(res_dir, "r_mstate_its_results.json"))
cat("[R] Saved r_mstate_its_results.json cleanly.\n")
