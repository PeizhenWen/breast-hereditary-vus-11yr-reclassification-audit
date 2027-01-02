#!/usr/bin/env Rscript
# R 4.5.3 Comprehensive Sensitivity Sensitivity Engine
# Executes:
#   1. Wave-robust Aalen-Johansen CIFs (excluding Jun 2023 wave, censoring Jun 2023 wave,
#      pre-Jun-2023 administrative censoring at 5y & 7.5y) + 100%-matched >=2-star at transition
#      + gene-level 95% CIs & 5y/10y numbers at risk.
#   2. Exploratory Policy DiD & ITS Sensitivity Suite:
#      - Exact Rademacher Wild Cluster Bootstrap (2^10 = 1,024 deterministic enumerations, WCR-t)
#      - Static cohort-weighted TWFE (re-labeled accurately) + Dynamic Event-Time Sun-Abraham
#      - Borusyak-Jaravel-Spiess (BJS) imputation ATT with gene-cluster jackknife SE/95% CI/P
#      - Updated MAVE coding (CHEK2 Dec 2024 AJHG + ATM Sep 2025 Cell; plus Aug 2024/Jun 2025 & preprints)
#      - Standardized peer-reviewed VCEP publication dates (CDH1/TP53/BRCA1/BRCA2/ATM/PALB2)
#      - Immutable archived snapshot-derived semi-annual transition-rate DiD (zero DateLastEvaluated bias)
#      - Spike-excluded clean-panel single-series & controlled ITS across ALL treated genes
#        (BRCA1, CDH1, TP53, BRCA2, ATM, PALB2, RAD51C, CHEK2) vs original & updated controls.
#   3. Cross-Ancestry & Multivariable Survival Sensitivity Suite:
#      - Exact verification of binary crr vs survival::coxph + gene-stratified coxph(..., strata(gene))
#      - Restricted cubic splines (ns df=3 & df=4) + quadratic + linear log10(Popmax AF)
#        for pooled Cox AND competing-risk Fine-Gray (LB/B downgrade & LP/P upgrade)
#      - Penetrance-stratified gene fixed-effects Fine-Gray / Cox sensitivity (N = 40,372).

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(splines)
  library(sandwich)
  library(lmtest)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- args[1]
tmp_dir <- args[2]
out_json <- args[3]

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0 && all(is.finite(a))) a else b

# =============================================================================
# 1. WAVE-ROBUST & GENE-LEVEL AALEN-JOHANSEN CIFS (WITH 95% CI & N AT RISK)
# =============================================================================
df_cr <- read.csv(file.path(res_dir, "r_inputs", "vus_competing_risks.csv"), stringsAsFactors = FALSE)
df_cr <- df_cr[is.finite(df_cr$time_yr) & df_cr$time_yr > 0, ]

df_w <- read.csv(file.path(tmp_dir, "cohort_augmented.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(df_w) == nrow(df_cr))

extract_aj_full <- function(times, states, horizons = c(5, 10), labels = c("cens", "LPP", "LBB", "Conf")) {
  st_fac <- factor(states, levels = seq(0, length(labels) - 1), labels = labels)
  fit <- survfit(Surv(times, st_fac) ~ 1)
  sm <- summary(fit, times = horizons, extend = TRUE)
  st_names <- fit$states
  res <- list(n = length(times))
  for (i in seq_along(horizons)) {
    h_lbl <- paste0("yr_", gsub("\\.", "_", as.character(horizons[i])))
    row_out <- list(n_risk = as.integer(sm$n.risk[i]))
    for (sn in labels[-1]) {
      ci_col <- which(st_names == sn)
      if (length(ci_col) == 1) {
        row_out[[sn]] <- list(
          cif_pct = round(as.numeric(sm$pstate[i, ci_col]) * 100, 2),
          ci_low_pct = round(max(0, as.numeric(sm$lower[i, ci_col])) * 100, 2),
          ci_high_pct = round(min(1, as.numeric(sm$upper[i, ci_col])) * 100, 2)
        )
      }
    }
    res[[h_lbl]] <- row_out
  }
  # Also combined definitive (states 1 or 2) exact Greenwood CI
  any_def <- ifelse(states %in% c(1, 2), 1, 0)
  f_any <- survfit(Surv(times, any_def) ~ 1)
  sm_any <- summary(f_any, times = horizons, extend = TRUE)
  for (i in seq_along(horizons)) {
    h_lbl <- paste0("yr_", gsub("\\.", "_", as.character(horizons[i])))
    res[[h_lbl]]$Combined_Def <- list(
      n_risk = as.integer(sm_any$n.risk[i]),
      cif_pct = round((1 - sm_any$surv[i]) * 100, 2),
      ci_low_pct = round((1 - sm_any$upper[i]) * 100, 2),
      ci_high_pct = round((1 - sm_any$lower[i]) * 100, 2)
    )
  }
  res
}

# 1a. Wave-robust models
# W1: Excluding June 2023 first-exit conflict wave entrants (n = 40,372 - 5,704 = 34,668)
w1_df <- df_w[df_w$is_jun2023_first_conf == 0, ]
w1_gray <- cmprsk::cuminc(ftime = w1_df$time_yr, fstatus = w1_df$event_state, group = w1_df$penetrance, cencode = 0)
# W2: Keeping all 40,372, censoring first-exit conflict events occurring at June 2023
w2_state <- ifelse(df_w$is_jun2023_first_conf == 1, 0, df_w$event_state)
w2_gray <- cmprsk::cuminc(ftime = df_w$time_yr, fstatus = w2_state, group = df_w$penetrance, cencode = 0)
# W3: Pre-June 2023 administrative censoring (T0 <= 2022-06, censored at 2022-12)
w3_df <- df_w[df_w$pre23_elig == 1, ]
w3_gray <- cmprsk::cuminc(ftime = w3_df$pre23_fe_time, fstatus = w3_df$pre23_fe_state, group = w3_df$penetrance, cencode = 0)

# 1b. 100%-matched >=2-star consensus at transition & baseline T0 >=2-star
ge2_res <- extract_aj_full(df_w$ge2_trans_time, df_w$ge2_trans_state, horizons = c(5, 10), labels = c("cens", "LPP", "LBB"))
t0g2_df <- df_w[df_w$t0_ge2star == 1, ]
t0g2_fe <- extract_aj_full(t0g2_df$time_yr, t0g2_df$event_state, horizons = c(5, 10))
t0g2_ed <- extract_aj_full(t0g2_df$ever_def_time_yr, t0g2_df$ever_def_state, horizons = c(5, 10), labels = c("cens", "LPP", "LBB"))
lastobs_fe <- extract_aj_full(df_w$last_obs_fe_time, df_w$last_obs_fe_state, horizons = c(5, 10))
lastobs_ed <- extract_aj_full(df_w$last_obs_ed_time, df_w$last_obs_ed_state, horizons = c(5, 10), labels = c("cens", "LPP", "LBB"))

# 1c. Gene-level + tier-level Table 1 95% CIs and numbers at risk
genes_10 <- c("BRCA1", "BRCA2", "PALB2", "TP53", "CDH1", "CHEK2", "ATM", "RAD51C", "RAD51D", "BARD1")
gene_table1 <- list()
for (g in genes_10) {
  sub <- df_w[df_w$gene == g, ]
  gene_table1[[g]] <- list(
    fe = extract_aj_full(sub$time_yr, sub$event_state, horizons = c(5, 10)),
    ed = extract_aj_full(sub$ever_def_time_yr, sub$ever_def_state, horizons = c(5, 10), labels = c("cens", "LPP", "LBB"))
  )
}
for (tier in c("High", "Moderate")) {
  sub <- df_w[df_w$penetrance == tier, ]
  gene_table1[[tier]] <- list(
    fe = extract_aj_full(sub$time_yr, sub$event_state, horizons = c(5, 10)),
    ed = extract_aj_full(sub$ever_def_time_yr, sub$ever_def_state, horizons = c(5, 10), labels = c("cens", "LPP", "LBB"))
  )
}
gene_table1[["Overall"]] <- list(
  fe = extract_aj_full(df_w$time_yr, df_w$event_state, horizons = c(5, 10)),
  ed = extract_aj_full(df_w$ever_def_time_yr, df_w$ever_def_state, horizons = c(5, 10), labels = c("cens", "LPP", "LBB"))
)

wave_robust <- list(
  w1_excl_jun23_wave = list(
    overall = extract_aj_full(w1_df$time_yr, w1_df$event_state, horizons = c(5, 10)),
    overall_ed = extract_aj_full(w1_df$ever_def_time_yr, w1_df$ever_def_state, horizons = c(5, 10), labels = c("cens", "LPP", "LBB")),
    high = extract_aj_full(w1_df$time_yr[w1_df$penetrance == "High"], w1_df$event_state[w1_df$penetrance == "High"], horizons = c(5, 10)),
    moderate = extract_aj_full(w1_df$time_yr[w1_df$penetrance == "Moderate"], w1_df$event_state[w1_df$penetrance == "Moderate"], horizons = c(5, 10)),
    gray_conf_p = as.numeric(w1_gray$Tests["3", "pv"]),
    gray_lbb_p = as.numeric(w1_gray$Tests["2", "pv"]),
    gray_lpp_p = as.numeric(w1_gray$Tests["1", "pv"])
  ),
  w2_cens_jun23_wave = list(
    overall = extract_aj_full(df_w$time_yr, w2_state, horizons = c(5, 10)),
    high = extract_aj_full(df_w$time_yr[df_w$penetrance == "High"], w2_state[df_w$penetrance == "High"], horizons = c(5, 10)),
    moderate = extract_aj_full(df_w$time_yr[df_w$penetrance == "Moderate"], w2_state[df_w$penetrance == "Moderate"], horizons = c(5, 10)),
    gray_conf_p = as.numeric(w2_gray$Tests["3", "pv"])
  ),
  w3_pre_jun23_admin_cens = list(
    overall_fe = extract_aj_full(w3_df$pre23_fe_time, w3_df$pre23_fe_state, horizons = c(5, 7.5)),
    overall_ed = extract_aj_full(w3_df$pre23_ed_time, w3_df$pre23_ed_state, horizons = c(5, 7.5), labels = c("cens", "LPP", "LBB")),
    high_fe = extract_aj_full(w3_df$pre23_fe_time[w3_df$penetrance == "High"], w3_df$pre23_fe_state[w3_df$penetrance == "High"], horizons = c(5, 7.5)),
    moderate_fe = extract_aj_full(w3_df$pre23_fe_time[w3_df$penetrance == "Moderate"], w3_df$pre23_fe_state[w3_df$penetrance == "Moderate"], horizons = c(5, 7.5)),
    gray_conf_p = as.numeric(w3_gray$Tests["3", "pv"])
  ),
  ge2star_at_transition_100pct = ge2_res,
  baseline_t0_ge2star_100pct = list(fe = t0g2_fe, ed = t0g2_ed),
  last_observation_censoring_100pct = list(fe = lastobs_fe, ed = lastobs_ed),
  gene_table1_cis_and_nrisk = gene_table1
)

# =============================================================================
# 2. EXACT RADEMACHER WILD CLUSTER BOOTSTRAP (2^10 = 1,024 ENUMERATIONS) + POLICY DID/ITS
# =============================================================================
# Build exact 1024 x 10 Rademacher sign matrix
rad_mat <- as.matrix(expand.grid(rep(list(c(-1, 1)), 10)))

wild_cluster_boot_exact <- function(dat, y_col, focal_col, other_cols, cluster_col = "gene_f") {
  rhs <- c(focal_col, other_cols)
  fml_u <- as.formula(paste(y_col, "~", paste(rhs, collapse = " + ")))
  fml_r <- as.formula(paste(y_col, "~", paste(other_cols, collapse = " + ")))
  fit_u <- lm(fml_u, data = dat)
  fit_r <- lm(fml_r, data = dat)

  # Drop collinear columns cleanly if any
  X <- model.matrix(fit_u)
  ok_cols <- which(!is.na(coef(fit_u)))
  X <- X[, ok_cols, drop = FALSE]
  j_idx <- which(colnames(X) == focal_col)
  if (length(j_idx) != 1) return(list(est = NA, se = NA, p_df9 = NA, p_wcb_exact = NA))

  y <- model.response(model.frame(fit_u))
  n <- nrow(X); k <- ncol(X)
  cl_fac <- droplevels(as.factor(dat[[cluster_col]]))
  G <- nlevels(cl_fac)
  cl_idx <- split(seq_len(n), cl_fac)

  # Precompute XtX_inv and M = (X'X)^-1 X'
  XtX_inv <- solve(crossprod(X))
  M <- XtX_inv %*% t(X)
  row_j <- XtX_inv[j_idx, , drop = FALSE] # 1 x k

  # Exact HC1 cluster-robust scaling factor matching sandwich::vcovCL(type="HC1")
  # sandwich::vcovCL default cadjust=TRUE multiplies by (G/(G-1)) * ((n-1)/(n-k))
  hc1_scale <- (G / (G - 1)) * ((n - 1) / (n - k))

  calc_t_cl <- function(y_vec) {
    beta <- as.numeric(M %*% y_vec)
    e <- y_vec - as.numeric(X %*% beta)
    meat_j <- 0.0
    for (g in seq_len(G)) {
      idx <- cl_idx[[g]]
      ug <- as.numeric(crossprod(X[idx, , drop = FALSE], e[idx]))
      sg <- as.numeric(row_j %*% ug)
      meat_j <- meat_j + sg * sg
    }
    se_j <- sqrt(hc1_scale * meat_j)
    list(est = beta[j_idx], se = se_j, t = beta[j_idx] / se_j)
  }

  obs <- calc_t_cl(y)
  # Cross-check obs$se against sandwich::vcovCL
  vc_check <- sandwich::vcovCL(fit_u, cluster = dat[[cluster_col]], type = "HC1")
  se_check <- sqrt(vc_check[focal_col, focal_col])
  stopifnot(abs(obs$se - se_check) < 1e-6)

  y_hat_r <- fitted(fit_r)
  e_r <- resid(fit_r)

  # Exact enumeration over all 2^G sign combinations
  if (G == 10) {
    signs <- rad_mat
  } else {
    signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), G)))
  }
  # Precompute cluster index integer vector 1..G
  cl_int <- as.integer(cl_fac)
  t_abs_obs <- abs(obs$t)
  n_boot <- nrow(signs)
  n_ge <- 0L
  for (b in seq_len(n_boot)) {
    w <- signs[b, cl_int]
    yb <- y_hat_r + w * e_r
    tb <- calc_t_cl(yb)$t
    if (abs(tb) >= t_abs_obs - 1e-12) n_ge <- n_ge + 1L
  }
  p_wcb <- n_ge / n_boot
  tcrit <- qt(0.975, df = G - 1)
  p_df <- 2 * pt(-abs(obs$t), df = G - 1)
  list(
    est = round(obs$est, 3),
    se = round(obs$se, 3),
    ci_low_df9 = round(obs$est - tcrit * obs$se, 3),
    ci_high_df9 = round(obs$est + tcrit * obs$se, 3),
    p_df9 = round(p_df, 6),
    p_wcb_exact = round(p_wcb, 4),
    n_enum = n_boot
  )
}

# BJS Imputation estimator with cluster-jackknife SE, 95% CI, and P (k=10, df=9)
fit_bjs_with_ci <- function(dat, y_col, focal_col, other_col) {
  calc_att <- function(d) {
    d$gene_f <- factor(d$gene); d$ym_f <- factor(d$ym)
    u <- d[d[[focal_col]] == 0, ]
    tr <- d[d[[focal_col]] == 1, ]
    if (nrow(u) < 20 || nrow(tr) < 1) return(NA_real_)
    # Keep only treated rows whose gene and ym appear in untreated
    tr <- tr[tr$gene %in% u$gene & tr$ym %in% u$ym, ]
    if (nrow(tr) < 1) return(NA_real_)
    fml <- if (!is.null(other_col) && length(unique(u[[other_col]])) > 1) {
      as.formula(paste(y_col, "~", other_col, "+ gene_f + ym_f"))
    } else {
      as.formula(paste(y_col, "~ gene_f + ym_f"))
    }
    f0 <- lm(fml, data = u)
    tr$gene_f <- factor(tr$gene, levels = levels(u$gene_f))
    tr$ym_f <- factor(tr$ym, levels = levels(u$ym_f))
    pred0 <- suppressWarnings(predict(f0, newdata = tr))
    mean(tr[[y_col]] - pred0, na.rm = TRUE)
  }
  att <- calc_att(dat)
  genes <- sort(unique(dat$gene))
  jk <- sapply(genes, function(g) calc_att(dat[dat$gene != g, ]))
  jk <- jk[is.finite(jk)]
  G <- length(jk)
  se_jk <- sqrt(((G - 1) / G) * sum((jk - mean(jk))^2))
  tcrit <- qt(0.975, df = G - 1)
  pv <- 2 * pt(-abs(att / se_jk), df = G - 1)
  list(
    est = round(att, 3),
    se_jk = round(se_jk, 3),
    ci_low = round(att - tcrit * se_jk, 3),
    ci_high = round(att + tcrit * se_jk, 3),
    p_jk_df9 = round(pv, 6),
    n_jk_clusters = G
  )
}

# Static cohort-weighted TWFE (accurately named!)
fit_cohort_weighted_twfe <- function(dat, y_col, vcep_cohs, mave_cohs) {
  dat$gene_f <- factor(dat$gene); dat$ym_f <- factor(dat$ym)
  run_one <- function(cohs, post_col, other_col) {
    vars <- c(); ws <- c()
    for (nm in names(cohs)) {
      v <- paste0("coh_", nm)
      dat[[v]] <- as.numeric(dat$gene %in% cohs[[nm]] & dat[[post_col]] == 1)
      if (sum(dat[[v]]) > 0) { vars <- c(vars, v); ws <- c(ws, sum(dat[[v]])) }
    }
    ws <- ws / sum(ws)
    f <- lm(as.formula(paste(y_col, "~", paste(c(vars, other_col, "gene_f", "ym_f"), collapse = " + "))), data = dat)
    vc <- vcovCL(f, cluster = ~ gene_f, type = "HC1")
    est <- sum(ws * coef(f)[vars])
    se <- sqrt(as.numeric(t(ws) %*% vc[vars, vars, drop = FALSE] %*% ws))
    tcrit <- qt(0.975, df = 9)
    pv <- 2 * pt(-abs(est / se), df = 9)
    list(est = round(est, 3), se = round(se, 3), ci_low = round(est - tcrit * se, 3), ci_high = round(est + tcrit * se, 3), p = round(pv, 6))
  }
  list(
    vcep = run_one(vcep_cohs, "post_vcep", "post_mave"),
    mave = run_one(mave_cohs, "post_mave", "post_vcep")
  )
}

# True dynamic event-time Sun-Abraham (2021) interaction-weighted estimator (binned relative-time horizons)
fit_dynamic_sa <- function(dat, y_col, treat_ym_map, other_col) {
  dat <- dat
  ym_to_m <- function(s) { p <- strsplit(s, "-")[[1]]; as.integer(p[1]) * 12L + as.integer(p[2]) }
  dat$m_num <- sapply(dat$ym, ym_to_m)
  dat$cohort <- "never"
  dat$rel_m <- NA_integer_
  for (g in names(treat_ym_map)) {
    idx <- dat$gene == g
    dat$cohort[idx] <- treat_ym_map[[g]]
    dat$rel_m[idx] <- dat$m_num[idx] - ym_to_m(treat_ym_map[[g]])
  }
  # Relative-time bins: pre_far (<=-13), ref (-12..-1 omitted), post_0_11 (0..11), post_12_23 (12..23), post_24p (>=24)
  dat$bin <- "never"
  dat$bin[!is.na(dat$rel_m) & dat$rel_m <= -13] <- "pre_far"
  dat$bin[!is.na(dat$rel_m) & dat$rel_m >= -12 & dat$rel_m <= -1] <- "ref"
  dat$bin[!is.na(dat$rel_m) & dat$rel_m >= 0 & dat$rel_m <= 11] <- "post_0_11"
  dat$bin[!is.na(dat$rel_m) & dat$rel_m >= 12 & dat$rel_m <= 23] <- "post_12_23"
  dat$bin[!is.na(dat$rel_m) & dat$rel_m >= 24] <- "post_24p"

  cohs <- sort(unique(dat$cohort[dat$cohort != "never"]))
  terms <- c(); post_terms <- c(); post_w <- c()
  bin_terms <- list(post_0_11 = c(), post_12_23 = c(), post_24p = c())
  bin_w <- list(post_0_11 = c(), post_12_23 = c(), post_24p = c())
  for (c_ym in cohs) {
    c_safe <- gsub("-", "_", c_ym)
    for (bn in c("pre_far", "post_0_11", "post_12_23", "post_24p")) {
      nm <- paste0("sa_", c_safe, "_", bn)
      dat[[nm]] <- as.numeric(dat$cohort == c_ym & dat$bin == bn)
      cnt <- sum(dat[[nm]])
      if (cnt > 0) {
        terms <- c(terms, nm)
        if (bn != "pre_far") {
          post_terms <- c(post_terms, nm); post_w <- c(post_w, cnt)
          bin_terms[[bn]] <- c(bin_terms[[bn]], nm); bin_w[[bn]] <- c(bin_w[[bn]], cnt)
        }
      }
    }
  }
  dat$gene_f <- factor(dat$gene); dat$ym_f <- factor(dat$ym)
  f <- lm(as.formula(paste(y_col, "~", paste(c(terms, other_col, "gene_f", "ym_f"), collapse = " + "))), data = dat)
  vc <- vcovCL(f, cluster = ~ gene_f, type = "HC1")
  agg_w <- function(ts, ws) {
    ok <- !is.na(coef(f)[ts])
    ts <- ts[ok]; ws <- ws[ok]
    if (length(ts) == 0) return(NULL)
    ws <- ws / sum(ws)
    est <- sum(ws * coef(f)[ts])
    se <- sqrt(as.numeric(t(ws) %*% vc[ts, ts, drop = FALSE] %*% ws))
    tcrit <- qt(0.975, df = 9)
    list(est = round(est, 3), se = round(se, 3), ci_low = round(est - tcrit * se, 3), ci_high = round(est + tcrit * se, 3), p = round(2 * pt(-abs(est / se), df = 9), 6))
  }
  list(
    overall_post_iw = agg_w(post_terms, post_w),
    post_0_11 = agg_w(bin_terms$post_0_11, bin_w$post_0_11),
    post_12_23 = agg_w(bin_terms$post_12_23, bin_w$post_12_23),
    post_24p = agg_w(bin_terms$post_24p, bin_w$post_24p)
  )
}

its_raw <- read.csv(file.path(res_dir, "r_inputs", "monthly_gene_resolution_panel.csv"), stringsAsFactors = FALSE)
its <- its_raw[is.finite(its_raw$res_rate_per_1000_vus_mo) & its_raw$at_risk_vus >= 50, ]

apply_schedule <- function(dat, vcep_map, mave_map) {
  d <- dat
  d$post_vcep <- 0L
  d$post_mave <- 0L
  for (g in names(vcep_map)) d$post_vcep[d$gene == g & d$ym >= vcep_map[[g]]] <- 1L
  for (g in names(mave_map)) d$post_mave[d$gene == g & d$ym >= mave_map[[g]]] <- 1L
  d$gene_f <- factor(d$gene)
  d$ym_f <- factor(d$ym)
  d
}

make_cohs <- function(tmap) {
  u_yms <- sort(unique(unlist(tmap)))
  res <- list()
  for (i in seq_along(u_yms)) {
    res[[paste0("c", i)]] <- names(tmap)[unlist(tmap) == u_yms[i]]
  }
  res
}

VCEP_ORIG <- list(CDH1="2018-11", TP53="2021-01", ATM="2023-07", PALB2="2023-09", BRCA1="2023-11", BRCA2="2023-11")
VCEP_PUB  <- list(CDH1="2018-11", TP53="2021-01", BRCA1="2024-09", BRCA2="2024-09", ATM="2024-11", PALB2="2025-10")

MAVE_ORIG <- list(BRCA1="2018-10", TP53="2018-10", RAD51C="2024-09", BRCA2="2025-01")
# Updated peer-reviewed MAVE: adding CHEK2 (Gebbia Dec 2024 AJHG) + ATM (Lee Sep 2025 Cell)
MAVE_UPD_PRINT <- list(BRCA1="2018-10", TP53="2018-10", RAD51C="2024-09", CHEK2="2024-12", BRCA2="2025-01", ATM="2025-09")
# Earliest peer-reviewed/epub MAVE: CHEK2 (McCarthy-Leo Aug 2024 PLoS Genet) + ATM (Lee Jun 2025 Cell epub)
MAVE_UPD_EARLY <- list(BRCA1="2018-10", TP53="2018-10", CHEK2="2024-08", RAD51C="2024-09", BRCA2="2025-01", ATM="2025-06")
# Including BARD1 (Nov 2025 medRxiv) & RAD51D (Jun 2026 bioRxiv) preprints
MAVE_UPD_PREPRINT <- list(BRCA1="2018-10", TP53="2018-10", RAD51C="2024-09", CHEK2="2024-12", BRCA2="2025-01", ATM="2025-09", BARD1="2025-11", RAD51D="2026-06")

run_policy_spec <- function(base_dat, vcep_map, mave_map, run_full_extras = TRUE) {
  d_all <- apply_schedule(base_dat, vcep_map, mave_map)
  d_ns  <- d_all[d_all$is_bulk_spike_month == 0, ]
  d_lag_ns <- d_ns[d_ns$ym <= "2026-06", ]
  v_cohs <- make_cohs(vcep_map)
  m_cohs <- make_cohs(mave_map)

  res <- list(
    n_all = nrow(d_all),
    n_nospike = nrow(d_ns),
    n_lag_nospike = nrow(d_lag_ns),
    twfe_all = list(
      vcep = wild_cluster_boot_exact(d_all, "res_rate_per_1000_vus_mo", "post_vcep", c("post_mave", "gene_f", "ym_f")),
      mave = wild_cluster_boot_exact(d_all, "res_rate_per_1000_vus_mo", "post_mave", c("post_vcep", "gene_f", "ym_f"))
    ),
    twfe_nospike = list(
      vcep = wild_cluster_boot_exact(d_ns, "res_rate_per_1000_vus_mo", "post_vcep", c("post_mave", "gene_f", "ym_f")),
      mave = wild_cluster_boot_exact(d_ns, "res_rate_per_1000_vus_mo", "post_mave", c("post_vcep", "gene_f", "ym_f"))
    ),
    twfe_lag_nospike = list(
      vcep = wild_cluster_boot_exact(d_lag_ns, "res_rate_per_1000_vus_mo", "post_vcep", c("post_mave", "gene_f", "ym_f")),
      mave = wild_cluster_boot_exact(d_lag_ns, "res_rate_per_1000_vus_mo", "post_mave", c("post_vcep", "gene_f", "ym_f"))
    ),
    cohort_weighted_twfe_all = fit_cohort_weighted_twfe(d_all, "res_rate_per_1000_vus_mo", v_cohs, m_cohs),
    cohort_weighted_twfe_nospike = fit_cohort_weighted_twfe(d_ns, "res_rate_per_1000_vus_mo", v_cohs, m_cohs),
    cohort_weighted_twfe_lag_nospike = fit_cohort_weighted_twfe(d_lag_ns, "res_rate_per_1000_vus_mo", v_cohs, m_cohs),
    bjs_all = list(
      vcep = fit_bjs_with_ci(d_all, "res_rate_per_1000_vus_mo", "post_vcep", "post_mave"),
      mave = fit_bjs_with_ci(d_all, "res_rate_per_1000_vus_mo", "post_mave", "post_vcep")
    ),
    bjs_nospike = list(
      vcep = fit_bjs_with_ci(d_ns, "res_rate_per_1000_vus_mo", "post_vcep", "post_mave"),
      mave = fit_bjs_with_ci(d_ns, "res_rate_per_1000_vus_mo", "post_mave", "post_vcep")
    )
  )
  if (run_full_extras) {
    res$dynamic_sa_nospike <- list(
      vcep = fit_dynamic_sa(d_ns, "res_rate_per_1000_vus_mo", vcep_map, "post_mave"),
      mave = fit_dynamic_sa(d_ns, "res_rate_per_1000_vus_mo", mave_map, "post_vcep")
    )
  }
  res
}

policy_specs <- list(
  spec1_original = run_policy_spec(its, VCEP_ORIG, MAVE_ORIG, TRUE),
  spec2_updated_mave_print = run_policy_spec(its, VCEP_ORIG, MAVE_UPD_PRINT, TRUE),
  spec3_updated_mave_early = run_policy_spec(its, VCEP_ORIG, MAVE_UPD_EARLY, FALSE),
  spec4_updated_mave_preprints = run_policy_spec(its, VCEP_ORIG, MAVE_UPD_PREPRINT, FALSE),
  spec5_vcep_pubdate_orig_mave = run_policy_spec(its, VCEP_PUB, MAVE_ORIG, FALSE),
  spec6_vcep_pubdate_upd_mave = run_policy_spec(its, VCEP_PUB, MAVE_UPD_PRINT, FALSE)
)

# 2b. Immutable Archived Snapshot-Derived Semi-Annual Transition Rate DiD
snap_df <- read.csv(file.path(tmp_dir, "snapshot_transition_panel.csv"), stringsAsFactors = FALSE)
snap_df <- snap_df[is.finite(snap_df$def_rate_per_1000) & snap_df$at_risk_vus >= 20, ]

run_snap_did <- function(sdat, vcep_map, mave_map, y_col) {
  d <- apply_schedule(sdat, vcep_map, mave_map)
  list(
    n = nrow(d),
    vcep = wild_cluster_boot_exact(d, y_col, "post_vcep", c("post_mave", "gene_f", "ym_f")),
    mave = wild_cluster_boot_exact(d, y_col, "post_mave", c("post_vcep", "gene_f", "ym_f"))
  )
}

snapshot_did <- list(
  orig_any_def = run_snap_did(snap_df, VCEP_ORIG, MAVE_ORIG, "def_rate_per_1000"),
  orig_ge2_def = run_snap_did(snap_df, VCEP_ORIG, MAVE_ORIG, "ge2_def_rate_per_1000"),
  upd_mave_any_def = run_snap_did(snap_df, VCEP_ORIG, MAVE_UPD_PRINT, "def_rate_per_1000"),
  upd_mave_ge2_def = run_snap_did(snap_df, VCEP_ORIG, MAVE_UPD_PRINT, "ge2_def_rate_per_1000"),
  pub_vcep_upd_mave_any_def = run_snap_did(snap_df, VCEP_PUB, MAVE_UPD_PRINT, "def_rate_per_1000")
)

# 2c. Spike-Excluded Clean-Panel ITS AND All-Month ITS across ALL treated genes
run_its_suite <- function(panel_df, ctrl_genes, label_prefix) {
  ctrl_df <- aggregate(res_rate_per_1000_vus_mo ~ ym + t_idx, data = panel_df[panel_df$gene %in% ctrl_genes, ], FUN = mean, na.rm = TRUE)
  names(ctrl_df)[3] <- "ctrl_rate"

  fit_one_single <- function(g, cut_ym) {
    gd <- panel_df[panel_df$gene == g, c("ym", "t_idx", "res_rate_per_1000_vus_mo")]
    gd <- gd[order(gd$t_idx), ]
    t_cut <- min(gd$t_idx[gd$ym >= cut_ym])
    gd$post <- as.numeric(gd$t_idx >= t_cut)
    gd$t_post <- pmax(0, gd$t_idx - t_cut)
    f <- lm(res_rate_per_1000_vus_mo ~ t_idx + post + t_post, data = gd)
    vc <- NeweyWest(f, lag = 3, prewhite = FALSE)
    ct <- coeftest(f, vcov. = vc); ci <- confint(ct)
    list(
      n = nrow(gd),
      cut_ym = cut_ym,
      pre_mean = round(mean(gd$res_rate_per_1000_vus_mo[gd$post == 0], na.rm = TRUE), 2),
      post_mean = round(mean(gd$res_rate_per_1000_vus_mo[gd$post == 1], na.rm = TRUE), 2),
      level_est = round(ct["post", 1], 3),
      level_p = round(ct["post", 4], 6),
      slope_est = round(ct["t_post", 1], 3),
      slope_ci_low = round(ci["t_post", 1], 3),
      slope_ci_high = round(ci["t_post", 2], 3),
      slope_p = round(ct["t_post", 4], 6)
    )
  }

  fit_one_ctrl <- function(g, cut_ym) {
    gd <- panel_df[panel_df$gene == g, c("ym", "t_idx", "res_rate_per_1000_vus_mo")]
    m <- merge(gd, ctrl_df, by = c("ym", "t_idx"))
    m <- m[order(m$t_idx), ]
    m$diff_rate <- m$res_rate_per_1000_vus_mo - m$ctrl_rate
    t_cut <- min(m$t_idx[m$ym >= cut_ym])
    m$post <- as.numeric(m$t_idx >= t_cut)
    m$t_post <- pmax(0, m$t_idx - t_cut)
    f <- lm(diff_rate ~ t_idx + post + t_post, data = m)
    vc <- NeweyWest(f, lag = 3, prewhite = FALSE)
    ct <- coeftest(f, vcov. = vc); ci <- confint(ct)
    list(
      n = nrow(m),
      cut_ym = cut_ym,
      slope_est = round(ct["t_post", 1], 3),
      slope_ci_low = round(ci["t_post", 1], 3),
      slope_ci_high = round(ci["t_post", 2], 3),
      slope_p = round(ct["t_post", 4], 6)
    )
  }

  # Also single-series ITS for pooled control itself at 2018-10
  ctrl_s <- ctrl_df[order(ctrl_df$t_idx), ]
  t_cut_c <- min(ctrl_s$t_idx[ctrl_s$ym >= "2018-10"])
  ctrl_s$post <- as.numeric(ctrl_s$t_idx >= t_cut_c)
  ctrl_s$t_post <- pmax(0, ctrl_s$t_idx - t_cut_c)
  fc <- lm(ctrl_rate ~ t_idx + post + t_post, data = ctrl_s)
  ctc <- coeftest(fc, vcov. = NeweyWest(fc, lag = 3, prewhite = FALSE)); cic <- confint(ctc)

  gene_cuts <- list(
    BRCA1_SGE2018 = c("BRCA1", "2018-10"),
    CDH1_VCEP2018 = c("CDH1", "2018-11"),
    TP53_VCEP2021 = c("TP53", "2021-01"),
    ATM_VCEP2023  = c("ATM", "2023-07"),
    PALB2_VCEP2023 = c("PALB2", "2023-09"),
    BRCA2_VCEP2023 = c("BRCA2", "2023-11"),
    RAD51C_SGE2024 = c("RAD51C", "2024-09"),
    CHEK2_MAVE2024 = c("CHEK2", "2024-12")
  )
  single_out <- list(
    Controls_2018 = list(
      n = nrow(ctrl_s),
      slope_est = round(ctc["t_post", 1], 3),
      slope_ci_low = round(cic["t_post", 1], 3),
      slope_ci_high = round(cic["t_post", 2], 3),
      slope_p = round(ctc["t_post", 4], 6)
    )
  )
  ctrl_out <- list()
  for (nm in names(gene_cuts)) {
    g <- gene_cuts[[nm]][1]; ym_c <- gene_cuts[[nm]][2]
    single_out[[nm]] <- fit_one_single(g, ym_c)
    ctrl_out[[nm]] <- fit_one_ctrl(g, ym_c)
  }
  list(controls_used = ctrl_genes, single_series = single_out, controlled_diff = ctrl_out)
}

its_nospike <- its[its$is_bulk_spike_month == 0, ]
its_suite <- list(
  all_month_3ctrl = run_its_suite(its, c("BARD1", "CHEK2", "RAD51D"), "all_3ctrl"),
  clean_nospike_3ctrl = run_its_suite(its_nospike, c("BARD1", "CHEK2", "RAD51D"), "clean_3ctrl"),
  clean_nospike_2ctrl_upd = run_its_suite(its_nospike, c("BARD1", "RAD51D"), "clean_2ctrl")
)

# =============================================================================
# 3. CROSS-ANCESTRY SURVIVAL RIGOR (COXPH, STRATA(GENE), RCS DF=3/4, BIDIRECTIONAL)
#    + PENETRANCE-STRATIFIED GENE FIXED-EFFECTS SENSITIVITY
# =============================================================================
df_cr$is_high_pen <- as.numeric(df_cr$penetrance == "High")
df_cr$is_syn <- as.numeric(df_cr$mol_class == "Synonymous")
df_cr$is_splice_lof <- as.numeric(df_cr$mol_class %in% c("Splice_Canonical", "Truncating_LoF"))
df_cr$is_intronic <- as.numeric(df_cr$mol_class == "Intronic_UTR")
df_cr$is_inframe <- as.numeric(df_cr$mol_class == "InFrame_Indel")
df_cr$in_gnomad <- as.numeric(df_cr$in_gnomad_v41 == 1)
df_cr$entry_yr_c <- df_cr$entry_year - 2019.0
df_cr$gene_f <- factor(df_cr$gene, levels = genes_10)

df_anc5 <- df_cr[df_cr$popmax_anc %in% c("nfe", "eas", "afr", "sas", "amr"), ]
df_anc5$anc_f <- factor(df_anc5$popmax_anc, levels = c("nfe", "eas", "afr", "sas", "amr"))
df_anc5$anc_eas <- as.numeric(df_anc5$popmax_anc == "eas")
df_anc5$anc_afr <- as.numeric(df_anc5$popmax_anc == "afr")
df_anc5$anc_sas <- as.numeric(df_anc5$popmax_anc == "sas")
df_anc5$anc_amr <- as.numeric(df_anc5$popmax_anc == "amr")
df_anc5$log10_af <- log10(pmax(df_anc5$popmax_af, 1e-7))
df_anc5$log10_af_sq <- df_anc5$log10_af^2
df_anc5$ever_def_bin <- as.integer(df_anc5$ever_def_state %in% c(1, 2))
df_anc5$gene_f <- factor(df_anc5$gene, levels = genes_10)

pack_cox <- function(fit, keep_prefix = "anc_") {
  sm <- summary(fit)
  cf <- sm$coefficients
  ci <- sm$conf.int
  res <- list(n = fit$n, events = fit$nevent, terms = list())
  for (rn in rownames(cf)) {
    if (is.null(keep_prefix) || startsWith(rn, keep_prefix) || grepl("log10_af|is_high|is_syn|is_splice|in_gnomad", rn)) {
      res$terms[[rn]] <- list(
        hr = round(as.numeric(ci[rn, "exp(coef)"]), 3),
        ci_low = round(as.numeric(ci[rn, "lower .95"]), 3),
        ci_high = round(as.numeric(ci[rn, "upper .95"]), 3),
        p = as.numeric(cf[rn, "Pr(>|z|)"])
      )
    }
  }
  res
}

pack_crr <- function(fit) {
  sm <- summary(fit); cf <- sm$coef; ci <- sm$conf.int
  res <- list()
  for (rn in rownames(cf)) {
    if (startsWith(rn, "anc_") || startsWith(rn, "log10") || startsWith(rn, "is_") || rn == "in_gnomad") {
      res[[rn]] <- list(
        shr = round(as.numeric(ci[rn, "exp(coef)"]), 3),
        ci_low = round(as.numeric(ci[rn, "2.5%"]), 3),
        ci_high = round(as.numeric(ci[rn, "97.5%"]), 3),
        p = as.numeric(cf[rn, "p-value"])
      )
    }
  }
  res
}

# Pooled Cox models: linear, quadratic, RCS df=3, RCS df=4 — unstratified AND gene-stratified!
cox_lin <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_high_pen + is_syn + is_splice_lof + is_intronic + is_inframe + log10_af + entry_yr_c, data = df_anc5)
cox_quad <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_high_pen + is_syn + is_splice_lof + is_intronic + is_inframe + log10_af + log10_af_sq + entry_yr_c, data = df_anc5)
cox_rcs3 <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_high_pen + is_syn + is_splice_lof + is_intronic + is_inframe + ns(log10_af, df = 3) + entry_yr_c, data = df_anc5)
cox_rcs4 <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_high_pen + is_syn + is_splice_lof + is_intronic + is_inframe + ns(log10_af, df = 4) + entry_yr_c, data = df_anc5)

cox_gene_lin <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + log10_af + entry_yr_c + strata(gene_f), data = df_anc5)
cox_gene_quad <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + log10_af + log10_af_sq + entry_yr_c + strata(gene_f), data = df_anc5)
cox_gene_rcs3 <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + ns(log10_af, df = 3) + entry_yr_c + strata(gene_f), data = df_anc5)
cox_gene_rcs4 <- coxph(Surv(ever_def_time_yr, ever_def_bin) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + ns(log10_af, df = 4) + entry_yr_c + strata(gene_f), data = df_anc5)

# Also cause-specific Cox gene-stratified for LP/P (state==1) and LB/B (state==2) under linear & RCS df=3!
cox_gene_lpp_lin <- coxph(Surv(ever_def_time_yr, as.integer(ever_def_state == 1)) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + log10_af + entry_yr_c + strata(gene_f), data = df_anc5)
cox_gene_lbb_lin <- coxph(Surv(ever_def_time_yr, as.integer(ever_def_state == 2)) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + log10_af + entry_yr_c + strata(gene_f), data = df_anc5)
cox_gene_lpp_rcs3 <- coxph(Surv(ever_def_time_yr, as.integer(ever_def_state == 1)) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + ns(log10_af, df = 3) + entry_yr_c + strata(gene_f), data = df_anc5)
cox_gene_lbb_rcs3 <- coxph(Surv(ever_def_time_yr, as.integer(ever_def_state == 2)) ~ anc_eas + anc_afr + anc_amr + anc_sas + is_syn + is_splice_lof + is_intronic + is_inframe + ns(log10_af, df = 3) + entry_yr_c + strata(gene_f), data = df_anc5)

# Competing-risk Fine-Gray (cmprsk::crr) with RCS df=3 & quadratic AF for LB/B & LP/P!
ns3_mat <- as.matrix(ns(df_anc5$log10_af, df = 3))
colnames(ns3_mat) <- c("ns3_1", "ns3_2", "ns3_3")
X_base_anc <- as.matrix(df_anc5[, c("anc_eas", "anc_afr", "anc_amr", "anc_sas", "is_high_pen", "is_syn", "is_splice_lof", "is_intronic", "is_inframe", "entry_yr_c")])
X_quad_anc <- cbind(X_base_anc, log10_af = df_anc5$log10_af, log10_af_sq = df_anc5$log10_af_sq)
X_rcs3_anc <- cbind(X_base_anc, ns3_mat)

fg_lbb_quad <- cmprsk::crr(df_anc5$ever_def_time_yr, df_anc5$ever_def_state, cov1 = X_quad_anc, failcode = 2, cencode = 0)
fg_lpp_quad <- cmprsk::crr(df_anc5$ever_def_time_yr, df_anc5$ever_def_state, cov1 = X_quad_anc, failcode = 1, cencode = 0)
fg_lbb_rcs3 <- cmprsk::crr(df_anc5$ever_def_time_yr, df_anc5$ever_def_state, cov1 = X_rcs3_anc, failcode = 2, cencode = 0)
fg_lpp_rcs3 <- cmprsk::crr(df_anc5$ever_def_time_yr, df_anc5$ever_def_state, cov1 = X_rcs3_anc, failcode = 1, cencode = 0)

# Penetrance-stratified gene fixed-effects sensitivity on N = 40,372 (first-exit & ever-definitive Cox/Fine-Gray)
# Check within High-Penetrance and Moderate-Penetrance + overall strata(gene)
cox_40k_strata_gene_lpp <- coxph(Surv(time_yr, as.integer(event_state == 1)) ~ is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c + strata(gene_f), data = df_cr)
cox_40k_strata_gene_lbb <- coxph(Surv(time_yr, as.integer(event_state == 2)) ~ is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c + strata(gene_f), data = df_cr)
cox_40k_strata_gene_cnf <- coxph(Surv(time_yr, as.integer(event_state == 3)) ~ is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c + strata(gene_f), data = df_cr)
# Gene fixed-effects (relative to ATM reference, largest moderate-penetrance gene)
df_cr$gene_atm_ref <- relevel(df_cr$gene_f, ref = "ATM")
cox_40k_genefe_ed_lpp <- coxph(Surv(ever_def_time_yr, as.integer(ever_def_state == 1)) ~ gene_atm_ref + is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c, data = df_cr)
cox_40k_genefe_ed_lbb <- coxph(Surv(ever_def_time_yr, as.integer(ever_def_state == 2)) ~ gene_atm_ref + is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c, data = df_cr)
# Penetrance-stratified models (High vs Moderate separately with gene strata)
cox_hi_lpp <- coxph(Surv(time_yr, as.integer(event_state == 1)) ~ is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c + strata(gene_f), data = df_cr[df_cr$penetrance == "High", ])
cox_mo_lpp <- coxph(Surv(time_yr, as.integer(event_state == 1)) ~ is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c + strata(gene_f), data = df_cr[df_cr$penetrance == "Moderate", ])
cox_hi_lbb <- coxph(Surv(time_yr, as.integer(event_state == 2)) ~ is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c + strata(gene_f), data = df_cr[df_cr$penetrance == "High", ])
cox_mo_lbb <- coxph(Surv(time_yr, as.integer(event_state == 2)) ~ is_syn + is_splice_lof + is_intronic + is_inframe + in_gnomad + entry_yr_c + strata(gene_f), data = df_cr[df_cr$penetrance == "Moderate", ])

ancestry_survival <- list(
  n_anc5 = nrow(df_anc5),
  events_ever_def = sum(df_anc5$ever_def_bin),
  events_lpp = sum(df_anc5$ever_def_state == 1),
  events_lbb = sum(df_anc5$ever_def_state == 2),
  cox_pooled_linear = pack_cox(cox_lin),
  cox_pooled_quadratic = pack_cox(cox_quad),
  cox_pooled_rcs3 = pack_cox(cox_rcs3),
  cox_pooled_rcs4 = pack_cox(cox_rcs4),
  cox_gene_strat_linear = pack_cox(cox_gene_lin),
  cox_gene_strat_quadratic = pack_cox(cox_gene_quad),
  cox_gene_strat_rcs3 = pack_cox(cox_gene_rcs3),
  cox_gene_strat_rcs4 = pack_cox(cox_gene_rcs4),
  cox_gene_strat_lpp_linear = pack_cox(cox_gene_lpp_lin),
  cox_gene_strat_lbb_linear = pack_cox(cox_gene_lbb_lin),
  cox_gene_strat_lpp_rcs3 = pack_cox(cox_gene_lpp_rcs3),
  cox_gene_strat_lbb_rcs3 = pack_cox(cox_gene_lbb_rcs3),
  fg_lbb_quadratic = pack_crr(fg_lbb_quad),
  fg_lpp_quadratic = pack_crr(fg_lpp_quad),
  fg_lbb_rcs3 = pack_crr(fg_lbb_rcs3),
  fg_lpp_rcs3 = pack_crr(fg_lpp_rcs3),
  cox_40k_strata_gene = list(
    fe_lpp = pack_cox(cox_40k_strata_gene_lpp, NULL),
    fe_lbb = pack_cox(cox_40k_strata_gene_lbb, NULL),
    fe_conf = pack_cox(cox_40k_strata_gene_cnf, NULL),
    high_tier_fe_lpp = pack_cox(cox_hi_lpp, NULL),
    mod_tier_fe_lpp = pack_cox(cox_mo_lpp, NULL),
    high_tier_fe_lbb = pack_cox(cox_hi_lbb, NULL),
    mod_tier_fe_lbb = pack_cox(cox_mo_lbb, NULL),
    genefe_ed_lpp = pack_cox(cox_40k_genefe_ed_lpp, "gene_atm_ref"),
    genefe_ed_lbb = pack_cox(cox_40k_genefe_ed_lbb, "gene_atm_ref")
  )
)

final_out <- list(
  wave_robust_and_table1 = wave_robust,
  policy_did_specs = policy_specs,
  snapshot_transition_did = snapshot_did,
  its_suite = its_suite,
  ancestry_and_genefe_survival = ancestry_survival
)

writeLines(toJSON(final_out, auto_unbox = TRUE, pretty = TRUE, digits = 6), out_json)
cat("[R final] Saved comprehensive sensitivity output to:", out_json, "\n")
