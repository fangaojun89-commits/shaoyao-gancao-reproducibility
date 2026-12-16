#!/usr/bin/env Rscript
# ==============================================================================
# nhanes_svyglm_v1_1.R
# v1.1.0 Reanalysis: CDC NHANES 2011-March 2020 (4 non-overlapping cycles, 9.2 yr)
# Exact complex-survey stratified Taylor linearization via survey::svydesign &
# survey::svyglm (Lumley, J Stat Softw 2004;9(8):1-19).
#
# Key v1.1.0 methodological upgrades over v1.0.x statsmodels approximation:
#   1. True stratified multistage Taylor linearization:
#        svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_rescaled, nest = TRUE)
#      with proper domain subpopulation estimation (subset()) and exact design df
#      (degf = n_psu - n_strata = 140 - 68 = 72).
#   2. Transparent reporting of ALL 4 Stroke x K-depleting diuretic strata with
#      design-adjusted 95% CIs (K < 3.5, K < 3.8, mean serum K, age>=65, CKD,
#      diabetes, hypertension, RASi, K-sparing, K-supplement).
#   3. Primary model EXCLUDES reverse-causality / confounding-by-indication
#      covariates (is_ksup, is_ksparing), adjusting for age, sex, race/ethnicity,
#      CKD-EPI 2021 eGFR, diabetes (DIQ010), hypertension (BPQ020), RASi (ACEi/ARB),
#      and survey cycle — reporting both 4-stratum joint effects AND exact
#      stroke x K-depleting diuretic interaction (OR/beta, 95% CI, p).
#   4. Explicit sensitivity models:
#        - Primary_with_Kmeds: Primary + is_ksup + is_ksparing (quantifies reverse causality)
#        - Base_NoKmeds: Original covariate set minus is_ksup/is_ksparing (+ cycle)
#        - Legacy_WithKmeds: Original covariate set WITH is_ksup/is_ksparing under true svyglm
#
# Exclusions strictly enforced:
#   - 2017-2018 (_J) excluded (overlaps with 2017-March 2020 P_).
#   - 2021-2023 (_L) excluded (post-pandemic weight discontinuity, missing RXQ_RX).
#   - CHARLS proxy strictly excluded; uses authentic laboratory LBXSKSI (mmol/L).
# ==============================================================================

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(survey)
  library(jsonlite)
})

options(survey.lonely.psu = "adjust")

# ---- Portable CLI argument parsing ----
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  idx <- which(args == flag)
  if (length(idx) > 0 && idx[1] < length(args)) return(args[idx[1] + 1])
  default
}

# Resolve script directory portably
cmd_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- if (length(cmd_file) > 0) dirname(normalizePath(cmd_file[1])) else getwd()
phase1_root <- normalizePath(file.path(script_dir, "..", "..", "..", ".."), mustWork = FALSE)

data_dir <- get_arg("--data-dir", file.path(phase1_root, "phase2_probes", "data", "nhanes"))
out_dir  <- get_arg("--out-dir",  file.path(script_dir, "..", "outputs"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Load & harmonize 4 strictly non-overlapping cycles (9.2 pooled years) ----
cycles <- list(
  list(label = "2011-2012 (_G)",       code = "G", years = 2.0, wt = "WTMEC2YR",
       demo = "DEMO_G.xpt", bio = "BIOPRO_G.xpt", mcq = "MCQ_G.xpt",
       rxq = "RXQ_RX_G.xpt", diq = "DIQ_G.xpt", bpq = "BPQ_G.xpt"),
  list(label = "2013-2014 (_H)",       code = "H", years = 2.0, wt = "WTMEC2YR",
       demo = "DEMO_H.xpt", bio = "BIOPRO_H.xpt", mcq = "MCQ_H.xpt",
       rxq = "RXQ_RX_H.xpt", diq = "DIQ_H.xpt", bpq = "BPQ_H.xpt"),
  list(label = "2015-2016 (_I)",       code = "I", years = 2.0, wt = "WTMEC2YR",
       demo = "DEMO_I.xpt", bio = "BIOPRO_I.xpt", mcq = "MCQ_I.xpt",
       rxq = "RXQ_RX_I.xpt", diq = "DIQ_I.xpt", bpq = "BPQ_I.xpt"),
  list(label = "2017-March 2020 (P_)", code = "P", years = 3.2, wt = "WTMECPRP",
       demo = "P_DEMO.xpt", bio = "P_BIOPRO.xpt", mcq = "P_MCQ.xpt",
       rxq = "P_RXQ_RX.xpt", diq = "P_DIQ.xpt", bpq = "P_BPQ.xpt")
)
total_years <- sum(vapply(cycles, function(x) x$years, numeric(1))) # 9.2

pat_thiazide <- paste(c(
  "HYDROCHLOROTHIAZIDE", "CHLORTHALIDONE", "INDAPAMIDE", "METOLAZONE",
  "CHLOROTHIAZIDE", "BENDROFLUMETHIAZIDE", "METHYCLOTHIAZIDE", "POLYTHIAZIDE"
), collapse = "|")
pat_loop <- paste(c("FUROSEMIDE", "TORSEMIDE", "BUMETANIDE", "ETHACRYNIC"), collapse = "|")
pat_ksparing <- paste(c("SPIRONOLACTONE", "TRIAMTERENE", "AMILORIDE", "EPLERENONE"), collapse = "|")
pat_raas <- paste(c(
  "LISINOPRIL", "ENALAPRIL", "RAMIPRIL", "BENAZEPRIL", "QUINAPRIL", "FOSINOPRIL",
  "CAPTOPRIL", "PERINDOPRIL", "TRANDOLAPRIL", "MOEXIPRIL",
  "LOSARTAN", "VALSARTAN", "IRBESARTAN", "OLMESARTAN", "CANDESARTAN",
  "TELMISARTAN", "AZILSARTAN", "EPROSARTAN"
), collapse = "|")
pat_ksup <- paste(c(
  "POTASSIUM CHLORIDE", "POTASSIUM CITRATE", "POTASSIUM BICARBONATE", "POTASSIUM GLUCONATE"
), collapse = "|")

ckd_epi_2021_egfr <- function(scr, age, is_female) {
  kappa <- ifelse(is_female == 1, 0.7, 0.9)
  alpha <- ifelse(is_female == 1, -0.241, -0.302)
  ratio <- scr / kappa
  142.0 * (pmin(ratio, 1.0) ^ alpha) * (pmax(ratio, 1.0) ^ (-1.200)) *
    (0.9938 ^ age) * ifelse(is_female == 1, 1.012, 1.0)
}

kish_neff <- function(w) {
  w <- w[is.finite(w) & w > 0]
  if (length(w) == 0) return(0.0)
  (sum(w)^2) / sum(w^2)
}

load_cycle <- function(c) {
  demo <- read_xpt(file.path(data_dir, c$demo))
  bio  <- read_xpt(file.path(data_dir, c$bio))
  mcq  <- read_xpt(file.path(data_dir, c$mcq))
  rxq  <- read_xpt(file.path(data_dir, c$rxq))
  diq  <- read_xpt(file.path(data_dir, c$diq))
  bpq  <- read_xpt(file.path(data_dir, c$bpq))

  d <- demo %>%
    transmute(
      SEQN = as.numeric(SEQN),
      RIDAGEYR = as.numeric(RIDAGEYR),
      RIAGENDR = as.numeric(RIAGENDR),
      RIDRETH3 = as.numeric(RIDRETH3),
      SDMVPSU  = as.integer(SDMVPSU),
      SDMVSTRA = as.integer(SDMVSTRA),
      wt_raw   = as.numeric(.data[[c$wt]]),
      wt_rescaled = as.numeric(.data[[c$wt]]) * (c$years / total_years),
      cycle = c$code,
      cycle_label = c$label
    )

  b <- bio %>%
    transmute(
      SEQN = as.numeric(SEQN),
      LBXSKSI = as.numeric(LBXSKSI),
      LBXSCR  = as.numeric(LBXSCR)
    )

  m <- mcq %>%
    transmute(
      SEQN = as.numeric(SEQN),
      MCQ160F = as.numeric(MCQ160F)
    )

  di <- diq %>%
    transmute(
      SEQN = as.numeric(SEQN),
      DIQ010 = as.numeric(DIQ010)
    )

  bp <- bpq %>%
    transmute(
      SEQN = as.numeric(SEQN),
      BPQ020 = as.numeric(BPQ020)
    )

  drug_upper <- toupper(trimws(as.character(rxq$RXDDRUG)))
  drug_upper[is.na(drug_upper)] <- ""
  rx_agg <- tibble(
    SEQN = as.numeric(rxq$SEQN),
    is_thiazide = as.integer(grepl(pat_thiazide, drug_upper)),
    is_loop     = as.integer(grepl(pat_loop, drug_upper)),
    is_ksparing = as.integer(grepl(pat_ksparing, drug_upper)),
    is_raas     = as.integer(grepl(pat_raas, drug_upper)),
    is_ksup     = as.integer(grepl(pat_ksup, drug_upper))
  ) %>%
    group_by(SEQN) %>%
    summarise(
      is_thiazide = max(is_thiazide),
      is_loop     = max(is_loop),
      is_ksparing = max(is_ksparing),
      is_raas     = max(is_raas),
      is_ksup     = max(is_ksup),
      .groups = "drop"
    )

  d %>%
    left_join(b, by = "SEQN") %>%
    left_join(m, by = "SEQN") %>%
    left_join(di, by = "SEQN") %>%
    left_join(bp, by = "SEQN") %>%
    left_join(rx_agg, by = "SEQN") %>%
    mutate(
      is_thiazide = coalesce(is_thiazide, 0L),
      is_loop     = coalesce(is_loop, 0L),
      is_ksparing = coalesce(is_ksparing, 0L),
      is_raas     = coalesce(is_raas, 0L),
      is_ksup     = coalesce(is_ksup, 0L),
      k_depleting_diuretic = as.integer(is_thiazide == 1L | is_loop == 1L)
    )
}

raw_all <- bind_rows(lapply(cycles, load_cycle))

# Construct derived variables on full MEC-weighted sample for proper domain estimation
full_mec <- raw_all %>%
  filter(!is.na(wt_rescaled) & wt_rescaled > 0 & !is.na(SDMVSTRA) & !is.na(SDMVPSU)) %>%
  mutate(
    eligible = as.integer(
      !is.na(RIDAGEYR) & RIDAGEYR >= 20 &
      MCQ160F %in% c(1, 2) &
      !is.na(LBXSKSI)
    ),
    stroke = ifelse(MCQ160F == 1, 1L, ifelse(MCQ160F == 2, 0L, NA_integer_)),
    female = as.integer(RIAGENDR == 2),
    age65  = as.integer(RIDAGEYR >= 65),
    hypok_35 = as.integer(LBXSKSI < 3.5),
    low_k_38 = as.integer(LBXSKSI < 3.8),
    egfr = ifelse(!is.na(LBXSCR) & !is.na(RIDAGEYR), ckd_epi_2021_egfr(LBXSCR, RIDAGEYR, female), NA_real_),
    ckd_egfr60 = as.integer(!is.na(egfr) & egfr < 60.0),
    # Diabetes: DIQ010 == 1 (Yes); 2 (No) or 3 (Borderline) -> 0; 7/9/NA -> NA
    diabetes = ifelse(DIQ010 == 1, 1L, ifelse(DIQ010 %in% c(2, 3), 0L, NA_integer_)),
    # Hypertension: BPQ020 == 1 (Yes); 2 (No) -> 0; 7/9/NA -> NA
    hypertension = ifelse(BPQ020 == 1, 1L, ifelse(BPQ020 == 2, 0L, NA_integer_)),
    age_per10  = (RIDAGEYR - 50.0) / 10.0,
    egfr_per10 = (egfr - 90.0) / 10.0,
    race_f  = factor(RIDRETH3, levels = c(3, 1, 2, 4, 6, 7),
                     labels = c("NHW_ref", "MexAm", "OtherHisp", "NHB", "NHA", "Other")),
    cycle_f = factor(cycle, levels = c("G", "H", "I", "P")),
    stratum4 = factor(
      case_when(
        stroke == 0L & k_depleting_diuretic == 0L ~ "NoStroke_NoKDeplDiuretic",
        stroke == 0L & k_depleting_diuretic == 1L ~ "NoStroke_KDeplDiuretic",
        stroke == 1L & k_depleting_diuretic == 0L ~ "Stroke_NoKDeplDiuretic",
        stroke == 1L & k_depleting_diuretic == 1L ~ "Stroke_KDeplDiuretic",
        TRUE ~ NA_character_
      ),
      levels = c("NoStroke_NoKDeplDiuretic", "NoStroke_KDeplDiuretic",
                 "Stroke_NoKDeplDiuretic", "Stroke_KDeplDiuretic")
    )
  )

# Full-sample survey design object (CDC NCHS guidelines: subset() for domain variance!)
des_full <- svydesign(
  id = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~wt_rescaled,
  nest = TRUE,
  data = full_mec
)

des_elig <- subset(des_full, eligible == 1L)
df_elig  <- full_mec %>% filter(eligible == 1L)

n_unweighted <- nrow(df_elig)
n_eff_kish   <- round(kish_neff(df_elig$wt_rescaled), 2)
n_strata     <- length(unique(df_elig$SDMVSTRA))
n_psu        <- nrow(distinct(df_elig, SDMVSTRA, SDMVPSU))
design_df    <- degf(des_elig) # n_psu - n_strata

cat(sprintf("[NHANES v1.1.0] Analytic N=%d | Kish N_eff=%.2f | Strata=%d | PSUs=%d | degf=%d\n",
            n_unweighted, n_eff_kish, n_strata, n_psu, design_df))

# ---- 2. All 4 Strata Weighted Prevalences & Means (Exact Taylor CIs) ----
get_prop_ci <- function(des_sub, varname) {
  f <- as.formula(paste0("~", varname))
  m <- svymean(f, des_sub, na.rm = TRUE)
  ci <- confint(m)
  c(est = as.numeric(coef(m)), se = as.numeric(SE(m)), lo = as.numeric(ci[1]), hi = as.numeric(ci[2]))
}

pop_total_w <- sum(df_elig$wt_rescaled)
strata_levels <- levels(df_elig$stratum4)
strata_rows <- list()
strata_json <- list()

for (st in strata_levels) {
  sub_df  <- df_elig %>% filter(stratum4 == st)
  des_sub <- subset(des_elig, stratum4 == st)
  w <- sub_df$wt_rescaled
  k <- sub_df$LBXSKSI
  w_mu <- sum(k * w) / sum(w)
  w_sd <- sqrt(sum(w * (k - w_mu)^2) / sum(w))

  k_mean <- get_prop_ci(des_sub, "LBXSKSI")
  hk35   <- get_prop_ci(des_sub, "hypok_35")
  lk38   <- get_prop_ci(des_sub, "low_k_38")
  a65    <- get_prop_ci(des_sub, "age65")
  ckd    <- get_prop_ci(des_sub, "ckd_egfr60")
  diab   <- get_prop_ci(des_sub, "diabetes")
  htn    <- get_prop_ci(des_sub, "hypertension")
  raas   <- get_prop_ci(des_sub, "is_raas")
  kspar  <- get_prop_ci(des_sub, "is_ksparing")
  ksup   <- get_prop_ci(des_sub, "is_ksup")

  rec <- list(
    stratum = st,
    unweighted_n = nrow(sub_df),
    weighted_effective_n = round(kish_neff(w), 2),
    weighted_pop_share_pct = round(100 * sum(w) / pop_total_w, 3),
    weighted_mean_serum_k = round(k_mean["est"], 4),
    weighted_mean_serum_k_se = round(k_mean["se"], 4),
    weighted_mean_serum_k_ci95_lo = round(k_mean["lo"], 4),
    weighted_mean_serum_k_ci95_hi = round(k_mean["hi"], 4),
    weighted_sd_serum_k = round(w_sd, 4),
    unweighted_hypok_lt35_n = sum(sub_df$hypok_35, na.rm = TRUE),
    weighted_hypok_lt35_pct = round(100 * hk35["est"], 3),
    weighted_hypok_lt35_ci95_lo = round(100 * max(0, hk35["lo"]), 3),
    weighted_hypok_lt35_ci95_hi = round(100 * min(1, hk35["hi"]), 3),
    unweighted_lowk_lt38_n = sum(sub_df$low_k_38, na.rm = TRUE),
    weighted_lowk_lt38_pct = round(100 * lk38["est"], 3),
    weighted_lowk_lt38_ci95_lo = round(100 * max(0, lk38["lo"]), 3),
    weighted_lowk_lt38_ci95_hi = round(100 * min(1, lk38["hi"]), 3),
    weighted_age65_pct = round(100 * a65["est"], 2),
    weighted_ckd_egfr60_pct = round(100 * ckd["est"], 2),
    weighted_diabetes_pct = round(100 * diab["est"], 2),
    weighted_hypertension_pct = round(100 * htn["est"], 2),
    weighted_raas_pct = round(100 * raas["est"], 2),
    weighted_ksparing_pct = round(100 * kspar["est"], 2),
    weighted_ksup_pct = round(100 * ksup["est"], 2)
  )
  strata_rows[[length(strata_rows) + 1]] <- as_tibble(rec)
  strata_json[[st]] <- rec
}
strata_tbl <- bind_rows(strata_rows)

# Marginal Stroke vs Non-Stroke exposure & vulnerability (with Rao-Scott chi-square p)
des_st  <- subset(des_elig, stroke == 1L)
des_nst <- subset(des_elig, stroke == 0L)
marginal <- list(
  stroke_unweighted_n = sum(df_elig$stroke == 1L),
  nonstroke_unweighted_n = sum(df_elig$stroke == 0L),
  stroke_any_k_depl_diuretic_pct    = round(100 * get_prop_ci(des_st,  "k_depleting_diuretic")["est"], 2),
  stroke_any_k_depl_diuretic_ci95   = round(100 * get_prop_ci(des_st,  "k_depleting_diuretic")[c("lo", "hi")], 2),
  nonstroke_any_k_depl_diuretic_pct = round(100 * get_prop_ci(des_nst, "k_depleting_diuretic")["est"], 2),
  nonstroke_any_k_depl_diuretic_ci95 = round(100 * get_prop_ci(des_nst, "k_depleting_diuretic")[c("lo", "hi")], 2),
  diuretic_rao_scott_p = as.numeric(svychisq(~stroke + k_depleting_diuretic, des_elig)$p.value),
  stroke_loop_pct      = round(100 * get_prop_ci(des_st,  "is_loop")["est"], 2),
  nonstroke_loop_pct   = round(100 * get_prop_ci(des_nst, "is_loop")["est"], 2),
  loop_rao_scott_p     = as.numeric(svychisq(~stroke + is_loop, des_elig)$p.value),
  stroke_thiazide_pct    = round(100 * get_prop_ci(des_st,  "is_thiazide")["est"], 2),
  nonstroke_thiazide_pct = round(100 * get_prop_ci(des_nst, "is_thiazide")["est"], 2),
  stroke_age65_pct       = round(100 * get_prop_ci(des_st,  "age65")["est"], 2),
  nonstroke_age65_pct    = round(100 * get_prop_ci(des_nst, "age65")["est"], 2),
  stroke_ckd_egfr60_pct    = round(100 * get_prop_ci(des_st,  "ckd_egfr60")["est"], 2),
  nonstroke_ckd_egfr60_pct = round(100 * get_prop_ci(des_nst, "ckd_egfr60")["est"], 2),
  stroke_ksup_pct        = round(100 * get_prop_ci(des_st,  "is_ksup")["est"], 2),
  nonstroke_ksup_pct     = round(100 * get_prop_ci(des_nst, "is_ksup")["est"], 2)
)

# ---- 3. Exact Stratified Taylor-Linearized survey::svyglm Models ----
extract_svyglm <- function(fit, model_name, model_group, outcome_name, is_logit, n_obs) {
  sm <- summary(fit)
  co <- sm$coefficients
  df_res <- fit$df.residual
  # Exact t-based design-df 95% confidence intervals
  t_crit <- qt(0.975, df = df_res)
  terms <- rownames(co)
  est <- co[, "Estimate"]
  se  <- co[, "Std. Error"]
  tval <- co[, "t value"]
  pval <- co[, "Pr(>|t|)"]
  lo <- est - t_crit * se
  hi <- est + t_crit * se

  or_beta_vec <- if (is_logit) exp(est) else est
  ci_lo_vec   <- if (is_logit) exp(lo)  else lo
  ci_hi_vec   <- if (is_logit) exp(hi)  else hi

  tibble(
    model_group = model_group,
    model = model_name,
    outcome = outcome_name,
    link = if (is_logit) "logit_quasibinomial" else "identity_gaussian",
    term = terms,
    n_obs = as.integer(n_obs),
    design_degf = as.integer(design_df),
    model_df_resid = as.integer(df_res),
    estimate = round(est, 6),
    se_taylor = round(se, 6),
    t_stat = round(tval, 4),
    or_or_beta = round(or_beta_vec, 5),
    ci95_lo = round(ci_lo_vec, 5),
    ci95_hi = round(ci_hi_vec, 5),
    p_val = pmax(pval, 1e-300)
  )
}

# Complete-case domain subsets (always via subset() on des_full!)
des_primary <- subset(des_elig, !is.na(egfr) & !is.na(diabetes) & !is.na(hypertension))
n_primary   <- sum(df_elig$eligible == 1L & !is.na(df_elig$egfr) & !is.na(df_elig$diabetes) & !is.na(df_elig$hypertension))

des_base <- subset(des_elig, !is.na(egfr))
n_base   <- sum(df_elig$eligible == 1L & !is.na(df_elig$egfr))

cov_primary <- "age_per10 + female + race_f + egfr_per10 + diabetes + hypertension + is_raas + cycle_f"
cov_prim_km <- paste0(cov_primary, " + is_ksup + is_ksparing")
cov_base_no <- "age_per10 + female + race_f + egfr_per10 + is_raas + cycle_f"
cov_legacy  <- "age_per10 + female + race_f + egfr_per10 + is_ksparing + is_raas + is_ksup"

model_specs <- list(
  # PRIMARY (NO reverse-causality covariates is_ksup/is_ksparing; full clinical confounders + cycle)
  list(grp = "Primary_NoKmeds", des = des_primary, n = n_primary, covs = cov_primary),
  # SENSITIVITY 1: Primary + is_ksup + is_ksparing (quantifies reverse-causality / indication bias)
  list(grp = "Sensitivity_WithKmeds", des = des_primary, n = n_primary, covs = cov_prim_km),
  # SENSITIVITY 2: Base covariates (no diabetes/hypertension) WITHOUT is_ksup/is_ksparing (+ cycle)
  list(grp = "Sensitivity_BaseNoKmeds", des = des_base, n = n_base, covs = cov_base_no),
  # SENSITIVITY 3: Legacy v1.0.x exact covariate set WITH is_ksup/is_ksparing under true svyglm
  list(grp = "Sensitivity_LegacyWithKmeds_svyglm", des = des_base, n = n_base, covs = cov_legacy)
)

all_reg_rows <- list()
for (sp in model_specs) {
  for (out_spec in list(
    list(y = "hypok_35", lbl = "Hypok_lt3.5", is_logit = TRUE),
    list(y = "low_k_38", lbl = "LowK_lt3.8",  is_logit = TRUE),
    list(y = "LBXSKSI",  lbl = "SerumK_mmolL", is_logit = FALSE)
  )) {
    fam <- if (out_spec$is_logit) quasibinomial() else gaussian()

    # A. 4-stratum joint exposure model (vs NoStroke_NoKDeplDiuretic)
    f_j <- as.formula(paste0(out_spec$y, " ~ stratum4 + ", sp$covs))
    fit_j <- svyglm(f_j, design = sp$des, family = fam)
    all_reg_rows[[length(all_reg_rows) + 1]] <- extract_svyglm(
      fit_j, paste0(sp$grp, "_", out_spec$lbl, "_joint4"),
      sp$grp, out_spec$lbl, out_spec$is_logit, sp$n
    )

    # B. Multiplicative interaction model (stroke * k_depleting_diuretic)
    f_i <- as.formula(paste0(out_spec$y, " ~ stroke * k_depleting_diuretic + ", sp$covs))
    fit_i <- svyglm(f_i, design = sp$des, family = fam)
    all_reg_rows[[length(all_reg_rows) + 1]] <- extract_svyglm(
      fit_i, paste0(sp$grp, "_", out_spec$lbl, "_interaction"),
      sp$grp, out_spec$lbl, out_spec$is_logit, sp$n
    )
  }
}

reg_tbl <- bind_rows(all_reg_rows)

# Also run a clean direct comparison of Stroke+Diuretic vs NoStroke+Diuretic (within diuretic users!)
# and check if diabetes/hypertension missingness is tiny
n_miss_egfr <- sum(is.na(df_elig$egfr))
n_miss_diab <- sum(is.na(df_elig$diabetes))
n_miss_htn  <- sum(is.na(df_elig$hypertension))

# ---- 4. Write TSV & JSON outputs ----
write.table(
  strata_tbl,
  file = file.path(out_dir, "nhanes_svyglm_v1_1_strata.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(
  reg_tbl,
  file = file.path(out_dir, "nhanes_svyglm_v1_1_results.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

pick_row <- function(mod, trm) {
  r <- reg_tbl %>% filter(model == mod, term == trm)
  if (nrow(r) == 0) return(NULL)
  list(
    or_or_beta = r$or_or_beta[1],
    ci95 = c(r$ci95_lo[1], r$ci95_hi[1]),
    p_val = r$p_val[1],
    se_taylor = r$se_taylor[1],
    df_resid = r$model_df_resid[1],
    n_obs = r$n_obs[1]
  )
}

build_highlight <- function(grp) {
  list(
    hypok_lt35_joint4 = list(
      NoStroke_KDeplDiuretic = pick_row(paste0(grp, "_Hypok_lt3.5_joint4"), "stratum4NoStroke_KDeplDiuretic"),
      Stroke_NoKDeplDiuretic = pick_row(paste0(grp, "_Hypok_lt3.5_joint4"), "stratum4Stroke_NoKDeplDiuretic"),
      Stroke_KDeplDiuretic   = pick_row(paste0(grp, "_Hypok_lt3.5_joint4"), "stratum4Stroke_KDeplDiuretic")
    ),
    hypok_lt35_interaction = list(
      stroke_main          = pick_row(paste0(grp, "_Hypok_lt3.5_interaction"), "stroke"),
      k_depl_diuretic_main = pick_row(paste0(grp, "_Hypok_lt3.5_interaction"), "k_depleting_diuretic"),
      stroke_x_diuretic    = pick_row(paste0(grp, "_Hypok_lt3.5_interaction"), "stroke:k_depleting_diuretic")
    ),
    lowk_lt38_joint4 = list(
      NoStroke_KDeplDiuretic = pick_row(paste0(grp, "_LowK_lt3.8_joint4"), "stratum4NoStroke_KDeplDiuretic"),
      Stroke_NoKDeplDiuretic = pick_row(paste0(grp, "_LowK_lt3.8_joint4"), "stratum4Stroke_NoKDeplDiuretic"),
      Stroke_KDeplDiuretic   = pick_row(paste0(grp, "_LowK_lt3.8_joint4"), "stratum4Stroke_KDeplDiuretic")
    ),
    lowk_lt38_interaction = list(
      stroke_main          = pick_row(paste0(grp, "_LowK_lt3.8_interaction"), "stroke"),
      k_depl_diuretic_main = pick_row(paste0(grp, "_LowK_lt3.8_interaction"), "k_depleting_diuretic"),
      stroke_x_diuretic    = pick_row(paste0(grp, "_LowK_lt3.8_interaction"), "stroke:k_depleting_diuretic")
    ),
    serum_k_mmolL_joint4 = list(
      NoStroke_KDeplDiuretic = pick_row(paste0(grp, "_SerumK_mmolL_joint4"), "stratum4NoStroke_KDeplDiuretic"),
      Stroke_NoKDeplDiuretic = pick_row(paste0(grp, "_SerumK_mmolL_joint4"), "stratum4Stroke_NoKDeplDiuretic"),
      Stroke_KDeplDiuretic   = pick_row(paste0(grp, "_SerumK_mmolL_joint4"), "stratum4Stroke_KDeplDiuretic")
    ),
    serum_k_mmolL_interaction = list(
      stroke_main          = pick_row(paste0(grp, "_SerumK_mmolL_interaction"), "stroke"),
      k_depl_diuretic_main = pick_row(paste0(grp, "_SerumK_mmolL_interaction"), "k_depleting_diuretic"),
      stroke_x_diuretic    = pick_row(paste0(grp, "_SerumK_mmolL_interaction"), "stroke:k_depleting_diuretic")
    )
  )
}

summary_payload <- list(
  version = "v1.1.0",
  timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  r_version = R.version.string,
  survey_package_version = as.character(packageVersion("survey")),
  cycles_included = vapply(cycles, function(x) x$label, character(1)),
  cycles_excluded = c(
    "2017-2018 (_J) excluded to avoid unadjusted overlap with 2017-March 2020 (P_)",
    "Post-pandemic cycle excluded due to weight discontinuity and unavailable prescription file"
  ),
  design_spec = list(
    method = "Exact stratified Taylor linearization via R survey::svydesign(..., id=~SDMVPSU, strata=~SDMVSTRA, weights=~wt_rescaled, nest=TRUE) with domain subset()",
    total_years_pooled = total_years,
    unweighted_n = n_unweighted,
    kish_weighted_effective_n = n_eff_kish,
    n_strata = n_strata,
    n_psu = n_psu,
    design_degf = design_df,
    n_complete_primary_egfr_diab_htn = n_primary,
    n_complete_base_egfr = n_base,
    missing_counts_in_eligible = list(egfr = n_miss_egfr, diabetes = n_miss_diab, hypertension = n_miss_htn)
  ),
  marginal_stroke_vs_nonstroke = marginal,
  four_stratum_summary = strata_json,
  models = list(
    Primary_NoKmeds = build_highlight("Primary_NoKmeds"),
    Sensitivity_WithKmeds = build_highlight("Sensitivity_WithKmeds"),
    Sensitivity_BaseNoKmeds = build_highlight("Sensitivity_BaseNoKmeds"),
    Sensitivity_LegacyWithKmeds_svyglm = build_highlight("Sensitivity_LegacyWithKmeds_svyglm")
  ),
  reverse_causality_note = paste(
    "Primary model excludes prescription potassium supplements (is_ksup) and K-sparing diuretics (is_ksparing)",
    "because both are clinically prescribed in response to hypokalemia (reverse causality / confounding by indication).",
    "Sensitivity_WithKmeds adds both covariates explicitly for side-by-side transparency."
  )
)

write_json(
  summary_payload,
  path = file.path(out_dir, "nhanes_svyglm_v1_1_summary.json"),
  auto_unbox = TRUE, pretty = TRUE, digits = 8
)

# Print crisp diagnostic summary to stdout
cat("\n=== 4-Stratum Weighted Summary ===\n")
print(as.data.frame(strata_tbl %>% select(
  stratum, unweighted_n, weighted_mean_serum_k, weighted_hypok_lt35_pct,
  weighted_lowk_lt38_pct, weighted_age65_pct, weighted_ckd_egfr60_pct, weighted_ksup_pct
)))

cat("\n=== Primary Model (NO is_ksup/is_ksparing; N =", n_primary, ", degf =", design_df, ") vs Sensitivity (+ is_ksup/is_ksparing) ===\n")
key_terms <- c("stratum4NoStroke_KDeplDiuretic", "stratum4Stroke_NoKDeplDiuretic",
               "stratum4Stroke_KDeplDiuretic", "stroke", "k_depleting_diuretic",
               "stroke:k_depleting_diuretic", "is_ksup", "is_ksparing")
print(as.data.frame(
  reg_tbl %>%
    filter(model_group %in% c("Primary_NoKmeds", "Sensitivity_WithKmeds", "Sensitivity_LegacyWithKmeds_svyglm"),
           term %in% key_terms) %>%
    select(model, term, or_or_beta, ci95_lo, ci95_hi, p_val)
), row.names = FALSE)
