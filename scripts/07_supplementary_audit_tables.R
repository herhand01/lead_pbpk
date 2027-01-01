# ==============================================================================
# scripts/07_supplementary_audit_tables.R
#   Consolidated Final Supplementary Tables (6 Clean Excel Worksheets)
#
#   Outputs (outputs/07_supplementary_audit_tables.xlsx):
#     Sheet 1 (1_BMR_log1p_Durations)  : Exact log1p(0.05/0.10) relative GM BMRs
#                                        and 5-45 y end-of-exposure & period-mean
#                                        BPb under constant daily uptake.
#     Sheet 2 (2_S1A_S1B_Validation)   : Table S1A raw/log r & Lin's CCC (CCC<=r)
#                                        and Table S1B predictive calibration
#                                        lm(ln_obs ~ ln_pred) with 95% CIs.
#     Sheet 3 (3_Table2_S2B_CR2)       : Table 2 (10 endpoints x 3 models) &
#                                        Table S2B (n=267 joint current-BPb)
#                                        with 16-site CR2 Satterthwaite 95% CIs
#                                        and WCB p-values on identical samples.
#     Sheet 4 (4_BMD_n275_FE_VIF)      : Unified n=275 (16-site) 2x2 BMD matrix
#                                        (Pooled vs Site-FE x Indiv vs Cluster,
#                                        unified denominator) & within-site VIFs.
#     Sheet 5 (5_Selection_Audit)      : Included (n=299) vs Excluded (n=81)
#                                        and missing-covariate (n=19) profiles.
#     Sheet 6 (6_S6E_Common290_AM_GM)  : Common n=290 arithmetic-mean & GM bone-
#                                        to-BPb ratios & tenure-stratum summary.
# ==============================================================================

if (!dir.exists("R")) {
  stop("Please set your working directory to the repository root (folder containing R/).")
}

t_all0 <- Sys.time()
suppressPackageStartupMessages({
  library(deSolve)
  library(openxlsx)
  library(sandwich)
  library(lmtest)
  library(nlme)
})
has_club <- requireNamespace("clubSandwich", quietly = TRUE)

SEED  <- 20261017L
NBOOT <- 1000L
N_WCB <- 2000L

HISTORY_PATH <- "data/surveillance_history_2013_2025.csv"
BASE_PATH    <- "data/cohort_baseline.csv"
DS_V10_PATH  <- "data/analysis_dataset_ehp_v10.csv"
CACHE_V10    <- "intermediate/pbpk_refit_2013_2025_3models.csv"
OUT_XLSX     <- "outputs/07_supplementary_audit_tables.xlsx"

for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
            "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit",
            "15_data", "16_regression", "20_bmd_engine", "21_bmd",
            "30_reverse_dosimetry")) {
  source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
}
for (fp in c(HISTORY_PATH, BASE_PATH, DS_V10_PATH, CACHE_V10)) {
  if (!file.exists(fp)) stop(paste("Required file not found:", fp))
}
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

# Background equilibrium intakes (1.5 ug/dL at age 40 after 20 y constant intake)
BG_Lp  <- leg_bg_intake(1.5, 1, 70.0, 20.0, mode = "leggett_plus")
BG_Of  <- of_bg_intake(1.5,  1, 70.0, 20.0)
BG_L93 <- leg_bg_intake(1.5, 1, 70.0, 20.0, mode = "leggett_1993")

rev_solve <- function(kind, target_bone, yrs_exposed = 35.0, hire_age = 25.0,
                      sex = 1, wt = 70.0, mode_L = "leggett_plus",
                      bg_val = NULL, lo = 0.05, hi = 25000.0, tol = 1e-4) {
  if (!is.finite(target_bone) || target_bone <= 0) {
    return(list(I = NA_real_, bpb_end = NA_real_, bpb_mean = NA_real_,
                status = "invalid", below_bg = NA))
  }
  if (kind == "L") {
    options(leggett_mode = mode_L)
    BG[["L"]] <<- bg_val
  } else {
    BG[["O"]] <<- bg_val
  }
  r <- rev_intake_for(kind, target_bone, "bone", yrs_exposed = yrs_exposed,
                      hire_age = hire_age, sex = sex, wt = wt,
                      lo = lo, hi = hi, tol = tol)
  bp_end  <- rev_blood_at(kind,   r$I, yrs_exposed = yrs_exposed, hire_age = hire_age, sex = sex, wt = wt)
  bp_mean <- rev_blood_mean(kind, r$I, yrs_exposed = yrs_exposed, hire_age = hire_age, sex = sex, wt = wt)
  list(I = as.numeric(r$I), bpb_end = as.numeric(bp_end), bpb_mean = as.numeric(bp_mean),
       status = r$status, below_bg = (as.numeric(r$I) < bg_val))
}

D1325   <- fit_load(HISTORY_PATH, BASE_PATH, fit_min = 2013L, fit_max = 2025L, hct_max = 2025L)
FIT_ALL <- read.csv(CACHE_V10, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
FIT_OK  <- FIT_ALL[FIT_ALL$identifiable, , drop = FALSE]
A_ALL   <- core_load(DS_V10_PATH, analysis_only = FALSE)
A_V10   <- A_ALL[!is.na(A_ALL$pbpk_basis) & A_ALL$pbpk_basis == "fit", , drop = FALSE]

ix_f <- match(A_V10$sid, FIT_OK$sid)
for (cn in c("bone_Lp", "bone_Of", "bone_L93", "cort_Lp", "cort_Of", "cort_L93",
             "trab_Lp", "trab_Of", "trab_L93", "I_Lp", "I_Of", "I_L93")) {
  if (cn %in% names(FIT_OK)) A_V10[[cn]] <- FIT_OK[[cn]][ix_f]
}
A_V10$ln_pbb <- ifelse(!is.na(A_V10$pbb) & A_V10$pbb > 0, log(A_V10$pbb), NA_real_)

EP_NAG <- list(id = "nag", name = "Urinary NAG", var = "ln_nag", kind = "cont",
               adv = "up", cov = BMD_CVU,
               bmr = list("sd", 0.5), bmr2 = list("sd", 1.0),
               bmr_txt = "0.5 SD", bmr2_txt = "1.0 SD")
EX_Lp  <- list(id = "Lp",  name = "Leggett+",           var = "bone_Lp",  restrict = "fit")
EX_Of  <- list(id = "Of",  name = "O'Flaherty/Sweeney", var = "bone_Of",  restrict = "fit")
EX_L93 <- list(id = "L93", name = "Leggett 1993",       var = "bone_L93", restrict = "fit")

# ------------------------------------------------------------------------------
# [Sheet 1] Relative GM BMRs (log1p) & Exposure-Duration End / Period-Mean BPb
# ------------------------------------------------------------------------------
bmr_grid <- list(
  list("5% GM relative increase [log1p(0.05)=0.04879]",  list("rel_log", 0.05)),
  list("10% GM relative increase [log1p(0.10)=0.09531]", list("rel_log", 0.10)),
  list("0.5 residual SD",                                list("sd",      0.50)),
  list("1.0 residual SD (Primary)",                      list("sd",      1.00))
)
s1_bmr <- do.call(rbind, lapply(bmr_grid, function(bg) {
  ep_t <- EP_NAG; ep_t$bmr2 <- bg[[2]]
  rL  <- bmd_one(A_V10, ep_t, EX_Lp,  "bmr2", nboot = NBOOT, seed = SEED)
  rO  <- bmd_one(A_V10, ep_t, EX_Of,  "bmr2", nboot = NBOOT, seed = SEED)
  r93 <- bmd_one(A_V10, ep_t, EX_L93, "bmr2", nboot = NBOOT, seed = SEED)
  vL  <- rev_solve("L", rL$bmdl,  35.0, 25.0, 1, 70.0, "leggett_plus", BG_Lp)
  vO  <- rev_solve("O", rO$bmdl,  35.0, 25.0, 1, 70.0, "",             BG_Of)
  v93 <- rev_solve("L", r93$bmdl, 35.0, 25.0, 1, 70.0, "leggett_1993", BG_L93)
  data.frame(
    Section = "1A_BMR_35y", Scenario = bg[[1]],
    Model = c("Leggett+", "O'Flaherty/Sweeney", "Leggett 1993"),
    n = c(rL$n, rO$n, r93$n),
    BMD = round(c(rL$bmd, rO$bmd, r93$bmd), 3),
    BMDL = round(c(rL$bmdl, rO$bmdl, r93$bmdl), 3),
    BMDU = round(c(rL$bmdu, rO$bmdu, r93$bmdu), 3),
    Intake_ug_d = round(c(vL$I, vO$I, v93$I), 3),
    BG_ug_d = round(c(BG_Lp, BG_Of, BG_L93), 3),
    Below_BG_Intake = c(vL$below_bg, vO$below_bg, v93$below_bg),
    Status = c(vL$status, vO$status, v93$status),
    End_BPb_ug_dL = round(c(vL$bpb_end, vO$bpb_end, v93$bpb_end), 2),
    Mean_BPb_ug_dL = round(c(vL$bpb_mean, vO$bpb_mean, v93$bpb_mean), 2),
    stringsAsFactors = FALSE
  )
}))

r0_Lp  <- bmd_one(A_V10, EP_NAG, EX_Lp,  "bmr2", nboot = NBOOT, seed = SEED)
r0_Of  <- bmd_one(A_V10, EP_NAG, EX_Of,  "bmr2", nboot = NBOOT, seed = SEED)
r0_L93 <- bmd_one(A_V10, EP_NAG, EX_L93, "bmr2", nboot = NBOOT, seed = SEED)

dur_specs <- list(
  list("5.0 y (ages 25-30)",             5.0,  25.0),
  list("6.2 y (median, ages 25-31.2)",   6.2,  25.0),
  list("10.0 y (ages 25-35)",            10.0, 25.0),
  list("15.0 y (ages 25-40)",            15.0, 25.0),
  list("20.0 y (ages 25-45)",            20.0, 25.0),
  list("30.0 y (ages 25-55)",            30.0, 25.0),
  list("35.0 y (ages 25-60, ref)",       35.0, 25.0),
  list("40.0 y (ages 25-65)",            40.0, 25.0),
  list("45.0 y (ages 20-65, U.S. OSHA)", 45.0, 20.0),
  list("45.0 y (ages 25-70, same start)",45.0, 25.0)
)
s1_dur <- do.call(rbind, lapply(dur_specs, function(ds) {
  vL  <- rev_solve("L", r0_Lp$bmdl,  ds[[2]], ds[[3]], 1, 70.0, "leggett_plus", BG_Lp)
  vO  <- rev_solve("O", r0_Of$bmdl,  ds[[2]], ds[[3]], 1, 70.0, "",             BG_Of)
  v93 <- rev_solve("L", r0_L93$bmdl, ds[[2]], ds[[3]], 1, 70.0, "leggett_1993", BG_L93)
  data.frame(
    Section = "1B_Duration_1SD", Scenario = ds[[1]],
    Model = c("Leggett+", "O'Flaherty/Sweeney", "Leggett 1993"),
    n = c(r0_Lp$n, r0_Of$n, r0_L93$n),
    BMD = round(c(r0_Lp$bmd, r0_Of$bmd, r0_L93$bmd), 3),
    BMDL = round(c(r0_Lp$bmdl, r0_Of$bmdl, r0_L93$bmdl), 3),
    BMDU = round(c(r0_Lp$bmdu, r0_Of$bmdu, r0_L93$bmdu), 3),
    Intake_ug_d = round(c(vL$I, vO$I, v93$I), 3),
    BG_ug_d = round(c(BG_Lp, BG_Of, BG_L93), 3),
    Below_BG_Intake = c(vL$below_bg, vO$below_bg, v93$below_bg),
    Status = c(vL$status, vO$status, v93$status),
    End_BPb_ug_dL = round(c(vL$bpb_end, vO$bpb_end, v93$bpb_end), 2),
    Mean_BPb_ug_dL = round(c(vL$bpb_mean, vO$bpb_mean, v93$bpb_mean), 2),
    stringsAsFactors = FALSE
  )
}))
sheet1_bmr <- rbind(s1_bmr, s1_dur)

# ------------------------------------------------------------------------------
# [Sheet 2] Table S1A Exact r/CCC & Table S1B Predictive Calibration lm(obs~pred)
# ------------------------------------------------------------------------------
lin_ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y); vx <- var(x); vy <- var(y); sxy <- cov(x, y)
  2 * sxy / (vx + vy + (mx - my)^2)
}
deming_slope <- function(x, y) {
  sxx <- var(x); syy <- var(y); sxy <- cov(x, y)
  (syy - sxx + sqrt((syy - sxx)^2 + 4 * sxy^2)) / (2 * sxy)
}

H_RAW <- read.csv(HISTORY_PATH, colClasses = "character", check.names = FALSE, encoding = "UTF-8")
H_RAW$dt  <- pdate(H_RAW$date1); H_RAW$pbv <- .num(H_RAW$pbb)
H_OK  <- H_RAW[!is.na(H_RAW$dt) & is.finite(H_RAW$pbv) & H_RAW$pbv > 0, , drop = FALSE]
sv_df <- data.frame(sid = trimws(A_ALL$sid), sv_dt = pdate(A_ALL$survey_date),
                    res_pbb = A_ALL$pbb, stringsAsFactors = FALSE)
sv_df <- sv_df[!is.na(sv_df$sv_dt) & is.finite(sv_df$res_pbb) & sv_df$res_pbb > 0, , drop = FALSE]

pair_rows <- do.call(rbind, lapply(seq_len(nrow(sv_df)), function(i) {
  m <- H_OK[trimws(H_OK$subj_id) == sv_df$sid[i], , drop = FALSE]
  if (nrow(m) == 0L) return(NULL)
  dd <- abs(as.numeric(m$dt - sv_df$sv_dt[i])); k <- which.min(dd)
  data.frame(sid = sv_df$sid[i], gap_d = dd[k], ext = m$pbv[k], res = sv_df$res_pbb[i],
             stringsAsFactors = FALSE)
}))

s2_s1a <- do.call(rbind, lapply(c(30, 90, 180, 365), function(win) {
  p <- pair_rows[pair_rows$gap_d <= win, , drop = FALSE]
  lx <- log(p$ext); ly <- log(p$res); d <- ly - lx
  data.frame(
    Table = "S1A_Paired", Window_or_Model = sprintf("+/- %d days", win), n = nrow(p),
    Ext_Med_or_RMSE = round(median(p$ext), 2), Res_Med_or_W2x = round(median(p$res), 2),
    Bias_pct = round(100 * (exp(mean(d)) - 1), 2),
    LoA95_or_W15x = sprintf("%.2f-%.2f", exp(mean(d) - 1.96 * sd(d)), exp(mean(d) + 1.96 * sd(d))),
    Raw_r = round(cor(p$ext, p$res), 4), Raw_CCC = round(lin_ccc(p$ext, p$res), 4),
    Log_r = round(cor(lx, ly), 4),       Log_CCC = round(lin_ccc(lx, ly), 4),
    Deming_Log_Slope = round(deming_slope(lx, ly), 3),
    Wilcoxon_p = signif(wilcox.test(p$res, p$ext, paired = TRUE)$p.value, 3),
    Cal_ObsOnPred_Int = NA_real_, Cal_ObsOnPred_Slope_95CI = "", stringsAsFactors = FALSE
  )
}))

cal_one <- function(lbl, obs_v, pred_v) {
  ok <- is.finite(obs_v) & obs_v > 0 & is.finite(pred_v) & pred_v > 0
  lo <- log(obs_v[ok]); lp <- log(pred_v[ok]); d <- lp - lo; rat <- pred_v[ok] / obs_v[ok]
  f_op <- lm(lo ~ lp); ci_op <- confint(f_op)["lp", ]
  data.frame(
    Table = "S1B_Calib", Window_or_Model = lbl, n = sum(ok),
    Ext_Med_or_RMSE = round(sqrt(mean(d^2)), 4),
    Res_Med_or_W2x = round(100 * mean(rat >= 0.5 & rat <= 2.0), 1),
    Bias_pct = round(100 * (exp(mean(d)) - 1), 2),
    LoA95_or_W15x = sprintf("1.5x=%.1f%%", 100 * mean(rat >= 1/1.5 & rat <= 1.5)),
    Raw_r = round(cor(obs_v[ok], pred_v[ok]), 4), Raw_CCC = round(lin_ccc(obs_v[ok], pred_v[ok]), 4),
    Log_r = round(cor(lo, lp), 4),                Log_CCC = round(lin_ccc(lo, lp), 4),
    Deming_Log_Slope = round(deming_slope(lp, lo), 3), Wilcoxon_p = NA_real_,
    Cal_ObsOnPred_Int = round(unname(coef(f_op)[1]), 4),
    Cal_ObsOnPred_Slope_95CI = sprintf("%.3f (%.3f, %.3f)", unname(coef(f_op)[2]), ci_op[1], ci_op[2]),
    stringsAsFactors = FALSE
  )
}

past_gm  <- vapply(FIT_OK$sid, function(s) { ob <- D1325$obs[[s]]; if (is.null(ob)) NA_real_ else exp(mean(log(ob$y))) }, numeric(1))
past_lst <- vapply(FIT_OK$sid, function(s) { ob <- D1325$obs[[s]]; if (is.null(ob)) NA_real_ else ob$y[nrow(ob)] }, numeric(1))

s2_s1b <- rbind(
  cal_one("2026 Research: Leggett+",          FIT_OK$pbb26_res, FIT_OK$blsv_Lp),
  cal_one("2026 Research: O'Flaherty/Sweeney", FIT_OK$pbb26_res, FIT_OK$blsv_Of),
  cal_one("2026 Research: Leggett 1993",       FIT_OK$pbb26_res, FIT_OK$blsv_L93),
  cal_one("2026 Research: Historical GM",      FIT_OK$pbb26_res, past_gm),
  cal_one("2026 Research: Most Recent Prior",  FIT_OK$pbb26_res, past_lst),
  cal_one("2026 External: Leggett+",           FIT_OK$obs26_ext, FIT_OK$pred26_Lp),
  cal_one("2026 External: O'Flaherty/Sweeney", FIT_OK$obs26_ext, FIT_OK$pred26_Of),
  cal_one("2026 External: Leggett 1993",       FIT_OK$obs26_ext, FIT_OK$pred26_L93)
)
sheet2_val <- rbind(s2_s1a, s2_s1b)

# ------------------------------------------------------------------------------
# [Sheet 3] Table 2 (10 endpoints x 3 models) & Table S2B (n=267) CR2 95% CIs
# ------------------------------------------------------------------------------
wcb_p <- function(df, yv, xv, covs, B = N_WCB, seed = SEED) {
  f_full <- as.formula(paste(yv, "~", xv, "+", paste(covs, collapse = " + "), "+ site_f"))
  f_null <- as.formula(paste(yv, "~", paste(covs, collapse = " + "), "+ site_f"))
  ff <- lm(f_full, data = df); fn <- lm(f_null, data = df)
  get_t <- function(obj) {
    vc <- sandwich::vcovCL(obj, cluster = df$site_f, type = "HC1")
    unname(coef(obj)[[xv]] / sqrt(vc[xv, xv]))
  }
  t0 <- get_t(ff); y0 <- fitted(fn); e0 <- residuals(fn)
  sites <- unique(df$site_f); gi <- match(df$site_f, sites); G <- length(sites)
  set.seed(seed); ts <- numeric(B); db <- df
  for (b in seq_len(B)) {
    wg <- sample(c(-1, 1), G, TRUE); db[[yv]] <- y0 + e0 * wg[gi]
    ts[b] <- get_t(lm(f_full, data = db))
  }
  mean(abs(ts) >= abs(t0), na.rm = TRUE)
}

fit_fe_cr2 <- function(df, yv, xv, covs, scale_iqr = NULL, scale_sdy = NULL, do_wcb = TRUE) {
  df$site_f <- factor(df$site)
  iqr_x <- if (is.null(scale_iqr)) diff(quantile(df[[xv]], c(0.25, 0.75), names = FALSE)) else scale_iqr
  sd_y  <- if (is.null(scale_sdy)) sd(df[[yv]]) else scale_sdy
  sc <- iqr_x / sd_y
  ff <- lm(as.formula(paste(yv, "~", xv, "+", paste(covs, collapse = " + "), "+ site_f")), data = df)
  sm <- summary(ff)$coefficients[xv, ]
  b_sd <- unname(sm["Estimate"]) * sc; se_fe <- unname(sm["Std. Error"]) * sc; fe_p <- unname(sm["Pr(>|t|)"])
  cr2_df <- NA_real_; cr2_p <- NA_real_; cr2_ci <- ""
  if (has_club && nlevels(df$site_f) >= 4L) {
    rx <- tryCatch(clubSandwich::coef_test(ff, vcov = "CR2", cluster = df$site_f, test = "Satterthwaite"), error = function(e) NULL)
    if (!is.null(rx) && xv %in% rownames(rx)) {
      cr2_se <- rx[xv, "SE"] * sc; cr2_df <- rx[xv, "df_Satt"]; cr2_p <- rx[xv, "p_Satt"]
      tc <- qt(0.975, cr2_df)
      cr2_ci <- sprintf("%+.3f, %+.3f", b_sd - tc * cr2_se, b_sd + tc * cr2_se)
    }
  }
  wp <- if (do_wcb) tryCatch(wcb_p(df, yv, xv, covs, N_WCB, SEED), error = function(e) NA_real_) else NA_real_
  list(n = nrow(df), nsite = nlevels(df$site_f), beta_sd = b_sd,
       fe_ci = sprintf("%+.3f, %+.3f", b_sd - 1.96 * se_fe, b_sd + 1.96 * se_fe),
       fe_p = fe_p, cr2_df = cr2_df, cr2_ci = cr2_ci, cr2_p = cr2_p, wcb_p = wp)
}

covfor <- function(yv, ur) if (yv %in% c("moca", "moca_z")) CORE_COG else if (ur) CORE_UR else CORE_GEN
specs_10 <- list(
  list("Primary",     "ln_nag",     "Urinary NAG",            TRUE),
  list("Supportive",  "b_zpp",      "Blood ZPP",              FALSE),
  list("Exploratory", "b_plt",      "Platelet count",         FALSE),
  list("Exploratory", "egfr_crcys", "eGFR (CKD-EPI 2021)",    FALSE),
  list("Exploratory", "ln_acr",     "Urinary ACR",            TRUE),
  list("Exploratory", "s_cysc",     "Serum cystatin C",       FALSE),
  list("Exploratory", "b_hb",       "Hemoglobin",             FALSE),
  list("Exploratory", "moca_z",     "Cognitive score (MoCA)", FALSE),
  list("Exploratory", "sbp",        "Systolic BP",            FALSE),
  list("Exploratory", "dbp",        "Diastolic BP",           FALSE)
)

s3_t2 <- do.call(rbind, lapply(list(
  c("bone_Lp", "Leggett+"), c("bone_Of", "O'Flaherty/Sweeney"), c("bone_L93", "Leggett 1993")
), function(mp) {
  bv <- mp[1]; mlbl <- mp[2]
  out <- do.call(rbind, lapply(specs_10, function(sp) {
    yv <- sp[[2]]; covs <- covfor(yv, sp[[4]])
    cnt <- table(A_V10$site)
    k <- !is.na(A_V10[[yv]]) & !is.na(A_V10[[bv]]) & !is.na(A_V10$site)
    for (cc in covs) k <- k & !is.na(A_V10[[cc]])
    k <- k & (as.integer(cnt[A_V10$site]) >= 4L)
    r <- fit_fe_cr2(A_V10[k, , drop = FALSE], yv, bv, covs, do_wcb = (yv %in% c("ln_nag", "b_zpp", "b_plt", "b_hb")))
    data.frame(
      Section = "3A_Table2_CR2", Model = mlbl, Endpoint = sp[[3]], n = r$n, Sites = r$nsite,
      Within_Beta_SD = round(r$beta_sd, 4), FE_95CI = r$fe_ci, FE_p = signif(r$fe_p, 3),
      CR2_df = round(r$cr2_df, 2), CR2_95CI = r$cr2_ci, CR2_p = signif(r$cr2_p, 3),
      WCB_p = signif(r$wcb_p, 3), stringsAsFactors = FALSE
    )
  }))
  out$FE_BH_FDR_q <- signif(bh(out$FE_p), 3); out$CR2_BH_FDR_q <- signif(bh(out$CR2_p), 3)
  out
}))

s3_s2b <- do.call(rbind, lapply(list(
  c("bone_Lp", "Leggett+",          "pbb",    "Current BPb (linear)"),
  c("bone_Of", "O'Flaherty/Sweeney","pbb",    "Current BPb (linear)"),
  c("bone_Lp", "Leggett+",          "ln_pbb", "Current BPb (ln)"),
  c("bone_Of", "O'Flaherty/Sweeney","ln_pbb", "Current BPb (ln)")
), function(sp) {
  bv <- sp[1]; blbl <- sp[2]; pv <- sp[3]; plbl <- sp[4]
  cnt <- table(A_V10$site)
  k <- !is.na(A_V10$ln_nag) & !is.na(A_V10[[bv]]) & !is.na(A_V10[[pv]]) & !is.na(A_V10$site)
  for (cc in CORE_UR) k <- k & !is.na(A_V10[[cc]])
  k <- k & (as.integer(cnt[A_V10$site]) >= 4L)
  df <- A_V10[k, , drop = FALSE]
  iqr_b <- diff(quantile(df[[bv]], c(0.25, 0.75), names = FALSE))
  iqr_p <- diff(quantile(df[[pv]], c(0.25, 0.75), names = FALSE))
  sd_y  <- sd(df$ln_nag)
  r_bs <- fit_fe_cr2(df, "ln_nag", bv, CORE_UR,        iqr_b, sd_y, TRUE)
  r_bj <- fit_fe_cr2(df, "ln_nag", bv, c(CORE_UR, pv), iqr_b, sd_y, TRUE)
  r_ps <- fit_fe_cr2(df, "ln_nag", pv, CORE_UR,        iqr_p, sd_y, TRUE)
  r_pj <- fit_fe_cr2(df, "ln_nag", pv, c(CORE_UR, bv), iqr_p, sd_y, TRUE)
  att <- 100 * (1 - r_bj$beta_sd / r_bs$beta_sd)
  data.frame(
    Section = "3B_TableS2B_n267", Model = paste(blbl, "+", plbl),
    Endpoint = c(paste(blbl, "[Solo]"), paste(blbl, sprintf("[Joint, atten %.1f%%]", att)),
                 paste(plbl, "[Solo]"), paste(plbl, "[Joint]")),
    n = nrow(df), Sites = r_bs$nsite,
    Within_Beta_SD = round(c(r_bs$beta_sd, r_bj$beta_sd, r_ps$beta_sd, r_pj$beta_sd), 4),
    FE_95CI = c(r_bs$fe_ci, r_bj$fe_ci, r_ps$fe_ci, r_pj$fe_ci),
    FE_p = signif(c(r_bs$fe_p, r_bj$fe_p, r_ps$fe_p, r_pj$fe_p), 3),
    CR2_df = round(c(r_bs$cr2_df, r_bj$cr2_df, r_ps$cr2_df, r_pj$cr2_df), 2),
    CR2_95CI = c(r_bs$cr2_ci, r_bj$cr2_ci, r_ps$cr2_ci, r_pj$cr2_ci),
    CR2_p = signif(c(r_bs$cr2_p, r_bj$cr2_p, r_ps$cr2_p, r_pj$cr2_p), 3),
    WCB_p = signif(c(r_bs$wcb_p, r_bj$wcb_p, r_ps$wcb_p, r_pj$wcb_p), 3),
    FE_BH_FDR_q = NA_real_, CR2_BH_FDR_q = NA_real_, stringsAsFactors = FALSE
  )
}))
sheet3_cr2 <- rbind(s3_t2, s3_s2b)

# ------------------------------------------------------------------------------
# [Sheet 4] Unified n=275 2x2 BMD Matrix & Within-Site VIFs
# ------------------------------------------------------------------------------
calc_cbli_career <- function(s) {
  p <- D1325$P[[s]]; ob <- D1325$obs[[s]]
  if (is.null(p) || is.null(ob) || nrow(ob) < 1L) return(NA_real_)
  ob <- ob[order(ob$d), , drop = FALSE]; dts <- ob$d; y <- ob$y; n <- nrow(ob)
  t_sv <- if (!is.na(p$survey)) p$survey else dts[n]; t_ex <- min(p$hire, dts[1L])
  dt_pre <- max(0.0, as.numeric(dts[1L] - t_ex) / 365.25)
  dt_post <- max(0.0, as.numeric(t_sv - dts[n]) / 365.25)
  c_in <- if (n >= 2L) sum(0.5 * (y[-n] + y[-1L]) * (as.numeric(diff(dts)) / 365.25)) else 0.0
  c_car <- dt_pre * y[1L] + c_in + dt_post * y[n]
  if (c_car <= 0) y[1L] * 0.25 else c_car
}
A_V10$cbli_career <- vapply(A_V10$sid, calc_cbli_career, numeric(1))
A_V10$ln_tenure   <- ifelse(!is.na(A_V10$tenure_yr) & A_V10$tenure_yr >= 0, log(A_V10$tenure_yr + 0.5), NA_real_)

cnt_s <- table(A_V10$site)
k275 <- !is.na(A_V10$ln_nag) & !is.na(A_V10$bone_Lp) & !is.na(A_V10$bone_Of) &
        !is.na(A_V10$site) & (as.integer(cnt_s[A_V10$site]) >= 4L)
for (cc in BMD_CVU) k275 <- k275 & !is.na(A_V10[[cc]])
DF275 <- A_V10[k275, , drop = FALSE]; DF275$site_f <- factor(DF275$site)

run_bmd_2x2 <- function(bv, mlbl, kind, mode_L, bg_val) {
  ceil <- 1.5 * max(DF275[[bv]])
  f_pool <- as.formula(paste("ln_nag ~", bv, "+", paste(BMD_CVU, collapse = "+")))
  f_fe   <- as.formula(paste("ln_nag ~", bv, "+", paste(BMD_CVU, collapse = "+"), "+ site_f"))
  eval_bmd <- function(db, use_fe) {
    if (use_fe) db$site_f <- droplevels(factor(db$site))
    ft <- tryCatch(lm(if (use_fe) f_fe else f_pool, data = db), error = function(e) NULL)
    if (is.null(ft)) return(Inf)
    b1 <- tryCatch(coef(ft)[[bv]], error = function(e) NA_real_)
    if (!is.finite(b1) || b1 <= 0) return(Inf)
    val <- summary(ft)$sigma / b1
    if (!is.finite(val) || val <= 0 || val > ceil) Inf else val
  }
  sites <- unique(DF275$site); by_s <- split(seq_len(nrow(DF275)), DF275$site)
  combos <- list(list("1_Pooled_Indiv", FALSE, FALSE), list("2_Pooled_Cluster", FALSE, TRUE),
                 list("3_SiteFE_Indiv", TRUE,  FALSE), list("4_SiteFE_Cluster", TRUE,  TRUE))
  do.call(rbind, lapply(combos, function(cb) {
    use_fe <- cb[[2]]; use_cl <- cb[[3]]; b0 <- eval_bmd(DF275, use_fe)
    set.seed(SEED); vs <- numeric(NBOOT)
    for (b in seq_len(NBOOT)) {
      ix <- if (!use_cl) sample.int(nrow(DF275), nrow(DF275), TRUE)
            else unlist(by_s[sample(sites, length(sites), TRUE)], use.names = FALSE)
      vs[b] <- eval_bmd(DF275[ix, , drop = FALSE], use_fe)
    }
    bl <- pct_boot(vs, 5); bu <- pct_boot(vs, 95)
    rv <- rev_solve(kind, bl, 35.0, 25.0, 1, 70.0, mode_L, bg_val)
    data.frame(
      Section = "4A_BMD_2x2_n275", Model = mlbl, Spec = cb[[1]], n = nrow(DF275),
      BMD = round(b0, 3), BMDL = round(bl, 3), BMDU = round(bu, 3),
      Finite_Pct = round(100 * mean(is.finite(vs)), 1),
      End_BPb_35y = round(rv$bpb_end, 2), Mean_BPb_35y = round(rv$bpb_mean, 2),
      stringsAsFactors = FALSE
    )
  }))
}

s4_2x2 <- rbind(
  run_bmd_2x2("bone_Lp", "Leggett+",           "L", "leggett_plus", BG_Lp),
  run_bmd_2x2("bone_Of", "O'Flaherty/Sweeney", "O", "",             BG_Of)
)

calc_vifs <- function(xv, mlbl) {
  do.call(rbind, lapply(list(
    list("Base (7 covariates)",      BMD_CVU),
    list("+Linear tenure_yr",        c(BMD_CVU, "tenure_yr")),
    list("+Log ln(tenure_yr + 0.5)", c(BMD_CVU, "ln_tenure"))
  ), function(sc) {
    covs <- sc[[2]]
    r2_fe <- summary(lm(as.formula(paste(xv, "~", paste(covs, collapse = "+"), "+ site_f")), data = DF275))$r.squared
    f_x <- resid(lm(as.formula(paste(xv, "~ site_f")), data = DF275))
    Z_c <- sapply(covs, function(cc) resid(lm(as.formula(paste(cc, "~ site_f")), data = DF275)))
    r2_wi <- summary(lm(f_x ~ Z_c))$r.squared
    k280 <- !is.na(A_V10$ln_nag) & !is.na(A_V10[[xv]])
    for (cc in covs) k280 <- k280 & !is.na(A_V10[[cc]])
    r2_pl <- summary(lm(as.formula(paste(xv, "~", paste(covs, collapse = "+"))), data = A_V10[k280, ]))$r.squared
    data.frame(
      Section = "4B_VIF_Audit", Model = mlbl, Spec = sc[[1]], n = nrow(DF275),
      BMD = round(1 / (1 - r2_pl), 2), BMDL = round(1 / (1 - r2_wi), 2), BMDU = round(1 / (1 - r2_fe), 2),
      Finite_Pct = NA_real_, End_BPb_35y = NA_real_, Mean_BPb_35y = NA_real_, stringsAsFactors = FALSE
    )
  }))
}
# Note: For 4B_VIF_Audit rows, BMD=Pooled_VIF(n280), BMDL=WithinSite_Pure_VIF(n275), BMDU=SiteFE_Total_VIF(n275)
sheet4_fe_vif <- rbind(s4_2x2, do.call(rbind, list(
  calc_vifs("bone_Lp", "Leggett+"), calc_vifs("bone_Of", "O'Flaherty/Sweeney"),
  calc_vifs("bone_L93", "Leggett 1993"), calc_vifs("cbli_career", "CBLI_career")
)))

# ------------------------------------------------------------------------------
# [Sheet 5] Selection Audit: Included (n=299) vs Excluded (n=81) vs Missing (19)
# ------------------------------------------------------------------------------
A_ALL$grp_sel <- ifelse(A_ALL$sid %in% FIT_OK$sid, "Included_PBPK_299",
                 ifelse(A_ALL$flag_exclude == 1 | A_ALL$sid %in% FIT_ALL$sid, "Excluded_Chel_or_NonEst_3",
                        "Excluded_No2013_2025Recs_81"))
sum_sel <- function(sub_df, lbl) {
  gm_f <- function(v) { v <- v[is.finite(v) & v > 0]; if (length(v)) round(exp(mean(log(v))), 2) else NA_real_ }
  med_f <- function(v) { v <- v[is.finite(v)]; if (length(v)) round(median(v), 2) else NA_real_ }
  data.frame(
    Group = lbl, n = nrow(sub_df),
    Age_Med = med_f(sub_df$age_yr), Tenure_Med = med_f(sub_df$tenure_yr),
    Male_Pct = round(100 * mean(sub_df$female == 0, na.rm = TRUE), 1),
    Foreign_Pct = round(100 * mean(sub_df$foreign == 1, na.rm = TRUE), 1),
    BPb_GM = gm_f(sub_df$pbb), NAG_GM = gm_f(sub_df$u_nag),
    Cd_GM = gm_f(sub_df$b_cd), eGFR_Med = med_f(sub_df$egfr_crcys),
    NonMissing_Counts = sprintf("BPb=%d, NAG=%d, Cd=%d, eGFR=%d",
      sum(is.finite(sub_df$pbb) & sub_df$pbb > 0), sum(is.finite(sub_df$u_nag) & sub_df$u_nag > 0),
      sum(is.finite(sub_df$b_cd) & sub_df$b_cd > 0), sum(is.finite(sub_df$egfr_crcys))),
    stringsAsFactors = FALSE
  )
}
sheet5_sel <- rbind(
  sum_sel(A_ALL[A_ALL$grp_sel == "Included_PBPK_299", ],           "Included in PBPK reconstruction (n=299)"),
  sum_sel(A_ALL[A_ALL$grp_sel == "Excluded_No2013_2025Recs_81", ], "Excluded: No 2013-2025 surveillance records (n=81)"),
  sum_sel(A_ALL[A_ALL$grp_sel == "Excluded_Chel_or_NonEst_3", ],   "Excluded: Chelation or non-estimable (n=3)"),
  sum_sel(A_V10[!(A_V10$sid %in% A_V10$sid[!is.na(A_V10$ln_nag) & complete.cases(A_V10[, BMD_CVU])]), ],
          "Missing NAG or covariates among PBPK 299 (n=19)")
)

# ------------------------------------------------------------------------------
# [Sheet 6] Table S6E Common n=290 AM & GM + Common n=290 Tenure Strata
# ------------------------------------------------------------------------------
M290 <- A_V10[is.finite(A_V10$pbb) & A_V10$pbb > 0, , drop = FALSE]
am_bpb <- mean(M290$pbb); sd_bpb <- sd(M290$pbb); gm_bpb <- exp(mean(log(M290$pbb)))
mk_s6e <- function(lbl, cw, cc, ct) {
  vw <- M290[[cw]]; vc <- M290[[cc]]; vt <- M290[[ct]]
  data.frame(
    Section = "6A_S6E_Common290", Group = lbl, n = nrow(M290),
    BPb_AM_SD = sprintf("%.2f (%.2f)", am_bpb, sd_bpb), BPb_GM = round(gm_bpb, 2),
    Whole_AM = round(mean(vw), 2), Whole_GM = round(exp(mean(log(vw))), 2),
    Cort_AM  = round(mean(vc), 2), Cort_GM  = round(exp(mean(log(vc))), 2),
    Trab_AM  = round(mean(vt), 2), Trab_GM  = round(exp(mean(log(vt))), 2),
    Cort_to_BPb_AM_Ratio = round(mean(vc) / am_bpb, 3),
    Cort_to_BPb_GM_Ratio = round(exp(mean(log(vc))) / gm_bpb, 3),
    stringsAsFactors = FALSE
  )
}
s6_am <- rbind(
  mk_s6e("O'Flaherty/Sweeney (n=290)", "bone_Of",  "cort_Of",  "trab_Of"),
  mk_s6e("Leggett+ (n=290)",           "bone_Lp",  "cort_Lp",  "trab_Lp"),
  mk_s6e("Leggett 1993 (n=290)",       "bone_L93", "cort_L93", "trab_L93")
)
ten_lbls <- c("<3 years", "3 to <7 years", "7 to <12 years", "12 to <20 years", ">=20 years")
M290$ten_cat <- cut(M290$tenure_yr, breaks = c(-Inf, 3, 7, 12, 20, Inf), labels = ten_lbls, right = FALSE)
s6_ten <- do.call(rbind, lapply(ten_lbls, function(tl) {
  sub <- M290[M290$ten_cat == tl, , drop = FALSE]
  data.frame(
    Section = "6B_Tenure_Common290", Group = tl, n = nrow(sub),
    BPb_AM_SD = sprintf("%.2f (%.2f)", mean(sub$pbb), sd(sub$pbb)),
    BPb_GM = round(exp(mean(log(sub$pbb))), 2),
    Whole_AM = round(mean(sub$bone_Lp), 2), Whole_GM = round(exp(mean(log(sub$bone_Lp))), 2),
    Cort_AM  = round(mean(sub$bone_Of), 2), Cort_GM  = round(exp(mean(log(sub$bone_Of))), 2),
    Trab_AM  = round(mean(sub$I_Lp), 2),    Trab_GM  = round(exp(mean(log(sub$I_Lp))), 2),
    Cort_to_BPb_AM_Ratio = round(exp(mean(log(sub$cbli_career))), 1),
    Cort_to_BPb_GM_Ratio = round(exp(mean(log(sub$u_nag[is.finite(sub$u_nag) & sub$u_nag > 0]))), 2),
    stringsAsFactors = FALSE
  )
}))
sheet6_s6e <- rbind(s6_am, s6_ten)

wb <- createWorkbook()
add_sh <- function(nm, df) {
  addWorksheet(wb, nm); writeData(wb, nm, df)
  setColWidths(wb, nm, cols = seq_len(ncol(df)), widths = "auto")
}
add_sh("1_BMR_log1p_Durations", sheet1_bmr)
add_sh("2_S1A_S1B_Validation",  sheet2_val)
add_sh("3_Table2_S2B_CR2",      sheet3_cr2)
add_sh("4_BMD_n275_FE_VIF",     sheet4_fe_vif)
add_sh("5_Selection_Audit",     sheet5_sel)
add_sh("6_S6E_Common290_AM_GM", sheet6_s6e)
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)

cat(sprintf("[DONE] Supplementary audit tables saved to %s (%.1f sec).\n",
            OUT_XLSX, as.numeric(difftime(Sys.time(), t_all0, units = "secs"))))
