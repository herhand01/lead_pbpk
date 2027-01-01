# ==============================================================================
# scripts/02_mc400_menopause_and_fig1.R
#   EHP 최종 투고본(v10.0) — Track 1/2 몬테카를로(각 400회) + 여성 폐경기·가임기 역산
#                            + 고해상도(300 dpi) 영문 Figure 1–4 일괄 생성
#
#   [사전 조건] scripts/01_main_pbpk_and_sensitivity.R 실행 완료
#     - intermediate/pbpk_refit_2013_2025_3models.csv
#     - data/analysis_dataset_ehp_v10.csv
#
#   [출력 파일]
#     - outputs/02_mc400_and_menopause.xlsx (6개 시트)
#     - outputs/figures_step02/Figure1~Figure4 (.png 300 dpi & 벡터 .pdf)
#
#   예상 소요 시간: 약 4–6분 (Windows 멀티코어 병렬 처리)
# ==============================================================================

# Portable working-directory check (run from the repository root containing R/)
if (!dir.exists("R")) {
  stop("Please set your working directory to the repository root (folder containing R/).")
}
t_all0 <- Sys.time()

HISTORY_PATH <- "data/surveillance_history_2013_2025.csv"
BASE_PATH    <- "data/cohort_baseline.csv"
DS_V10_PATH  <- "data/analysis_dataset_ehp_v10.csv"
CACHE_V10    <- "intermediate/pbpk_refit_2013_2025_3models.csv"
OUT_XLSX     <- "outputs/02_mc400_and_menopause.xlsx"
OUT_FIG_DIR  <- "outputs/figures_step02"

N_MC      <- 400L
N_BOOT    <- 1000L
N_REP     <- 5L
SEED_BMD  <- 20261017L
SEED_T1L  <- 20261101L
SEED_T1O  <- 20261102L
SEED_T2L  <- 20261103L
SEED_T2O  <- 20261104L
DPI       <- 300

pkgs <- c("deSolve", "openxlsx", "parallel", "ggplot2", "patchwork", "scales")
miss_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs)) stop("Missing required R packages: ", paste(miss_pkgs, collapse = ", "), ". Please install them manually before running this script.")
has_ragg <- requireNamespace("ragg", quietly = TRUE)
suppressPackageStartupMessages({
  library(deSolve); library(openxlsx); library(parallel)
  library(ggplot2); library(patchwork); library(scales)
})

for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
            "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit",
            "15_data", "16_regression", "20_bmd_engine", "21_bmd", "30_reverse_dosimetry")) {
  fp <- file.path("R", paste0(f, ".R"))
  if (file.exists(fp)) source(fp, encoding = "UTF-8")
}
if (!exists("lstsq")) lstsq <- function(Z, y) as.numeric(.pinv(Z) %*% y)

options(leggett_mode = "leggett_plus")
N_CORES <- max(1L, min(detectCores(logical = TRUE) - 1L, 8L))
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ── 1. EHP_01 산출물 로드 & 배경 곡선 구성 ──────────────────────────────────
cat("=== [1] EHP_01 결과 로드 및 v10.0 기준 BMDL/역산 확인 ===\n")
if (!file.exists(CACHE_V10) || !file.exists(DS_V10_PATH)) {
  stop("scripts/01_main_pbpk_and_sensitivity.R 을 먼저 실행해 주세요.")
}

D1325   <- fit_load(HISTORY_PATH, BASE_PATH, fit_min = 2013L, fit_max = 2025L)
FIT_ALL <- read.csv(CACHE_V10, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
FIT_OK  <- FIT_ALL[FIT_ALL$identifiable, , drop = FALSE]
A_ALL   <- core_load(DS_V10_PATH, analysis_only = FALSE)
A_V10   <- A_ALL[A_ALL$pbpk_basis == "fit", , drop = FALSE]
A_V10$ln_zpp <- ifelse(!is.na(A_V10$b_zpp) & A_V10$b_zpp > 0, log(A_V10$b_zpp), NA_real_)

kr_bg_blood_yr <- function(cal_yr) {
  yrs_a <- c(1985, 1986, 1987, 1992, 1993, 2004, 2005, 2008, 2009, 2010, 2011, 2012, 2013, 2016, 2017, 2018, 2035)
  val_a <- c(18.17, 18.17, 19.69, 19.69, 2.71, 2.71, 2.61, 2.32, 2.29, 2.18, 2.13, 2.00, 1.93, 1.69, 1.54, 1.51, 1.51)
  exp(approx(yrs_a, log(val_a), xout = pmin(pmax(cal_yr, 1985), 2035))$y)
}
pre2013_occ_ratio <- function(cal_yr) {
  yrs_r <- c(1950, 2000, 2005, 2011, 2013, 2035)
  val_r <- c(2.59, 2.59, 1.65, 1.26, 1.00, 1.00)
  exp(approx(yrs_r, log(val_r), xout = pmin(pmax(cal_yr, 1950), 2035))$y)
}

bg_Lp <- leg_bg_intake(1.5, mode = "leggett_plus")
bg_Of <- of_bg_intake(1.5)
BG[["L"]] <- bg_Lp; BG[["O"]] <- bg_Of

# BMD 부트스트랩 1,000회 분포 추출
EP_NAG <- list(id = "nag", name = "ln NAG", var = "ln_nag", kind = "cont", adv = "up",
               bmr = list("sd", 0.5), bmr2 = list("sd", 1.0), cov = BMD_CVU,
               bmr_txt = "0.5 SD", bmr2_txt = "1 SD")

get_bmd_boot <- function(var_name, seed_val) {
  ex <- list(id = var_name, name = var_name, var = var_name, restrict = "fit")
  S  <- bmd_subset(A_V10, EP_NAG, ex)
  d <- S$d; y <- S$y; X <- S$X; n <- length(y)
  f0 <- fit_cont(d, y, X, "lin")
  bmd0 <- bmd_cont(f0, f0$sigma, ceiling = 1.5 * max(d))
  set.seed(seed_val)
  boots <- numeric(0)
  for (i in seq_len(N_BOOT)) {
    ii <- sample.int(n, n, replace = TRUE)
    ff <- try(fit_cont(d[ii], y[ii], X[ii, , drop = FALSE], "lin"), silent = TRUE)
    if (inherits(ff, "try-error") || is.null(ff)) next
    bb <- bmd_cont(ff, ff$sigma, ceiling = 1.5 * max(d))
    if (is.finite(bb) && bb > 0) boots <- c(boots, bb)
  }
  list(n = n, bmd = bmd0, bmdl = unname(quantile(boots, 0.05, type = 7)),
       bmdu = unname(quantile(boots, 0.95, type = 7)), boot = boots)
}

BMD_L <- get_bmd_boot("bone_Lp", SEED_BMD)
BMD_O <- get_bmd_boot("bone_Of", SEED_BMD)
det_I_L   <- rev_intake_for("L", BMD_L$bmdl, "bone", yrs_exposed = 35.0, sex = 1, wt = 70.0)$I
det_BLL_L <- rev_blood_at("L", det_I_L, 35.0, sex = 1, wt = 70.0)
det_I_O   <- rev_intake_for("O", BMD_O$bmdl, "bone", yrs_exposed = 35.0, sex = 1, wt = 70.0)$I
det_BLL_O <- rev_blood_at("O", det_I_O, 35.0, sex = 1, wt = 70.0)
cat(sprintf("  Leggett+        : BMDL=%.3f → 35y I=%.2f, BPb=%.2f µg/dL\n", BMD_L$bmdl, det_I_L, det_BLL_L))
cat(sprintf("  O'Flaherty 2000 : BMDL=%.3f → 35y I=%.2f, BPb=%.2f µg/dL\n", BMD_O$bmdl, det_I_O, det_BLL_O))

# Track 1 대표 근로자 5명 선정 (근속 10·30·50·70·90 분위, 2013–2025 기록 ≥2건)
cand <- data.frame(
  sid = A_V10$sid, tenure = A_V10$tenure_yr, n_obs = A_V10$n_obs,
  bone_L = A_V10$bone_Lp, bone_O = A_V10$bone_Of, stringsAsFactors = FALSE
)
cand <- cand[!is.na(cand$n_obs) & cand$n_obs >= 2L & is.finite(cand$tenure) &
             is.finite(cand$bone_L) & cand$bone_L > 0 & is.finite(cand$bone_O) & cand$bone_O > 0, ]
cand <- cand[order(cand$tenure), ]
pick_idx <- round(seq(0.10, 0.90, length.out = N_REP) * nrow(cand))
rep_df   <- cand[pick_idx, , drop = FALSE]

rep_info <- lapply(seq_len(nrow(rep_df)), function(i) {
  s <- rep_df$sid[i]; p <- D1325$P[[s]]; ob <- D1325$obs[[s]]; hh <- D1325$hct[[s]]
  z <- fit_axis(p, ob, D1325$obs26[[s]], hh)
  s_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1) / 365.25
  list(sid = s, sex = p$sex, wt = p$wt, a0 = z$a0, t_hire = z$t_hire, t_obs = z$t_obs, y = z$y,
       t_sv = if (!is.na(z$t_sv)) z$t_sv else max(z$t_obs),
       hct_t = z$hct_t, hct_v = z$hct_v, start_yr = s_yr,
       bone0_L = rep_df$bone_L[i], bone0_O = rep_df$bone_O[i])
})

rtrunc_norm <- function(n, mean, sd, lo, hi) {
  out <- numeric(n); need <- seq_len(n)
  while (length(need) > 0L) {
    v <- rnorm(length(need), mean, sd); ok <- v >= lo & v <= hi
    if (any(ok)) { out[need[ok]] <- v[ok]; need <- need[!ok] }
  }
  out
}
rlnorm_mult <- function(n, gsd) exp(rnorm(n, 0, log(gsd)))

# ── 2. Track 1 & Track 2 몬테카를로 (각 400회, 병렬) ─────────────────────────
cat("\n=== [2] Track 1 & Track 2 몬테카를로 (각 400회 × 2모형, 병렬) ===\n")
set.seed(SEED_T1L)
draws_T1L <- data.frame(
  iter = seq_len(N_MC),
  m_ucl = rtrunc_norm(N_MC, 1.0, 0.3, 0.4, 1.6),
  m_k_rbc = rtrunc_norm(N_MC, 1.0, 0.4, 0.2, 1.8),
  m_rbc_pl = rtrunc_norm(N_MC, 1.0, 0.4, 0.2, 1.8),
  m_k_bone = rlnorm_mult(N_MC, 1.30),
  m_bs_pl  = rlnorm_mult(N_MC, 1.25),
  m_bs_ex  = rlnorm_mult(N_MC, 1.25),
  m_bmass  = rlnorm_mult(N_MC, 1.10),
  bg_blood = 1.5 * rlnorm_mult(N_MC, 1.30),
  bmd_draw = sample(BMD_L$boot, N_MC, replace = TRUE)
)
set.seed(SEED_T1O)
draws_T1O <- data.frame(
  iter = seq_len(N_MC),
  v_C1 = rtrunc_norm(N_MC, 1.0, 0.3, 0.4, 1.6),
  v_BIND = rtrunc_norm(N_MC, 2700, 1080, 540, 4860),
  m_KBIND = rlnorm_mult(N_MC, 1.25),
  m_LEAD  = rlnorm_mult(N_MC, 1.30),
  m_BASE  = rlnorm_mult(N_MC, 1.25),
  m_P0    = rlnorm_mult(N_MC, 1.25),
  m_bmass = rlnorm_mult(N_MC, 1.10),
  bg_blood = 1.5 * rlnorm_mult(N_MC, 1.30),
  bmd_draw = sample(BMD_O$boot, N_MC, replace = TRUE)
)

emp_df <- do.call(rbind, lapply(A_V10$sid, function(s) {
  p <- D1325$P[[s]]
  if (is.null(p) || is.na(p$birth) || is.na(p$hire)) return(NULL)
  ha <- as.numeric(p$hire - p$birth) / Y
  data.frame(sex = p$sex, wt = p$wt, hire_age = pmin(pmax(ha, 20.0), 45.0))
}))
make_T2_draws <- function(seed_val) {
  set.seed(seed_val)
  ix <- sample.int(nrow(emp_df), N_MC, replace = TRUE)
  sx <- emp_df$sex[ix]
  hct <- ifelse(sx == 1L, rtrunc_norm(N_MC, 0.452, 0.028, 0.36, 0.54),
                          rtrunc_norm(N_MC, 0.410, 0.025, 0.33, 0.49))
  data.frame(iter = seq_len(N_MC), sex = sx, wt = emp_df$wt[ix], hire_age = emp_df$hire_age[ix],
             hct = hct, m_ren = rtrunc_norm(N_MC, 1.0, 0.3, 0.4, 1.6),
             v_BIND = rtrunc_norm(N_MC, 2700, 1080, 540, 4860),
             m_krbc = rtrunc_norm(N_MC, 1.0, 0.4, 0.2, 1.8))
}
draws_T2L <- make_T2_draws(SEED_T2L)
draws_T2O <- make_T2_draws(SEED_T2O)

# Track 1 워커 (A안 시대배경 + 2013이전 추세 일관 적용)
worker_T1_L <- function(row_i) {
  d <- draws_T1L[row_i, ]; p0 <- leg_P_plus
  lp <- list(ucl = p0$ucl*d$m_ucl, k_rbc = p0$k_rbc*d$m_k_rbc, rbc_pl = p0$rbc_pl*d$m_rbc_pl,
             k_cs = p0$k_cs*d$m_k_bone, k_ts = p0$k_ts*d$m_k_bone,
             cs_pl = p0$cs_pl*d$m_bs_pl, ts_pl = p0$ts_pl*d$m_bs_pl,
             cs_ce = p0$cs_ce*d$m_bs_ex, ts_te = p0$ts_te*d$m_bs_ex)
  bm <- d$m_bmass
  m_bg <- leggett_new(1, 70.0, 20.0, params = lp, mode = "leggett_plus")
  bg_I <- uniroot(function(Iv) {
    s <- leg_run_fast(m_bg, function(t) Iv, 20*Y, t_eval = c(20*Y))
    (s[nrow(s),"RBC"]+s[nrow(s),"PL"]+s[nrow(s),"PB"])/(m_bg$blood_L*10) - d$bg_blood
  }, c(0.05, 80.0), tol = 1e-4)$root
  bg_scale <- bg_I / d$bg_blood

  pred_L <- function(ri, Iv, ext = NULL) {
    f_in <- function(t) {
      cy <- ri$start_yr + t / Y
      if (t < ri$t_hire) kr_bg_blood_yr(cy) * (d$bg_blood / 1.5) * bg_scale
      else if (cy < 2013.0) Iv * pre2013_occ_ratio(cy) else Iv
    }
    te <- sort(unique(c(ri$t_obs, ext)))
    m  <- leggett_new(ri$sex, ri$wt, ri$a0, params = lp, mode = "leggett_plus")
    s  <- leg_run_fast(m, f_in, max(te) + 1.0, t_eval = te)
    bl <- (s[,"RBC"]+s[,"PL"]+s[,"PB"])/(m$blood_L*10)
    g  <- leg_bone_mass_g(m) * bm
    tot <- (s[,"CS"]+s[,"CE"]+s[,"CV"]+s[,"TS"]+s[,"TE"]+s[,"TV"])/sum(g)
    list(t = s[,"time"], bl = as.numeric(bl), tot = as.numeric(tot))
  }
  ratios <- numeric(length(rep_info)); gr <- (sqrt(5)-1)/2
  for (j in seq_along(rep_info)) {
    ri <- rep_info[[j]]
    sse <- function(Iv) { pr <- pred_L(ri, Iv); sum((log(pmax(pr$bl[match(ri$t_obs,pr$t)],1e-3)) - log(ri$y))^2) }
    a <- log(0.3); b <- log(2000.0); cc <- b-gr*(b-a); dd <- a+gr*(b-a); fc <- sse(exp(cc)); fd <- sse(exp(dd))
    for (it in 1:28) {
      if (b-a < 5e-3) break
      if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b-gr*(b-a); fc <- sse(exp(cc)) }
      else         { a <- cc; cc <- dd; fc <- fd; dd <- a+gr*(b-a); fd <- sse(exp(dd)) }
    }
    pf <- pred_L(ri, exp((a+b)/2), ri$t_sv)
    ratios[j] <- pf$tot[match(ri$t_sv, pf$t)] / ri$bone0_L
  }
  r_scale <- exp(mean(log(pmax(ratios, 1e-6))))
  pod_bone <- d$bmd_draw * r_scale

  # 35년 역산
  m_r <- leggett_new(1, 70.0, 20.0, params = lp, mode = "leggett_plus")
  g_r <- leg_bone_mass_g(m_r) * bm
  ev <- function(Iv) {
    s <- leg_run_fast(m_r, function(t) if (t < 5*Y) bg_I else Iv, 40*Y + 1, t_eval = c(0, 40*Y))
    list(bone = (sum(s[2,c("CS","CE","CV")])+sum(s[2,c("TS","TE","TV")]))/sum(g_r),
         bl   = (s[2,"RBC"]+s[2,"PL"]+s[2,"PB"])/(m_r$blood_L*10))
  }
  lo <- 0.5; hi <- 2000.0
  for (it in 1:40) { mid <- sqrt(lo*hi); if (ev(mid)$bone < pod_bone) lo <- mid else hi <- mid; if (hi/lo < 1.002) break }
  I_opt <- sqrt(lo*hi); out <- ev(I_opt)
  data.frame(iter = d$iter, r_scale = r_scale, bmd_draw = d$bmd_draw,
             pod_bone = pod_bone, I_35 = I_opt, bll_35 = out$bl)
}

worker_T1_O <- function(row_i) {
  d <- draws_T1O[row_i, ]
  op <- list(C1 = d$v_C1, BIND = d$v_BIND, KBIND = 7.5*d$m_KBIND,
             LEAD = 15000.0*d$m_LEAD, BASE = 0.10*d$m_BASE,
             P0M = 0.02*d$m_P0, P0F = 0.01*d$m_P0)
  bm <- d$m_bmass
  m_bg <- oflaherty_new(1, 70.0, 20.0, params = op)
  bg_I <- uniroot(function(Iv) {
    s <- of_run_fast(m_bg, function(t) Iv, 20*Y, t_eval = c(20*Y))
    s[nrow(s),"BLOOD"]/(m_bg$VBL*10) - d$bg_blood
  }, c(0.05, 80.0), tol = 1e-4)$root
  bg_scale <- bg_I / d$bg_blood

  pred_O <- function(ri, Iv, hf, ext = NULL) {
    f_in <- function(t) {
      cy <- ri$start_yr + t / Y
      if (t < ri$t_hire) kr_bg_blood_yr(cy) * (d$bg_blood / 1.5) * bg_scale
      else if (cy < 2013.0) Iv * pre2013_occ_ratio(cy) else Iv
    }
    te <- sort(unique(c(ri$t_obs, ext)))
    m  <- oflaherty_new(ri$sex, ri$wt, ri$a0, hct_fn = hf, params = op)
    s  <- of_run_fast(m, f_in, max(te) + 1.0, t_eval = te)
    bl <- s[,"BLOOD"]/(m$VBL*10)
    g  <- of_bone_mass_g(m) * bm
    tot <- (rowSums(s[, OF_CORT_COLS, drop=FALSE]) + s[,"TRAB"]) / sum(g)
    list(t = s[,"time"], bl = as.numeric(bl), tot = as.numeric(tot))
  }
  ratios <- numeric(length(rep_info)); gr <- (sqrt(5)-1)/2
  for (j in seq_along(rep_info)) {
    ri <- rep_info[[j]]
    hf <- of_make_hct_fn_fast(ri$hct_t, ri$hct_v, if (ri$sex == 1) 0.46 else 0.410)
    sse <- function(Iv) { pr <- pred_O(ri, Iv, hf); sum((log(pmax(pr$bl[match(ri$t_obs,pr$t)],1e-3)) - log(ri$y))^2) }
    a <- log(0.3); b <- log(2000.0); cc <- b-gr*(b-a); dd <- a+gr*(b-a); fc <- sse(exp(cc)); fd <- sse(exp(dd))
    for (it in 1:28) {
      if (b-a < 5e-3) break
      if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b-gr*(b-a); fc <- sse(exp(cc)) }
      else         { a <- cc; cc <- dd; fc <- fd; dd <- a+gr*(b-a); fd <- sse(exp(dd)) }
    }
    pf <- pred_O(ri, exp((a+b)/2), hf, ri$t_sv)
    ratios[j] <- pf$tot[match(ri$t_sv, pf$t)] / ri$bone0_O
  }
  r_scale <- exp(mean(log(pmax(ratios, 1e-6))))
  pod_bone <- d$bmd_draw * r_scale

  m_r <- oflaherty_new(1, 70.0, 20.0, params = op)
  g_r <- of_bone_mass_g(m_r) * bm
  ev <- function(Iv) {
    s <- of_run_fast(m_r, function(t) if (t < 5*Y) bg_I else Iv, 40*Y + 1, t_eval = c(0, 40*Y))
    list(bone = (sum(s[2, OF_CORT_COLS]) + s[2,"TRAB"]) / sum(g_r),
         bl   = s[2,"BLOOD"] / (m_r$VBL * 10))
  }
  lo <- 0.5; hi <- 2000.0
  for (it in 1:40) { mid <- sqrt(lo*hi); if (ev(mid)$bone < pod_bone) lo <- mid else hi <- mid; if (hi/lo < 1.002) break }
  I_opt <- sqrt(lo*hi); out <- ev(I_opt)
  data.frame(iter = d$iter, r_scale = r_scale, bmd_draw = d$bmd_draw,
             pod_bone = pod_bone, I_35 = I_opt, bll_35 = out$bl)
}

worker_T2_L <- function(row_i) {
  d <- draws_T2L[row_i, ]; p0 <- leg_P_plus
  lp <- list(ucl = p0$ucl*d$m_ren, k_rbc = p0$k_rbc*d$m_krbc)
  t_hire <- (d$hire_age - 20.0)*Y; t_end <- (d$hire_age + 35.0 - 20.0)*Y
  m <- leggett_new(d$sex, d$wt, 20.0, params = lp, mode = "leggett_plus", hct = d$hct)
  g <- leg_bone_mass_g(m)
  ev <- function(Iv) {
    s <- leg_run_fast(m, function(t) if (t < t_hire) bg_Lp else Iv, t_end + 1, t_eval = c(0, t_end))
    list(bone = (sum(s[2,c("CS","CE","CV")])+sum(s[2,c("TS","TE","TV")]))/sum(g),
         bl   = (s[2,"RBC"]+s[2,"PL"]+s[2,"PB"])/(m$blood_L*10))
  }
  lo <- 0.5; hi <- 2000.0
  for (it in 1:40) { mid <- sqrt(lo*hi); if (ev(mid)$bone < BMD_L$bmdl) lo <- mid else hi <- mid; if (hi/lo < 1.002) break }
  I_opt <- sqrt(lo*hi); out <- ev(I_opt)
  data.frame(iter = d$iter, sex = d$sex, wt = d$wt, hire_age = d$hire_age, I_35 = I_opt, bll_35 = out$bl)
}

worker_T2_O <- function(row_i) {
  d <- draws_T2O[row_i, ]
  op <- list(C1 = d$m_ren, BIND = d$v_BIND)
  t_hire <- (d$hire_age - 20.0)*Y; t_end <- (d$hire_age + 35.0 - 20.0)*Y
  m <- oflaherty_new(d$sex, d$wt, 20.0, params = op, hct = d$hct)
  g <- of_bone_mass_g(m)
  ev <- function(Iv) {
    s <- of_run_fast(m, function(t) if (t < t_hire) bg_Of else Iv, t_end + 1, t_eval = c(0, t_end))
    list(bone = (sum(s[2, OF_CORT_COLS]) + s[2,"TRAB"]) / sum(g),
         bl   = s[2,"BLOOD"] / (m$VBL * 10))
  }
  lo <- 0.5; hi <- 2000.0
  for (it in 1:40) { mid <- sqrt(lo*hi); if (ev(mid)$bone < BMD_O$bmdl) lo <- mid else hi <- mid; if (hi/lo < 1.002) break }
  I_opt <- sqrt(lo*hi); out <- ev(I_opt)
  data.frame(iter = d$iter, sex = d$sex, wt = d$wt, hire_age = d$hire_age, I_35 = I_opt, bll_35 = out$bl)
}

run_par <- function(lbl, fn_nm, n_it) {
  t0 <- Sys.time()
  cl <- makeCluster(N_CORES)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterExport(cl, c("draws_T1L","draws_T1O","draws_T2L","draws_T2O","rep_info",
                      "BMD_L","BMD_O","bg_Lp","bg_Of","kr_bg_blood_yr","pre2013_occ_ratio",
                      "worker_T1_L","worker_T1_O","worker_T2_L","worker_T2_O"), envir = .GlobalEnv)
  clusterEvalQ(cl, {
    suppressPackageStartupMessages(library(deSolve))
    for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","11_pbpk_oflaherty","11b_oflaherty_fast","12_fit"))
      source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
    options(leggett_mode = "leggett_plus")
  })
  wfn <- get(fn_nm, envir = .GlobalEnv)
  res <- parLapply(cl, seq_len(n_it), function(i) try(wfn(i), silent = TRUE))
  stopCluster(cl)
  ok <- !sapply(res, inherits, "try-error")
  cat(sprintf("  %s 완료: %d/%d 성공 (%.1f초)\n", lbl, sum(ok), n_it,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  do.call(rbind, res[ok])
}

res_T1L <- run_par("Track 1 — Leggett+",        "worker_T1_L", N_MC)
res_T1O <- run_par("Track 1 — O'Flaherty 2000", "worker_T1_O", N_MC)
res_T2L <- run_par("Track 2 — Leggett+",        "worker_T2_L", N_MC)
res_T2O <- run_par("Track 2 — O'Flaherty 2000", "worker_T2_O", N_MC)

# Track 1/2 요약 및 분산 분해
mk_t1 <- function(lbl, det_v, v) {
  q <- quantile(v, c(0.05, 0.50, 0.95), na.rm = TRUE)
  data.frame(지표 = lbl, 결정론 = round(det_v, 3), P05 = round(q[1], 3),
             P50 = round(q[2], 3), P95 = round(q[3], 3), 변동폭 = round(q[3]/q[1], 2),
             stringsAsFactors = FALSE)
}
decomp_v <- function(df, nm) {
  y <- log(df$bll_35); x1 <- log(df$bmd_draw); x2 <- log(df$r_scale)
  r2_e <- summary(lm(y ~ x1))$r.squared
  r2_b <- summary(lm(y ~ x1 + x2))$r.squared
  data.frame(모형 = nm, n = nrow(df),
             역학표본_pct = round(100 * r2_e, 2),
             PBPK모수_pct = round(100 * max(0, r2_b - r2_e), 2),
             비선형잔차_pct = round(100 * max(0, 1 - r2_b), 2), stringsAsFactors = FALSE)
}

tab_T1 <- rbind(
  mk_t1("Leggett+ — Bone Pb POD (µg/g)",      BMD_L$bmdl, res_T1L$pod_bone),
  mk_t1("Leggett+ — 35y Candidate BPb (µg/dL)", det_BLL_L, res_T1L$bll_35),
  mk_t1("O'Flaherty 2000 — Bone Pb POD (µg/g)", BMD_O$bmdl, res_T1O$pod_bone),
  mk_t1("O'Flaherty 2000 — 35y Candidate BPb (µg/dL)", det_BLL_O, res_T1O$bll_35)
)
tab_VD <- rbind(decomp_v(res_T1L, "Leggett+"), decomp_v(res_T1O, "O'Flaherty 2000"))

mk_t2 <- function(nm, df, det_I, det_bl) {
  qi <- quantile(df$I_35, c(0.05, 0.50, 0.95), na.rm=TRUE)
  qb <- quantile(df$bll_35, c(0.05, 0.50, 0.95), na.rm=TRUE)
  rbind(
    data.frame(모형 = nm, 지표 = "35y Candidate BPb (µg/dL)", 결정론 = round(det_bl, 2),
               P05 = round(qb[1], 2), P50 = round(qb[2], 2), P95 = round(qb[3], 2), 변동폭 = round(qb[3]/qb[1], 2)),
    data.frame(모형 = nm, 지표 = "35y Candidate Intake (µg/d)", 결정론 = round(det_I, 2),
               P05 = round(qi[1], 2), P50 = round(qi[2], 2), P95 = round(qi[3], 2), 변동폭 = round(qi[3]/qi[1], 2))
  )
}
tab_T2 <- rbind(mk_t2("Leggett+", res_T2L, det_I_L, det_BLL_L),
                mk_t2("O'Flaherty 2000", res_T2O, det_I_O, det_BLL_O))
print(tab_T1); print(tab_VD); print(tab_T2)

# ── 3. 여성 근로자 폐경기 골손실(18구획 ODE) 및 가임기 시나리오 ───────────────
cat("\n=== [3] 여성 근로자 폐경기 골손실(O'Flaherty 2000) & 가임기 시나리오 ===\n")
run_of_postmeno <- function(wt, I_occ, cort_loss_yr = 0.0, trab_loss_yr = 0.0,
                            p0_female = 0.01, hire_age = 25.0, end_age = 60.0, start_age = 20.0, hct = 0.410) {
  m <- oflaherty_new(sex = 2, weight = wt, age_yr = start_age, params = list(P0F = p0_female), hct = hct)
  t_hire <- (hire_age - start_age)*Y; t_end <- (end_age - start_age)*Y
  c_ld <- cort_loss_yr / 365.0; t_ld <- trab_loss_yr / 365.0
  deriv_pm <- function(t, y, parms) {
    age <- start_age + t / Y; in_pm <- (age >= 50.0 && age <= 60.0)
    k_cl <- if (in_pm) c_ld else 0.0; k_tl <- if (in_pm) t_ld else 0.0
    cv_t <- max(y[17L], 1e-6); tv_t <- max(y[18L], 1e-6)
    dCV <- -k_cl * cv_t; dTV <- -k_tl * tv_t
    cbfr_t <- (m$CBFR / m$CVBONE)*cv_t; tbfr_t <- (m$TBFR / m$TVBONE)*tv_t
    cbrr_t <- cbfr_t + k_cl*cv_t; tbrr_t <- tbfr_t + k_tl*tv_t
    pf <- 1.0 - hct; a_q <- pf + hct*m$G
    b_0 <- hct*m$BIND + m$G*hct*m$KBIND + pf*m$KBIND
    inv_2a <- 0.5/a_q; four_ka <- 4.0*m$KBIND*a_q
    CB <- max(y[1L], 0.0)/m$VBL; b <- b_0 - CB
    CP <- if (CB > 0) (-b + sqrt(b*b + four_ka*CB))*inv_2a else 0.0
    mk_c <- function(v, V, P) { cbp <- max(v,0)/(V*P); if (cbp > 0) pf*cbp + hct*cbp*(m$G + m$BIND/(m$KBIND+cbp)) else 0 }
    CBL <- mk_c(y[2L],m$VL,m$PL); CBK <- mk_c(y[3L],m$VK,m$PK); CBW <- mk_c(y[4L],m$VW,m$PW); CBP <- mk_c(y[5L],m$VP,m$PP)
    QEG <- (m$C1*(1.0 - m$C2A/(1.0 + m$C3*exp(-age))))*m$GFR
    RAKX <- (m$f_renal*QEG)*(max(y[3L],0)/(m$VK*m$PK))
    RALX <- ((1-m$f_renal)*QEG)*(max(y[2L],0)/(m$VL*m$PL))
    RAL <- m$QL*(CB-CBL)-RALX; RAK <- m$QK*(CB-CBK)-RAKX; RAW <- m$QW*(CB-CBW); RAP <- m$QP*(CB-CBP)
    TRAFBA <- m$LEAD*tbfr_t*CP; TRARBA <- tbrr_t*(y[6L]/tv_t); dTRAB <- TRAFBA - TRARBA
    TCBHA <- CB + (TRARBA - TRAFBA)/m$TQB
    ab <- y[7:14]; CAB <- sum(ab)
    CRAFBA <- m$LEAD*cbfr_t*CP; CRARBA <- cbrr_t*(CAB/cv_t)
    CCBHA <- CB + (CRARBA - CRAFBA)/m$CQB
    CCBPHA <- if (CCBHA > 0) (-(b_0-CCBHA)+sqrt((b_0-CCBHA)^2 + four_ka*CCBHA))*inv_2a else 0
    sc_cv <- cv_t/m$CVBONE; cb_sh <- ab/(cv_t*m$F_sh)
    RDBIN <- (m$k_surf*sc_cv)*(m$P_diff*CCBPHA); RDBEX <- (m$k_surf*sc_cv)*(m$R_diff*cb_sh[1L])
    CBDA <- CCBHA + (RDBEX - RDBIN)/m$CQB
    kd <- m$k_diff*sc_cv; S <- m$S_sh; F_sh <- m$F_sh; nr <- CRAFBA - CRARBA
    dAB <- numeric(8L)
    dAB[1L] <- (RDBIN-RDBEX) - kd*S[1L]*(cb_sh[1L]-cb_sh[2L]) + F_sh[1L]*nr
    for (i in 2:7) dAB[i] <- kd*(cb_sh[i-1L]*S[i-1L]+cb_sh[i+1L]*S[i]-cb_sh[i]*(S[i-1L]+S[i])) + F_sh[i]*nr
    dAB[8L] <- kd*(cb_sh[7L]*S[7L]-cb_sh[8L]*S[7L]) + F_sh[8L]*nr
    inp <- if (t < t_hire) bg_Of else I_occ
    dBLOOD <- inp + m$QL*(CBL-CB) + m$QK*(CBK-CB) + m$QW*(CBW-CB) + m$QP*(CBP-CB) + m$TQB*(TCBHA-CB) + m$CQB*(CBDA-CB)
    list(c(dBLOOD, RAL, RAK, RAW, RAP, dTRAB, dAB, RAKX, RALX, dCV, dTV))
  }
  y0 <- c(numeric(16L), m$CVBONE, m$TVBONE)
  te <- seq(0, t_end, by = 30.0); if (tail(te,1L) < t_end) te <- c(te, t_end)
  s  <- lsoda(y = y0, times = te, func = deriv_pm, parms = NULL, rtol = 1e-6, atol = 1e-9, hmax = 60)
  cg_t <- 0.80*m$WASH*1000*(s[,18L]/m$CVBONE); tg_t <- 0.20*m$WASH*1000*(s[,19L]/m$TVBONE)
  bn_t <- (rowSums(s[,8:15,drop=FALSE]) + s[,7L]) / (cg_t + tg_t); bl_t <- s[,2L]/(m$VBL*10)
  last <- nrow(s)
  list(bl_60 = bl_t[last], bone_peak = max(bn_t), ash_loss_pct = (1 - (cg_t[last]+tg_t[last])/(m$WASH*1000))*100)
}
solve_pm <- function(wt, pod, cl, tl, p0f = 0.01) {
  lo <- 0.5; hi <- 2000.0
  for (it in 1:45) { mid <- sqrt(lo*hi); if (run_of_postmeno(wt, mid, cl, tl, p0f)$bone_peak < pod) lo <- mid else hi <- mid; if (hi/lo < 1.001) break }
  Io <- sqrt(lo*hi); r <- run_of_postmeno(wt, Io, cl, tl, p0f)
  list(I = Io, bl_60 = r$bl_60, ash_loss = r$ash_loss_pct)
}

fem_rows <- list()
for (wf in c(60.0, 55.0)) {
  iL <- rev_intake_for("L", BMD_L$bmdl, "bone", 35.0, sex = 2, wt = wf)$I
  bL <- rev_blood_at("L", iL, 35.0, sex = 2, wt = wf)
  r0  <- solve_pm(wf, BMD_O$bmdl, 0.0,   0.0,   0.01); r0n <- solve_pm(wf, BMD_O$bmdl, 0.0,   0.0,   0.02)
  r1  <- solve_pm(wf, BMD_O$bmdl, 0.008, 0.025, 0.01); r1n <- solve_pm(wf, BMD_O$bmdl, 0.008, 0.025, 0.02)
  r2  <- solve_pm(wf, BMD_O$bmdl, 0.015, 0.040, 0.01); r2n <- solve_pm(wf, BMD_O$bmdl, 0.015, 0.040, 0.02)
  fem_rows[[length(fem_rows)+1L]] <- data.frame(
    모형 = c("Leggett+", rep("O'Flaherty 2000 (P0F=0.01)", 3), rep("O'Flaherty 2000 (P0=0.02)", 3)),
    체중 = wf,
    시나리오 = c("폐경기 미반영", "폐경기 미반영", "표준 폐경기(0.8/2.5%)", "고속 골다공증(1.5/4.0%)",
                 "폐경기 미반영", "표준 폐경기(0.8/2.5%)", "고속 골다공증(1.5/4.0%)"),
    총흡수량_ug_d = round(c(iL, r0$I, r1$I, r2$I, r0n$I, r1n$I, r2n$I), 2),
    혈중납_60세   = round(c(bL, r0$bl_60, r1$bl_60, r2$bl_60, r0n$bl_60, r1n$bl_60, r2n$bl_60), 2),
    골미네랄감소_pct = round(c(0, r0$ash_loss, r1$ash_loss, r2$ash_loss, r0n$ash_loss, r1n$ash_loss, r2n$ash_loss), 1),
    stringsAsFactors = FALSE
  )
}
# 가임기 여성 58 kg (5, 10, 15년 근속, 혈중납 5 & 10 µg/dL 목표)
repro_rows <- do.call(rbind, lapply(c(5, 10), function(bt) {
  do.call(rbind, lapply(c(5, 10, 15), function(yr) {
    iL <- rev_intake_for("L", bt, "blood", yr, sex = 2, wt = 58.0)$I
    bL <- rev_bone_at("L", iL, yr, sex = 2, wt = 58.0)
    iO <- rev_intake_for("O", bt, "blood", yr, sex = 2, wt = 58.0)$I
    bO <- rev_bone_at("O", iO, yr, sex = 2, wt = 58.0)
    data.frame(모형 = c("Leggett+", "O'Flaherty 2000"), 체중 = 58.0,
               시나리오 = sprintf("가임기 %d년 목표 BPb %d µg/dL", yr, bt),
               총흡수량_ug_d = round(c(iL, iO), 2), 혈중납_60세 = bt,
               골미네랄감소_pct = round(c(bL, bO), 2), stringsAsFactors = FALSE) # 골미네랄감소 열에 뼈중납 표기
  }))
}))
tab_fem <- rbind(do.call(rbind, fem_rows), repro_rows)
print(tab_fem)

# MC + 폐경기 엑셀 저장
wb <- createWorkbook()
sheets_mc <- list(
  "Track1_요약"          = tab_T1,
  "Track1_분산분해"      = tab_VD,
  "Track2_개인간변이"    = tab_T2,
  "여성_폐경기_가임기"   = tab_fem,
  "Track1_원시400회"     = rbind(cbind(모형="Leggett+", res_T1L), cbind(모형="O'Flaherty 2000", res_T1O)),
  "Track2_원시400회"     = rbind(cbind(모형="Leggett+", res_T2L), cbind(모형="O'Flaherty 2000", res_T2O))
)
for (sn in names(sheets_mc)) { addWorksheet(wb, sn); writeData(wb, sn, sheets_mc[[sn]]) }
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
cat(sprintf("  [저장] %s 완료!\n", OUT_XLSX))

# ── 4. EHP 출판용 고해상도(300 dpi) 영문 Figure 1–4 일괄 생성 ────────────────
cat("\n=== [4] EHP 영문 고해상도 Figure 1–4 생성 (outputs/figures_step02/) ===\n")
FONT_EN <- if (.Platform$OS.type == "windows") "Arial" else "sans"
if (.Platform$OS.type == "windows" && !has_ragg) try(windowsFonts(Arial = windowsFont("Arial")), silent = TRUE)

save_ehp <- function(plt, stem, w, h) {
  p_png <- file.path(OUT_FIG_DIR, paste0(stem, ".png"))
  p_pdf <- file.path(OUT_FIG_DIR, paste0(stem, ".pdf"))
  if (has_ragg) ggsave(p_png, plt, width = w, height = h, dpi = DPI, device = ragg::agg_png, bg = "white")
  else          ggsave(p_png, plt, width = w, height = h, dpi = DPI, bg = "white")
  try(ggsave(p_pdf, plt, width = w, height = h, device = cairo_pdf, bg = "white"), silent = TRUE)
  cat(sprintf("  [Saved] %s (.png & .pdf)\n", stem))
}

theme_ehp <- function(bs = 10) {
  theme_classic(base_size = bs, base_family = FONT_EN) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0, size = bs + 0.5, colour = "#111111"),
      axis.title = element_text(face = "bold", colour = "#1A1A1A"),
      axis.text  = element_text(colour = "#222222"),
      axis.line  = element_line(colour = "#222222", linewidth = 0.55),
      axis.ticks = element_line(colour = "#222222", linewidth = 0.45),
      panel.grid.major.y = element_line(colour = "#ECECEC", linewidth = 0.35),
      panel.grid.minor   = element_blank(),
      legend.background  = element_rect(fill = alpha("white", 0.90), colour = "#CCCCCC", linewidth = 0.3),
      legend.text        = element_text(size = bs - 1.2),
      plot.margin        = margin(8, 12, 8, 8)
    )
}

# Figure 1: Paired Agreement (±180 d)
RAW0  <- read.csv(DS_V10_PATH, colClasses = "character", check.names = FALSE, encoding = "UTF-8", na.strings = character(0))
H_RAW <- read.csv(HISTORY_PATH, colClasses = "character", check.names = FALSE, encoding = "UTF-8", na.strings = character(0))
names(H_RAW)[1] <- sub("^\ufeff", "", names(H_RAW)[1])
R0 <- data.frame(sid = trimws(RAW0$sid), industry = trimws(RAW0$industry),
                 pbb = suppressWarnings(as.numeric(RAW0$pbb)),
                 draw = pdate(RAW0$draw_date), stringsAsFactors = FALSE)
R0 <- R0[!is.na(R0$pbb) & R0$pbb > 0 & !is.na(R0$draw), ]
Hh <- data.frame(sid = trimws(H_RAW$subj_id), dt = pdate(H_RAW$date1),
                 ext = suppressWarnings(as.numeric(H_RAW$pbb)), stringsAsFactors = FALSE)
Hh <- Hh[!is.na(Hh$ext) & Hh$ext > 0 & !is.na(Hh$dt), ]
M1 <- merge(R0, Hh, by = "sid"); M1$agap <- abs(as.numeric(M1$draw - M1$dt))
S1 <- do.call(rbind, lapply(split(M1, M1$sid), function(g) g[which.min(g$agap), ]))
S1 <- S1[S1$agap <= 180, ]

ind_ord <- c("BATT","RECYC","FOUND","REDLD")
ind_eng <- c(BATT="Battery manufacturing", RECYC="Secondary smelting", FOUND="Foundry", REDLD="Lead oxide production")
ind_col <- c(BATT="#4E8457", RECYC="#C86D4E", FOUND="#3F6A7A", REDLD="#C9A53E")
ilabs   <- sapply(ind_ord, function(cd) sprintf("%s (n=%d)", ind_eng[[cd]], sum(S1$industry == cd, na.rm=TRUE)))
S1$ind_lab <- factor(ilabs[S1$industry], levels = unname(ilabs))
ICOL1 <- setNames(unname(ind_col[ind_ord]), unname(ilabs))
lx1 <- log(S1$ext); ly1 <- log(S1$pbb); n1 <- length(lx1)
sxx <- var(lx1); syy <- var(ly1); sxy <- cov(lx1, ly1)
bdm <- (syy - sxx + sqrt((syy-sxx)^2 + 4*sxy^2))/(2*sxy); adm <- mean(ly1) - bdm*mean(lx1)
ccc1 <- 2*sxy/(sxx + syy + (mean(lx1)-mean(ly1))^2)
xg1 <- exp(seq(log(min(S1$ext,S1$pbb)*0.9), log(max(S1$ext,S1$pbb)*1.1), length.out=200))
l_id <- "Identity line (y = x)"; l_dm <- sprintf("Deming fit (slope = %.2f)", bdm)
df1l <- rbind(data.frame(x=xg1,y=xg1,lt=l_id), data.frame(x=xg1,y=exp(adm+bdm*log(xg1)),lt=l_dm))
df1l$lt <- factor(df1l$lt, levels = c(l_id, l_dm))

p1A <- ggplot(S1, aes(x=ext, y=pbb, colour=ind_lab)) +
  geom_point(alpha=0.78, size=1.9) +
  geom_line(data=df1l, aes(x=x, y=y, linetype=lt), inherit.aes=FALSE, colour="#1A1A1A", linewidth=0.75) +
  annotate("text", x=45, y=2.1, label=sprintf("r = %.2f\nLin's CCC = %.3f", cor(lx1,ly1), ccc1),
           hjust=1, vjust=0, size=3.1, colour="#222222", family=FONT_EN) +
  scale_colour_manual(name=NULL, values=ICOL1) +
  scale_linetype_manual(name=NULL, values=setNames(c("solid","dashed"), c(l_id, l_dm))) +
  scale_x_log10(breaks=c(2,5,10,20,50)) + scale_y_log10(breaks=c(2,5,10,20,50)) +
  coord_cartesian(xlim=c(1.5,60), ylim=c(1.5,60)) +
  labs(title=sprintf("A. Paired Measurements (±180 days, n = %d)", n1),
       x="External Statutory Surveillance BPb (µg/dL)", y="2026 Research Study BPb (µg/dL)") +
  theme_ehp(10) + theme(panel.grid.major.x=element_line(colour="#ECECEC", linewidth=0.35),
                        legend.position=c(0.28,0.78), legend.spacing.y=unit(0.04,"cm"), legend.key.height=unit(0.36,"cm"))

S1$gm_p <- sqrt(S1$ext*S1$pbb); S1$rat <- S1$pbb/S1$ext
lr1 <- ly1 - lx1; mu1 <- mean(lr1); sd1 <- sd(lr1)
ba_m <- sprintf("Mean bias: %+.1f%%", (exp(mu1)-1)*100)
ba_l <- sprintf("95%% LoA: %.2f–%.2f×", exp(mu1-1.96*sd1), exp(mu1+1.96*sd1))
df1b <- data.frame(yv=c(exp(mu1), exp(mu1-1.96*sd1), exp(mu1+1.96*sd1)), lt=factor(c(ba_m,ba_l,ba_l), levels=c(ba_m,ba_l)))

p1B <- ggplot(S1, aes(x=gm_p, y=rat, colour=ind_lab)) +
  geom_hline(yintercept=1, colour="#222222", linewidth=0.6) +
  geom_hline(data=df1b, aes(yintercept=yv, linetype=lt), colour="#A64B2A", linewidth=0.75) +
  geom_point(alpha=0.78, size=1.9, show.legend=FALSE) +
  scale_colour_manual(values=ICOL1, guide="none") +
  scale_linetype_manual(name=NULL, values=setNames(c("solid","dashed"), c(ba_m, ba_l))) +
  scale_x_log10(breaks=c(2,5,10,20,50)) + scale_y_log10(breaks=c(0.5,0.7,1,1.5,2,3,5)) +
  labs(title="B. Bland–Altman Agreement (Log Scale)", x="Geometric Mean of Paired BPb (µg/dL)", y="Ratio (Research / External)") +
  theme_ehp(10) + theme(panel.grid.major.x=element_line(colour="#ECECEC", linewidth=0.35),
                        legend.position=c(0.73,0.90), legend.key.height=unit(0.40,"cm"))
save_ehp(p1A + p1B, "Figure1_Surveillance_Validation", 10.8, 4.9)

# Figure 2: Mundlak (Leggett+ v10) + ZPP Threshold
covfor <- function(yv, ur) if (yv %in% c("moca","moca_z")) CORE_COG else if (ur) CORE_UR else CORE_GEN
specs2 <- list(
  list("ln_nag","Urinary NAG",TRUE), list("b_zpp","Blood ZPP",FALSE), list("b_plt","Platelet count",FALSE),
  list("egfr_crcys","eGFR (CKD-EPI)",FALSE), list("ln_acr","Urinary ACR",TRUE), list("s_cysc","Serum cystatin C",FALSE),
  list("b_hb","Hemoglobin",FALSE), list("moca_z","Cognitive score (MoCA)",FALSE), list("sbp","Systolic BP",FALSE), list("dbp","Diastolic BP",FALSE)
)
df2A <- do.call(rbind, lapply(specs2, function(sp) {
  r <- mund(A_V10, sp[[1]], "bone_Lp", covfor(sp[[1]], sp[[3]]))
  data.frame(lab=sp[[2]], wi=r$wi$sd, lo=r$wi$sd-1.96*r$wi$se, hi=r$wi$sd+1.96*r$wi$se, bt=r$bt$sd,
             sig=ifelse(r$wi$p < 0.05, "Within-workplace (p < 0.05)", "Within-workplace (NS)"), stringsAsFactors=FALSE)
}))
df2A$lab <- factor(df2A$lab, levels = rev(df2A$lab))

p2A <- ggplot(df2A, aes(y=lab)) +
  geom_vline(xintercept=0, colour="#222222", linewidth=0.55) +
  geom_point(aes(x=bt, shape="Between-workplace (ref)"), colour="#888888", size=2.5) +
  geom_errorbarh(aes(xmin=lo, xmax=hi, colour=sig), height=0.24, linewidth=0.75) +
  geom_point(aes(x=wi, colour=sig), size=2.7) +
  scale_colour_manual(name=NULL, values=c("Within-workplace (p < 0.05)"="#C85A32", "Within-workplace (NS)"="#2B5B84")) +
  scale_shape_manual(name=NULL, values=c("Between-workplace (ref)"=15)) +
  labs(title="A. Mundlak Decomposition (Leggett+ Bone Pb)", x="Outcome Change per IQR Bone Pb (SD units)", y=NULL) +
  theme_ehp(10) + theme(panel.grid.major.y=element_blank(), panel.grid.major.x=element_line(colour="#ECECEC",linewidth=0.35),
                        legend.position=c(0.76,0.62), legend.spacing.y=unit(0.05,"cm"), legend.key.height=unit(0.36,"cm"))

EP_ZPP <- list(id="zpp", name="ln ZPP", var="ln_zpp", kind="cont", adv="up", bmr=list("sd",0.5), bmr2=list("sd",1.0), cov=BMD_CVG)
EX_PBB <- list(id="pbb", name="Current BPb", var="pbb", restrict="all")
zr1 <- bmd_one(A_V10, EP_ZPP, EX_PBB, "bmr",  nboot=N_BOOT, seed=SEED_BMD)
zr2 <- bmd_one(A_V10, EP_ZPP, EX_PBB, "bmr2", nboot=N_BOOT, seed=SEED_BMD)
S2 <- A_V10[!is.na(A_V10$pbb) & A_V10$pbb > 0 & !is.na(A_V10$b_zpp) & A_V10$b_zpp > 0, ]
B2 <- list(c(0,5),c(5,10),c(10,15),c(15,20),c(20,25),c(25,1e9)); L2 <- c("<5","5–10","10–15","15–20","20–25","≥25")
df2B <- do.call(rbind, lapply(seq_along(B2), function(i) {
  v <- S2$b_zpp[S2$pbb >= B2[[i]][1] & S2$pbb < B2[[i]][2]]; l <- log(v); se <- sd(l)/sqrt(length(v))
  data.frame(idx=i, lab=sprintf("%s\n(n=%d)", L2[i], length(v)), gm=exp(mean(l)), lo=exp(mean(l)-1.96*se), hi=exp(mean(l)+1.96*se))
}))
b2x <- function(v) pmin(pmax(v/5 + 0.5, 0.5), 6.4)
p2B <- ggplot(df2B, aes(x=idx, y=gm)) +
  annotate("rect", xmin=0.6, xmax=3.4, ymin=12, ymax=17.2, fill="#F0F3F7", alpha=0.85) +
  annotate("text", x=2.0, y=16.5, label="Plateau region", size=3.0, colour="#555555", family=FONT_EN) +
  geom_vline(xintercept=b2x(zr1$bmdl), linetype="dashed", colour="#C85A32", linewidth=0.7) +
  geom_vline(xintercept=b2x(zr2$bmdl), linetype="dashed", colour="#8B1E1E", linewidth=0.7) +
  annotate("text", x=b2x(zr1$bmdl), y=27.6, label=sprintf("BMDL %.2f\n(0.5 SD)", zr1$bmdl), size=2.9, colour="#C85A32", fontface="bold", family=FONT_EN) +
  annotate("text", x=b2x(zr2$bmdl), y=27.6, label=sprintf("BMDL %.2f\n(1 SD)", zr2$bmdl), size=2.9, colour="#8B1E1E", fontface="bold", family=FONT_EN) +
  geom_line(colour="#2B5B84", linewidth=0.85) + geom_errorbar(aes(ymin=lo, ymax=hi), width=0.16, colour="#2B5B84", linewidth=0.7) +
  geom_point(size=2.7, colour="#2B5B84") + scale_x_continuous(breaks=1:6, labels=df2B$lab) + coord_cartesian(ylim=c(10,31)) +
  labs(title="B. Supportive Biomarker: Blood ZPP Threshold", x="Current Blood Lead Stratum (µg/dL)", y="Blood ZPP GM (µg/dL, 95% CI)") + theme_ehp(10)
save_ehp(p2A + p2B + plot_layout(widths=c(1.15,1.0)), "Figure2_Mundlak_and_ZPP_Threshold", 11.4, 5.0)

# Figure 3: Dual-Model Bone Pb vs Urinary NAG (with 95% CI ribbon & non-overlapping Observed range in subtitle!)
mk_dr <- function(bv, ttl, xl, bmd_res, show_leg = TRUE) {
  ex <- list(id=bv, name=ttl, var=bv, restrict="fit")
  S <- bmd_subset(A_V10, EP_NAG, ex); M <- cbind(1, S$d, S$X); b <- lstsq(M, S$y); xb <- colMeans(S$X)
  adj <- S$y - as.numeric((S$X - matrix(xb, nrow(S$X), ncol(S$X), byrow=TRUE)) %*% b[-(1:2)])
  pts <- data.frame(bone = S$d, nag = exp(adj))
  pts$dec <- cut(pts$bone, quantile(pts$bone, seq(0,1,0.1)), include.lowest=TRUE)
  dec <- do.call(rbind, lapply(split(pts, pts$dec), function(g) data.frame(bone=mean(g$bone), m=mean(g$nag), se=sd(g$nag)/sqrt(nrow(g)))))
  omin <- min(pts$bone); omax <- max(pts$bone); gx <- seq(0, omax*1.03, length.out=200)
  s2 <- sum((S$y - as.numeric(M %*% b))^2)/(nrow(M) - ncol(M)); cb <- s2 * .pinv(t(M) %*% M)
  Mg <- cbind(1, gx, matrix(xb, length(gx), length(xb), byrow=TRUE))
  eh <- as.numeric(Mg %*% b); se_e <- sqrt(pmax(0, rowSums((Mg %*% cb) * Mg)))
  ldf <- data.frame(bone=gx, pred=exp(eh), lo=exp(eh-1.96*se_e), hi=exp(eh+1.96*se_e))
  ymax <- 12.2; dx <- omax * 0.025
  ggplot() +
    annotate("rect", xmin=omin, xmax=omax, ymin=0, ymax=Inf, fill="#F5F7FA", alpha=0.45) +
    geom_vline(xintercept=omin, colour="#888888", linetype="dotted", linewidth=0.55) +
    geom_ribbon(data=ldf, aes(x=bone, ymin=lo, ymax=hi), fill="#C86D3B", alpha=0.16) +
    geom_point(data=pts, aes(x=bone, y=nag), colour="#BFBFBF", alpha=0.52, size=1.5) +
    geom_line(data=ldf, aes(x=bone, y=pred, colour="Linear fit (95% CI)"), linewidth=1.05) +
    geom_errorbar(data=dec, aes(x=bone, ymin=m-se, ymax=m+se), width=omax*0.018, colour="#2B5B84", linewidth=0.65) +
    geom_point(data=dec, aes(x=bone, y=m, fill="Decile mean ± SE"), shape=21, size=2.8, colour="#2B5B84", stroke=0.75) +
    geom_vline(xintercept=bmd_res$bmdl, colour="#A62A2A", linewidth=0.85) +
    geom_vline(xintercept=bmd_res$bmd,  colour="#A62A2A", linewidth=0.85, linetype="dashed") +
    annotate("text", x=bmd_res$bmdl - dx, y=ymax*0.80, label=sprintf("BMDL = %.2f", bmd_res$bmdl), angle=90, hjust=0.5, colour="#A62A2A", fontface="bold", size=3.3, family=FONT_EN) +
    annotate("text", x=bmd_res$bmd  - dx, y=ymax*0.80, label=sprintf("BMD = %.2f",  bmd_res$bmd),  angle=90, hjust=0.5, colour="#A62A2A", size=3.2, family=FONT_EN) +
    scale_colour_manual(name=NULL, values=c("Linear fit (95% CI)"="#C86D3B")) +
    scale_fill_manual(name=NULL, values=c("Decile mean ± SE"="#2B5B84")) +
    coord_cartesian(ylim=c(0, ymax)) +
    labs(title=ttl, subtitle=sprintf("n = %d | Observed range: %.2f–%.1f µg/g", bmd_res$n, omin, omax),
         x=xl, y="Covariate-Adjusted Urinary NAG (IU/g Cr)") +
    theme_ehp(10) + theme(plot.subtitle=element_text(size=8.8, colour="#555555"),
                          legend.position=if (show_leg) c(0.80,0.87) else "none",
                          legend.spacing.y=unit(0.05,"cm"), legend.key.height=unit(0.36,"cm"))
}
p3A <- mk_dr("bone_Lp", "A. Leggett+ (OEHHA 2013/2015)", "Reconstructed Bone Lead — Leggett+ (µg/g)", BMD_L, TRUE)
p3B <- mk_dr("bone_Of", "B. O'Flaherty (2000) / Sweeney (2021)", "Reconstructed Bone Lead — O'Flaherty 2000 (µg/g)", BMD_O, FALSE) + labs(y=NULL)
save_ehp(p3A + p3B, "Figure3_BonePb_UrinaryNAG_DoseResponse", 10.8, 4.8)

# Figure 4: Uncertainty Contraction (Track 1 MC 400 draws)
mk_mc_plt <- function(df_mc, ttl, vd_row) {
  br <- df_mc$pod_bone / median(df_mc$pod_bone, na.rm=TRUE)
  lr <- df_mc$bll_35   / median(df_mc$bll_35,   na.rm=TRUE)
  lv <- c("Bone Pb POD\n(µg/g)", "Derived 35-y\nCandidate BPb (µg/dL)")
  dv <- rbind(data.frame(kind=lv[1], val=br), data.frame(kind=lv[2], val=lr))
  dv$kind <- factor(dv$kind, levels = lv)
  qb <- quantile(br, c(0.05,0.95), na.rm=TRUE); ql <- quantile(lr, c(0.05,0.95), na.rm=TRUE)
  sd_df <- data.frame(kind=factor(lv, levels=lv), lo=c(qb[1],ql[1]), hi=c(qb[2],ql[2]),
                      lbl=c(sprintf("%.2f×", qb[2]/qb[1]), sprintf("%.2f×", ql[2]/ql[1])))
  sub_t <- sprintf("Specified-distribution BPb variance:\nEpi sampling %.1f%% | PBPK %.2f%%",
                   vd_row$역학표본_pct, vd_row$PBPK모수_pct)
  ggplot(dv, aes(x=kind, y=val, fill=kind)) +
    geom_hline(yintercept=1, linetype="dotted", colour="#888888") +
    geom_violin(trim=TRUE, alpha=0.82, colour=NA, width=0.72) +
    geom_errorbar(data=sd_df, aes(x=kind, ymin=lo, ymax=hi), inherit.aes=FALSE, width=0.26, linewidth=0.8, colour="#222222") +
    geom_text(data=sd_df, aes(x=kind, y=hi*1.20, label=lbl, colour=kind), inherit.aes=FALSE, fontface="bold", size=3.8, family=FONT_EN, show.legend=FALSE) +
    annotate("label", x=2.0, y=0.20, label=sub_t, size=2.7, colour="#222222", fill="#F8F9FA", linewidth=0.25, family=FONT_EN) +
    scale_fill_manual(values=setNames(c("#E29B74","#7FA48B"), lv), guide="none") +
    scale_colour_manual(values=setNames(c("#A64B2A","#2C5E3B"), lv), guide="none") +
    scale_y_log10(breaks=c(0.1,0.3,0.5,1,2,3,5,10), limits=c(0.11, 12.0)) +
    labs(title=ttl, x=NULL, y="Ratio to Median (Log Scale)") + theme_ehp(10.5)
}
p4A <- mk_mc_plt(res_T1L, "A. Leggett+ Model (n = 400)",        tab_VD[tab_VD$모형=="Leggett+", ])
p4B <- mk_mc_plt(res_T1O, "B. O'Flaherty 2000 Model (n = 400)", tab_VD[tab_VD$모형=="O'Flaherty 2000", ]) + labs(y=NULL)
save_ehp(p4A + p4B, "Figure4_Uncertainty_Contraction", 9.6, 4.9)

cat(sprintf("\n[완료] EHP_02 종료 (총 %.1f초)!\n", as.numeric(difftime(Sys.time(), t_all0, units = "secs"))))
