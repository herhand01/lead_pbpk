# ==============================================================================
# EHP_03_v11_리뷰어최종보완.R
#   EHP v10 심사의견 반영 — 초경량 기술 검증 3종 + 개정 영문 그림 3종 일괄 산출
#
#   [사전 조건] EHP_01 및 EHP_02 실행 완료 (기존 v10 캐시·MC 결과 재사용)
#     - intermediate/pbpk_refit_2013_2025_3models.csv
#     - data/analysis_dataset_ehp_v10.csv
#     - outputs/02_mc400_and_menopause.xlsx
#
#   [수행 항목]
#     1) 심사의견 #3: 입사 전 기록 보유자(59명) 2구간 분리 모형(I_prior + I_curr)
#                     및 입사 후 기록 전용 모형 vs. 현행 단일-I 모형 비교
#     2) 심사의견 #6: Leggett+ 혈장 대각항 질량보존 교정(-STOM = -1.0/일) 전·후
#                     BMDL 및 35년 후보 BPb 영향량 정량화
#     3) 심사의견 #4: 만 20세가 1985년 이전인 28명의 1985년 이전 배경 가정
#                     (18.17 µg/dL 유지 vs. 1.5 µg/dL vs. 0 µg/일) 민감도 비교
#     4) 심사의견 #2·#8·#11: 영문 고해상도(300 dpi) 그림 3종 생성
#        - Figure2_Mundlak_DualModel (.png/.pdf): ZPP 제거, Leggett+ & O'Flaherty 병렬 Mundlak
#        - FigureS3_Blood_ZPP_Threshold (.png/.pdf): Blood ZPP 역치 곡선 SI 이동
#        - Figure4_Uncertainty_Propagation (.png/.pdf): 표현 완화 개정판
#
#   [출력 파일]
#     - outputs/03_prehire_stom_pre1985_audit.xlsx (4개 시트)
#     - outputs/figures_step03/ (Figure 2, Figure S3, Figure 4 — 300 dpi PNG + PDF)
#
#   예상 소요 시간: 약 1.5–2.5분 (Windows 멀티코어 병렬 처리)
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
MC_V10_XLSX  <- "outputs/02_mc400_and_menopause.xlsx"
OUT_XLSX     <- "outputs/03_prehire_stom_pre1985_audit.xlsx"
OUT_FIG_DIR  <- "outputs/figures_step03"

NBOOT <- 1000L
SEED  <- 20261017L
DPI   <- 300

pkgs <- c("deSolve", "openxlsx", "parallel", "ggplot2", "patchwork", "scales",
          "sandwich", "lmtest", "clubSandwich")
miss_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs)) stop("Missing required R packages: ", paste(miss_pkgs, collapse = ", "), ". Please install them manually before running this script.")
has_ragg <- requireNamespace("ragg", quietly = TRUE)
has_club <- requireNamespace("clubSandwich", quietly = TRUE)

suppressPackageStartupMessages({
  library(deSolve); library(openxlsx); library(parallel)
  library(ggplot2); library(patchwork); library(scales)
  library(sandwich); library(lmtest)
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
dir.create(OUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

if (!file.exists(CACHE_V10) || !file.exists(DS_V10_PATH)) {
  stop("scripts/01_main_pbpk_and_sensitivity.R 산출물이 먼저 필요합니다.")
}

cat(sprintf("=== EHP_03 v11 리뷰어 최종 보완 검증 시작 (코어 %d개) ===\n", N_CORES))

# ── 0. 공통 함수 및 v10 기준 자료 로드 ───────────────────────────────────────
kr_bg_blood_yr <- function(cal_yr, pre1985_mode = c("hold1985", "const15", "zero")) {
  pre1985_mode <- match.arg(pre1985_mode)
  if (pre1985_mode == "zero" && cal_yr < 1985.0) return(0.0)
  if (pre1985_mode == "const15" && cal_yr < 1985.0) return(1.5)
  yrs_a <- c(1985, 1986, 1987, 1992, 1993, 2004, 2005, 2008, 2009, 2010, 2011, 2012, 2013, 2016, 2017, 2018, 2035)
  val_a <- c(18.17, 18.17, 19.69, 19.69, 2.71, 2.71, 2.61, 2.32, 2.29, 2.18, 2.13, 2.00, 1.93, 1.69, 1.54, 1.51, 1.51)
  exp(approx(yrs_a, log(val_a), xout = pmin(pmax(cal_yr, 1985), 2035))$y)
}

pre2013_occ_ratio <- function(cal_yr) {
  yrs_r <- c(1950, 2000, 2005, 2011, 2013, 2035)
  val_r <- c(2.59, 2.59, 1.65, 1.26, 1.00, 1.00)
  exp(approx(yrs_r, log(val_r), xout = pmin(pmax(cal_yr, 1950), 2035))$y)
}

bg_bll_grid <- c(0.8, 1.5, 2.5, 4.0, 7.0, 12.0, 18.0, 22.0)
make_bg_curve <- function(kind, mode_L = "leggett_plus") {
  ins <- vapply(bg_bll_grid, function(b_tgt) {
    if (kind == "L") leg_bg_intake(b_tgt, sex = 1, weight = 70.0, yrs = 20.0, mode = mode_L)
    else             of_bg_intake(b_tgt,  sex = 1, weight = 70.0, yrs = 20.0)
  }, numeric(1))
  list(bll = bg_bll_grid, intake = ins, bg15 = ins[bg_bll_grid == 1.5])
}
BGC_Lp <- make_bg_curve("L", "leggett_plus")
BGC_Of <- make_bg_curve("O")
BG[["L"]] <- BGC_Lp$bg15; BG[["O"]] <- BGC_Of$bg15

bll_to_bg_intake <- function(bll_val, bgc) {
  if (bll_val <= 0.0) return(0.0)
  x <- pmin(pmax(bll_val, min(bgc$bll)), max(bgc$bll))
  approx(bgc$bll, bgc$intake, xout = x)$y
}

rev35_v11 <- function(kind, bmdl_val) {
  if (is.na(bmdl_val) || !is.finite(bmdl_val) || bmdl_val <= 0) return(list(I = NA_real_, bpb = NA_real_))
  options(leggett_mode = "leggett_plus")
  BG[["L"]] <<- BGC_Lp$bg15; BG[["O"]] <<- BGC_Of$bg15
  iv <- rev_intake_for(kind, bmdl_val, "bone", yrs_exposed = 35.0, hire_age = 25.0, sex = 1, wt = 70.0)$I
  bv <- rev_blood_at(kind, iv, yrs_exposed = 35.0, hire_age = 25.0, sex = 1, wt = 70.0)
  list(I = as.numeric(iv), bpb = as.numeric(bv))
}

D1325   <- fit_load(HISTORY_PATH, BASE_PATH, fit_min = 2013L, fit_max = 2025L)
FIT_ALL <- read.csv(CACHE_V10, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
FIT_OK  <- FIT_ALL[FIT_ALL$identifiable, , drop = FALSE]
A_ALL   <- core_load(DS_V10_PATH, analysis_only = FALSE)
A_V10   <- A_ALL[A_ALL$pbpk_basis == "fit", , drop = FALSE]
A_V10$ln_zpp <- ifelse(!is.na(A_V10$b_zpp) & A_V10$b_zpp > 0, log(A_V10$b_zpp), NA_real_)

EP_NAG <- list(id = "nag", name = "ln NAG", var = "ln_nag", kind = "cont", adv = "up",
               bmr = list("sd", 0.5), bmr2 = list("sd", 1.0), cov = BMD_CVU,
               bmr_txt = "0.5 SD", bmr2_txt = "1 SD")
EX_Lp <- list(id = "bone_Lp", name = "Leggett+",        var = "bone_Lp", restrict = "fit")
EX_Of <- list(id = "bone_Of", name = "O'Flaherty 2000", var = "bone_Of", restrict = "fit")

r0_Lp   <- bmd_one(A_V10, EP_NAG, EX_Lp, "bmr2", nboot = NBOOT, seed = SEED)
r0_Of   <- bmd_one(A_V10, EP_NAG, EX_Of, "bmr2", nboot = NBOOT, seed = SEED)
rev0_Lp <- rev35_v11("L", r0_Lp$bmdl)
rev0_Of <- rev35_v11("O", r0_Of$bmdl)

# 공통 평가 헬퍼 (Mundlak + CR2 + BMD + 35y BPb + 2026 연구채혈 검증)
eval_model_block <- function(df_in, lbl, blsv_L_vec = NULL, blsv_O_vec = NULL) {
  rL <- bmd_one(df_in, EP_NAG, EX_Lp, "bmr2", nboot = NBOOT, seed = SEED)
  rO <- bmd_one(df_in, EP_NAG, EX_Of, "bmr2", nboot = NBOOT, seed = SEED)
  mL <- mund(df_in, "ln_nag", "bone_Lp", CORE_UR)
  mO <- mund(df_in, "ln_nag", "bone_Of", CORE_UR)
  vL <- rev35_v11("L", rL$bmdl)
  vO <- rev35_v11("O", rO$bmdl)

  get_cr2_p <- function(xv) {
    if (!has_club) return(NA_real_)
    cnt <- table(df_in$site)
    k <- !is.na(df_in$ln_nag) & !is.na(df_in[[xv]]) & !is.na(df_in$site)
    for (cc in CORE_UR) k <- k & !is.na(df_in[[cc]])
    k <- k & (as.integer(cnt[df_in$site]) >= 4L)
    sub <- df_in[k, , drop = FALSE]; sub$site_f <- factor(sub$site)
    ff  <- lm(as.formula(paste("ln_nag ~", xv, "+", paste(CORE_UR, collapse = " + "), "+ site_f")), data = sub)
    ct  <- clubSandwich::coef_test(ff, vcov = "CR2", cluster = sub$site_f, test = "Satterthwaite")
    ct[rownames(ct) == xv, "p_Satt"]
  }
  val26_str <- function(pred_v) {
    if (is.null(pred_v)) return("")
    obs_v <- df_in$pbb
    ok <- is.finite(obs_v) & obs_v > 0 & is.finite(pred_v) & pred_v > 0
    if (sum(ok) < 10) return("")
    rat <- pred_v[ok] / obs_v[ok]
    sprintf("n=%d, r=%.3f, 1.5x=%.1f%%, 2.0x=%.1f%%", sum(ok),
            cor(log(obs_v[ok]), log(pred_v[ok])),
            100 * mean(rat >= 1/1.5 & rat <= 1.5),
            100 * mean(rat >= 0.5   & rat <= 2.0))
  }

  data.frame(
    시나리오 = lbl,
    모형 = c("Leggett+", "O'Flaherty 2000"),
    n_fit = nrow(df_in),
    뼈중납_GM = round(c(exp(mean(log(df_in$bone_Lp))), exp(mean(log(df_in$bone_Of)))), 3),
    n_Mund = c(mL$n, mO$n),
    Mundlak_beta = round(c(mL$wi$sd, mO$wi$sd), 4),
    Mundlak_p = signif(c(mL$wi$p, mO$wi$p), 3),
    CR2_p = signif(c(get_cr2_p("bone_Lp"), get_cr2_p("bone_Of")), 3),
    n_BMD = c(rL$n, rO$n),
    BMD  = round(c(rL$bmd,  rO$bmd),  3),
    BMDL = round(c(rL$bmdl, rO$bmdl), 3),
    흡수량_35y = round(c(vL$I,   vO$I),   2),
    혈중납_35y = round(c(vL$bpb, vO$bpb), 2),
    기준대비변화 = c(sprintf("%+.1f%%", 100 * (vL$bpb / rev0_Lp$bpb - 1)),
                     sprintf("%+.1f%%", 100 * (vO$bpb / rev0_Of$bpb - 1))),
    검증2026_연구채혈 = c(val26_str(blsv_L_vec), val26_str(blsv_O_vec)),
    stringsAsFactors = FALSE
  )
}

# ==============================================================================
# [Part 1] 심사의견 #3: 입사 전 기록 보유자(59명) 2구간 분리 모형 & 입사 후 전용
# ==============================================================================
cat("\n=== [1] 심사의견 #3: 입사 전·후 2구간 분리 모형(I_prior + I_curr) & 입사 후 전용 ===\n")

# 입사 전 기록 보유 59명 식별
pre_flags <- sapply(A_V10$sid, function(s) {
  p <- D1325$P[[s]]; ob <- D1325$obs[[s]]
  if (is.null(p) || is.null(ob) || nrow(ob) < 1L) return(c(n_pre = 0L, n_post = 0L))
  c(n_pre = sum(ob$d < p$hire), n_post = sum(ob$d >= p$hire))
})
n_pre_v  <- pre_flags["n_pre", ]
n_post_v <- pre_flags["n_post", ]

sids_pre_all  <- A_V10$sid[n_pre_v > 0L]
sids_pre_both <- A_V10$sid[n_pre_v > 0L & n_post_v > 0L]
sids_pre_only <- A_V10$sid[n_pre_v > 0L & n_post_v == 0L]
cat(sprintf("  입사 전 기록 보유: 총 %d명 (전·후 모두 보유 %d명 | 입사 전만 보유 %d명)\n",
            length(sids_pre_all), length(sids_pre_both), length(sids_pre_only)))

# 2구간(I_prior, I_curr) 및 입사 후 전용 적합 함수
fit_twoseg_one <- function(kind, p, ob, hh, bgc, I_init) {
  # 시간축: birth + 20yr, expo_prior = ob$d[1], hire_curr = p$hire
  z <- fit_axis(p, ob, NULL, hh)
  t_prior <- z$t_hire                                # min(p$hire, ob$d[1]) - start
  t_curr  <- max(as.numeric(p$hire - z$start), t_prior + 1.0)
  start_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1) / 365.25
  t_sv <- if (!is.na(z$t_sv)) z$t_sv else max(z$t_obs)
  te_fit <- sort(unique(z$t_obs))
  te_all <- sort(unique(c(z$t_obs, t_sv)))

  if (kind == "L") {
    m <- leggett_new(p$sex, p$wt, z$a0, mode = "leggett_plus")
  } else {
    hf <- of_make_hct_fn_fast(z$hct_t, z$hct_v, if (p$sex == 1) 0.46 else 0.410)
    m  <- oflaherty_new(p$sex, p$wt, z$a0, hct_fn = hf)
  }

  run_2seg <- function(I_pr, I_cu, te_use) {
    f_in <- function(t) {
      cy <- start_yr + t / Y
      if (t < t_prior) {
        return(bll_to_bg_intake(kr_bg_blood_yr(cy, "hold1985"), bgc))
      } else if (t < t_curr) {
        return(if (cy < 2013.0) I_pr * pre2013_occ_ratio(cy) else I_pr)
      } else {
        return(if (cy < 2013.0) I_cu * pre2013_occ_ratio(cy) else I_cu)
      }
    }
    if (kind == "L") {
      s <- leg_run_fast(m, f_in, max(te_use) + 1.0, t_eval = te_use)
      bl <- (s[, "RBC"] + s[, "PL"] + s[, "PB"]) / (m$blood_L * 10.0)
    } else {
      s <- of_run_fast(m, f_in, max(te_use) + 1.0, t_eval = te_use)
      bl <- s[, "BLOOD"] / (m$VBL * 10.0)
    }
    list(s = s, bl = as.numeric(bl), t = s[, "time"])
  }

  # 2D 최적화 (log I_prior, log I_curr) — 범위 [0.3, 2000]
  lo_l <- log(0.3); hi_l <- log(2000.0)
  obj2 <- function(par) {
    if (any(!is.finite(par)) || any(par < lo_l) || any(par > hi_l)) return(1e9)
    r <- run_2seg(exp(par[1]), exp(par[2]), te_fit)
    j <- match(z$t_obs, r$t)
    sum((log(pmax(r$bl[j], 1e-6)) - log(z$y))^2)
  }
  init_l <- rep(min(max(log(max(I_init, 1.0)), lo_l + 0.1), hi_l - 0.1), 2L)
  opt <- optim(init_l, obj2, method = "Nelder-Mead", control = list(maxit = 120, reltol = 1e-4))
  I_pr_hat <- exp(min(max(opt$par[1], lo_l), hi_l))
  I_cu_hat <- exp(min(max(opt$par[2], lo_l), hi_l))

  rf <- run_2seg(I_pr_hat, I_cu_hat, te_all)
  k_sv <- match(t_sv, rf$t)
  if (kind == "L") {
    g <- leg_bone_mass_g(m)
    tot <- (sum(rf$s[k_sv, c("CS","CE","CV")]) + sum(rf$s[k_sv, c("TS","TE","TV")])) / sum(g)
  } else {
    g <- of_bone_mass_g(m)
    tot <- (sum(rf$s[k_sv, OF_CORT_COLS]) + rf$s[k_sv, "TRAB"]) / sum(g)
  }
  c(I_prior = unname(I_pr_hat), I_curr = unname(I_cu_hat), bone = unname(as.numeric(tot)), bl_sv = unname(as.numeric(rf$bl[k_sv])))
}

# 입사 후 기록 전용 적합 함수 (t_hire = p$hire 고정, d >= p$hire 관측만 사용)
fit_posthire_only <- function(kind, p, ob, hh, bgc) {
  ob_post <- ob[ob$d >= p$hire, , drop = FALSE]
  if (nrow(ob_post) < 1L) return(c(ok = 0, I = NA_real_, bone = NA_real_, bl_sv = NA_real_))
  z <- fit_axis(p, ob_post, NULL, hh)
  if (max(z$t_obs) <= z$t_hire + 1e-6) return(c(ok = 0, I = NA_real_, bone = NA_real_, bl_sv = NA_real_))
  start_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1) / 365.25
  t_sv <- if (!is.na(z$t_sv)) z$t_sv else max(z$t_obs)
  te_fit <- sort(unique(z$t_obs)); te_all <- sort(unique(c(z$t_obs, t_sv)))
  if (kind == "L") {
    m <- leggett_new(p$sex, p$wt, z$a0, mode = "leggett_plus")
  } else {
    hf <- of_make_hct_fn_fast(z$hct_t, z$hct_v, if (p$sex == 1) 0.46 else 0.410)
    m  <- oflaherty_new(p$sex, p$wt, z$a0, hct_fn = hf)
  }
  run_s <- function(Iv, te_use) {
    f_in <- function(t) {
      cy <- start_yr + t / Y
      if (t < z$t_hire) bll_to_bg_intake(kr_bg_blood_yr(cy, "hold1985"), bgc)
      else if (cy < 2013.0) Iv * pre2013_occ_ratio(cy) else Iv
    }
    if (kind == "L") {
      s <- leg_run_fast(m, f_in, max(te_use) + 1.0, t_eval = te_use)
      bl <- (s[, "RBC"] + s[, "PL"] + s[, "PB"]) / (m$blood_L * 10.0)
    } else {
      s <- of_run_fast(m, f_in, max(te_use) + 1.0, t_eval = te_use)
      bl <- s[, "BLOOD"] / (m$VBL * 10.0)
    }
    list(s = s, bl = as.numeric(bl), t = s[, "time"])
  }
  sse <- function(Iv) { r <- run_s(Iv, te_fit); sum((log(pmax(r$bl[match(z$t_obs, r$t)], 1e-6)) - log(z$y))^2) }
  gr <- (sqrt(5) - 1) / 2; a <- log(0.3); b <- log(2000.0)
  cc <- b - gr*(b-a); dd <- a + gr*(b-a); fc <- sse(exp(cc)); fd <- sse(exp(dd))
  for (it in 1:35) {
    if (b - a < 2e-3) break
    if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b - gr*(b-a); fc <- sse(exp(cc)) }
    else         { a <- cc; cc <- dd; fc <- fd; dd <- a + gr*(b-a); fd <- sse(exp(dd)) }
  }
  Ih <- exp(0.5*(a+b)); rf <- run_s(Ih, te_all); k_sv <- match(t_sv, rf$t)
  if (kind == "L") {
    g <- leg_bone_mass_g(m)
    tot <- (sum(rf$s[k_sv, c("CS","CE","CV")]) + sum(rf$s[k_sv, c("TS","TE","TV")])) / sum(g)
  } else {
    g <- of_bone_mass_g(m)
    tot <- (sum(rf$s[k_sv, OF_CORT_COLS]) + rf$s[k_sv, "TRAB"]) / sum(g)
  }
  c(ok = 1, I = unname(Ih), bone = unname(as.numeric(tot)), bl_sv = unname(as.numeric(rf$bl[k_sv])))
}

# 병렬 실행 (50명 2구간 + 입사후 전용)
cl1 <- makeCluster(N_CORES)
pre_res <- tryCatch({
  clusterExport(cl1, c("D1325","FIT_OK","BGC_Lp","BGC_Of","kr_bg_blood_yr","pre2013_occ_ratio",
                       "bll_to_bg_intake","fit_twoseg_one","fit_posthire_only","sids_pre_both"),
                envir = environment())
  clusterEvalQ(cl1, {
    suppressPackageStartupMessages(library(deSolve))
    for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","11_pbpk_oflaherty","11b_oflaherty_fast","12_fit"))
      source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
  })
  parLapply(cl1, sids_pre_both, function(s) {
    p <- D1325$P[[s]]; ob <- D1325$obs[[s]]; hh <- D1325$hct[[s]]
    ix <- match(s, FIT_OK$sid)
    tL <- fit_twoseg_one("L", p, ob, hh, BGC_Lp, FIT_OK$I_Lp[ix])
    tO <- fit_twoseg_one("O", p, ob, hh, BGC_Of, FIT_OK$I_Of[ix])
    pL <- fit_posthire_only("L", p, ob, hh, BGC_Lp)
    pO <- fit_posthire_only("O", p, ob, hh, BGC_Of)
    data.frame(
      sid = s,
      I_pr_L = tL["I_prior"], I_cu_L = tL["I_curr"], bone_2s_L = tL["bone"], blsv_2s_L = tL["bl_sv"],
      I_pr_O = tO["I_prior"], I_cu_O = tO["I_curr"], bone_2s_O = tO["bone"], blsv_2s_O = tO["bl_sv"],
      ok_po  = (pL["ok"] > 0.5 && pO["ok"] > 0.5),
      bone_po_L = pL["bone"], blsv_po_L = pL["bl_sv"],
      bone_po_O = pO["bone"], blsv_po_O = pO["bl_sv"],
      stringsAsFactors = FALSE
    )
  })
}, finally = try(stopCluster(cl1), silent = TRUE))
df_pre50 <- do.call(rbind, pre_res)

# 데이터셋 변형 4종 구성 및 일괄 평가
blsv0_L <- FIT_OK$blsv_Lp[match(A_V10$sid, FIT_OK$sid)]
blsv0_O <- FIT_OK$blsv_Of[match(A_V10$sid, FIT_OK$sid)]

# B1: 2구간 모형 전체(n=299; 50명은 I_prior+I_curr 분리, 9명은 입사전 기록만 보유해 단일 I 유지)
A_2SEG_ALL <- A_V10
b2_L <- blsv0_L; b2_O <- blsv0_O
im <- match(df_pre50$sid, A_2SEG_ALL$sid)
A_2SEG_ALL$bone_Lp[im] <- df_pre50$bone_2s_L
A_2SEG_ALL$bone_Of[im] <- df_pre50$bone_2s_O
b2_L[im] <- df_pre50$blsv_2s_L; b2_O[im] <- df_pre50$blsv_2s_O

# B2: 2구간 모형 (입사 후 기록 0건인 9명 제외, n=290)
k_no9 <- !(A_2SEG_ALL$sid %in% sids_pre_only)
A_2SEG_NO9 <- A_2SEG_ALL[k_no9, , drop = FALSE]

# C: 입사 후 기록 전용 모형 (입사일 이후 관측만 사용, t_hire = hire_date 고정)
A_POST_ONLY <- A_V10
bp_L <- blsv0_L; bp_O <- blsv0_O
keep_po <- !(A_POST_ONLY$sid %in% sids_pre_only)
for (i in seq_len(nrow(df_pre50))) {
  ix <- match(df_pre50$sid[i], A_POST_ONLY$sid)
  if (!df_pre50$ok_po[i]) {
    keep_po[ix] <- FALSE
  } else {
    A_POST_ONLY$bone_Lp[ix] <- df_pre50$bone_po_L[i]
    A_POST_ONLY$bone_Of[ix] <- df_pre50$bone_po_O[i]
    bp_L[ix] <- df_pre50$blsv_po_L[i]; bp_O[ix] <- df_pre50$blsv_po_O[i]
  }
}
A_POST_ONLY <- A_POST_ONLY[keep_po, , drop = FALSE]

# D: 입사 전 기록 보유 59명 전원 제외
k_no59 <- !(A_V10$sid %in% sids_pre_all)
A_NO59 <- A_V10[k_no59, , drop = FALSE]

sheet1_prehire <- rbind(
  eval_model_block(A_V10,       "① 주 분석 v10 (단일 I, 299명)",                    blsv0_L,        blsv0_O),
  eval_model_block(A_2SEG_ALL,  "② 2구간 분리 모형(I_prior+I_curr, 전체 299명)",       b2_L,           b2_O),
  eval_model_block(A_2SEG_NO9,  "③ 2구간 분리 모형 (입사후 기록 없는 9명 제외, 290명)",b2_L[k_no9],    b2_O[k_no9]),
  eval_model_block(A_POST_ONLY, "④ 입사 후 기록 전용 모형 (t_hire=입사일 고정)",        bp_L[keep_po],  bp_O[keep_po]),
  eval_model_block(A_NO59,      "⑤ 입사 전 기록 보유 59명 전원 제외 (240명)",          blsv0_L[k_no59],blsv0_O[k_no59])
)
# 50명 I_prior vs I_curr 요약 출력
cat(sprintf("  50명 2구간 진단 — Leggett+ I_prior/I_curr 중앙비=%.2f (GM %.2f vs %.2f) | O'Flaherty 중앙비=%.2f (GM %.2f vs %.2f)\n",
            median(df_pre50$I_pr_L / df_pre50$I_cu_L), exp(mean(log(df_pre50$I_pr_L))), exp(mean(log(df_pre50$I_cu_L))),
            median(df_pre50$I_pr_O / df_pre50$I_cu_O), exp(mean(log(df_pre50$I_pr_O))), exp(mean(log(df_pre50$I_cu_O)))))
print(sheet1_prehire[, c("시나리오","모형","n_fit","Mundlak_p","CR2_p","BMDL","혈중납_35y","기준대비변화","검증2026_연구채혈")])

# ==============================================================================
# [Part 2] 심사의견 #6: Leggett+ (-STOM = -1.0/일) 질량보존 교정 전·후 영향량
# ==============================================================================
cat("\n=== [2] 심사의견 #6: Leggett+ (-STOM = -1.0/일) 질량보존 교정 전·후 영향 정량화 ===\n")

# 원본 OEHHA 2015 MATLAB 혈장 대각항(-STOM = -1.0/day 누수 포함) 고속 적분기
leg_make_deriv_stom_leak <- function(m, intake) {
  p <- m$p
  k_evf <- p$k_evf; k_rbc <- p$k_rbc; k_pb <- p$k_pb; k_urb <- p$k_urb; k_si <- p$k_si
  k_ts <- p$k_ts; k_cs <- p$k_cs; k_liv1 <- p$k_liv1; k_kidu <- p$k_kidu; k_kido <- p$k_kido
  k_st0 <- p$k_st0; k_st1 <- p$k_st1; k_st2 <- p$k_st2; k_brain <- p$k_brain; k_sweat <- p$k_sweat
  rbc_dep <- p$rbc_dep; rbc_thresh <- p$rbc_thresh; rbc_sat <- if (!is.null(m$rbc_sat_eff)) m$rbc_sat_eff else p$rbc_sat; rbc_pow <- p$rbc_pow
  inv_span <- 1.0 / (rbc_sat - rbc_thresh); inv_1mdep <- 1.0 / (1.0 - rbc_dep)
  ucl <- p$ucl; use_cu <- isTRUE(p$use_oehha_cu); cu_coef <- (1.0 - ucl) / (1.828 * 15.0)
  rbc_dL <- m$rbc_dL
  evf_pl <- p$evf_pl; rbc_pl <- p$rbc_pl; pb_pl <- p$pb_pl
  cs_pl <- p$cs_pl; cs_ce <- p$cs_ce; ce_cs <- p$ce_cs; ce_cv <- p$ce_cv; cv_pl <- p$cv_pl
  ts_pl <- p$ts_pl; ts_te <- p$ts_te; te_ts <- p$te_ts; te_tv <- p$te_tv; tv_pl <- p$tv_pl
  liv1_pl <- p$liv1_pl; liv1_si <- p$liv1_si; liv1_liv2 <- p$liv1_liv2; liv2_pl <- p$liv2_pl
  kidu_ur <- p$kidu_ur; kido_pl <- p$kido_pl
  st0_pl <- p$st0_pl; st1_pl <- p$st1_pl; st1_hair <- p$st1_hair; st2_pl <- p$st2_pl
  brain_pl <- p$brain_pl; si_pl <- p$si_pl; si_uli <- p$si_uli; uli_lli <- p$uli_lli; lli_fec <- p$lli_fec
  cs_out <- cs_pl + cs_ce; ce_out <- ce_cs + ce_cv; ts_out <- ts_pl + ts_te; te_out <- te_ts + te_tv
  liv1_out <- liv1_pl + liv1_si + liv1_liv2; st1_out <- st1_pl + st1_hair; si_out <- si_pl + si_uli

  function(t, y, parms) {
    rbc_conc <- y[3L] / rbc_dL
    if (rbc_conc > rbc_thresh) {
      frac <- max(0.0, 1.0 - (rbc_conc - rbc_thresh) * inv_span)
      sf <- rbc_dep * (frac ^ rbc_pow)
    } else sf <- rbc_dep
    fs <- (1.0 - sf) * inv_1mdep; sfm <- sf / rbc_dep
    cu <- if (use_cu) 1.0 + cu_coef * fs else 1.0
    cf <- cu * fs; uf <- ucl * fs
    a_evf <- cf*k_evf; a_rbc <- cu*sfm*k_rbc; a_pb <- cf*k_pb; a_urb <- uf*k_urb
    a_si <- cf*k_si; a_ts <- cf*k_ts; a_cs <- cf*k_cs; a_liv1 <- cf*k_liv1
    a_kidu <- uf*k_kidu; a_kido <- cf*k_kido
    a_st0 <- cf*k_st0; a_st1 <- cf*k_st1; a_st2 <- cf*k_st2; a_brain <- cf*k_brain; a_sweat <- cf*k_sweat
    pl_out <- a_evf + a_rbc + a_pb + a_urb + a_si + a_ts + a_cs +
              a_liv1 + a_kidu + a_kido + a_st0 + a_st1 + a_st2 + a_brain + a_sweat
    PL <- y[1L]
    # 원본 MATLAB 버그 재현: -(pl_out - 1.0)*PL
    list(c(
      intake(t) + evf_pl*y[2L] + rbc_pl*y[3L] + pb_pl*y[4L] +
        cs_pl*y[5L] + cv_pl*y[7L] + ts_pl*y[8L] + tv_pl*y[10L] +
        liv1_pl*y[11L] + liv2_pl*y[12L] + st0_pl*y[13L] + st1_pl*y[14L] +
        st2_pl*y[15L] + brain_pl*y[16L] + kido_pl*y[17L] + si_pl*y[18L] - (pl_out - 1.0)*PL,
      a_evf*PL - evf_pl*y[2L], a_rbc*PL - rbc_pl*y[3L], a_pb*PL - pb_pl*y[4L],
      a_cs*PL + ce_cs*y[6L] - cs_out*y[5L], cs_ce*y[5L] - ce_out*y[6L], ce_cv*y[6L] - cv_pl*y[7L],
      a_ts*PL + te_ts*y[9L] - ts_out*y[8L], ts_te*y[8L] - te_out*y[9L], te_tv*y[9L] - tv_pl*y[10L],
      a_liv1*PL - liv1_out*y[11L], liv1_liv2*y[11L] - liv2_pl*y[12L],
      a_st0*PL - st0_pl*y[13L], a_st1*PL - st1_out*y[14L], a_st2*PL - st2_pl*y[15L],
      a_brain*PL - brain_pl*y[16L], a_kido*PL - kido_pl*y[17L],
      a_si*PL + liv1_si*y[11L] - si_out*y[18L], a_kidu*PL - kidu_ur*y[19L],
      si_uli*y[18L] - uli_lli*y[20L], uli_lli*y[20L] - lli_fec*y[21L],
      a_urb*PL + kidu_ur*y[19L], lli_fec*y[21L], a_sweat*PL, st1_hair*y[14L]
    ))
  }
}

leg_run_stom <- function(m, intake, t_end, t_eval = NULL) {
  f <- leg_make_deriv_stom_leak(m, intake)
  y0 <- setNames(numeric(25L), LEG_NAMES)
  times <- if (is.null(t_eval)) c(0, t_end) else sort(unique(c(0, t_eval)))
  lsoda(y = y0, times = times, func = f, parms = NULL, rtol = 1e-6, atol = 1e-9, hmax = 60)
}

# 40년 질량보존 오차 비교 (50 µg/일)
m_mb <- leggett_new(1, 70.0, 20.0, mode = "leggett_plus")
s_fix <- leg_run_fast(m_mb, function(t) 50.0, 40*Y, t_eval = c(0, 40*Y))
s_org <- leg_run_stom(m_mb, function(t) 50.0, 40*Y, t_eval = c(0, 40*Y))
mb_fix <- abs(sum(s_fix[2, -1]) - 50*40*Y) / (50*40*Y) * 100
mb_org <- (sum(s_org[2, -1]) - 50*40*Y) / (50*40*Y) * 100

# 원본(-STOM 포함) 배경 1.5 흡수량 및 299명 병렬 재적합
bg15_stom <- uniroot(function(Iv) {
  s <- leg_run_stom(m_mb, function(t) Iv, 20*Y, t_eval = c(0, 20*Y))
  (s[2,"RBC"]+s[2,"PL"]+s[2,"PB"])/(m_mb$blood_L*10) - 1.5
}, c(0.1, 30.0), tol = 1e-6)$root
bgc_stom <- list(bll = BGC_Lp$bll, intake = BGC_Lp$intake * (bg15_stom / BGC_Lp$bg15), bg15 = bg15_stom)

cl2 <- makeCluster(N_CORES)
bone_stom_vec <- tryCatch({
  clusterExport(cl2, c("D1325","A_V10","bgc_stom","kr_bg_blood_yr","pre2013_occ_ratio",
                       "bll_to_bg_intake","leg_make_deriv_stom_leak","leg_run_stom"),
                envir = environment())
  clusterEvalQ(cl2, {
    suppressPackageStartupMessages(library(deSolve))
    for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","12_fit"))
      source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
  })
  unlist(parLapply(cl2, A_V10$sid, function(s) {
    p <- D1325$P[[s]]; ob <- D1325$obs[[s]]
    z <- fit_axis(p, ob, NULL, NULL)
    s_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1)/365.25
    t_sv <- if (!is.na(z$t_sv)) z$t_sv else max(z$t_obs)
    te_f <- sort(unique(z$t_obs)); te_a <- sort(unique(c(z$t_obs, t_sv)))
    m <- leggett_new(p$sex, p$wt, z$a0, mode = "leggett_plus")
    run_s <- function(Iv, te_u) {
      f_in <- function(t) {
        cy <- s_yr + t / Y
        if (t < z$t_hire) bll_to_bg_intake(kr_bg_blood_yr(cy, "hold1985"), bgc_stom)
        else if (cy < 2013.0) Iv * pre2013_occ_ratio(cy) else Iv
      }
      st <- leg_run_stom(m, f_in, max(te_u) + 1.0, t_eval = te_u)
      list(s = st, bl = as.numeric((st[,"RBC"]+st[,"PL"]+st[,"PB"])/(m$blood_L*10)), t = st[,"time"])
    }
    sse <- function(Iv) { r <- run_s(Iv, te_f); sum((log(pmax(r$bl[match(z$t_obs,r$t)],1e-6)) - log(z$y))^2) }
    gr <- (sqrt(5)-1)/2; a <- log(0.3); b <- log(2000.0)
    cc <- b - gr*(b-a); dd <- a + gr*(b-a); fc <- sse(exp(cc)); fd <- sse(exp(dd))
    for (it in 1:35) {
      if (b - a < 2e-3) break
      if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b - gr*(b-a); fc <- sse(exp(cc)) }
      else         { a <- cc; cc <- dd; fc <- fd; dd <- a + gr*(b-a); fd <- sse(exp(dd)) }
    }
    rf <- run_s(exp(0.5*(a+b)), te_a); k_sv <- match(t_sv, rf$t)
    g <- leg_bone_mass_g(m)
    as.numeric((sum(rf$s[k_sv, c("CS","CE","CV")]) + sum(rf$s[k_sv, c("TS","TE","TV")])) / sum(g))
  }))
}, finally = try(stopCluster(cl2), silent = TRUE))

A_STOM <- A_V10; A_STOM$bone_Lp <- bone_stom_vec
r_stom <- bmd_one(A_STOM, EP_NAG, EX_Lp, "bmr2", nboot = NBOOT, seed = SEED)
m_stom <- mund(A_STOM, "ln_nag", "bone_Lp", CORE_UR)

# 원본(-STOM 포함)으로 폐루프 35년 역산
ev_stom <- function(Iv) {
  s <- leg_run_stom(m_mb, function(t) if (t < 5*Y) bg15_stom else Iv, 40*Y + 1, t_eval = c(0, 40*Y))
  g <- leg_bone_mass_g(m_mb)
  list(bn = (sum(s[2,c("CS","CE","CV")]) + sum(s[2,c("TS","TE","TV")])) / sum(g),
       bl = (s[2,"RBC"]+s[2,"PL"]+s[2,"PB"]) / (m_mb$blood_L*10))
}
lo <- 0.5; hi <- 1000.0
for (it in 1:45) { mid <- sqrt(lo*hi); if (ev_stom(mid)$bn < r_stom$bmdl) lo <- mid else hi <- mid; if (hi/lo < 1.0005) break }
I_stom35 <- sqrt(lo*hi); bpb_stom35 <- ev_stom(I_stom35)$bl
rel_diff_stom <- 100 * (bone_stom_vec / A_V10$bone_Lp - 1)

sheet2_stom <- data.frame(
  구분 = c("교정 후 (본 연구 v10/v11: -STOM 제거)", "교정 전 (OEHHA 2015 MATLAB 원본: -STOM=-1.0 포함)"),
  질량보존오차_40y_pct = c(sprintf("%.2e%%", mb_fix), sprintf("%+.4f%%", mb_org)),
  배경1.5_흡수량 = round(c(BGC_Lp$bg15, bg15_stom), 4),
  뼈중납_GM = round(c(exp(mean(log(A_V10$bone_Lp))), exp(mean(log(bone_stom_vec)))), 4),
  개인뼈납_차이_중앙_최대_pct = c("기준 (0.00%)", sprintf("중앙 %+.3f%% / 최대 %.3f%%", median(rel_diff_stom), max(abs(rel_diff_stom)))),
  Mundlak_beta_p = c(sprintf("%+.4f (p=%.4g)", mund(A_V10,"ln_nag","bone_Lp",CORE_UR)$wi$sd, mund(A_V10,"ln_nag","bone_Lp",CORE_UR)$wi$p),
                     sprintf("%+.4f (p=%.4g)", m_stom$wi$sd, m_stom$wi$p)),
  BMD = round(c(r0_Lp$bmd, r_stom$bmd), 4),
  BMDL = round(c(r0_Lp$bmdl, r_stom$bmdl), 4),
  폐루프_35y_I = round(c(rev0_Lp$I, I_stom35), 3),
  폐루프_35y_BPb = round(c(rev0_Lp$bpb, bpb_stom35), 3),
  BPb_차이_pct = c("0.00%", sprintf("%+.3f%%", 100 * (bpb_stom35 / rev0_Lp$bpb - 1))),
  stringsAsFactors = FALSE
)
print(sheet2_stom)

# ==============================================================================
# [Part 3] 심사의견 #4: 만 20세가 1985년 이전인 28명의 1985년 이전 배경 민감도
# ==============================================================================
cat("\n=== [3] 심사의견 #4: 만 20세 < 1985년 도달자(28명) 1985년 이전 배경 민감도 ===\n")

sids_pre85 <- A_V10$sid[sapply(A_V10$sid, function(s) {
  p <- D1325$P[[s]]
  as.integer(format(p$birth + as.integer(AGE_START * Y), "%Y")) < 1985L
})]
cat(sprintf("  1985년 이전 만 20세 도달자: %d명 (%.1f%%)\n", length(sids_pre85), 100*length(sids_pre85)/nrow(A_V10)))

run_pre85_mode <- function(mode_tag, lbl) {
  cl3 <- makeCluster(N_CORES)
  mat <- tryCatch({
    clusterExport(cl3, c("D1325","sids_pre85","BGC_Lp","BGC_Of","kr_bg_blood_yr","pre2013_occ_ratio",
                         "bll_to_bg_intake","mode_tag"), envir = environment())
    clusterEvalQ(cl3, {
      suppressPackageStartupMessages(library(deSolve))
      for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","11_pbpk_oflaherty","11b_oflaherty_fast","12_fit"))
        source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
    })
    do.call(rbind, parLapply(cl3, sids_pre85, function(s) {
      p <- D1325$P[[s]]; ob <- D1325$obs[[s]]; hh <- D1325$hct[[s]]
      z <- fit_axis(p, ob, NULL, hh)
      s_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1)/365.25
      t_sv <- if (!is.na(z$t_sv)) z$t_sv else max(z$t_obs)
      te_f <- sort(unique(z$t_obs)); te_a <- sort(unique(c(z$t_obs, t_sv)))
      fit_k <- function(kind, bgc) {
        if (kind == "L") m <- leggett_new(p$sex, p$wt, z$a0, mode = "leggett_plus")
        else             m <- oflaherty_new(p$sex, p$wt, z$a0, hct_fn = of_make_hct_fn_fast(z$hct_t, z$hct_v, if (p$sex==1) 0.46 else 0.410))
        run_s <- function(Iv, te_u) {
          f_in <- function(t) {
            cy <- s_yr + t / Y
            if (t < z$t_hire) bll_to_bg_intake(kr_bg_blood_yr(cy, mode_tag), bgc)
            else if (cy < 2013.0) Iv * pre2013_occ_ratio(cy) else Iv
          }
          if (kind == "L") {
            st <- leg_run_fast(m, f_in, max(te_u)+1, t_eval=te_u)
            list(s=st, bl=as.numeric((st[,"RBC"]+st[,"PL"]+st[,"PB"])/(m$blood_L*10)), t=st[,"time"])
          } else {
            st <- of_run_fast(m, f_in, max(te_u)+1, t_eval=te_u)
            list(s=st, bl=as.numeric(st[,"BLOOD"]/(m$VBL*10)), t=st[,"time"])
          }
        }
        sse <- function(Iv) { r <- run_s(Iv, te_f); sum((log(pmax(r$bl[match(z$t_obs,r$t)],1e-6)) - log(z$y))^2) }
        gr <- (sqrt(5)-1)/2; a <- log(0.3); b <- log(2000.0)
        cc <- b - gr*(b-a); dd <- a + gr*(b-a); fc <- sse(exp(cc)); fd <- sse(exp(dd))
        for (it in 1:35) {
          if (b - a < 2e-3) break
          if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b - gr*(b-a); fc <- sse(exp(cc)) }
          else         { a <- cc; cc <- dd; fc <- fd; dd <- a + gr*(b-a); fd <- sse(exp(dd)) }
        }
        rf <- run_s(exp(0.5*(a+b)), te_a); k_sv <- match(t_sv, rf$t)
        if (kind == "L") { g <- leg_bone_mass_g(m); as.numeric((sum(rf$s[k_sv,c("CS","CE","CV")])+sum(rf$s[k_sv,c("TS","TE","TV")]))/sum(g)) }
        else             { g <- of_bone_mass_g(m);  as.numeric((sum(rf$s[k_sv, OF_CORT_COLS]) + as.numeric(rf$s[k_sv,"TRAB"]))/sum(g)) }
      }
      c(Lp = unname(fit_k("L", BGC_Lp)), Of = unname(fit_k("O", BGC_Of)))
    }))
  }, finally = try(stopCluster(cl3), silent = TRUE))
  df_t <- A_V10
  ix <- match(sids_pre85, df_t$sid)
  df_t$bone_Lp[ix] <- mat[, "Lp"]; df_t$bone_Of[ix] <- mat[, "Of"]
  eval_model_block(df_t, lbl)
}

sheet3_pre85 <- rbind(
  eval_model_block(A_V10, "① 주 분석 v10 (1985년 이전 = 1985–86 수준 18.17 µg/dL 유지, 28명)"),
  run_pre85_mode("const15", "② 민감도 4a (1985년 이전 = 현대 배경 1.5 µg/dL 적용, 28명)"),
  run_pre85_mode("zero",    "③ 민감도 4b (1985년 이전 = 배경 0 µg/일 극단 하한, 28명)")
)
print(sheet3_pre85[, c("시나리오","모형","뼈중납_GM","Mundlak_p","BMDL","혈중납_35y","기준대비변화")])

# 엑셀 저장
wb <- createWorkbook()
sheets_v11 <- list(
  "1_입사전후_2구간모형_비교"    = sheet1_prehire,
  "1b_50명_Iprior_Icurr_진단"    = df_pre50,
  "2_LeggettPlus_STOM교정전후"   = sheet2_stom,
  "3_1985이전배경_28명민감도"    = sheet3_pre85
)
for (sn in names(sheets_v11)) { addWorksheet(wb, sn); writeData(wb, sn, sheets_v11[[sn]]) }
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
cat(sprintf("\n[저장] %s 완료!\n", OUT_XLSX))

# ==============================================================================
# [Part 4] 심사의견 #2·#8·#11 반영: 개정 영문 그림 3종 (300 dpi PNG + PDF)
# ==============================================================================
cat("\n=== [4] 개정 영문 그림 3종 생성 (outputs/figures_step03/) ===\n")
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
      plot.title    = element_text(face = "bold", hjust = 0, size = bs + 0.4, colour = "#111111"),
      plot.subtitle = element_text(size = bs - 1.2, colour = "#555555"),
      axis.title    = element_text(face = "bold", colour = "#1A1A1A"),
      axis.text     = element_text(colour = "#222222"),
      axis.line     = element_line(colour = "#222222", linewidth = 0.55),
      axis.ticks    = element_line(colour = "#222222", linewidth = 0.45),
      panel.grid.major.x = element_line(colour = "#ECECEC", linewidth = 0.35),
      panel.grid.minor   = element_blank(),
      legend.background  = element_rect(fill = alpha("white", 0.92), colour = "#CCCCCC", linewidth = 0.3),
      legend.text        = element_text(size = bs - 1.3),
      plot.margin        = margin(8, 12, 8, 8)
    )
}

# 4A. Figure 2 (v11): Dual-Model Mundlak Decomposition (Leggett+ & O'Flaherty 2000; ZPP removed to SI)
covfor <- function(yv, ur) if (yv %in% c("moca","moca_z")) CORE_COG else if (ur) CORE_UR else CORE_GEN
specs2 <- list(
  list("ln_nag","Urinary NAG (Primary)",TRUE),
  list("b_zpp","Blood ZPP (Supportive)",FALSE),
  list("b_plt","Platelet count",FALSE),
  list("egfr_crcys","eGFR (CKD-EPI 2021)",FALSE),
  list("ln_acr","Urinary ACR",TRUE),
  list("s_cysc","Serum cystatin C",FALSE),
  list("b_hb","Hemoglobin",FALSE),
  list("moca_z","Cognitive score (K-MoCA)",FALSE),
  list("sbp","Systolic blood pressure",FALSE),
  list("dbp","Diastolic blood pressure",FALSE)
)

mk_mund_panel <- function(bv, ttl, show_leg = TRUE, show_y = TRUE) {
  df <- do.call(rbind, lapply(specs2, function(sp) {
    r <- mund(A_V10, sp[[1]], bv, covfor(sp[[1]], sp[[3]]))
    data.frame(lab = sp[[2]], wi = r$wi$sd, lo = r$wi$sd - 1.96*r$wi$se, hi = r$wi$sd + 1.96*r$wi$se,
               bt = r$bt$sd, sig = ifelse(r$wi$p < 0.05, "Within-workplace (p < 0.05)", "Within-workplace (NS)"),
               stringsAsFactors = FALSE)
  }))
  df$lab <- factor(df$lab, levels = rev(df$lab))
  p <- ggplot(df, aes(y = lab)) +
    geom_vline(xintercept = 0, colour = "#222222", linewidth = 0.55) +
    geom_point(aes(x = bt, shape = "Between-workplace (ref)"), colour = "#888888", size = 2.4) +
    geom_errorbarh(aes(xmin = lo, xmax = hi, colour = sig), height = 0.24, linewidth = 0.75) +
    geom_point(aes(x = wi, colour = sig), size = 2.6) +
    scale_colour_manual(name = NULL, values = c("Within-workplace (p < 0.05)" = "#C85A32",
                                                "Within-workplace (NS)" = "#2B5B84")) +
    scale_shape_manual(name = NULL, values = c("Between-workplace (ref)" = 15)) +
    coord_cartesian(xlim = c(-0.70, 1.38)) +
    labs(title = ttl, x = "Outcome Change per IQR Bone Pb (SD units)", y = NULL) +
    theme_ehp(10) +
    theme(panel.grid.major.y = element_blank(),
          legend.position = if (show_leg) c(0.75, 0.56) else "none",
          legend.spacing.y = unit(0.05, "cm"), legend.key.height = unit(0.35, "cm"))
  if (!show_y) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
}
p2_A <- mk_mund_panel("bone_Lp", "A. Leggett+ (OEHHA 2013/2015)",          TRUE,  TRUE)
p2_B <- mk_mund_panel("bone_Of", "B. O'Flaherty (2000) / Sweeney (2021)", FALSE, FALSE)
save_ehp(p2_A + p2_B + plot_layout(widths = c(1.25, 1.0)), "Figure2_Mundlak_DualModel", 11.4, 5.1)

# 4B. Figure S3 (v11): Standalone SI Figure — Supportive Blood ZPP Curve
EP_ZPP <- list(id="zpp", name="ln ZPP", var="ln_zpp", kind="cont", adv="up", bmr=list("sd",0.5), bmr2=list("sd",1.0), cov=BMD_CVG)
EX_PBB <- list(id="pbb", name="Current BPb", var="pbb", restrict="all")
zr1 <- bmd_one(A_V10, EP_ZPP, EX_PBB, "bmr",  nboot=NBOOT, seed=SEED)
zr2 <- bmd_one(A_V10, EP_ZPP, EX_PBB, "bmr2", nboot=NBOOT, seed=SEED)
S2 <- A_V10[!is.na(A_V10$pbb) & A_V10$pbb > 0 & !is.na(A_V10$b_zpp) & A_V10$b_zpp > 0, ]
B2 <- list(c(0,5),c(5,10),c(10,15),c(15,20),c(20,25),c(25,1e9)); L2 <- c("<5","5–10","10–15","15–20","20–25","≥25")
dfZ <- do.call(rbind, lapply(seq_along(B2), function(i) {
  v <- S2$b_zpp[S2$pbb >= B2[[i]][1] & S2$pbb < B2[[i]][2]]; l <- log(v); se <- sd(l)/sqrt(length(v))
  data.frame(idx=i, lab=sprintf("%s\n(n=%d)", L2[i], length(v)), gm=exp(mean(l)), lo=exp(mean(l)-1.96*se), hi=exp(mean(l)+1.96*se))
}))
b2x <- function(v) pmin(pmax(v/5 + 0.5, 0.5), 6.4)
pS3 <- ggplot(dfZ, aes(x=idx, y=gm)) +
  annotate("rect", xmin=0.6, xmax=3.4, ymin=12, ymax=17.2, fill="#F0F3F7", alpha=0.85) +
  annotate("text", x=2.0, y=16.5, label="Plateau region", size=3.1, colour="#555555", family=FONT_EN) +
  geom_vline(xintercept=b2x(zr1$bmdl), linetype="dashed", colour="#C85A32", linewidth=0.7) +
  geom_vline(xintercept=b2x(zr2$bmdl), linetype="dashed", colour="#8B1E1E", linewidth=0.7) +
  annotate("text", x=b2x(zr1$bmdl), y=27.6, label=sprintf("BMDL %.2f\n(0.5 SD)", zr1$bmdl), size=3.0, colour="#C85A32", fontface="bold", family=FONT_EN) +
  annotate("text", x=b2x(zr2$bmdl), y=27.6, label=sprintf("BMDL %.2f\n(1 SD)", zr2$bmdl), size=3.0, colour="#8B1E1E", fontface="bold", family=FONT_EN) +
  geom_line(colour="#2B5B84", linewidth=0.9) +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=0.16, colour="#2B5B84", linewidth=0.75) +
  geom_point(size=2.8, colour="#2B5B84") +
  scale_x_continuous(breaks=1:6, labels=dfZ$lab) + coord_cartesian(ylim=c(10,31)) +
  labs(title="Figure S3. Supportive Mechanistic Biomarker: Blood ZPP Across Current BPb Strata",
       subtitle="Power-model BMDLs (n = 289); bone-lead ZPP association was attenuated under small-cluster CR2/WCB inference",
       x="Current Blood Lead Stratum (µg/dL)", y="Blood ZPP GM (µg/dL, 95% CI)") +
  theme_ehp(10) + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour="#ECECEC", linewidth=0.35))
save_ehp(pS3, "FigureS3_Blood_ZPP_Threshold", 6.8, 4.9)

# 4C. Figure 4 (v11): Softened Framing (Propagation of Specified Kinetic Parameter Uncertainty)
if (file.exists(MC_V10_XLSX)) {
  t1_raw <- read.xlsx(MC_V10_XLSX, sheet = "Track1_원시400회")
  t1_vd  <- read.xlsx(MC_V10_XLSX, sheet = "Track1_분산분해")
  mk_mc_v11 <- function(mod_key, ttl) {
    df_mc <- t1_raw[t1_raw$모형 == mod_key, ]
    vd    <- t1_vd[t1_vd$모형 == mod_key, ]
    br <- df_mc$pod_bone / median(df_mc$pod_bone, na.rm=TRUE)
    lr <- df_mc$bll_35   / median(df_mc$bll_35,   na.rm=TRUE)
    lv <- c("Reconstructed Bone Pb\nPOD (µg/g)", "Closed-Loop 35-y\nCandidate BPb (µg/dL)")
    dv <- rbind(data.frame(kind=lv[1], val=br), data.frame(kind=lv[2], val=lr))
    dv$kind <- factor(dv$kind, levels = lv)
    qb <- quantile(br, c(0.05,0.95), na.rm=TRUE); ql <- quantile(lr, c(0.05,0.95), na.rm=TRUE)
    sd_df <- data.frame(kind=factor(lv, levels=lv), lo=c(qb[1],ql[1]), hi=c(qb[2],ql[2]),
                        lbl=c(sprintf("%.2f×", qb[2]/qb[1]), sprintf("%.2f×", ql[2]/ql[1])))
    pbpk_txt <- if (vd$PBPK모수_pct < 0.1) "<0.1%" else sprintf("~%.1f%%", vd$PBPK모수_pct)
    sub_t <- sprintf("Within specified distributions:\nEpi sampling ~%.0f%% | PBPK %s",
                     vd$역학표본_pct, pbpk_txt)
    ggplot(dv, aes(x=kind, y=val, fill=kind)) +
      geom_hline(yintercept=1, linetype="dotted", colour="#888888") +
      geom_violin(trim=TRUE, alpha=0.82, colour=NA, width=0.72) +
      geom_errorbar(data=sd_df, aes(x=kind, ymin=lo, ymax=hi), inherit.aes=FALSE, width=0.26, linewidth=0.8, colour="#222222") +
      geom_text(data=sd_df, aes(x=kind, y=hi*1.20, label=lbl, colour=kind), inherit.aes=FALSE, fontface="bold", size=3.8, family=FONT_EN, show.legend=FALSE) +
      annotate("label", x=2.0, y=0.20, label=sub_t, size=2.65, colour="#222222", fill="#F8F9FA", linewidth=0.25, family=FONT_EN) +
      scale_fill_manual(values=setNames(c("#E29B74","#7FA48B"), lv), guide="none") +
      scale_colour_manual(values=setNames(c("#A64B2A","#2C5E3B"), lv), guide="none") +
      scale_y_log10(breaks=c(0.1,0.3,0.5,1,2,3,5,10), limits=c(0.11, 12.0)) +
      labs(title=ttl, x=NULL, y="Ratio to Median (Log Scale)") +
      theme_ehp(10.5) + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour="#ECECEC", linewidth=0.35))
  }
  p4A <- mk_mc_v11("Leggett+",        "A. Leggett+ Implementation (n = 400)")
  p4B <- mk_mc_v11("O'Flaherty 2000", "B. O'Flaherty/Sweeney Implementation (n = 400)") + labs(y=NULL)
  save_ehp(p4A + p4B, "Figure4_Uncertainty_Propagation", 9.8, 5.0)
}

cat(sprintf("\n[완료] EHP_03 v11 보완 검증 종료 (총 %.1f초)!\n  - %s\n  - %s/\n",
            as.numeric(difftime(Sys.time(), t_all0, units = "secs")), OUT_XLSX, OUT_FIG_DIR))
