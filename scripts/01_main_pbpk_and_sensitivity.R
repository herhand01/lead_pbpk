# ==============================================================================
# scripts/01_main_pbpk_and_sensitivity.R
#   EHP 최종 투고본(v10.0) — 공식 원전 3모형 기반 A안(2013–2025 주 분석) 통합 실행
#
#   [공식 원전 PBPK 3모형 — 임의 재보정 모수 0개]
#     1) 주 모형     : Leggett+ (OEHHA 2013/2015; Vork & Carlisle 2020, 25구획)
#     2) 교차검증    : O'Flaherty (2000) / Sweeney (2021) dodoel.csl (16구획, 8-shell 확산, 실측 Hct)
#     3) 민감도 모형 : Leggett (1993) Table 1 성인 원형 (25구획)
#
#   [A안 노출 재구성 규약]
#     - 적합 구간       : 2013–2025년 법정 근로자건강진단 개인 혈중 납 (2026년 완전 분리)
#     - 2013년 이전 직업 : 전국 연도별 기하평균 비 적용 (2000≤ 2.59, 2005 1.65, 2011 1.26, 2013+ 1.00)
#     - 고용 이전 배경  : 1985–2025년 한국 일반인구 시대별 혈중 납 (Oh 2017, Seo 2021, KoNEHS 4기)
#                         각 비선형 모형의 8-점 평형 곡선으로 정확한 일일 배경 흡수량 환산
#     - 비식별 배제     : max(t_obs) <= t_hire 또는 평탄 목적함수 대상자 자동 제외
#
#   [출력 파일]
#     - intermediate/pbpk_refit_2013_2025_3models.csv      (병렬 재적합 캐시 — 재실행 시 즉시 재사용)
#     - data/analysis_dataset_ehp_v10.csv               (EHP_02 및 그림 재생성용 통합 데이터셋)
#     - outputs/01_main_pbpk_and_sensitivity.xlsx    (8개 시트: 본문 표 1–3 + SI 전 표)
#
#   예상 소요 시간: 최초 실행 약 3–5분 (Windows 멀티코어 병렬 처리)
# ==============================================================================

# Portable working-directory check (run from the repository root containing R/)
if (!dir.exists("R")) {
  stop("Please set your working directory to the repository root (folder containing R/).")
}
t_all0 <- Sys.time()

HISTORY_PATH <- "data/surveillance_history_2013_2025.csv"
BASE_PATH    <- "data/cohort_baseline.csv"
DS_PATH      <- "data/analysis_dataset.csv"
OUT_CACHE    <- "intermediate/pbpk_refit_2013_2025_3models.csv"
OUT_DS_V10   <- "data/analysis_dataset_ehp_v10.csv"
OUT_XLSX     <- "outputs/01_main_pbpk_and_sensitivity.xlsx"

FORCE_REFIT  <- FALSE   # TRUE면 기존 캐시 무시하고 3모형 전체 다시 적합
NBOOT        <- 1000L
SEED         <- 20261017L

pkgs <- c("deSolve", "openxlsx", "parallel", "nlme", "sandwich", "lmtest", "clubSandwich")
miss_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs)) stop("Missing required R packages: ", paste(miss_pkgs, collapse = ", "), ". Please install them manually before running this script.")
suppressPackageStartupMessages({
  library(deSolve); library(openxlsx); library(parallel)
  library(nlme);    library(sandwich); library(lmtest)
})
has_club <- requireNamespace("clubSandwich", quietly = TRUE)

# ── 0. 공식 원전 PBPK 및 통계 모듈 로드 ─────────────────────────────────────
for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
            "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit",
            "15_data", "16_regression", "20_bmd_engine", "21_bmd", "30_reverse_dosimetry")) {
  fp <- file.path("R", paste0(f, ".R"))
  if (file.exists(fp)) source(fp, encoding = "UTF-8")
}
if (!exists("lstsq")) lstsq <- function(Z, y) as.numeric(.pinv(Z) %*% y)

dir.create("intermediate", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

N_CORES <- max(1L, min(detectCores(logical = TRUE) - 1L, 8L))
cat(sprintf("=== EHP v10.0 통합 분석 시작 (사용 코어: %d개) ===\n", N_CORES))

# ── 1. 시대별 한국 배경(1985–2025) & 2013년 이전 전국 직업 추세 함수 ──────────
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

# 각 비선형 공식 원전 모형별 [혈중납 -> 20년 평형 일일 흡수량] 정확 매핑 곡선 사전 계산
cat("[1] 공식 원전 3모형 비선형 배경 환산 곡선 계산 중...\n")
bg_bll_grid <- c(0.8, 1.5, 2.5, 4.0, 7.0, 12.0, 18.0, 22.0)

make_bg_curve <- function(kind, mode_L = "leggett_plus") {
  ins <- vapply(bg_bll_grid, function(b_tgt) {
    if (kind == "L") {
      leg_bg_intake(b_tgt, sex = 1, weight = 70.0, yrs = 20.0, mode = mode_L)
    } else {
      of_bg_intake(b_tgt, sex = 1, weight = 70.0, yrs = 20.0)
    }
  }, numeric(1))
  list(bll = bg_bll_grid, intake = ins, bg15 = ins[bg_bll_grid == 1.5])
}

BGC_Lp  <- make_bg_curve("L", "leggett_plus")
BGC_L93 <- make_bg_curve("L", "leggett_1993")
BGC_Of  <- make_bg_curve("O")

bll_to_bg_intake <- function(bll_val, bgc) {
  x <- pmin(pmax(bll_val, min(bgc$bll)), max(bgc$bll))
  approx(bgc$bll, bgc$intake, xout = x)$y
}
cat(sprintf("  배경 1.5 µg/dL 일일 흡수량: Leggett+ %.3f | O'Flaherty 2000 %.3f | Leggett 1993 %.3f µg/일\n",
            BGC_Lp$bg15, BGC_Of$bg15, BGC_L93$bg15))

# 공식 역산 래퍼 (모형·모드별 BG 자동 세팅 — 항상 해당 모형의 정확한 배경값 사용)
rev_v10 <- function(kind, target_val, what = "bone", yrs = 35.0, sex = 1, wt = 70.0,
                    mode_L = "leggett_plus", hire_age = 25.0) {
  if (is.na(target_val) || !is.finite(target_val) || target_val <= 0) {
    return(list(I = NA_real_, bpb = NA_real_))
  }
  if (kind == "L") {
    options(leggett_mode = mode_L)
    BG[["L"]] <<- if (mode_L == "leggett_plus") BGC_Lp$bg15 else BGC_L93$bg15
    iv <- rev_intake_for("L", target_val, what, yrs_exposed = yrs, hire_age = hire_age, sex = sex, wt = wt)$I
    bv <- rev_blood_at("L", iv, yrs_exposed = yrs, hire_age = hire_age, sex = sex, wt = wt)
  } else {
    BG[["O"]] <<- BGC_Of$bg15
    iv <- rev_intake_for("O", target_val, what, yrs_exposed = yrs, hire_age = hire_age, sex = sex, wt = wt)$I
    bv <- rev_blood_at("O", iv, yrs_exposed = yrs, hire_age = hire_age, sex = sex, wt = wt)
  }
  list(I = as.numeric(iv), bpb = as.numeric(bv))
}

# ── 2. 자료 적재 (2013–2025 주 분석 & 2016–2025 내부 참고) ────────────────────
cat("[2] 자료 적재 (2013–2025 주 분석 구간)...\n")
D1325 <- fit_load(HISTORY_PATH, BASE_PATH, fit_min = 2013L, fit_max = 2025L)
D1625 <- fit_load(HISTORY_PATH, BASE_PATH, fit_min = 2016L, fit_max = 2025L)
A_ALL <- core_load(DS_PATH, analysis_only = FALSE)
RAW   <- read.csv(DS_PATH, colClasses = "character", check.names = FALSE,
                  encoding = "UTF-8", na.strings = character(0))
names(RAW)[1] <- sub("^\ufeff", "", names(RAW)[1])

sids_elig <- intersect(names(D1325$P), names(D1325$obs))
cat(sprintf("  전체 등록: %d명 | 2013–2025 기록 ≥1건(킬레이션·제외 후): %d명\n",
            nrow(A_ALL), length(sids_elig)))

# 단일 대상자 공식 원전 모형 적합 함수 (시대별 배경 + 2013년 이전 추세 지원)
fit_one_v10 <- function(kind, mode_L, p, ob, ob26, hh, bgc,
                        bg_mode = c("hist", "const", "custom"),
                        custom_bg_blood = 1.5,
                        use_pre2013_trend = TRUE,
                        LP = NULL, of_params = NULL,
                        gs_tol = 1e-3, gs_max = 40L) {
  bg_mode <- match.arg(bg_mode)
  if (is.null(p) || is.null(ob) || nrow(ob) < 1L) return(NULL)
  z <- fit_axis(p, ob, ob26, hh)
  if (max(z$t_obs) <= z$t_hire + 1e-6) {
    return(list(identifiable = FALSE, n_obs = nrow(ob)))
  }

  start_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1) / 365.25
  custom_bg_I <- if (bg_mode == "custom") bll_to_bg_intake(custom_bg_blood, bgc) else bgc$bg15

  make_f <- function(I_occ) {
    function(t) {
      if (t < z$t_hire) {
        if (bg_mode == "const")  return(bgc$bg15)
        if (bg_mode == "custom") return(custom_bg_I)
        cal_yr <- start_yr + t / Y
        return(bll_to_bg_intake(kr_bg_blood_yr(cal_yr), bgc))
      } else {
        if (use_pre2013_trend) {
          cal_yr <- start_yr + t / Y
          if (cal_yr < 2013.0) return(I_occ * pre2013_occ_ratio(cal_yr))
        }
        return(I_occ)
      }
    }
  }

  extra <- c(if (!is.na(z$t_sv)) z$t_sv else NULL, z$t26)
  te_fit <- sort(unique(z$t_obs))
  te_all <- sort(unique(c(z$t_obs, extra)))

  if (kind == "L") {
    m <- leggett_new(p$sex, p$wt, z$a0, params = LP, mode = mode_L)
    run_s <- function(I_occ, te_use) {
      s <- leg_run_fast(m, make_f(I_occ), max(te_use) + 1.0, t_eval = te_use)
      bl <- (s[, "RBC"] + s[, "PL"] + s[, "PB"]) / (m$blood_L * 10.0)
      list(s = s, bl = as.numeric(bl), t = s[, "time"])
    }
  } else {
    hf <- of_make_hct_fn_fast(z$hct_t, z$hct_v, if (p$sex == 1) 0.46 else 0.410)
    m  <- oflaherty_new(p$sex, p$wt, z$a0, hct_fn = hf, params = of_params)
    run_s <- function(I_occ, te_use) {
      s <- of_run_fast(m, make_f(I_occ), max(te_use) + 1.0, t_eval = te_use)
      bl <- s[, "BLOOD"] / (m$VBL * 10.0)
      list(s = s, bl = as.numeric(bl), t = s[, "time"])
    }
  }

  sse <- function(I_occ) {
    r <- run_s(I_occ, te_fit)
    j <- match(z$t_obs, r$t)
    sum((log(pmax(r$bl[j], 1e-6)) - log(z$y))^2)
  }

  # 평탄 목적함수 최종 확인
  s_lo <- sse(1.0); s_hi <- sse(500.0)
  if (!is.finite(s_lo) || !is.finite(s_hi) || abs(s_hi - s_lo) < 1e-7) {
    return(list(identifiable = FALSE, n_obs = nrow(ob)))
  }

  gr <- (sqrt(5) - 1) / 2
  a <- log(0.3); b <- log(2000.0)
  cc <- b - gr * (b - a); dd <- a + gr * (b - a)
  fc <- sse(exp(cc)); fd <- sse(exp(dd))
  for (it in seq_len(gs_max)) {
    if (b - a < gs_tol) break
    if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b - gr * (b - a); fc <- sse(exp(cc)) }
    else         { a <- cc; cc <- dd; fc <- fd; dd <- a + gr * (b - a); fd <- sse(exp(dd)) }
  }
  I_hat <- exp(0.5 * (a + b))
  rf <- run_s(I_hat, te_all)
  j  <- match(z$t_obs, rf$t)
  lres <- log(pmax(rf$bl[j], 1e-6)) - log(z$y)
  k_sv <- if (!is.na(z$t_sv)) match(z$t_sv, rf$t) else nrow(rf$s)

  if (kind == "L") {
    g  <- leg_bone_mass_g(m)
    cc <- (rf$s[k_sv, "CS"] + rf$s[k_sv, "CE"] + rf$s[k_sv, "CV"]) / g[["cort"]]
    tt <- (rf$s[k_sv, "TS"] + rf$s[k_sv, "TE"] + rf$s[k_sv, "TV"]) / g[["trab"]]
    tot <- (cc * g[["cort"]] + tt * g[["trab"]]) / (g[["cort"]] + g[["trab"]])
  } else {
    g  <- of_bone_mass_g(m)
    cc <- sum(rf$s[k_sv, OF_CORT_COLS]) / g[["cort"]]
    tt <- rf$s[k_sv, "TRAB"] / g[["trab"]]
    tot <- (cc * g[["cort"]] + tt * g[["trab"]]) / (g[["cort"]] + g[["trab"]])
  }
  pred26_ext <- if (length(z$t26)) mean(rf$bl[match(z$t26, rf$t)]) else NA_real_
  obs26_ext  <- if (length(z$y26)) mean(z$y26) else NA_real_

  list(
    identifiable = TRUE, n_obs = nrow(ob),
    I = I_hat, at_bound = (I_hat > 1900 || I_hat < 0.35),
    rmse = sqrt(mean(lres^2)), bias = mean(lres),
    bl_sv = rf$bl[k_sv], bone_tot = as.numeric(tot),
    bone_cort = as.numeric(cc), bone_trab = as.numeric(tt),
    pbb26_res = p$pbb26, pred26_ext = pred26_ext, obs26_ext = obs26_ext,
    pre_hire_any = (ob$d[1] < p$hire),
    pre_hire_6m  = (ob$d[1] < (p$hire - 180L)),
    expo_pre2013 = (min(p$hire, ob$d[1]) < as.Date("2013-01-01"))
  )
}

# ── 3. 공식 원전 3모형 병렬 코호트 재적합 (캐시 지원) ─────────────────────────
if (!FORCE_REFIT && file.exists(OUT_CACHE)) {
  cat(sprintf("\n[3] 기존 재적합 캐시(%s) 로드!\n", OUT_CACHE))
  FIT_ALL <- read.csv(OUT_CACHE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
} else {
  cat(sprintf("\n[3] 공식 원전 3모형 병렬 코호트 재적합 시작 (%d명 × 3모형, 코어 %d개)...\n",
              length(sids_elig), N_CORES))
  t0 <- Sys.time()
  cl <- makeCluster(N_CORES)
  fit_rows <- tryCatch({
    clusterExport(cl, c("D1325", "BGC_Lp", "BGC_Of", "BGC_L93", "kr_bg_blood_yr",
                        "pre2013_occ_ratio", "bll_to_bg_intake", "fit_one_v10"),
                  envir = environment())
    clusterEvalQ(cl, {
      suppressPackageStartupMessages(library(deSolve))
      for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
                  "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit")) {
        source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
      }
    })

    parLapply(cl, sids_elig, function(s) {
    p <- D1325$P[[s]]; ob <- D1325$obs[[s]]; ob26 <- D1325$obs26[[s]]; hh <- D1325$hct[[s]]
    rLp  <- fit_one_v10("L", "leggett_plus", p, ob, ob26, hh, BGC_Lp,  "hist", 1.5, TRUE)
    rOf  <- fit_one_v10("O", "leggett_plus", p, ob, ob26, hh, BGC_Of,  "hist", 1.5, TRUE)
    rL93 <- fit_one_v10("L", "leggett_1993", p, ob, ob26, hh, BGC_L93, "hist", 1.5, TRUE)
    ok <- !is.null(rLp) && !is.null(rOf) && !is.null(rL93) &&
          isTRUE(rLp$identifiable) && isTRUE(rOf$identifiable) && isTRUE(rL93$identifiable)
    gval <- function(r, k) if (ok) r[[k]] else NA_real_
    data.frame(
      sid = s, n_obs = nrow(ob), identifiable = ok,
      pre_hire_any = if (ok) rLp$pre_hire_any else FALSE,
      pre_hire_6m  = if (ok) rLp$pre_hire_6m  else FALSE,
      expo_pre2013 = if (ok) rLp$expo_pre2013 else FALSE,
      pbb26_res    = p$pbb26,
      obs26_ext    = if (ok) rLp$obs26_ext else NA_real_,
      I_Lp   = gval(rLp, "I"),   atb_Lp = if (ok) rLp$at_bound else NA,
      rmse_Lp = gval(rLp, "rmse"), bias_Lp = gval(rLp, "bias"), blsv_Lp = gval(rLp, "bl_sv"),
      pred26_Lp = gval(rLp, "pred26_ext"),
      bone_Lp = gval(rLp, "bone_tot"), cort_Lp = gval(rLp, "bone_cort"), trab_Lp = gval(rLp, "bone_trab"),
      I_Of   = gval(rOf, "I"),   atb_Of = if (ok) rOf$at_bound else NA,
      rmse_Of = gval(rOf, "rmse"), bias_Of = gval(rOf, "bias"), blsv_Of = gval(rOf, "bl_sv"),
      pred26_Of = gval(rOf, "pred26_ext"),
      bone_Of = gval(rOf, "bone_tot"), cort_Of = gval(rOf, "bone_cort"), trab_Of = gval(rOf, "bone_trab"),
      I_L93  = gval(rL93, "I"),  atb_L93 = if (ok) rL93$at_bound else NA,
      rmse_L93 = gval(rL93, "rmse"), bias_L93 = gval(rL93, "bias"), blsv_L93 = gval(rL93, "bl_sv"),
      pred26_L93 = gval(rL93, "pred26_ext"),
      bone_L93 = gval(rL93, "bone_tot"), cort_L93 = gval(rL93, "bone_cort"), trab_L93 = gval(rL93, "bone_trab"),
      stringsAsFactors = FALSE
    )
    })
  }, finally = try(stopCluster(cl), silent = TRUE))
  FIT_ALL <- do.call(rbind, fit_rows)
  write.csv(FIT_ALL, OUT_CACHE, row.names = FALSE, fileEncoding = "UTF-8")
  cat(sprintf("  재적합 완료 (%.1f초): 식별 %d명 / 비식별 제외 %d명 (%s)\n",
              as.numeric(difftime(Sys.time(), t0, units = "secs")),
              sum(FIT_ALL$identifiable), sum(!FIT_ALL$identifiable),
              paste(FIT_ALL$sid[!FIT_ALL$identifiable], collapse = ",")))
}

FIT_OK <- FIT_ALL[FIT_ALL$identifiable, , drop = FALSE]

# 주 분석 데이터셋 A_ALL_V10 / A_V10 구성 (core_load 기반 + 공식 원전 3모형 뼈중납)
A_ALL_V10 <- A_ALL
idx_f <- match(A_ALL_V10$sid, FIT_OK$sid)
ok_f  <- !is.na(idx_f)
A_ALL_V10$pbpk_basis <- ifelse(ok_f, "fit", "none")
for (cn in c("bone_Lp","cort_Lp","trab_Lp","I_Lp",
             "bone_Of","cort_Of","trab_Of","I_Of",
             "bone_L93","cort_L93","trab_L93","I_L93",
             "n_obs","pre_hire_any","pre_hire_6m","expo_pre2013")) {
  A_ALL_V10[[cn]] <- NA
  A_ALL_V10[[cn]][ok_f] <- FIT_OK[[cn]][idx_f[ok_f]]
}
A_ALL_V10$ln_pbb     <- ifelse(!is.na(A_ALL_V10$pbb)   & A_ALL_V10$pbb > 0,   log(A_ALL_V10$pbb),   NA_real_)
A_ALL_V10$ln_zpp     <- ifelse(!is.na(A_ALL_V10$b_zpp) & A_ALL_V10$b_zpp > 0, log(A_ALL_V10$b_zpp), NA_real_)
A_ALL_V10$ln_nag_raw <- A_ALL_V10$ln_nag + A_ALL_V10$ln_ucr - log(100)

A_V10 <- A_ALL_V10[A_ALL_V10$pbpk_basis == "fit", , drop = FALSE]

# EHP_02 및 그림 재생성용 CSV 저장
RAW_V10 <- RAW
idx_r   <- match(trimws(RAW_V10$sid), FIT_OK$sid)
ok_r    <- !is.na(idx_r)
RAW_V10$pbpk_basis <- ifelse(ok_r, "fit", "none")
for (cn in c("bone_Lp","cort_Lp","I_Lp","bone_Of","cort_Of","I_Of","bone_L93","I_L93","n_obs")) {
  v_c <- rep("", nrow(RAW_V10))
  v_c[ok_r] <- sprintf("%.17g", as.numeric(FIT_OK[[cn]][idx_r[ok_r]]))
  RAW_V10[[cn]] <- v_c
}
write.csv(RAW_V10, OUT_DS_V10, row.names = FALSE, na = "", fileEncoding = "UTF-8")

# ── 4. 핵심 BMD / Mundlak / 35년 역산 기준값 ─────────────────────────────────
EP_NAG <- list(id = "nag", name = "ln NAG", var = "ln_nag", kind = "cont", adv = "up",
               bmr = list("sd", 0.5), bmr2 = list("sd", 1.0), cov = BMD_CVU,
               bmr_txt = "0.5 SD", bmr2_txt = "1 SD")
EX_Lp  <- list(id = "bone_Lp",  name = "Leggett+",        var = "bone_Lp",  restrict = "fit")
EX_Of  <- list(id = "bone_Of",  name = "O'Flaherty 2000", var = "bone_Of",  restrict = "fit")
EX_L93 <- list(id = "bone_L93", name = "Leggett 1993",    var = "bone_L93", restrict = "fit")

r0_Lp  <- bmd_one(A_V10, EP_NAG, EX_Lp,  "bmr2", nboot = NBOOT, seed = SEED)
r0_Of  <- bmd_one(A_V10, EP_NAG, EX_Of,  "bmr2", nboot = NBOOT, seed = SEED)
r0_L93 <- bmd_one(A_V10, EP_NAG, EX_L93, "bmr2", nboot = NBOOT, seed = SEED)
m0_Lp  <- mund(A_V10, "ln_nag", "bone_Lp",  CORE_UR)
m0_Of  <- mund(A_V10, "ln_nag", "bone_Of",  CORE_UR)
m0_L93 <- mund(A_V10, "ln_nag", "bone_L93", CORE_UR)

rev0_Lp  <- rev_v10("L", r0_Lp$bmdl,  "bone", 35.0, 1, 70.0, "leggett_plus")
rev0_Of  <- rev_v10("O", r0_Of$bmdl,  "bone", 35.0, 1, 70.0)
rev0_L93 <- rev_v10("L", r0_L93$bmdl, "bone", 35.0, 1, 70.0, "leggett_1993")

cat("\n====================================================================\n")
cat("★ v10.0 주 분석(공식 원전 3모형 · 2013–2025 · 시대배경 + 2013전 추세) ★\n")
cat(sprintf("  Leggett+        (n_fit=%d, BMD=%d, Mund=%d): β=%+.3f (p=%.4g) | BMD=%.3f, BMDL=%.3f → 35y I=%.2f, BPb=%.2f µg/dL\n",
            nrow(A_V10), r0_Lp$n,  m0_Lp$n,  m0_Lp$wi$sd,  m0_Lp$wi$p,  r0_Lp$bmd,  r0_Lp$bmdl,  rev0_Lp$I,  rev0_Lp$bpb))
cat(sprintf("  O'Flaherty 2000 (n_fit=%d, BMD=%d, Mund=%d): β=%+.3f (p=%.4g) | BMD=%.3f, BMDL=%.3f → 35y I=%.2f, BPb=%.2f µg/dL\n",
            nrow(A_V10), r0_Of$n,  m0_Of$n,  m0_Of$wi$sd,  m0_Of$wi$p,  r0_Of$bmd,  r0_Of$bmdl,  rev0_Of$I,  rev0_Of$bpb))
cat(sprintf("  Leggett 1993    (n_fit=%d, BMD=%d, Mund=%d): β=%+.3f (p=%.4g) | BMD=%.3f, BMDL=%.3f → 35y I=%.2f, BPb=%.2f µg/dL\n",
            nrow(A_V10), r0_L93$n, m0_L93$n, m0_L93$wi$sd, m0_L93$wi$p, r0_L93$bmd, r0_L93$bmdl, rev0_L93$I, rev0_L93$bpb))
cat("====================================================================\n")

# ── [Sheet 0] 대상자 흐름 & Table 1 (흡연 3범주, 3모형 뼈중납, 근속 층화 포함) ─
tot_obs_n <- sum(FIT_OK$n_obs)
med_obs_n <- median(FIT_OK$n_obs)
rng_obs_n <- range(FIT_OK$n_obs)
n_cd_mund <- mund(A_V10[!is.na(A_V10$ln_cd), ], "ln_nag", "bone_Lp", CORE_UR)$n

smk_cur <- sum(A_ALL_V10$smoke_now == 1, na.rm = TRUE)
smk_ex  <- sum(A_ALL_V10$smoke_ex  == 1, na.rm = TRUE)
smk_nev <- sum(A_ALL_V10$smoke_now == 0 & A_ALL_V10$smoke_ex == 0, na.rm = TRUE)
smk_mis <- sum(is.na(A_ALL_V10$smoke_now))

sum_cont <- function(lbl, v, log_gm = FALSE) {
  v_ok <- v[!is.na(v) & is.finite(v)]
  if (log_gm) v_ok <- v_ok[v_ok > 0]
  qs <- quantile(v_ok, c(0, 0.05, 0.25, 0.50, 0.75, 0.95, 1.0), names = FALSE)
  data.frame(
    구분 = "Table1_연속형", 항목 = lbl, n = length(v_ok), 결측 = nrow(A_ALL_V10) - length(v_ok),
    요약 = if (log_gm) sprintf("GM %.2f (GSD %.2f)", exp(mean(log(v_ok))), exp(sd(log(v_ok))))
           else        sprintf("Med %.1f (IQR %.1f–%.1f)", qs[4], qs[3], qs[5]),
    분포_범위 = sprintf("P5–P95 %.2f–%.2f (Min–Max %.2f–%.2f)", qs[2], qs[6], qs[1], qs[7]),
    stringsAsFactors = FALSE
  )
}

flow_rows <- data.frame(
  구분 = "대상자흐름",
  항목 = c("1. 전체 등록(18개 사업장)", "2. 2026 연구 BPb 측정", "3. 2013–2025 검진≥1건(킬레이션 제외)",
           "4. 흡수량 식별 가능 PBPK 주 표본", "   └ 1건 단독 / ≥2건 / ≥3건 / ≥4건",
           "5. 소변 NAG BMD 표본", "6. 16개 사업장 Mundlak 표본", "7. 혈중 Cd 보정 Mundlak 표본",
           "흡연상태 (N=383): 현재 / 과거 / 비흡연 (결측)"),
  n = c(nrow(A_ALL_V10), sum(!is.na(A_ALL_V10$pbb) & A_ALL_V10$pbb > 0), nrow(FIT_ALL),
        nrow(FIT_OK), sum(FIT_OK$n_obs == 1L), r0_Lp$n, m0_Lp$n, n_cd_mund, 383 - smk_mis),
  결측 = c(0, sum(is.na(A_ALL_V10$pbb)), nrow(A_ALL_V10) - nrow(FIT_ALL),
           sum(!FIT_ALL$identifiable), NA_integer_, nrow(FIT_OK) - r0_Lp$n,
           r0_Lp$n - m0_Lp$n, m0_Lp$n - n_cd_mund, smk_mis),
  요약 = c("18 sites, 4 industries", "Research ICP-MS", "Excl chelation 1",
           sprintf("%d명 (총 %d건, 중앙 %g회, %d–%d회)", nrow(FIT_OK), tot_obs_n, med_obs_n, rng_obs_n[1], rng_obs_n[2]),
           sprintf("1건 %d / ≥2건 %d / ≥3건 %d / ≥4건 %d", sum(FIT_OK$n_obs==1), sum(FIT_OK$n_obs>=2), sum(FIT_OK$n_obs>=3), sum(FIT_OK$n_obs>=4)),
           "Complete NAG + 7 covariates", "16 sites (n≥4/site)", "Complete blood Cd",
           sprintf("현재 %d(%.1f%%) / 과거 %d(%.1f%%) / 비흡연 %d(%.1f%%)",
                   smk_cur, 100*smk_cur/(383-smk_mis), smk_ex, 100*smk_ex/(383-smk_mis), smk_nev, 100*smk_nev/(383-smk_mis))),
  분포_범위 = c("", "", "",
                sprintf("비식별 제외: %s | L+-OF log r = %.3f",
                        paste(FIT_ALL$sid[!FIT_ALL$identifiable], collapse=","),
                        cor(log(FIT_OK$bone_Lp), log(FIT_OK$bone_Of))),
                "", "", "", "", sprintf("결측 %d명", smk_mis)),
  stringsAsFactors = FALSE
)

t1_cont <- rbind(
  sum_cont("Age (years)", A_ALL_V10$age_yr, FALSE),
  sum_cont("Tenure (years)", A_ALL_V10$tenure_yr, FALSE),
  sum_cont("BMI (kg/m²)", A_ALL_V10$bmi, FALSE),
  sum_cont("Alcohol (drinks/wk)", A_ALL_V10$alc, FALSE),
  sum_cont("Urinary Cr (mg/dL)", A_ALL_V10$u_cr_basis, TRUE),
  sum_cont("eGFR (CKD-EPI 2021)", A_ALL_V10$egfr_crcys, FALSE),
  sum_cont("Research BPb (µg/dL)", A_ALL_V10$pbb, TRUE),
  sum_cont("Bone Pb — Leggett+ (µg/g)", A_V10$bone_Lp, TRUE),
  sum_cont("Cortical Pb — Leggett+ (µg/g)", A_V10$cort_Lp, TRUE),
  sum_cont("Bone Pb — O'Flaherty 2000 (µg/g)", A_V10$bone_Of, TRUE),
  sum_cont("Cortical Pb — O'Flaherty 2000 (µg/g)", A_V10$cort_Of, TRUE),
  sum_cont("Bone Pb — Leggett 1993 (µg/g)", A_V10$bone_L93, TRUE),
  sum_cont("Intake — Leggett+ (µg/d)", A_V10$I_Lp, TRUE),
  sum_cont("Intake — O'Flaherty 2000 (µg/d)", A_V10$I_Of, TRUE),
  sum_cont("Blood Cd (µg/L)", A_ALL_V10$b_cd, TRUE),
  sum_cont("Urinary NAG (IU/g Cr)", A_ALL_V10$u_nag, TRUE)
)

# 근속 5구간 층화
ten_brks <- list(c(-1,3), c(3,7), c(7,12), c(12,20), c(20,1e9))
ten_lbls <- c("<3 years", "3 to <7 years", "7 to <12 years", "12 to <20 years", "≥20 years")
gm_s <- function(v) { v <- v[!is.na(v) & is.finite(v) & v > 0]; exp(mean(log(v))) }
t1_ten <- do.call(rbind, lapply(seq_along(ten_brks), function(i) {
  s_all <- A_ALL_V10[!is.na(A_ALL_V10$tenure_yr) & A_ALL_V10$tenure_yr >= ten_brks[[i]][1] & A_ALL_V10$tenure_yr < ten_brks[[i]][2], ]
  s_fit <- s_all[s_all$pbpk_basis == "fit", ]
  data.frame(
    구분 = "Table1_근속층화", 항목 = ten_lbls[i], n = nrow(s_all), 결측 = nrow(s_all) - nrow(s_fit),
    요약 = sprintf("BPb %.2f / L+ %.2f / OF %.2f (Bone n=%d)", gm_s(s_all$pbb), gm_s(s_fit$bone_Lp), gm_s(s_fit$bone_Of), nrow(s_fit)),
    분포_범위 = sprintf("L+ %.2f× / OF %.2f×",
                        gm_s(s_fit$bone_Lp) / gm_s(A_V10$bone_Lp[A_V10$tenure_yr < 3]),
                        gm_s(s_fit$bone_Of) / gm_s(A_V10$bone_Of[A_V10$tenure_yr < 3])),
    stringsAsFactors = FALSE
  )
}))
sheet0_t1 <- rbind(flow_rows, t1_cont, t1_ten)

# ── [Sheet 1] 2026년 시간적 분리 검증 (1.5배·2.0배·보정기울기) + Kim(2007) ────
cat("\n[4] 2026년 시간적 분리 검증 및 Kim(2007) 비노출 대조...\n")
val_one <- function(lbl, mod, obs_v, pred_v) {
  ok <- is.finite(obs_v) & obs_v > 0 & is.finite(pred_v) & pred_v > 0
  lo <- log(obs_v[ok]); lp <- log(pred_v[ok]); d <- lp - lo; rat <- pred_v[ok] / obs_v[ok]
  w15 <- sum(rat >= 1/1.5 & rat <= 1.5); w20 <- sum(rat >= 0.5 & rat <= 2.0)
  data.frame(
    검증자료 = lbl, 모형 = mod, n = sum(ok),
    로그편의 = round(mean(d), 4), 편의_pct = round(100 * (exp(mean(d)) - 1), 2),
    로그RMSE = round(sqrt(mean(d^2)), 4), log_r = round(cor(lo, lp), 4),
    보정기울기 = round(unname(coef(lm(lo ~ lp))[2]), 3),
    일치1.5배_건 = w15, 일치1.5배_pct = round(100 * w15 / sum(ok), 1),
    일치2.0배_건 = w20, 일치2.0배_pct = round(100 * w20 / sum(ok), 1),
    비고 = "", stringsAsFactors = FALSE
  )
}
int_one <- function(mod, rmse_v, bias_v, atb_v) {
  data.frame(
    검증자료 = "내부 적합도 (2013–2025)", 모형 = mod, n = length(rmse_v),
    로그편의 = round(median(bias_v, na.rm=TRUE), 4), 편의_pct = NA_real_,
    로그RMSE = round(median(rmse_v, na.rm=TRUE), 4), log_r = NA_real_, 보정기울기 = NA_real_,
    일치1.5배_건 = NA_integer_, 일치1.5배_pct = NA_real_, 일치2.0배_건 = NA_integer_, 일치2.0배_pct = NA_real_,
    비고 = sprintf("≥2건 RMSE=%.4f | 경계도달=%d명", median(rmse_v[FIT_OK$n_obs >= 2L], na.rm=TRUE), sum(atb_v, na.rm=TRUE)),
    stringsAsFactors = FALSE
  )
}

sim_kim2007 <- function(kind, mode_L, bgc, bg_mode) {
  t_end <- (49.2 - AGE_START) * Y
  f_in <- function(t) {
    if (bg_mode == "const") return(bgc$bg15)
    bll_to_bg_intake(kr_bg_blood_yr(1955 + AGE_START + t / Y), bgc)
  }
  if (kind == "L") {
    m <- leggett_new(1, 68.0, AGE_START, mode = mode_L)
    s <- leg_run_fast(m, f_in, t_end + 1.0, t_eval = c(0, t_end))
    g <- leg_bone_mass_g(m)
    c(bpb = (s[2,"RBC"]+s[2,"PL"]+s[2,"PB"])/(m$blood_L*10), cort = (s[2,"CS"]+s[2,"CE"]+s[2,"CV"])/g[["cort"]])
  } else {
    m <- oflaherty_new(1, 68.0, AGE_START)
    s <- of_run_fast(m, f_in, t_end + 1.0, t_eval = c(0, t_end))
    g <- of_bone_mass_g(m)
    c(bpb = s[2,"BLOOD"]/(m$VBL*10), cort = sum(s[2, OF_CORT_COLS])/g[["cort"]])
  }
}
k_Lph <- sim_kim2007("L","leggett_plus",BGC_Lp,"hist"); k_Ofh <- sim_kim2007("O","",BGC_Of,"hist"); k_L93h <- sim_kim2007("L","leggett_1993",BGC_L93,"hist")
k_Lpc <- sim_kim2007("L","leggett_plus",BGC_Lp,"const"); k_Ofc <- sim_kim2007("O","",BGC_Of,"const")

sheet1_val <- rbind(
  int_one("Leggett+",        FIT_OK$rmse_Lp,  FIT_OK$bias_Lp,  FIT_OK$atb_Lp),
  int_one("O'Flaherty 2000", FIT_OK$rmse_Of,  FIT_OK$bias_Of,  FIT_OK$atb_Of),
  int_one("Leggett 1993",    FIT_OK$rmse_L93, FIT_OK$bias_L93, FIT_OK$atb_L93),
  val_one("주 검증: 2026년 연구 직접 채혈",      "Leggett+",        FIT_OK$pbb26_res, FIT_OK$blsv_Lp),
  val_one("주 검증: 2026년 연구 직접 채혈",      "O'Flaherty 2000", FIT_OK$pbb26_res, FIT_OK$blsv_Of),
  val_one("주 검증: 2026년 연구 직접 채혈",      "Leggett 1993",    FIT_OK$pbb26_res, FIT_OK$blsv_L93),
  val_one("보조 검증: 2026년 외부 근로자건강진단","Leggett+",       FIT_OK$obs26_ext, FIT_OK$pred26_Lp),
  val_one("보조 검증: 2026년 외부 근로자건강진단","O'Flaherty 2000",FIT_OK$obs26_ext, FIT_OK$pred26_Of),
  val_one("보조 검증: 2026년 외부 근로자건강진단","Leggett 1993",   FIT_OK$obs26_ext, FIT_OK$pred26_L93)
)
sheet1_val$비고[nrow(sheet1_val)] <- sprintf(
  "Kim(2007) 실측(BPb 3.70, 경골 3.49) 대조 — 시대배경: L+(%.2f, %.2f) / OF(%.2f, %.2f) / L93(%.2f, %.2f) | 일정1.5: L+(%.2f, %.2f) / OF(%.2f, %.2f)",
  k_Lph["bpb"], k_Lph["cort"], k_Ofh["bpb"], k_Ofh["cort"], k_L93h["bpb"], k_L93h["cort"],
  k_Lpc["bpb"], k_Lpc["cort"], k_Ofc["bpb"], k_Ofc["cort"]
)
print(sheet1_val[, c("검증자료","모형","n","로그편의","로그RMSE","log_r","보정기울기","일치1.5배_pct","일치2.0배_pct")])

# ── [Sheet 2] Table 2 Mundlak 10종 (3모형) + 16개 사업장 소수 군집(CR2·WCB) ───
cat("\n[5] 16개 사업장 Mundlak 10종 (3모형) + CR2 Satterthwaite & Wild Cluster Bootstrap...\n")
covfor <- function(yv, ur) if (yv %in% c("moca","moca_z")) CORE_COG else if (ur) CORE_UR else CORE_GEN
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

run_mund10 <- function(bv, mlbl) {
  df <- do.call(rbind, lapply(specs_10, function(sp) {
    r <- mund(A_V10, sp[[2]], bv, covfor(sp[[2]], sp[[4]]))
    data.frame(구분 = mlbl, 위계 = sp[[1]], 종점 = sp[[3]], n = r$n,
               사업장간_beta = round(r$bt$sd, 4),
               사업장간_95CI = sprintf("%+.3f, %+.3f", r$bt$sd - 1.96*r$bt$se, r$bt$sd + 1.96*r$bt$se),
               사업장간_p = signif(r$bt$p, 3),
               사업장내_beta = round(r$wi$sd, 4),
               사업장내_95CI = sprintf("%+.3f, %+.3f", r$wi$sd - 1.96*r$wi$se, r$wi$sd + 1.96*r$wi$se),
               사업장내_p = signif(r$wi$p, 3),
               간내차이_p = signif(r$diff_p, 3), stringsAsFactors = FALSE)
  }))
  df$BH_FDR_q <- signif(bh(df$사업장내_p), 3)
  df
}

wcb_p <- function(df, yv, xv, covs, B = 2000L, seed = SEED) {
  f_full <- as.formula(paste(yv, "~", xv, "+", paste(covs, collapse = " + "), "+ site_f"))
  f_null <- as.formula(paste(yv, "~", paste(covs, collapse = " + "), "+ site_f"))
  ff <- lm(f_full, data = df); fn <- lm(f_null, data = df)
  get_t <- function(obj) { vc <- sandwich::vcovCL(obj, cluster = df$site_f, type = "HC1"); unname(coef(obj)[[xv]] / sqrt(vc[xv, xv])) }
  t0 <- get_t(ff); y0 <- fitted(fn); e0 <- residuals(fn)
  sites <- unique(df$site_f); gi <- match(df$site_f, sites); G <- length(sites)
  set.seed(seed); ts <- numeric(B); db <- df
  for (b in seq_len(B)) { wg <- sample(c(-1,1), G, TRUE); db[[yv]] <- y0 + e0*wg[gi]; ts[b] <- get_t(lm(f_full, data = db)) }
  mean(abs(ts) >= abs(t0), na.rm = TRUE)
}

run_small_cl <- function(yv, lbl, covs, xv, mlbl) {
  cnt <- table(A_V10$site)
  k <- !is.na(A_V10[[yv]]) & !is.na(A_V10[[xv]]) & !is.na(A_V10$site)
  for (cc in covs) k <- k & !is.na(A_V10[[cc]])
  k <- k & (as.integer(cnt[A_V10$site]) >= 4L)
  df <- A_V10[k, , drop = FALSE]; df$site_f <- factor(df$site)
  df$x_bt <- ave(df[[xv]], df$site_f, FUN = mean); df$x_wi <- df[[xv]] - df$x_bt
  sc <- diff(quantile(df[[xv]], c(0.25, 0.75), names = FALSE)) / sd(df[[yv]])
  ff <- lm(as.formula(paste(yv, "~", xv, "+", paste(covs, collapse = " + "), "+ site_f")), data = df)
  ct_hc1 <- lmtest::coeftest(ff, vcov = sandwich::vcovCL(ff, cluster = df$site_f, type = "HC1"))[xv, ]
  cr2_df <- NA_real_; cr2_p <- NA_real_; cr2_ci <- ""
  if (has_club) {
    rx <- clubSandwich::coef_test(ff, vcov = "CR2", cluster = df$site_f, test = "Satterthwaite")
    rx <- rx[rownames(rx) == xv, , drop = FALSE]
    cr2_df <- rx$df_Satt; cr2_p <- rx$p_Satt; tc <- qt(0.975, cr2_df)
    cr2_ci <- sprintf("%+.3f, %+.3f", rx$beta*sc - tc*rx$SE*sc, rx$beta*sc + tc*rx$SE*sc)
  }
  wp <- wcb_p(df, yv, xv, covs, 2000L, SEED)
  re <- summary(nlme::lme(as.formula(paste(yv, "~ x_bt + x_wi +", paste(covs, collapse = " + "))),
                          random = ~ 1 | site_f, data = df, method = "REML"))$tTable["x_wi", ]
  data.frame(구분 = paste0("CR2/WCB — ", mlbl), 위계 = "소수군집", 종점 = lbl, n = nrow(df),
             사업장간_beta = round(re["Value"]*sc, 4),
             사업장간_95CI = sprintf("sites=%d, CR2_df=%.2f", nlevels(df$site_f), cr2_df),
             사업장간_p = signif(ct_hc1["Pr(>|t|)"], 3),
             사업장내_beta = round(summary(ff)$coefficients[xv,"Estimate"]*sc, 4),
             사업장내_95CI = cr2_ci,
             사업장내_p = signif(cr2_p, 3),
             간내차이_p = signif(wp, 3),
             BH_FDR_q   = signif(re["p-value"], 3), stringsAsFactors = FALSE)
}

sheet2_t2 <- rbind(
  run_mund10("bone_Lp",  "Leggett+ (Primary)"),
  run_mund10("bone_Of",  "O'Flaherty 2000 (Cross-Val)"),
  run_mund10("bone_L93", "Leggett 1993 (Sensitivity)"),
  run_small_cl("ln_nag", "Urinary NAG", CORE_UR,  "bone_Lp",  "Leggett+"),
  run_small_cl("ln_nag", "Urinary NAG", CORE_UR,  "bone_Of",  "O'Flaherty 2000"),
  run_small_cl("ln_nag", "Urinary NAG", CORE_UR,  "bone_L93", "Leggett 1993"),
  run_small_cl("b_zpp",  "Blood ZPP",   CORE_GEN, "bone_Lp",  "Leggett+"),
  run_small_cl("b_zpp",  "Blood ZPP",   CORE_GEN, "bone_Of",  "O'Flaherty 2000"),
  run_small_cl("b_plt",  "Platelet",    CORE_GEN, "bone_Lp",  "Leggett+"),
  run_small_cl("b_plt",  "Platelet",    CORE_GEN, "bone_Of",  "O'Flaherty 2000")
)

# ── [Sheet 3] 현재 BPb 조건부 동시모형 (v35 표 7 형식) ────────────────────────
cat("[6] 현재 BPb 조건부 동시모형 (v35 표 7 형식)...\n")
run_cond <- function(bv, blbl, pv, plbl) {
  k <- !is.na(A_V10$ln_nag) & !is.na(A_V10[[bv]]) & !is.na(A_V10[[pv]])
  for (cc in CORE_UR) k <- k & !is.na(A_V10[[cc]])
  df <- A_V10[k, , drop = FALSE]; rc <- cor(df[[bv]], df[[pv]])
  cb1 <- summary(lm(as.formula(paste("ln_nag ~", bv, "+", paste(CORE_UR, collapse="+"))), data=df))$coefficients[bv,]
  cp1 <- summary(lm(as.formula(paste("ln_nag ~", pv, "+", paste(CORE_UR, collapse="+"))), data=df))$coefficients[pv,]
  cjt <- summary(lm(as.formula(paste("ln_nag ~", bv, "+", pv, "+", paste(CORE_UR, collapse="+"))), data=df))$coefficients
  vb  <- 1 / (1 - summary(lm(as.formula(paste(bv, "~", pv, "+", paste(CORE_UR, collapse="+"))), data=df))$r.squared)
  vp  <- 1 / (1 - summary(lm(as.formula(paste(pv, "~", bv, "+", paste(CORE_UR, collapse="+"))), data=df))$r.squared)
  mb1 <- mund(df, "ln_nag", bv, CORE_UR); mp1 <- mund(df, "ln_nag", pv, CORE_UR)
  mbj <- mund(df, "ln_nag", bv, c(CORE_UR, pv)); mpj <- mund(df, "ln_nag", pv, c(CORE_UR, bv))
  rbind(
    data.frame(조합 = paste(blbl,"+",plbl), 지표 = blbl, n_통합 = nrow(df), n_사업장내 = mbj$n,
               상관_r = round(rc, 3), VIF = round(vb, 2),
               사업장내_단독 = sprintf("%+.3f (p=%.4g)", mb1$wi$sd, mb1$wi$p),
               사업장내_공동 = sprintf("%+.3f (95%%CI %+.3f,%+.3f; p=%.4g)", mbj$wi$sd, mbj$wi$sd-1.96*mbj$wi$se, mbj$wi$sd+1.96*mbj$wi$se, mbj$wi$p),
               통합OLS_단독 = sprintf("%+.5f (p=%.3g)", cb1["Estimate"], cb1["Pr(>|t|)"]),
               통합OLS_공동 = sprintf("%+.5f (p=%.3g)", cjt[bv,"Estimate"], cjt[bv,"Pr(>|t|)"]), stringsAsFactors = FALSE),
    data.frame(조합 = paste(blbl,"+",plbl), 지표 = plbl, n_통합 = nrow(df), n_사업장내 = mpj$n,
               상관_r = round(rc, 3), VIF = round(vp, 2),
               사업장내_단독 = sprintf("%+.3f (p=%.4g)", mp1$wi$sd, mp1$wi$p),
               사업장내_공동 = sprintf("%+.3f (95%%CI %+.3f,%+.3f; p=%.4g)", mpj$wi$sd, mpj$wi$sd-1.96*mpj$wi$se, mpj$wi$sd+1.96*mpj$wi$se, mpj$wi$p),
               통합OLS_단독 = sprintf("%+.5f (p=%.3g)", cp1["Estimate"], cp1["Pr(>|t|)"]),
               통합OLS_공동 = sprintf("%+.5f (p=%.3g)", cjt[pv,"Estimate"], cjt[pv,"Pr(>|t|)"]), stringsAsFactors = FALSE)
  )
}
sheet3_cond <- rbind(
  run_cond("bone_Lp", "Leggett+ bone Pb",        "pbb",    "Current BPb (linear)"),
  run_cond("bone_Of", "O'Flaherty 2000 bone Pb", "pbb",    "Current BPb (linear)"),
  run_cond("bone_Lp", "Leggett+ bone Pb",        "ln_pbb", "Current BPb (ln)"),
  run_cond("bone_Of", "O'Flaherty 2000 bone Pb", "ln_pbb", "Current BPb (ln)")
)

# ── [Sheet 4] BMD 상세, 사분위, AIC-MA, 근속 5–40년, BMR 4종, 부트스트랩 4종 ──
cat("[7] BMD 상세, 사분위 추세, AIC-MA, 근속 5–40년, BMR 4종, 부트스트랩 4종...\n")
bmd_summary_one <- function(ex, r_obj, kind, mode_L) {
  S <- bmd_subset(A_V10, EP_NAG, ex)
  df <- data.frame(y = S$y, d = S$d, S$X)
  fl <- lm(y ~ ., data = df); cf <- summary(fl)$coefficients["d",]; rsd <- summary(fl)$sigma
  fits <- set_of_fits(S$d, S$y, S$X); okf <- Filter(function(t) !isTRUE(t$fit$bound), fits)
  aics <- sapply(okf, function(t) t$fit$aic); ws <- exp(-0.5*(aics - min(aics))); ws <- ws / sum(ws)
  sig0 <- bmd_sigma0(S$d, S$y, S$X)
  bmds <- sapply(okf, function(t) bmd_cont(t$fit, bmr_abs(EP_NAG$bmr2, t$fit, sig0), ceiling = t$ceil))
  fin  <- is.finite(bmds); ma_bmd <- sum(ws[fin]*bmds[fin])/sum(ws[fin])
  df$q <- cut(df$d, breaks = quantile(df$d, seq(0,1,0.25), names=FALSE), include.lowest=TRUE, labels=c("Q1","Q2","Q3","Q4"))
  df$qn <- as.numeric(df$q)
  fq <- summary(lm(as.formula(paste("y ~ q +", paste(BMD_CVU, collapse="+"))), data=df))$coefficients
  ft <- summary(lm(as.formula(paste("y ~ qn +", paste(BMD_CVU, collapse="+"))), data=df))$coefficients["qn",]
  qm <- tapply(df$d, df$q, median)
  rv <- rev_v10(kind, r_obj$bmdl, "bone", 35.0, 1, 70.0, mode_L)
  data.frame(
    구분 = "4A_BMD요약", 항목 = ex$name, 모형 = ex$name, n = r_obj$n,
    BMD = round(r_obj$bmd, 3), BMDL = round(r_obj$bmdl, 3), BMDU = round(r_obj$bmdu, 3),
    흡수량_35y = round(rv$I, 2), 혈중납_35y = round(rv$bpb, 2),
    세부내용 = sprintf("선형 β=%.5f(p=%.2g), rSD=%.3f, MA_BMD=%.3f(%s) | Q2=%+.3f(p=%.2f), Q3=%+.3f(p=%.2f), Q4=%+.3f(p=%.4g,중앙%.2f) | 추세 β=%+.3f(p=%.4g)",
                       cf["Estimate"], cf["Pr(>|t|)"], rsd, ma_bmd,
                       paste(sprintf("%s:w=%.2f", sapply(okf[fin],`[[`,"shape"), ws[fin]), collapse=","),
                       fq["qQ2","Estimate"], fq["qQ2","Pr(>|t|)"],
                       fq["qQ3","Estimate"], fq["qQ3","Pr(>|t|)"],
                       fq["qQ4","Estimate"], fq["qQ4","Pr(>|t|)"], qm["Q4"],
                       ft["Estimate"], ft["Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}
s4_a <- rbind(
  bmd_summary_one(EX_Lp,  r0_Lp,  "L", "leggett_plus"),
  bmd_summary_one(EX_Of,  r0_Of,  "O", ""),
  bmd_summary_one(EX_L93, r0_L93, "L", "leggett_1993")
)

# 4B. 근속 기간별 역산 (5, 6.2, 10, 15, 20, 25, 30, 35, 40년)
yrs_g <- c(5, 6.2, 10, 15, 20, 25, 30, 35, 40)
s4_b <- do.call(rbind, lapply(yrs_g, function(yr) {
  rl <- rev_v10("L", r0_Lp$bmdl, "bone", yr, 1, 70.0, "leggett_plus")
  ro <- rev_v10("O", r0_Of$bmdl, "bone", yr, 1, 70.0)
  r9 <- rev_v10("L", r0_L93$bmdl,"bone", yr, 1, 70.0, "leggett_1993")
  data.frame(
    구분 = "4B_근속역산", 항목 = sprintf("%.1f년", yr),
    모형 = c("Leggett+", "O'Flaherty 2000", "Leggett 1993"), n = r0_Lp$n,
    BMD  = round(c(r0_Lp$bmd, r0_Of$bmd, r0_L93$bmd), 3),
    BMDL = round(c(r0_Lp$bmdl, r0_Of$bmdl, r0_L93$bmdl), 3),
    BMDU = round(c(r0_Lp$bmdu, r0_Of$bmdu, r0_L93$bmdu), 3),
    흡수량_35y = round(c(rl$I, ro$I, r9$I), 2),
    혈중납_35y = round(c(rl$bpb, ro$bpb, r9$bpb), 2),
    세부내용 = sprintf("근속 %.1f년 (남 70kg, 25세 입사)", yr), stringsAsFactors = FALSE
  )
}))
# 4B-OSHA: 45-year working lifetime (ages 20-65, U.S. OSHA significant-risk convention)
rl45 <- rev_v10("L", r0_Lp$bmdl, "bone", 45.0, 1, 70.0, "leggett_plus", hire_age = 20.0)
ro45 <- rev_v10("O", r0_Of$bmdl, "bone", 45.0, 1, 70.0, hire_age = 20.0)
r945 <- rev_v10("L", r0_L93$bmdl,"bone", 45.0, 1, 70.0, "leggett_1993", hire_age = 20.0)
s4_b <- rbind(s4_b, data.frame(
  구분 = "4B_근속역산", 항목 = "45.0년 (OSHA 20-65세)",
  모형 = c("Leggett+", "O'Flaherty 2000", "Leggett 1993"), n = r0_Lp$n,
  BMD  = round(c(r0_Lp$bmd, r0_Of$bmd, r0_L93$bmd), 3),
  BMDL = round(c(r0_Lp$bmdl, r0_Of$bmdl, r0_L93$bmdl), 3),
  BMDU = round(c(r0_Lp$bmdu, r0_Of$bmdu, r0_L93$bmdu), 3),
  흡수량_35y = round(c(rl45$I, ro45$I, r945$I), 2),
  혈중납_35y = round(c(rl45$bpb, ro45$bpb, r945$bpb), 2),
  세부내용 = "근속 45.0년 (남 70kg, 만 20세 입사-65세, U.S. OSHA 관행)", stringsAsFactors = FALSE
))
rl45s <- rev_v10("L", r0_Lp$bmdl, "bone", 45.0, 1, 70.0, "leggett_plus", hire_age = 25.0)
ro45s <- rev_v10("O", r0_Of$bmdl, "bone", 45.0, 1, 70.0, hire_age = 25.0)
r945s <- rev_v10("L", r0_L93$bmdl,"bone", 45.0, 1, 70.0, "leggett_1993", hire_age = 25.0)
s4_b <- rbind(s4_b, data.frame(
  구분 = "4B_근속역산", 항목 = "45.0년 (동일입사 25-70세)",
  모형 = c("Leggett+", "O'Flaherty 2000", "Leggett 1993"), n = r0_Lp$n,
  BMD  = round(c(r0_Lp$bmd, r0_Of$bmd, r0_L93$bmd), 3),
  BMDL = round(c(r0_Lp$bmdl, r0_Of$bmdl, r0_L93$bmdl), 3),
  BMDU = round(c(r0_Lp$bmdu, r0_Of$bmdu, r0_L93$bmdu), 3),
  흡수량_35y = round(c(rl45s$I, ro45s$I, r945s$I), 2),
  혈중납_35y = round(c(rl45s$bpb, ro45s$bpb, r945s$bpb), 2),
  세부내용 = "근속 45.0년 (남 70kg, 만 25세 입사-70세, 동일 입사연령 비교)", stringsAsFactors = FALSE
))

# 4C. BMR 4종
bmr_specs <- list(
  list("5% 상대변화 [log1p(0.05)]",  list("rel_log", 0.05)),
  list("10% 상대변화 [log1p(0.10)]", list("rel_log", 0.10)),
  list("0.5 SD",                  list("sd",  0.50)),
  list("1.0 SD (주 분석)",        list("sd",  1.00))
)
s4_c <- do.call(rbind, lapply(bmr_specs, function(bs) {
  ep_t <- EP_NAG; ep_t$bmr2 <- bs[[2]]
  rl <- bmd_one(A_V10, ep_t, EX_Lp, "bmr2", nboot = NBOOT, seed = SEED)
  ro <- bmd_one(A_V10, ep_t, EX_Of, "bmr2", nboot = NBOOT, seed = SEED)
  vl <- rev_v10("L", rl$bmdl, "bone", 35.0, 1, 70.0, "leggett_plus")
  vo <- rev_v10("O", ro$bmdl, "bone", 35.0, 1, 70.0)
  data.frame(
    구분 = "4C_BMR4종", 항목 = bs[[1]], 모형 = c("Leggett+", "O'Flaherty 2000"), n = c(rl$n, ro$n),
    BMD = round(c(rl$bmd, ro$bmd), 3), BMDL = round(c(rl$bmdl, ro$bmdl), 3), BMDU = round(c(rl$bmdu, ro$bmdu), 3),
    흡수량_35y = round(c(vl$I, vo$I), 2), 혈중납_35y = round(c(vl$bpb, vo$bpb), 2),
    세부내용 = "", stringsAsFactors = FALSE
  )
}))

# 4D. 부트스트랩 4종
boot4_v10 <- function(bv, mlbl, kind, mode_L) {
  k <- !is.na(A_V10$ln_nag) & !is.na(A_V10[[bv]]) & !is.na(A_V10$site)
  for (cc in BMD_CVU) k <- k & !is.na(A_V10[[cc]])
  df <- A_V10[k, , drop = FALSE]; df$site_f <- factor(df$site)
  f0 <- as.formula(paste("ln_nag ~", bv, "+", paste(BMD_CVU, collapse = "+")))
  f1 <- as.formula(paste("ln_nag ~", bv, "+", paste(BMD_CVU, collapse = "+"), "+ site_f"))
  ceil <- 1.5 * max(df[[bv]], na.rm = TRUE)
  cb <- function(d_b, fe) {
    if (fe) d_b$site_f <- droplevels(factor(d_b$site))
    ft <- tryCatch(lm(if (fe) f1 else f0, data = d_b), error = function(e) NULL)
    if (is.null(ft)) return(Inf)
    b1 <- tryCatch(coef(ft)[[bv]], error = function(e) NA_real_)
    if (!is.finite(b1) || b1 <= 0) return(Inf)
    val <- summary(ft)$sigma / b1
    if (!is.finite(val) || val <= 0 || val > ceil) Inf else val
  }
  sites <- unique(df$site); by_s <- split(seq_len(nrow(df)), df$site)
  modes <- list(c("indiv","① 개인 부트스트랩 (기본)"), c("cluster","② 18개 사업장 군집 부트스트랩"),
                c("strat","③ 사업장 내 층화 부트스트랩"), c("fe_cluster","④ 사업장 고정효과(FE) + 군집"))
  do.call(rbind, lapply(modes, function(md) {
    set.seed(SEED); vs <- numeric(NBOOT)
    for (b in seq_len(NBOOT)) {
      ix <- if (md[1] == "indiv") sample.int(nrow(df), nrow(df), TRUE)
            else if (md[1] == "strat") unlist(lapply(by_s, function(v) sample(v, length(v), TRUE)))
            else unlist(by_s[sample(sites, length(sites), TRUE)], use.names = FALSE)
      vs[b] <- cb(df[ix, , drop = FALSE], md[1] == "fe_cluster")
    }
    vok <- vs[is.finite(vs) & vs > 0]
    b0 <- cb(df, md[1] == "fe_cluster"); bl <- pct_boot(vs, 5); bu <- pct_boot(vs, 95)
    rv <- rev_v10(kind, bl, "bone", 35.0, 1, 70.0, mode_L)
    data.frame(구분 = "4D_부트스트랩4종", 항목 = md[2], 모형 = mlbl, n = nrow(df),
               BMD = round(b0, 3), BMDL = round(bl, 3), BMDU = round(bu, 3),
               흡수량_35y = round(rv$I, 2), 혈중납_35y = round(rv$bpb, 2),
               세부내용 = sprintf("유한비율 %.1f%%", 100 * length(vok) / NBOOT), stringsAsFactors = FALSE)
  }))
}
s4_d <- rbind(boot4_v10("bone_Lp", "Leggett+", "L", "leggett_plus"),
              boot4_v10("bone_Of", "O'Flaherty 2000", "O", ""))
sheet4_bmd <- rbind(s4_a, s4_b, s4_c, s4_d)

# ── [Sheet 5] 다차원 민감도 분석 일괄 실행 (각 시나리오별 자체 BMDL -> 공식 역산) ─
cat("\n[8] 다차원 민감도 분석 일괄 실행 중...\n")
eval_s5 <- function(df_in, lbl, ep_u = EP_NAG, cov_m = CORE_UR) {
  rl <- bmd_one(df_in, ep_u, EX_Lp, "bmr2", nboot = NBOOT, seed = SEED)
  ro <- bmd_one(df_in, ep_u, EX_Of, "bmr2", nboot = NBOOT, seed = SEED)
  ml <- mund(df_in, ep_u$var, "bone_Lp", cov_m)
  mo <- mund(df_in, ep_u$var, "bone_Of", cov_m)
  vl <- rev_v10("L", rl$bmdl, "bone", 35.0, 1, 70.0, "leggett_plus")
  vo <- rev_v10("O", ro$bmdl, "bone", 35.0, 1, 70.0)
  data.frame(
    시나리오 = lbl, 모형 = c("Leggett+", "O'Flaherty 2000"),
    n_fit = nrow(df_in), n_BMD = c(rl$n, ro$n),
    Mundlak_beta = round(c(ml$wi$sd, mo$wi$sd), 4),
    Mundlak_p    = signif(c(ml$wi$p,  mo$wi$p), 3),
    BMD  = round(c(rl$bmd, ro$bmd), 3), BMDL = round(c(rl$bmdl, ro$bmdl), 3),
    흡수량_35y = round(c(vl$I, vo$I), 2), 혈중납_35y = round(c(vl$bpb, vo$bpb), 2),
    기준대비변화 = c(sprintf("%+.1f%%", 100*(vl$bpb/rev0_Lp$bpb - 1)),
                     sprintf("%+.1f%%", 100*(vo$bpb/rev0_Of$bpb - 1))),
    stringsAsFactors = FALSE
  )
}

# 병렬 부분/전체 재적합 헬퍼 (과거 추세·배경·외국인·2016-2025 민감도용)
refit_sens_par <- function(df_base, D_src, bg_mode = "hist", use_trend = TRUE,
                           sub_sids = NULL, custom_bg_map = NULL, excl_bound = FALSE) {
  df_out <- df_base
  tsids  <- if (is.null(sub_sids)) df_out$sid else intersect(sub_sids, df_out$sid)
  cl <- makeCluster(N_CORES)
  on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
  clusterExport(cl, c("D_src","BGC_Lp","BGC_Of","kr_bg_blood_yr","pre2013_occ_ratio",
                      "bll_to_bg_intake","fit_one_v10","bg_mode","use_trend","custom_bg_map"),
                envir = environment())
  clusterEvalQ(cl, {
    suppressPackageStartupMessages(library(deSolve))
    for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","11_pbpk_oflaherty","11b_oflaherty_fast","12_fit"))
      source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
  })
  res_l <- parLapply(cl, tsids, function(s) {
    p <- D_src$P[[s]]; ob <- D_src$obs[[s]]; hh <- D_src$hct[[s]]
    if (is.null(p) || is.null(ob) || nrow(ob) < 1L) return(c(ok = 0, Lp = NA_real_, Of = NA_real_))
    bm <- bg_mode; cb <- 1.5
    if (!is.null(custom_bg_map) && s %in% names(custom_bg_map)) { bm <- "custom"; cb <- custom_bg_map[[s]] }
    rL <- fit_one_v10("L","leggett_plus", p, ob, NULL, hh, BGC_Lp, bm, cb, use_trend, gs_tol = 2e-3, gs_max = 35L)
    rO <- fit_one_v10("O","leggett_plus", p, ob, NULL, hh, BGC_Of, bm, cb, use_trend, gs_tol = 2e-3, gs_max = 35L)
    ok <- !is.null(rL) && !is.null(rO) && isTRUE(rL$identifiable) && isTRUE(rO$identifiable)
    if (ok && excl_bound && (rL$at_bound || rO$at_bound)) ok <- FALSE
    c(ok = as.numeric(ok), Lp = if (ok) rL$bone_tot else NA_real_, Of = if (ok) rO$bone_tot else NA_real_)
  })
  stopCluster(cl)
  mat <- do.call(rbind, res_l)
  keep <- rep(TRUE, nrow(df_out))
  for (i in seq_along(tsids)) {
    ix <- match(tsids[i], df_out$sid)
    if (mat[i,"ok"] < 0.5) keep[ix] <- FALSE
    else { df_out$bone_Lp[ix] <- mat[i,"Lp"]; df_out$bone_Of[ix] <- mat[i,"Of"] }
  }
  df_out[keep, , drop = FALSE]
}

s5_list <- list()
s5_list[[1]] <- eval_s5(A_V10, "① 주 분석 (2013–2025, 시대별 배경 + 2013이전 추세)")

pre13_sids <- A_V10$sid[A_V10$expo_pre2013]
cat(sprintf("  - 2013이전 일정 흡수량 재적합 (2013전 입사 %d명)...\n", length(pre13_sids)))
A_NOTREND   <- refit_sens_par(A_V10, D1325, "hist",  FALSE, pre13_sids)
s5_list[[2]] <- eval_s5(A_NOTREND, sprintf("② 2013년 이전 일정 흡수량 (추세 미반영, %d명)", length(pre13_sids)))

cat("  - 고용 이전 일정 배경 1.5 µg/dL 재적합...\n")
A_CONSTBG   <- refit_sens_par(A_V10, D1325, "const", TRUE)
s5_list[[3]] <- eval_s5(A_CONSTBG, "③ 고용 이전 일정 배경 1.5 µg/dL (유연휘발유 미반영)")

A_BOTHCONST <- refit_sens_par(A_CONSTBG, D1325, "const", FALSE, pre13_sids)
s5_list[[4]] <- eval_s5(A_BOTHCONST, "④ 2013이전 일정 흡수량 + 배경 1.5 일정")

# 기록 건수 / 전직 / 킬레이션 / 공변량 / 크레아티닌
s5_list[[5]] <- eval_s5(A_V10[A_V10$n_obs >= 2L, ], "⑤ 기록 건수 제한: ≥2건")
s5_list[[6]] <- eval_s5(A_V10[A_V10$n_obs >= 3L, ], "⑥ 기록 건수 제한: ≥3건")
s5_list[[7]] <- eval_s5(A_V10[A_V10$n_obs >= 4L, ], "⑦ 기록 건수 제한: ≥4건")
s5_list[[8]] <- eval_s5(A_V10[!A_V10$pre_hire_6m,  ], sprintf("⑧ 전직 노출 제외: 입사 6개월 전(%d명) 제외", sum(A_V10$pre_hire_6m)))
s5_list[[9]] <- eval_s5(A_V10[!A_V10$pre_hire_any, ], sprintf("⑨ 전직 노출 제외: 입사 전 기록 전원(%d명) 제외", sum(A_V10$pre_hire_any)))
# Exclusion of suspected chelation cases via de-identified dataset flag column
# (flag_chelation_susp: 2 = strong suspicion [n=2], 1 = possible suspicion [n=2], 0 = none)
if ("flag_chelation_susp" %in% names(A_V10)) {
  s5_list[[10]] <- eval_s5(A_V10[is.na(A_V10$flag_chelation_susp) | A_V10$flag_chelation_susp < 2L, ], "⑩ 킬레이션 강한 의심 2명 제외")
  s5_list[[11]] <- eval_s5(A_V10[is.na(A_V10$flag_chelation_susp) | A_V10$flag_chelation_susp < 1L, ], "⑪ 킬레이션 의심 전체 4명 제외")
} else {
  message("Note: flag_chelation_susp column not present in dataset; skipping suspected-chelation sensitivity rows.")
}

ep_cd_ln <- EP_NAG; ep_cd_ln$cov <- c(BMD_CVU, "ln_cd")
ep_cd_li <- EP_NAG; ep_cd_li$cov <- c(BMD_CVU, "b_cd")
ep_egfr  <- EP_NAG; ep_egfr$cov  <- c(BMD_CVU, "egfr_crcys", "s_cysc")
ep_for   <- EP_NAG; ep_for$cov   <- c(BMD_CVU, "foreign")
ep_raw   <- EP_NAG; ep_raw$var   <- "ln_nag_raw"
ep_nocr  <- EP_NAG; ep_nocr$cov  <- setdiff(BMD_CVU, c("ln_ucr"))

s5_list[[12]] <- eval_s5(A_V10, "⑫ + ln(혈중 Cd) 보정",                       ep_cd_ln, c(CORE_UR,"ln_cd"))
s5_list[[13]] <- eval_s5(A_V10, "⑬ + 혈중 Cd 선형 보정",                      ep_cd_li, c(CORE_UR,"b_cd"))
s5_list[[14]] <- eval_s5(A_V10, "⑭ + eGFR 및 시스타틴 C 동시 보정",          ep_egfr,  c(CORE_UR,"egfr_crcys","s_cysc"))
s5_list[[15]] <- eval_s5(A_V10, "⑮ + 외국 국적 공변량 보정",                 ep_for,   c(CORE_UR,"foreign"))
s5_list[[16]] <- eval_s5(A_V10, "⑯ 크레아티닌: ln(raw NAG)+ln(uCr) [동치]",   ep_raw,   CORE_UR)
s5_list[[17]] <- eval_s5(A_V10, "⑰ 크레아티닌: ln(NAG/Cr) 단독(ln uCr 제외)", ep_nocr,  setdiff(CORE_UR,"ln_ucr"))

# 외국인 공표국 배경 & 상한 배경
pub_nat_bg <- c("중국"=3.2, "베트남"=3.5, "태국"=2.8, "인도네시아"=3.4, "필리핀"=3.6,
                "네팔"=4.2, "방글라데시"=4.5, "스리랑카"=3.3, "미얀마"=3.8, "파키스탄"=5.1, "러시아"=2.9)
for_sids <- A_V10$sid[!is.na(A_V10$foreign) & A_V10$foreign == 1]
bg_pub <- list(); bg_cap <- list()
for (s in for_sids) {
  nt <- trimws(as.character(A_V10$nationality[match(s, A_V10$sid)]))
  if (nt %in% names(pub_nat_bg)) bg_pub[[s]] <- pub_nat_bg[[nt]]
  ob <- D1325$obs[[s]]
  if (!is.null(ob) && nrow(ob) > 0L) bg_cap[[s]] <- max(1.5, 0.80 * min(ob$y, na.rm = TRUE))
}
if (length(bg_pub) > 0L) {
  A_FPUB <- refit_sens_par(A_V10, D1325, "hist", TRUE, names(bg_pub), bg_pub, TRUE)
  s5_list[[length(s5_list)+1L]] <- eval_s5(A_FPUB, sprintf("⑱ 외국인 공표국 배경 적용 (%d명)", length(bg_pub)))
}
if (length(bg_cap) > 0L) {
  A_FCAP <- refit_sens_par(A_V10, D1325, "hist", TRUE, names(bg_cap), bg_cap, TRUE)
  s5_list[[length(s5_list)+1L]] <- eval_s5(A_FCAP, sprintf("⑲ 외국인 배경 상한(최소×0.8, %d명)", length(bg_cap)))
}

# [내부 참고 전용 — 원고 비수록] 2016–2025 구간 비교
cat("  - (내부 참고 전용) 2016–2025 구간 비교 재적합...\n")
A_1625_REF <- refit_sens_par(A_V10, D1625, "hist", TRUE)
s5_list[[length(s5_list)+1L]] <- eval_s5(A_1625_REF, "[내부참고·비수록] 2016–2025 제한 (시대배경+2013전 추세)")

sheet5_sens <- do.call(rbind, s5_list)
print(sheet5_sens[, c("시나리오","모형","n_BMD","Mundlak_p","BMDL","혈중납_35y","기준대비변화")])

# ── [Sheet 6] 공식 원전 2모형 8개 모수군 Known-Error Injection (±25%, ±50%) ───
cat("\n[9] 8개 구조 모수군 Known-Error Injection (±25%, ±50% 스트레스 테스트, 병렬)...\n")
set.seed(SEED)
qc32   <- cut(A_V10$bone_Lp, quantile(A_V10$bone_Lp, seq(0,1,0.25), na.rm=TRUE), include.lowest=TRUE)
pick32 <- unlist(lapply(split(seq_len(nrow(A_V10)), qc32), function(v) sample(v, min(8L, length(v)))))
sids32 <- A_V10$sid[pick32]
b0_Lp32 <- A_V10$bone_Lp[pick32]; b0_Of32 <- A_V10$bone_Of[pick32]

ke_jobs <- expand.grid(
  task = c("L_kbone","L_bspl","L_krbc","L_ucl","O_LEAD","O_BASE","O_BIND","O_C1"),
  dp   = c(-0.50, -0.25, +0.25, +0.50),
  stringsAsFactors = FALSE
)

cl_ke <- makeCluster(N_CORES)
ke_res <- tryCatch({
  clusterExport(cl_ke, c("D1325","sids32","b0_Lp32","b0_Of32","BGC_Lp","BGC_Of",
                         "kr_bg_blood_yr","pre2013_occ_ratio","bll_to_bg_intake","fit_one_v10",
                         "r0_Lp","r0_Of","rev0_Lp","rev0_Of","ke_jobs"),
                envir = environment())
  clusterEvalQ(cl_ke, {
    suppressPackageStartupMessages(library(deSolve))
    for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","11_pbpk_oflaherty","11b_oflaherty_fast","12_fit"))
      source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
  })

  parLapply(cl_ke, seq_len(nrow(ke_jobs)), function(k) {
  tk <- ke_jobs$task[k]; dp <- ke_jobs$dp[k]; mult <- 1.0 + dp
  is_L <- startsWith(tk, "L_")
  if (is_L) {
    p0 <- leg_P_plus
    lp <- if (tk == "L_kbone") list(k_cs = p0$k_cs*mult, k_ts = p0$k_ts*mult)
          else if (tk == "L_bspl") list(cs_pl = p0$cs_pl*mult, ts_pl = p0$ts_pl*mult)
          else if (tk == "L_krbc") list(k_rbc = p0$k_rbc*mult)
          else list(ucl = p0$ucl*mult)
    # 교란 모수 하의 배경 1.5 환산 곡선 근사 (bg15만 정확 재산출 후 비율 유지)
    bg15_p <- leg_bg_intake(1.5, 1, 70.0, 20.0, mode = "leggett_plus", params = lp)
    bgc_p  <- list(bll = BGC_Lp$bll, intake = BGC_Lp$intake * (bg15_p / BGC_Lp$bg15), bg15 = bg15_p)
    bp <- vapply(sids32, function(s) {
      r <- fit_one_v10("L","leggett_plus", D1325$P[[s]], D1325$obs[[s]], NULL, D1325$hct[[s]],
                       bgc_p, "hist", 1.5, TRUE, LP = lp, gs_tol = 4e-3, gs_max = 28L)
      if (is.null(r) || !isTRUE(r$identifiable)) NA_real_ else r$bone_tot
    }, numeric(1))
    rats <- bp / b0_Lp32
    rgm <- exp(mean(log(rats), na.rm=TRUE)); rgsd <- exp(sd(log(rats), na.rm=TRUE))
    bmdl_p <- r0_Lp$bmdl * rgm
    # 동일 교란 모수로 35년 역산
    m_r <- leggett_new(1, 70.0, AGE_START, params = lp, mode = "leggett_plus")
    g_r <- leg_bone_mass_g(m_r)
    ev <- function(It) {
      s <- leg_run_fast(m_r, function(t) if (t < 5*Y) bg15_p else It, 40*Y + 1, t_eval = c(0, 40*Y))
      list(bn = (sum(s[2,c("CS","CE","CV")])+sum(s[2,c("TS","TE","TV")]))/sum(g_r),
           bl = (s[2,"RBC"]+s[2,"PL"]+s[2,"PB"])/(m_r$blood_L*10))
    }
    lo <- 0.5; hi <- 1500.0
    for (it in 1:40) { mid <- sqrt(lo*hi); if (ev(mid)$bn < bmdl_p) lo <- mid else hi <- mid; if (hi/lo < 1.001) break }
    bpb_p <- ev(sqrt(lo*hi))$bl; ref_bpb <- rev0_Lp$bpb; mod_nm <- "Leggett+"
  } else {
    op <- if (tk == "O_LEAD") list(LEAD = of_P_orig$LEAD*mult)
          else if (tk == "O_BASE") list(BASE = of_P_orig$BASE*mult)
          else if (tk == "O_BIND") list(BIND = of_P_orig$BIND*mult)
          else list(C1 = of_P_orig$C1*mult)
    bg15_p <- of_bg_intake(1.5, 1, 70.0, 20.0, params = op)
    bgc_p  <- list(bll = BGC_Of$bll, intake = BGC_Of$intake * (bg15_p / BGC_Of$bg15), bg15 = bg15_p)
    bp <- vapply(sids32, function(s) {
      r <- fit_one_v10("O","leggett_plus", D1325$P[[s]], D1325$obs[[s]], NULL, D1325$hct[[s]],
                       bgc_p, "hist", 1.5, TRUE, of_params = op, gs_tol = 4e-3, gs_max = 28L)
      if (is.null(r) || !isTRUE(r$identifiable)) NA_real_ else r$bone_tot
    }, numeric(1))
    rats <- bp / b0_Of32
    rgm <- exp(mean(log(rats), na.rm=TRUE)); rgsd <- exp(sd(log(rats), na.rm=TRUE))
    bmdl_p <- r0_Of$bmdl * rgm
    m_r <- oflaherty_new(1, 70.0, AGE_START, params = op)
    g_r <- of_bone_mass_g(m_r)
    ev <- function(It) {
      s <- of_run_fast(m_r, function(t) if (t < 5*Y) bg15_p else It, 40*Y + 1, t_eval = c(0, 40*Y))
      list(bn = (sum(s[2, OF_CORT_COLS]) + s[2,"TRAB"]) / sum(g_r),
           bl = s[2,"BLOOD"] / (m_r$VBL * 10))
    }
    lo <- 0.5; hi <- 1500.0
    for (it in 1:40) { mid <- sqrt(lo*hi); if (ev(mid)$bn < bmdl_p) lo <- mid else hi <- mid; if (hi/lo < 1.001) break }
    bpb_p <- ev(sqrt(lo*hi))$bl; ref_bpb <- rev0_Of$bpb; mod_nm <- "O'Flaherty 2000"
  }
  data.frame(모형 = mod_nm, 모수군 = tk, 교란 = sprintf("%+.0f%%", 100*dp),
             뼈배수_GM = round(rgm, 4), 개인간_GSD = round(rgsd, 4),
             BMDL_변화pct = round(100*(rgm - 1), 2),
             폐루프_35y_BPb = round(bpb_p, 2),
             폐루프_BPb_변화pct = round(100*(bpb_p/ref_bpb - 1), 2), stringsAsFactors = FALSE)
  })
}, finally = try(stopCluster(cl_ke), silent = TRUE))
sheet6_ke <- do.call(rbind, ke_res)
print(sheet6_ke)

# ── [Sheet 7] 재현성 세션 정보 동결 ──────────────────────────────────────────
pkg_chk <- c("deSolve","nlme","sandwich","lmtest","clubSandwich","openxlsx","ggplot2")
sheet7_sess <- data.frame(
  항목 = c("Run_Timestamp","R_version","Platform","Seed","NBOOT","Fit_Window",
           "Pre2013_Trend","PreEmp_BG","BG15_Lplus","BG15_OF2000","BG15_L1993",
           paste0("pkg_", pkg_chk)),
  값 = c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), R.version.string, R.version$platform,
         as.character(SEED), as.character(NBOOT), "2013-2025 (2026 held-out)",
         "2000<=:2.59, 2005:1.65, 2011:1.26, 2013+:1.00",
         "1985-2025 KR historical (Oh 2017, Seo 2021, KoNEHS4) via nonlinear 8-pt equilibrium spline",
         sprintf("%.4f", BGC_Lp$bg15), sprintf("%.4f", BGC_Of$bg15), sprintf("%.4f", BGC_L93$bg15),
         sapply(pkg_chk, function(p) if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "NA")),
  stringsAsFactors = FALSE
)

# ── 저장 ─────────────────────────────────────────────────────────────────────
wb <- createWorkbook()
sheets_all <- list(
  "0_대상자흐름_및_Table1"        = sheet0_t1,
  "1_2026시간분리검증_및_Kim2007" = sheet1_val,
  "2_Table2_Mundlak_CR2_WCB"      = sheet2_t2,
  "3_현재BPb_조건부동시모형"      = sheet3_cond,
  "4_Table3_BMD_역산_BMR_Boot"    = sheet4_bmd,
  "5_다차원민감도_통합"           = sheet5_sens,
  "6_KnownError_8모수군"          = sheet6_ke,
  "7_재현성_세션정보"             = sheet7_sess
)
for (sn in names(sheets_all)) {
  addWorksheet(wb, sn)
  if (is.data.frame(sheets_all[[sn]]) && nrow(sheets_all[[sn]]) > 0L) writeData(wb, sn, sheets_all[[sn]])
}
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
cat(sprintf("\n[완료] EHP_01 종료 (총 %.1f초)!\n  - %s\n  - %s\n  - %s\n",
            as.numeric(difftime(Sys.time(), t_all0, units = "secs")),
            OUT_CACHE, OUT_DS_V10, OUT_XLSX))
