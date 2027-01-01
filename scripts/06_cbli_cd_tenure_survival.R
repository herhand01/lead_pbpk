# ==============================================================================
# EHP_06_v13_CBLI_업종_근속검증.R
#   EHP v12 국제 심사자 보고서(Major 1, 5, 6, 7) 대응 — 초경량 최종 검증 스크립트
#
#   [사전 조건] EHP_01 실행 완료 (기존 v10 캐시 재사용; ODE 개인 재적합 없음)
#     - data/analysis_dataset_ehp_v10.csv
#     - data/surveillance_history_2013_2025.csv
#     - data/cohort_baseline.csv
#     - intermediate/pbpk_refit_2013_2025_3models.csv
#
#   [수행 항목 — 국제 심사자 핵심 요구 4종]
#     1) [Major 1] CBLI(누적 혈중 납 지수) 3종 vs. PBPK 재구성 뼈 중 납 3모형 전면 비교
#        - CBLI_obs    : 2013–2025 관측구간 순수 사다리꼴 적분 (µg/dL·yr)
#        - CBLI_career : 노출 시작일~조사일 경력 전체 사다리꼴 적분 (µg/dL·yr)
#        - CBLI_hist   : 2013년 이전 전국 추세 배수 반영 경력 전체 적분 (µg/dL·yr)
#        -> 상관행렬(log r, Spearman ρ), 16개 사업장 Mundlak/CR2/WCB, 1-SD BMDL → 35년 등가 BPb
#     2) [Major 5] 4개 업종별 혈중 Cd 분포(Kruskal-Wallis 검정) + (참고) 축전지/비축전지 층화
#        -> 전 사업장 Cd 미사용 사실의 생체지표 입증 (2차 제련 RECYC 혈중 Cd 최저 확인)
#     3) [Major 6] 근속(tenure_yr / ln(tenure+0.5)) 보정 민감도 분석 (VIF, Mundlak, CR2/WCB, BMDL)
#     4) [Major 7] 근속 5구간별 과거 BPb 추이(최초·평균·최대)·입사연도·전직기록 비율 진단
#
#   [출력 파일]
#     - outputs/06_cbli_cd_tenure_survival.xlsx (6개 시트)
#
#   예상 소요 시간: 약 15–25초
# ==============================================================================

# Portable working-directory check (run from the repository root containing R/)
if (!dir.exists("R")) {
  stop("Please set your working directory to the repository root (folder containing R/).")
}
t0 <- Sys.time()

HISTORY_PATH <- "data/surveillance_history_2013_2025.csv"
BASE_PATH    <- "data/cohort_baseline.csv"
DS_V10_PATH  <- "data/analysis_dataset_ehp_v10.csv"
CACHE_V10    <- "intermediate/pbpk_refit_2013_2025_3models.csv"
OUT_XLSX     <- "outputs/06_cbli_cd_tenure_survival.xlsx"

NBOOT <- 1000L
N_WCB <- 2000L
SEED  <- 20261017L

pkgs <- c("deSolve", "openxlsx", "sandwich", "lmtest", "clubSandwich")
miss_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs)) stop("Missing required R packages: ", paste(miss_pkgs, collapse = ", "), ". Please install them manually before running this script.")
has_club <- requireNamespace("clubSandwich", quietly = TRUE)

suppressPackageStartupMessages({
  library(deSolve); library(openxlsx); library(sandwich); library(lmtest)
})

for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
            "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit",
            "15_data", "16_regression", "20_bmd_engine", "21_bmd", "30_reverse_dosimetry")) {
  fp <- file.path("R", paste0(f, ".R"))
  if (file.exists(fp)) source(fp, encoding = "UTF-8")
}
if (!exists("lstsq")) lstsq <- function(Z, y) as.numeric(.pinv(Z) %*% y)

for (fp in c(HISTORY_PATH, BASE_PATH, DS_V10_PATH, CACHE_V10)) {
  if (!file.exists(fp)) stop(paste("필수 파일 미발견:", fp))
}
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

cat("=== EHP_06 v13 CBLI · 업종별 Cd · 근속 보정 · 생존편향 진단 시작 ===\n")

# ── 0. 공통 정전 배경·역산·추세·군집추론 함수 ────────────────────────────────
pre2013_occ_ratio <- function(cal_yr) {
  yrs_r <- c(1950, 2000, 2005, 2011, 2013, 2035)
  val_r <- c(2.59, 2.59, 1.65, 1.26, 1.00, 1.00)
  exp(approx(yrs_r, log(val_r), xout = pmin(pmax(cal_yr, 1950), 2035))$y)
}

BG_Lp  <- leg_bg_intake(1.5, sex = 1, weight = 70.0, yrs = 20.0, mode = "leggett_plus")
BG_L93 <- leg_bg_intake(1.5, sex = 1, weight = 70.0, yrs = 20.0, mode = "leggett_1993")
BG_Of  <- of_bg_intake(1.5,  sex = 1, weight = 70.0, yrs = 20.0)

rev_canonical <- function(kind, bmdl_val, mode_L = "leggett_plus") {
  if (is.na(bmdl_val) || !is.finite(bmdl_val) || bmdl_val <= 0) {
    return(list(I = NA_real_, bpb = NA_real_))
  }
  if (kind == "L") {
    options(leggett_mode = mode_L)
    BG[["L"]] <<- if (mode_L == "leggett_plus") BG_Lp else BG_L93
  } else {
    BG[["O"]] <<- BG_Of
  }
  r_iv <- rev_intake_for(kind, bmdl_val, "bone", yrs_exposed = 35.0,
                         hire_age = 25.0, sex = 1, wt = 70.0, lo = 0.5, hi = 3000.0)
  if (!identical(r_iv$status, "ok")) {
    r_iv <- rev_intake_for(kind, bmdl_val, "bone", yrs_exposed = 35.0,
                           hire_age = 25.0, sex = 1, wt = 70.0, lo = 0.05, hi = 25000.0)
  }
  bv <- rev_blood_at(kind, r_iv$I, yrs_exposed = 35.0, hire_age = 25.0, sex = 1, wt = 70.0)
  list(I = as.numeric(r_iv$I), bpb = as.numeric(bv))
}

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
    wg <- sample(c(-1, 1), G, TRUE)
    db[[yv]] <- y0 + e0 * wg[gi]
    ts[b] <- get_t(lm(f_full, data = db))
  }
  mean(abs(ts) >= abs(t0), na.rm = TRUE)
}

eval_within_cluster <- function(D_in, yv, xv, covs, minn = 4L) {
  cnt <- table(D_in$site)
  k <- !is.na(D_in[[yv]]) & !is.na(D_in[[xv]]) & !is.na(D_in$site)
  for (cc in covs) k <- k & !is.na(D_in[[cc]])
  k <- k & (as.integer(cnt[D_in$site]) >= minn) & !is.na(cnt[D_in$site])
  df <- D_in[k, , drop = FALSE]
  if (nrow(df) < 35L || length(unique(df$site)) < 3L) {
    return(list(n = nrow(df), nsite = length(unique(df$site)),
                beta = NA_real_, ci = "", fe_p = NA_real_, cr2_p = NA_real_, wcb_p = NA_real_))
  }
  df$site_f <- factor(df$site)
  sc <- diff(quantile(df[[xv]], c(0.25, 0.75), names = FALSE)) / sd(df[[yv]])
  ff <- lm(as.formula(paste(yv, "~", xv, "+", paste(covs, collapse = " + "), "+ site_f")), data = df)
  sm <- summary(ff)$coefficients[xv, ]
  b_sd <- unname(sm["Estimate"]) * sc
  se_fe <- unname(sm["Std. Error"]) * sc
  fe_p <- unname(sm["Pr(>|t|)"])
  ci_str <- sprintf("%+.3f, %+.3f", b_sd - 1.96 * se_fe, b_sd + 1.96 * se_fe)
  cr2_p <- NA_real_
  if (has_club && nlevels(df$site_f) >= 4L) {
    rx <- tryCatch(clubSandwich::coef_test(ff, vcov = "CR2", cluster = df$site_f, test = "Satterthwaite"),
                   error = function(e) NULL)
    if (!is.null(rx) && xv %in% rownames(rx)) cr2_p <- rx[xv, "p_Satt"]
  }
  wp <- tryCatch(wcb_p(df, yv, xv, covs, N_WCB, SEED), error = function(e) NA_real_)
  list(n = nrow(df), nsite = nlevels(df$site_f), beta = b_sd, ci = ci_str,
       fe_p = fe_p, cr2_p = cr2_p, wcb_p = wp)
}

# 데이터 적재
D1325   <- fit_load(HISTORY_PATH, BASE_PATH, fit_min = 2013L, fit_max = 2025L)
FIT_ALL <- read.csv(CACHE_V10, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
FIT_OK  <- FIT_ALL[FIT_ALL$identifiable, , drop = FALSE]
A_ALL   <- core_load(DS_V10_PATH, analysis_only = FALSE)
A_V10   <- A_ALL[A_ALL$pbpk_basis == "fit", , drop = FALSE]

ix_f <- match(A_V10$sid, FIT_OK$sid)
for (cn in c("I_Lp", "I_Of", "pre_hire_any", "pre_hire_6m")) {
  if (cn %in% names(FIT_OK)) A_V10[[cn]] <- FIT_OK[[cn]][ix_f]
}

# ==============================================================================
# [Part 1] Major 1: CBLI 3종 산출 및 PBPK 뼈 중 납 3모형과 전면 비교
# ==============================================================================
cat("\n=== [1] Major 1: CBLI 3종 vs. PBPK 뼈 중 납 3모형 전면 비교 ===\n")

to_cal_yr <- function(dt) {
  as.numeric(format(dt, "%Y")) + (as.numeric(format(dt, "%j")) - 1.0) / 365.25
}

calc_cbli_one <- function(s) {
  p  <- D1325$P[[s]]
  ob <- D1325$obs[[s]]
  if (is.null(p) || is.null(ob) || nrow(ob) < 1L) {
    return(c(cbli_obs = NA_real_, cbli_career = NA_real_, cbli_hist = NA_real_,
             hx_first = NA_real_, hx_mean = NA_real_, hx_max = NA_real_, hire_yr = NA_real_))
  }
  ob <- ob[order(ob$d), , drop = FALSE]
  dts <- ob$d; y <- ob$y; n <- nrow(ob)
  t_sv <- if (!is.na(p$survey)) p$survey else dts[n]
  t_ex <- min(p$hire, dts[1])

  # (A) CBLI_obs: 2013–2025 관측구간 순수 사다리꼴 적분 (단일 기록자는 y * 1.0 yr)
  if (n >= 2L) {
    dy <- as.numeric(diff(dts)) / 365.25
    c_obs <- sum(0.5 * (y[-n] + y[-1L]) * dy)
  } else {
    c_obs <- y[1L] * 1.0
  }

  # (B) CBLI_career: 노출 시작일(t_ex) ~ 조사일(t_sv) 경력 전체 사다리꼴 적분
  dt_pre  <- max(0.0, as.numeric(dts[1L] - t_ex) / 365.25)
  dt_post <- max(0.0, as.numeric(t_sv - dts[n]) / 365.25)
  c_inner <- if (n >= 2L) sum(0.5 * (y[-n] + y[-1L]) * (as.numeric(diff(dts)) / 365.25)) else 0.0
  c_car   <- dt_pre * y[1L] + c_inner + dt_post * y[n]
  if (c_car <= 0) c_car <- y[1L] * 0.25

  # (C) CBLI_hist: 경력 전체 + 2013년 이전 구간에 전국 노출 추세 배수(pre2013_occ_ratio) 일관 적용
  #     관측 최초일(dts[1]) 이전 미관측 구간을 30일 단위로 수치 적분
  c_pre_hist <- 0.0
  if (dt_pre > 0) {
    y_start <- to_cal_yr(t_ex)
    y_first <- to_cal_yr(dts[1L])
    grid_yr <- seq(y_start, y_first, length.out = max(2L, ceiling(dt_pre * 12) + 1L))
    mids    <- 0.5 * (grid_yr[-length(grid_yr)] + grid_yr[-1L])
    r_ref   <- pre2013_occ_ratio(y_first)
    # dts[1] 이전 연도의 상대 추세 배수 (2013년 이후는 1.0)
    mults   <- pre2013_occ_ratio(mids) / r_ref
    c_pre_hist <- sum(y[1L] * mults * diff(grid_yr))
  }
  c_hist <- c_pre_hist + c_inner + dt_post * y[n]
  if (c_hist <= 0) c_hist <- y[1L] * 0.25

  c(cbli_obs = c_obs, cbli_career = c_car, cbli_hist = c_hist,
    hx_first = y[1L], hx_mean = exp(mean(log(y))), hx_max = max(y),
    hire_yr = as.numeric(format(p$hire, "%Y")))
}

cbli_mat <- t(vapply(A_V10$sid, calc_cbli_one, numeric(7L)))
for (cn in colnames(cbli_mat)) A_V10[[cn]] <- cbli_mat[, cn]

EP_NAG <- list(id = "nag", name = "ln NAG", var = "ln_nag", kind = "cont", adv = "up",
               bmr = list("sd", 0.5), bmr2 = list("sd", 1.0), cov = BMD_CVU,
               bmr_txt = "0.5 SD", bmr2_txt = "1 SD")

# 6개 노출지표 (PBPK 3 + CBLI 3) 전면 대조표
exp_specs <- list(
  list("bone_Lp",     "Leggett+ Bone Pb (µg/g)",              "L", "leggett_plus"),
  list("bone_Of",     "O'Flaherty/Sweeney Bone Pb (µg/g)",    "O", ""),
  list("bone_L93",    "Leggett 1993 Bone Pb (µg/g)",          "L", "leggett_1993"),
  list("cbli_obs",    "CBLI_obs (2013–2025 관측, µg/dL·yr)",  "C", ""),
  list("cbli_career", "CBLI_career (경력 전체, µg/dL·yr)",    "C", ""),
  list("cbli_hist",   "CBLI_hist (2013이전 추세, µg/dL·yr)",  "C", "")
)

tab1a_cbli <- do.call(rbind, lapply(exp_specs, function(sp) {
  xv <- sp[[1]]; lbl <- sp[[2]]; kd <- sp[[3]]; ml <- sp[[4]]
  v  <- A_V10[[xv]]
  gm <- exp(mean(log(v[v > 0]))); gsd <- exp(sd(log(v[v > 0])))
  iq <- diff(quantile(v, c(0.25, 0.75), names = FALSE))

  w  <- eval_within_cluster(A_V10, "ln_nag", xv, CORE_UR)
  ex <- list(id = xv, name = lbl, var = xv, restrict = "fit")
  rb <- bmd_one(A_V10, EP_NAG, ex, "bmr2", nboot = NBOOT, seed = SEED)
  S  <- bmd_subset(A_V10, EP_NAG, ex)
  f0 <- fit_cont(S$d, S$y, S$X, rb$shape)

  if (kd %in% c("L", "O")) {
    rv <- rev_canonical(kd, rb$bmdl, ml)
    bpb35 <- rv$bpb
    bpb_note <- "동일 모형 PBPK 35년 역산"
  } else {
    bpb35 <- rb$bmdl / 35.0
    bpb_note <- "단순 선형 나눗셈 (BMDL ÷ 35년)"
  }

  r_lp <- cor(log(A_V10$bone_Lp), log(v))
  r_of <- cor(log(A_V10$bone_Of), log(v))

  data.frame(
    노출지표 = lbl,
    GM_GSD = sprintf("%.2f (%.2f)", gm, gsd),
    IQR = round(iq, 2),
    log_r_Leggett = round(r_lp, 3),
    log_r_OFlaherty = round(r_of, 3),
    n_Mundlak = w$n,
    사업장내_beta = round(w$beta, 4),
    사업장내_95CI = w$ci,
    FE_p = signif(w$fe_p, 3),
    CR2_p = signif(w$cr2_p, 3),
    WCB_p = signif(w$wcb_p, 3),
    n_BMD = rb$n,
    AIC최적모형 = rb$shape,
    잔차SD = round(f0$sigma, 4),
    BMD_1SD = round(rb$bmd, 3),
    BMDL_1SD = round(rb$bmdl, 3),
    BMDU_1SD = round(rb$bmdu, 3),
    등가35년_BPb = round(bpb35, 2),
    환산방식 = bpb_note,
    stringsAsFactors = FALSE
  )
}))

# 상관행렬 (Log-Pearson r & Spearman rho)
vars6 <- c("bone_Lp", "bone_Of", "bone_L93", "cbli_obs", "cbli_career", "cbli_hist", "pbb", "tenure_yr")
ok_c  <- complete.cases(A_V10[, vars6]) & A_V10$pbb > 0 & A_V10$tenure_yr >= 0
M_log <- cbind(log(A_V10[ok_c, vars6[1:7]]), tenure_yr = A_V10$tenure_yr[ok_c])
tab1b_corr <- data.frame(
  변수 = vars6,
  round(cor(M_log, method = "pearson"), 3),
  check.names = FALSE, stringsAsFactors = FALSE
)
tab1b_spear <- data.frame(
  변수 = paste0(vars6, " (Spearman)"),
  round(cor(A_V10[ok_c, vars6], method = "spearman"), 3),
  check.names = FALSE, stringsAsFactors = FALSE
)
tab1b_corr_all <- rbind(tab1b_corr, tab1b_spear)

print(tab1a_cbli[, c("노출지표","log_r_Leggett","log_r_OFlaherty","사업장내_beta","CR2_p","WCB_p","BMDL_1SD","등가35년_BPb")])
print(tab1b_corr[, c("변수","bone_Lp","bone_Of","cbli_obs","cbli_career","cbli_hist","tenure_yr")])

# ==============================================================================
# [Part 2] Major 5: 4개 업종별 혈중 Cd 분포(전 사업장 Cd 미사용 입증) + 참고 업종층화
# ==============================================================================
cat("\n=== [2] Major 5: 4개 업종별 혈중 Cd 분포 & 참고 업종 층화 ===\n")

ind_order <- c("BATT", "RECYC", "FOUND", "REDLD")
ind_names <- c(BATT = "납축전지 제조 (BATT)", RECYC = "폐축전지 재생연·2차 제련 (RECYC)",
               FOUND = "주조 (FOUND)", REDLD = "광명단·산화연 제조 (REDLD)")
cd_ok <- A_ALL[!is.na(A_ALL$b_cd) & A_ALL$b_cd > 0, , drop = FALSE]
kw_cd <- kruskal.test(b_cd ~ factor(industry), data = cd_ok)

tab2a_cd <- do.call(rbind, lapply(c(ind_order, "ALL"), function(ind) {
  sub <- if (ind == "ALL") cd_ok else cd_ok[cd_ok$industry == ind, , drop = FALSE]
  v   <- sub$b_cd
  qs  <- quantile(v, c(0.25, 0.50, 0.75, 0.95), names = FALSE)
  data.frame(
    업종 = if (ind == "ALL") "전체 (18개 사업장, Cd 공정 미사용)" else ind_names[[ind]],
    n = length(v),
    혈중Cd_GM = round(exp(mean(log(v))), 3),
    GSD = round(exp(sd(log(v))), 3),
    중앙값_IQR = sprintf("%.3f (%.3f–%.3f)", qs[2], qs[1], qs[3]),
    P95 = round(qs[4], 3),
    최대값 = round(max(v), 3),
    BEI_5이상_n = sprintf("%d (%.1f%%)", sum(v >= 5.0), 100 * mean(v >= 5.0)),
    Kruskal_Wallis_p = if (ind == "ALL") sprintf("%.4f (4업종 간)", kw_cd$p.value) else "",
    stringsAsFactors = FALSE
  )
}))
print(tab2a_cd)

# 참고: 일반 업종 이질성 점검 (납축전지 단독 vs 비축전지)
run_ind_sub <- function(D_sub, grp_lbl) {
  do.call(rbind, lapply(list(list("bone_Lp","Leggett+","L","leggett_plus"),
                             list("bone_Of","O'Flaherty/Sweeney","O","")), function(sp) {
    xv <- sp[[1]]; mlbl <- sp[[2]]; kd <- sp[[3]]; ml <- sp[[4]]
    w  <- eval_within_cluster(D_sub, "ln_nag", xv, CORE_UR)
    ex <- list(id = xv, name = mlbl, var = xv, restrict = "fit")
    rb <- tryCatch(bmd_one(D_sub, EP_NAG, ex, "bmr2", nboot = NBOOT, seed = SEED), error = function(e) NULL)
    bmd_v <- if (!is.null(rb)) rb$bmd else NA_real_
    bmdl_v <- if (!is.null(rb)) rb$bmdl else NA_real_
    n_b <- if (!is.null(rb)) rb$n else NA_integer_
    rv <- rev_canonical(kd, bmdl_v, ml)
    data.frame(업종하위군 = grp_lbl, 모형 = mlbl, n_Mund = w$n, 사업장수 = w$nsite,
               사업장내_beta = round(w$beta, 4), FE_p = signif(w$fe_p, 3),
               CR2_p = signif(w$cr2_p, 3), WCB_p = signif(w$wcb_p, 3),
               n_BMD = n_b, BMD = round(bmd_v, 3), BMDL = round(bmdl_v, 3),
               등가35년_BPb = round(rv$bpb, 2), stringsAsFactors = FALSE)
  }))
}
tab2b_ind <- rbind(
  run_ind_sub(A_V10, "전체 4업종 (주 분석)"),
  run_ind_sub(A_V10[A_V10$industry == "BATT", , drop = FALSE], "납축전지 제조 단독 (BATT)"),
  run_ind_sub(A_V10[A_V10$industry != "BATT", , drop = FALSE], "비축전지 3업종 통합 (RECYC+FOUND+REDLD)")
)
print(tab2b_ind)

# ==============================================================================
# [Part 3] Major 6: 근속(tenure_yr 및 ln(tenure+0.5)) 보정 민감도 분석
# ==============================================================================
cat("\n=== [3] Major 6: 근속 보정 민감도 분석 (VIF, Mundlak/CR2/WCB, BMDL) ===\n")

A_V10$ln_tenure <- log(pmax(A_V10$tenure_yr, 0) + 0.5)

run_tenure_sens <- function(xv, mlbl, kd, ml) {
  specs_t <- list(
    list("① 기본 모형 (근속 미보정, 주 분석)",           CORE_UR,                      BMD_CVU),
    list("② + 근속 선형 보정 (+ tenure_yr)",            c(CORE_UR, "tenure_yr"),      c(BMD_CVU, "tenure_yr")),
    list("③ + 근속 로그 보정 (+ ln[tenure + 0.5])",     c(CORE_UR, "ln_tenure"),      c(BMD_CVU, "ln_tenure"))
  )
  do.call(rbind, lapply(specs_t, function(st) {
    slbl <- st[[1]]; cov_m <- st[[2]]; cov_b <- st[[3]]
    w <- eval_within_cluster(A_V10, "ln_nag", xv, cov_m)

    # Within-site VIF (n=275, 16 sites with n>=4, site-demeaned) & pooled VIF (n=280)
    k_ok <- !is.na(A_V10$ln_nag) & !is.na(A_V10[[xv]])
    for (cc in cov_b) k_ok <- k_ok & !is.na(A_V10[[cc]])
    df_b <- A_V10[k_ok, , drop = FALSE]
    r_ten <- cor(df_b[[xv]], df_b$tenure_yr)
    cnt_s <- table(A_V10$site)
    k_wi  <- k_ok & !is.na(A_V10$site) & (as.integer(cnt_s[A_V10$site]) >= 4L)
    df_w  <- A_V10[k_wi, , drop = FALSE]; df_w$site_f <- factor(df_w$site)
    fx_wi <- resid(lm(as.formula(paste(xv, "~ site_f")), data = df_w))
    Zc_wi <- sapply(cov_b, function(cc) resid(lm(as.formula(paste(cc, "~ site_f")), data = df_w)))
    vif_x <- 1.0 / max(1.0 - summary(lm(fx_wi ~ Zc_wi))$r.squared, 1e-6)

    ep_t <- EP_NAG; ep_t$cov <- cov_b
    ex_t <- list(id = xv, name = mlbl, var = xv, restrict = "fit")
    rb   <- bmd_one(A_V10, ep_t, ex_t, "bmr2", nboot = NBOOT, seed = SEED)
    if (kd %in% c("L", "O")) {
      bpb35 <- rev_canonical(kd, rb$bmdl, ml)$bpb
    } else {
      bpb35 <- rb$bmdl / 35.0
    }

    data.frame(
      노출지표 = mlbl, 보정시나리오 = slbl,
      근속상관_r = round(r_ten, 3), 노출_VIF = round(vif_x, 2),
      n_Mund = w$n, 사업장내_beta = round(w$beta, 4), 사업장내_95CI = w$ci,
      FE_p = signif(w$fe_p, 3), CR2_p = signif(w$cr2_p, 3), WCB_p = signif(w$wcb_p, 3),
      n_BMD = rb$n, BMD = round(rb$bmd, 3), BMDL = round(rb$bmdl, 3),
      등가35년_BPb = round(bpb35, 2), stringsAsFactors = FALSE
    )
  }))
}

tab3_tenure <- rbind(
  run_tenure_sens("bone_Lp",     "Leggett+",           "L", "leggett_plus"),
  run_tenure_sens("bone_Of",     "O'Flaherty/Sweeney", "O", ""),
  run_tenure_sens("bone_L93",    "Leggett 1993",       "L", "leggett_1993"),
  run_tenure_sens("cbli_career", "CBLI_career",        "C", "")
)
print(tab3_tenure[, c("노출지표","보정시나리오","근속상관_r","노출_VIF","사업장내_beta","CR2_p","WCB_p","BMDL","등가35년_BPb")])

# ==============================================================================
# [Part 4] Major 7: 근속 5구간별 과거 BPb 추이 · 입사연도 · 전직기록 비율 진단
# ==============================================================================
cat("\n=== [4] Major 7: 근속 5구간별 과거 BPb 추이 및 건강근로자 생존편향 진단 ===\n")

ten_brks <- list(c(-1, 3), c(3, 7), c(7, 12), c(12, 20), c(20, 1e9))
ten_lbls <- c("<3 years", "3 to <7 years", "7 to <12 years", "12 to <20 years", ">=20 years")

gm_pos <- function(x) { x <- x[is.finite(x) & x > 0]; if (!length(x)) NA_real_ else exp(mean(log(x))) }

tab4_surv <- do.call(rbind, lapply(seq_along(ten_brks), function(i) {
  lo <- ten_brks[[i]][1]; hi <- ten_brks[[i]][2]
  s_all <- A_ALL[!is.na(A_ALL$tenure_yr) & A_ALL$tenure_yr >= lo & A_ALL$tenure_yr < hi, , drop = FALSE]
  s_fit <- A_V10[!is.na(A_V10$tenure_yr) & A_V10$tenure_yr >= lo & A_V10$tenure_yr < hi, , drop = FALSE]
  hy <- s_fit$hire_yr[is.finite(s_fit$hire_yr)]
  hq <- if (length(hy)) quantile(hy, c(0.25, 0.50, 0.75), names = FALSE) else c(NA, NA, NA)
  data.frame(
    근속구간 = ten_lbls[i],
    n_전체 = nrow(s_all),
    n_PBPK = nrow(s_fit),
    입사연도_중앙_IQR = sprintf("%.0f (%.0f–%.0f)", hq[2], hq[1], hq[3]),
    연구2026_BPb_GM = round(gm_pos(s_all$pbb), 2),
    검진최초_BPb_GM = round(gm_pos(s_fit$hx_first), 2),
    검진개인평균_BPb_GM = round(gm_pos(s_fit$hx_mean), 2),
    검진개인최대_BPb_GM = round(gm_pos(s_fit$hx_max), 2),
    적합흡수량_I_Lp_GM = round(gm_pos(s_fit$I_Lp), 2),
    CBLI_career_GM = round(gm_pos(s_fit$cbli_career), 1),
    Leggett뼈납_GM = round(gm_pos(s_fit$bone_Lp), 2),
    OFlaherty뼈납_GM = round(gm_pos(s_fit$bone_Of), 2),
    전직기록보유율_pct = round(100 * mean(as.logical(s_fit$pre_hire_any), na.rm = TRUE), 1),
    stringsAsFactors = FALSE
  )
}))
print(tab4_surv)

# 엑셀 저장
wb <- createWorkbook()
sheets_v13 <- list(
  "1a_CBLI_대_뼈납_전면비교"     = tab1a_cbli,
  "1b_CBLI_뼈납_상관행렬"        = tab1b_corr_all,
  "2a_업종별_혈중Cd_분포"        = tab2a_cd,
  "2b_업종층화_참고민감도"       = tab2b_ind,
  "3_근속보정_민감도"            = tab3_tenure,
  "4_근속구간별_과거BPb_생존진단"= tab4_surv
)
for (sn in names(sheets_v13)) { addWorksheet(wb, sn); writeData(wb, sn, sheets_v13[[sn]]) }
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)

cat(sprintf("\n[완료] EHP_06 종료 (총 %.1f초)!\n  - %s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), OUT_XLSX))
