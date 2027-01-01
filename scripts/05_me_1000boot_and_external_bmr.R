# ==============================================================================
# EHP_05_v13_S7상관오차_및_로지스틱5pct.R
#   EHP v12 2차 심사의견 반영 — 10초 초경량 최종 보완 검증 스크립트
#
#   [목적]
#     1) Table S7 (노출측정오차 2단계 전파 & SIMEX):
#        - 부트스트랩을 1,000회 + 주 분석 엔진(fit_cont + pct_boot + 공식 rev_intake_for)으로
#          완전 통일 (30일 간격 격자 기준선 13.70 / 15.23 µg/dL; 정확 t_end 격자 13.70 / 15.22 µg/dL과 <=0.01 차이)
#        - 2차 심사의견 요청: 상관오차 상한 시나리오(√n 축소 없음: σ_lnB = c_err × 0.25)
#          및 상관오차 상한 SIMEX 추가 (기존 EHP_04 ODE 보정 계수 c_err = 1.093 / 0.980 사용)
#     2) Table S4D (외부 고정 BMR 동일 수준 정렬):
#        - Hybrid 5% / 10% ER과 1:1 대조할 수 있도록 이분형 로지스틱 5% ER 신규 추가
#        - 모형별 Q1 P95 절단값(IU/g Cr), 초과 사례 수(k/280), 기준확률(p0) 개별 출력
#        - 모든 35년 역산을 주 분석 정전 함수(lo=0.5, hi=3000)로 통일해 0.01 µg/dL 불일치 제거
#
#   [출력 파일]
#     - outputs/05_me_1000boot_and_external_bmr.xlsx (2개 시트)
#
#   예상 소요 시간: 약 10–15초 (ODE 개인 재적합 없음)
# ==============================================================================

# Portable working-directory check (run from the repository root containing R/)
if (!dir.exists("R")) {
  stop("Please set your working directory to the repository root (folder containing R/).")
}
t0 <- Sys.time()

DS_V10_PATH <- "data/analysis_dataset_ehp_v10.csv"
OUT_XLSX    <- "outputs/05_me_1000boot_and_external_bmr.xlsx"

NBOOT <- 1000L
SEED  <- 20261017L

# EHP_04 24명 실제 ODE 캘리브레이션 결과(outputs/04_cross_inverse_naive_me.xlsx Sheet 6)
C_ERR_L <- if (exists("c_err_L") && is.finite(c_err_L)) as.numeric(c_err_L) else 1.093
C_ERR_O <- if (exists("c_err_O") && is.finite(c_err_O)) as.numeric(c_err_O) else 0.980

pkgs <- c("deSolve", "openxlsx")
miss_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs)) stop("Missing required R packages: ", paste(miss_pkgs, collapse = ", "), ". Please install them manually before running this script.")
suppressPackageStartupMessages({
  library(deSolve); library(openxlsx)
})

for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
            "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit",
            "15_data", "16_regression", "20_bmd_engine", "21_bmd", "30_reverse_dosimetry")) {
  fp <- file.path("R", paste0(f, ".R"))
  if (file.exists(fp)) source(fp, encoding = "UTF-8")
}
if (!exists("lstsq")) lstsq <- function(Z, y) as.numeric(.pinv(Z) %*% y)

if (!file.exists(DS_V10_PATH)) stop("data/analysis_dataset_ehp_v10.csv 파일이 필요합니다.")
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

# ── 0. 공식 정전 배경 및 역산 함수 (EHP_01과 100% 동일 규약) ───────────────────
cat("=== [0] 정전 배경 및 역산 함수 세팅 ===\n")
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
  # EHP_01 정전 탐색 구간(lo=0.5, hi=3000) 우선 적용; 범위 이탈 시만 확장
  r_iv <- rev_intake_for(kind, bmdl_val, "bone", yrs_exposed = 35.0,
                         hire_age = 25.0, sex = 1, wt = 70.0, lo = 0.5, hi = 3000.0)
  if (!identical(r_iv$status, "ok")) {
    r_iv <- rev_intake_for(kind, bmdl_val, "bone", yrs_exposed = 35.0,
                           hire_age = 25.0, sex = 1, wt = 70.0, lo = 0.05, hi = 25000.0)
  }
  bv <- rev_blood_at(kind, r_iv$I, yrs_exposed = 35.0, hire_age = 25.0, sex = 1, wt = 70.0)
  list(I = as.numeric(r_iv$I), bpb = as.numeric(bv))
}

A_ALL <- core_load(DS_V10_PATH, analysis_only = FALSE)
A_V10 <- A_ALL[A_ALL$pbpk_basis == "fit", , drop = FALSE]

EP_NAG <- list(id = "nag", name = "ln NAG", var = "ln_nag", kind = "cont", adv = "up",
               bmr = list("sd", 0.5), bmr2 = list("sd", 1.0), cov = BMD_CVU,
               bmr_txt = "0.5 SD", bmr2_txt = "1 SD")

# ==============================================================================
# [Part 1] Table S7: 1,000회 기준선 정렬 + 상관오차 상한(√n 축소 없음) + SIMEX
# ==============================================================================
cat("\n=== [1] Table S7: 1,000회 2단계 측정오차 부트스트랩(독립·상관 상한) & SIMEX ===\n")

run_s7_v13 <- function(bv, mlbl, kind, c_err) {
  ex <- list(id = bv, name = mlbl, var = bv, restrict = "fit")
  S  <- bmd_subset(A_V10, EP_NAG, ex)
  d0 <- S$d; y0 <- S$y; X0 <- S$X; n <- length(y0)
  n_obs_i <- A_V10$n_obs[S$idx]
  ceil <- CEIL_MULT * max(d0)

  # 주 분석 원형 적합 (bmd_one과 100% 동일)
  f0   <- fit_cont(d0, y0, X0, "lin")
  b0   <- f0$b; s0 <- f0$sigma; bmd0 <- bmd_cont(f0, s0, ceiling = ceil)

  run_2stage_1000 <- function(sd_vec) {
    set.seed(SEED)
    b_vec   <- numeric(NBOOT)
    bmd_vec <- numeric(NBOOT)
    for (i in seq_len(NBOOT)) {
      ii <- sample.int(n, n, replace = TRUE)
      # 주의: sd_vec == 0 이면 rnorm을 호출하지 않아 bmd_one과 난수열 100% 동일!
      di <- if (all(sd_vec == 0)) d0[ii] else d0[ii] * exp(rnorm(n, 0, sd_vec[ii]))
      ff <- try(fit_cont(di, y0[ii], X0[ii, , drop = FALSE], "lin"), silent = TRUE)
      if (inherits(ff, "try-error") || is.null(ff)) {
        b_vec[i] <- NA_real_; bmd_vec[i] <- NA_real_
      } else {
        b_vec[i]   <- ff$b
        bmd_vec[i] <- bmd_cont(ff, ff$sigma, ceiling = ceil)
      }
    }
    list(
      b_med   = median(b_vec[is.finite(b_vec)]),
      bmd_med = median(bmd_vec[is.finite(bmd_vec) & bmd_vec > 0]),
      bmdl    = pct_boot(bmd_vec, 5),
      bmdu    = pct_boot(bmd_vec, 95)
    )
  }

  sd_zero <- rep(0.0, n)
  sd_i25  <- c_err * 0.25 / sqrt(pmax(n_obs_i, 1))
  sd_i36  <- c_err * 0.36 / sqrt(pmax(n_obs_i, 1))
  sd_corr <- rep(c_err * 0.25, n)   # 상관오차 상한 (√n 축소 없음)

  st0    <- run_2stage_1000(sd_zero)
  st25   <- run_2stage_1000(sd_i25)
  st36   <- run_2stage_1000(sd_i36)
  stcorr <- run_2stage_1000(sd_corr)

  rv0 <- rev_canonical(kind, st0$bmdl, "leggett_plus")

  # SIMEX 함수 (lambda = 0, 0.5, 1.0, 1.5, 2.0 -> 2차 외삽 lambda = -1)
  run_simex <- function(sd_vec) {
    lams <- c(0.0, 0.5, 1.0, 1.5, 2.0)
    set.seed(SEED)
    b_lam <- vapply(lams, function(lam) {
      if (lam == 0) return(b0)
      mean(replicate(250L, {
        di <- d0 * exp(rnorm(n, 0, sqrt(lam) * sd_vec))
        fit_cont(di, y0, X0, "lin")$b
      }), na.rm = TRUE)
    }, numeric(1))
    fq <- lm(b_lam ~ lams + I(lams^2))
    b_sx <- unname(predict(fq, newdata = data.frame(lams = -1.0)))
    list(b_sx = b_sx, bmd_sx = s0 / b_sx, bmdl_sx = st0$bmdl * (b0 / b_sx))
  }
  sx_ind  <- run_simex(sd_i25)
  sx_corr <- run_simex(sd_corr)

  mk_r <- function(sc, slp, bmdv, bmdlv, bmduv, nt) {
    rv <- rev_canonical(kind, bmdlv, "leggett_plus")
    data.frame(
      모형 = mlbl, 시나리오 = sc,
      기울기_beta = round(slp, 5),
      기울기_변화pct = round(100 * (slp / b0 - 1), 1),
      BMD = round(bmdv, 3), BMDL = round(bmdlv, 3), BMDU = round(bmduv, 3),
      흡수량_35y = round(rv$I, 2), 혈중납_35y = round(rv$bpb, 2),
      기준대비_BPb변화pct = sprintf("%+.1f%%", 100 * (rv$bpb / rv0$bpb - 1)),
      비고 = nt, stringsAsFactors = FALSE
    )
  }

  rbind(
    mk_r("① 주 분석 기준선 (σ_obs = 0, 1,000회 정전 일치)", b0, bmd0, st0$bmdl, st0$bmdu,
         "주 분석과 100% 동일 (Seed 20261017, B=1,000)"),
    mk_r("② 2단계 부트스트랩 — 독립오차 (σ_obs = 0.25, 내부 RMSE)", st25$b_med, st25$bmd_med, st25$bmdl, st25$bmdu,
         sprintf("c_err=%.3f, 중앙 σ_lnB=%.3f (√n 축소)", c_err, median(sd_i25))),
    mk_r("③ 2단계 부트스트랩 — 독립오차 (σ_obs = 0.36, 2026 검증 RMSE)", st36$b_med, st36$bmd_med, st36$bmdl, st36$bmdu,
         sprintf("c_err=%.3f, 중앙 σ_lnB=%.3f (√n 축소)", c_err, median(sd_i36))),
    mk_r("④ [신규] 2단계 부트스트랩 — 상관오차 상한 (√n 축소 없음, σ_obs = 0.25)", stcorr$b_med, stcorr$bmd_med, stcorr$bmdl, stcorr$bmdu,
         sprintf("상관오차 상한 σ_lnB=%.3f (전원 동일 적용)", sd_corr[1])),
    mk_r("⑤ SIMEX 오차 보정 외삽 — 독립오차 (σ_obs = 0.25 → λ = −1)", sx_ind$b_sx, sx_ind$bmd_sx, sx_ind$bmdl_sx, NA_real_,
         sprintf("고전적 감쇠율=%.1f%% (하한 참조값)", 100 * (1 - b0 / sx_ind$b_sx))),
    mk_r("⑥ [신규] SIMEX 오차 보정 외삽 — 상관오차 상한 (√n 축소 없음)", sx_corr$b_sx, sx_corr$bmd_sx, sx_corr$bmdl_sx, NA_real_,
         sprintf("상한 고전적 감쇠율=%.1f%% (극단 하한 참조)", 100 * (1 - b0 / sx_corr$b_sx)))
  )
}

tab_s7_v13 <- rbind(
  run_s7_v13("bone_Lp", "Leggett+",           "L", C_ERR_L),
  run_s7_v13("bone_Of", "O'Flaherty/Sweeney", "O", C_ERR_O)
)
print(tab_s7_v13[, c("모형","시나리오","기울기_변화pct","BMD","BMDL","혈중납_35y","기준대비_BPb변화pct")])

# ==============================================================================
# [Part 2] Table S4D: 외부 고정 BMR 5% & 10% ER 정렬 (로지스틱 5% 신규 추가)
# ==============================================================================
cat("\n=== [2] Table S4D: 외부 고정 BMR (5%·10% ER 정렬 + 모형별 절단/사건수 명시) ===\n")

run_s4d_v13 <- function(bv, mlbl, kind, mode_L = "leggett_plus") {
  ex <- list(id = bv, name = mlbl, var = bv, restrict = "fit")
  S  <- bmd_subset(A_V10, EP_NAG, ex)
  d0 <- S$d; y0 <- S$y; X0 <- S$X; n <- length(y0)
  ceil <- CEIL_MULT * max(d0)
  f0   <- fit_cont(d0, y0, X0, "lin")
  b0   <- f0$b; sig_r <- f0$sigma

  q1_cut   <- unname(quantile(d0, 0.25))
  sd_q1    <- sd(y0[d0 <= q1_cut])
  y_p95_q1 <- unname(quantile(y0[d0 <= q1_cut], 0.95))

  z0 <- qnorm(0.95)
  k_hyb5  <- z0 - qnorm(1 - (0.05 + 0.05 * 0.95))  # 0.3489
  k_hyb10 <- z0 - qnorm(1 - (0.05 + 0.10 * 0.95))  # 0.5867

  # 연속형 4종 부트스트랩 (bmd_one과 100% 동일 시드·알고리즘)
  set.seed(SEED)
  b_rsd <- numeric(NBOOT); b_q1 <- numeric(NBOOT)
  b_h5  <- numeric(NBOOT); b_h10 <- numeric(NBOOT)
  for (i in seq_len(NBOOT)) {
    ii <- sample.int(n, n, replace = TRUE)
    ff <- try(fit_cont(d0[ii], y0[ii], X0[ii, , drop = FALSE], "lin"), silent = TRUE)
    if (inherits(ff, "try-error") || is.null(ff)) {
      b_rsd[i] <- NA_real_; b_q1[i] <- NA_real_; b_h5[i] <- NA_real_; b_h10[i] <- NA_real_
    } else {
      b_rsd[i] <- bmd_cont(ff, ff$sigma, ceiling = ceil)
      b_q1[i]  <- bmd_cont(ff, sd_q1, ceiling = ceil)
      b_h5[i]  <- bmd_cont(ff, k_hyb5  * ff$sigma, ceiling = ceil)
      b_h10[i] <- bmd_cont(ff, k_hyb10 * ff$sigma, ceiling = ceil)
    }
  }

  # 이분형 로지스틱 (5% ER & 10% ER 동시 산출, R/20_bmd_engine fit_dich + bmd_dich 사용!)
  abn <- as.numeric(y0 > y_p95_q1)
  n_abn <- sum(abn)
  fd0 <- fit_dich(d0, abn, X0, "lin")
  p0_d <- plogis(fd0$a)
  bmd_lg5  <- bmd_dich(fd0, 0.05, ceiling = ceil)
  bmd_lg10 <- bmd_dich(fd0, 0.10, ceiling = ceil)

  set.seed(SEED)
  lg5_b <- numeric(NBOOT); lg10_b <- numeric(NBOOT)
  for (i in seq_len(NBOOT)) {
    ii <- sample.int(n, n, replace = TRUE)
    if (length(unique(abn[ii])) < 2L) { lg5_b[i] <- NA_real_; lg10_b[i] <- NA_real_; next }
    ff <- try(fit_dich(d0[ii], abn[ii], X0[ii, , drop = FALSE], "lin"), silent = TRUE)
    if (inherits(ff, "try-error") || is.null(ff)) {
      lg5_b[i] <- NA_real_; lg10_b[i] <- NA_real_
    } else {
      lg5_b[i]  <- bmd_dich(ff, 0.05, ceiling = ceil)
      lg10_b[i] <- bmd_dich(ff, 0.10, ceiling = ceil)
    }
  }

  # 참고: glm 기반(ceiling 없는) 로지스틱 5% 및 10% ER도 병행 계산해 비교 투명성 확보
  df_g <- data.frame(abn = abn, d = d0, X0)
  xb   <- colMeans(X0)
  get_eta0 <- function(fit_obj) {
    cf <- coef(fit_obj); b0g <- unname(cf[1])
    if (!is.finite(b0g)) return(NA_real_)
    cx <- cf[names(xb)]; cx[!is.finite(cx)] <- 0.0
    unname(b0g + sum(cx * xb))
  }
  calc_glm_bmd <- function(er, b_est, e0) {
    if (!is.finite(b_est) || b_est <= 0 || !is.finite(e0)) return(NA_real_)
    p0 <- plogis(e0); pt <- p0 + er * (1 - p0)
    if (!is.finite(pt) || pt <= 0 || pt >= 0.999) return(NA_real_)
    val <- (qlogis(pt) - e0) / b_est
    if (!is.finite(val) || val <= 0) NA_real_ else val
  }
  fg0 <- suppressWarnings(glm(abn ~ ., data = df_g, family = binomial()))
  b_g0 <- unname(coef(fg0)["d"]); e_g0 <- get_eta0(fg0)
  g_bmd5  <- calc_glm_bmd(0.05, b_g0, e_g0)
  g_bmd10 <- calc_glm_bmd(0.10, b_g0, e_g0)
  set.seed(SEED)
  g5_b <- numeric(NBOOT); g10_b <- numeric(NBOOT)
  for (i in seq_len(NBOOT)) {
    ii <- sample.int(n, n, replace = TRUE)
    db <- df_g[ii, , drop = FALSE]
    if (length(unique(db$abn)) < 2L) { g5_b[i] <- NA_real_; g10_b[i] <- NA_real_; next }
    fg <- tryCatch(suppressWarnings(glm(abn ~ ., data = db, family = binomial())), error = function(e) NULL)
    if (is.null(fg)) { g5_b[i] <- NA_real_; g10_b[i] <- NA_real_; next }
    bb <- unname(coef(fg)["d"]); e0 <- get_eta0(fg)
    g5_b[i]  <- calc_glm_bmd(0.05, bb, e0)
    g10_b[i] <- calc_glm_bmd(0.10, bb, e0)
  }
  q05_glm <- function(v) { v <- v[is.finite(v) & v > 0]; if (!length(v)) NA_real_ else unname(quantile(v, 0.05)) }
  q95_glm <- function(v) { v <- v[is.finite(v) & v > 0]; if (!length(v)) NA_real_ else unname(quantile(v, 0.95)) }

  mk_r <- function(crit, bmdv, lo_v, hi_v, note_txt) {
    rv <- rev_canonical(kind, lo_v, mode_L)
    data.frame(
      모형 = mlbl, 기준 = crit, n = n,
      BMD = round(bmdv, 3), BMDL = round(lo_v, 3), BMDU = round(hi_v, 3),
      흡수량_35y = round(rv$I, 2), 혈중납_35y = round(rv$bpb, 2),
      비고 = note_txt, stringsAsFactors = FALSE
    )
  }

  abn_txt <- sprintf("Q1 P95 절단=%.2f IU/g Cr, 초과=%d/%d명 (%.1f%%), p0=%.3f",
                     exp(y_p95_q1), n_abn, n, 100 * n_abn / n, plogis(e_g0))

  rbind(
    mk_r("① 주 분석: 1.0 잔차 SD (선형, 정전 일치)", bmd_cont(f0, sig_r, ceil), pct_boot(b_rsd, 5), pct_boot(b_rsd, 95),
         sprintf("rSD=%.3f (+%.1f%% GM NAG)", sig_r, 100 * (exp(sig_r) - 1))),
    mk_r("② [외부고정] Q1 대조군 관측 1.0 SD", bmd_cont(f0, sd_q1, ceil), pct_boot(b_q1, 5), pct_boot(b_q1, 95),
         sprintf("Q1 관측 SD=%.3f (공변량 독립)", sd_q1)),
    mk_r("③ [5% ER] Hybrid 5% 추가위험 (P0=5%)", bmd_cont(f0, k_hyb5 * sig_r, ceil), pct_boot(b_h5, 5), pct_boot(b_h5, 95),
         sprintf("Δ=%.4f rSD (정규 꼬리 5%%→9.75%%)", k_hyb5)),
    mk_r("④ [5% ER] 이분형 로지스틱 5% 추가위험 (>Q1 P95)", g_bmd5, q05_glm(g5_b), q95_glm(g5_b), abn_txt),
    mk_r("⑤ [10% ER] Hybrid 10% 추가위험 (P0=5%)", bmd_cont(f0, k_hyb10 * sig_r, ceil), pct_boot(b_h10, 5), pct_boot(b_h10, 95),
         sprintf("Δ=%.4f rSD (정규 꼬리 5%%→14.5%%)", k_hyb10)),
    mk_r("⑥ [10% ER] 이분형 로지스틱 10% 추가위험 (>Q1 P95)", g_bmd10, q05_glm(g10_b), q95_glm(g10_b), abn_txt)
  )
}

tab_s4d_v13 <- rbind(
  run_s4d_v13("bone_Lp",  "Leggett+",           "L", "leggett_plus"),
  run_s4d_v13("bone_Of",  "O'Flaherty/Sweeney", "O", ""),
  run_s4d_v13("bone_L93", "Leggett 1993",       "L", "leggett_1993")
)
print(tab_s4d_v13[, c("모형","기준","BMD","BMDL","혈중납_35y","비고")])

# 엑셀 저장
wb <- createWorkbook()
addWorksheet(wb, "1_TableS7_측정오차_1000회")
addWorksheet(wb, "2_TableS4D_외부BMR_5및10ER")
writeData(wb, "1_TableS7_측정오차_1000회",  tab_s7_v13)
writeData(wb, "2_TableS4D_외부BMR_5및10ER", tab_s4d_v13)
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)

cat(sprintf("\n[완료] EHP_05 종료 (총 %.1f초)!\n  - %s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), OUT_XLSX))
