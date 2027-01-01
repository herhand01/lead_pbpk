# ==============================================================================
# EHP_04_v12_심사최종검증.R
#   EHP v11 심사의견 핵심 쟁점 ①~④ 및 Minor 지적 7종 일괄 정량 검증 + 그림 2종 개정
#
#   [사전 조건] EHP_01 및 EHP_02 실행 완료 (기존 v10 캐시·MC 결과 재사용)
#     - intermediate/pbpk_refit_2013_2025_3models.csv
#     - data/analysis_dataset_ehp_v10.csv
#     - outputs/02_mc400_and_menopause.xlsx
#
#   [수행 항목 — v11 심사의견 우선순위 2~10번 일괄 완파]
#     1) [쟁점 ①] BMDL 경험/로그정규 백분위 표 + 교차-역산 반증 검사 (Cross-Inverse Falsification)
#     2) [쟁점 ②] Table 4 비교축 완전 교정(결정론 BMD vs BMDL 분리) + MCSE(2,000회)
#                 + 5명 대표자 대리법 vs 32명 층화 표본 직접 비교 검증(20회 병렬)
#     3) [쟁점 ③] Table 1 보완(3모형 뼈·치밀골 IQR, 근속 소수 4자리, 전직 46/59명 5자리 검증)
#                 + 한국 KXRF 문헌(Kim 2007, Weaver 2005) 치밀골 구획 대조표
#     4) [쟁점 ④-3] 2026년 검증 나이브 벤치마크(개인 과거 GM · 최근 직전값 vs PBPK 3모형)
#     5) [쟁점 ④-1, ④-4] 외부 고정 BMR 3종(Q1 대조군 SD, Hybrid 5%/10% 추가위험,
#                 Q1 P95 초과 로지스틱) + 역치·하키스틱(Piecewise linear) 모형 비교
#     6) [쟁점 ④-2] 노출측정오차 2단계 전파(30명 ODE 캘리브레이션 + 500회 2단계 부트스트랩 + SIMEX)
#     7) [Minor #4] 개인 공기 중 납 시료 대 적합 흡수량 비교표 (가용 시 자동 산출)
#     8) [Minor #5 & 쟁점 ②] 개정 영문 그림 2종 (outputs/figures_step04/, 300 dpi PNG + PDF)
#        - Figure3_BonePb_UrinaryNAG_DoseResponse: 사분위(Q1–Q4) 평균±SE 추가
#        - Figure4_Uncertainty_Propagation: 결정론 BMD·BMDL 기준점 명시
#
#   [출력 파일]
#     - outputs/04_cross_inverse_naive_me.xlsx (8개 시트)
#     - outputs/figures_step04/Figure3 & Figure4 (.png 300 dpi + .pdf)
#
#   예상 소요 시간: 약 2–3분 (Windows 멀티코어 병렬 처리)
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
AIR_CSV_PATH <- "data/personal_air_dust.csv"
OUT_XLSX     <- "outputs/04_cross_inverse_naive_me.xlsx"
OUT_FIG_DIR  <- "outputs/figures_step04"

NBOOT <- 1000L
SEED  <- 20261017L
DPI   <- 300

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
dir.create(OUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create("outputs", recursive = TRUE, showWarnings = FALSE)

if (!file.exists(CACHE_V10) || !file.exists(DS_V10_PATH) || !file.exists(MC_V10_XLSX)) {
  stop("EHP_01 및 EHP_02 산출물이 먼저 필요합니다.")
}

cat(sprintf("=== EHP_04 v12 심사 최종 검증 시작 (코어 %d개) ===\n", N_CORES))

# ── 0. 공통 배경·역산 함수 및 v10 기준 자료 로드 ─────────────────────────────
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

bg_bll_grid <- c(0.8, 1.5, 2.5, 4.0, 7.0, 12.0, 18.0, 22.0)
make_bg_curve <- function(kind, mode_L = "leggett_plus") {
  ins <- vapply(bg_bll_grid, function(b_tgt) {
    if (kind == "L") leg_bg_intake(b_tgt, sex = 1, weight = 70.0, yrs = 20.0, mode = mode_L)
    else             of_bg_intake(b_tgt,  sex = 1, weight = 70.0, yrs = 20.0)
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

# 넓은 탐색범위(0.05 ~ 25000 ug/d)를 지원하는 35년 역산 함수 (교차-역산 반증용)
rev35_wide <- function(kind, target_bone, mode_L = "leggett_plus") {
  if (is.na(target_bone) || !is.finite(target_bone) || target_bone <= 0) {
    return(list(I = NA_real_, bpb = NA_real_, status = "invalid"))
  }
  if (kind == "L") {
    options(leggett_mode = mode_L)
    BG[["L"]] <<- if (mode_L == "leggett_plus") BGC_Lp$bg15 else BGC_L93$bg15
  } else {
    BG[["O"]] <<- BGC_Of$bg15
  }
  r_iv <- rev_intake_for(kind, target_bone, "bone", yrs_exposed = 35.0,
                         hire_age = 25.0, sex = 1, wt = 70.0, lo = 0.05, hi = 25000.0)
  bv <- rev_blood_at(kind, r_iv$I, yrs_exposed = 35.0, hire_age = 25.0, sex = 1, wt = 70.0)
  list(I = as.numeric(r_iv$I), bpb = as.numeric(bv), status = r_iv$status)
}

D1325   <- fit_load(HISTORY_PATH, BASE_PATH, fit_min = 2013L, fit_max = 2025L)
FIT_ALL <- read.csv(CACHE_V10, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
FIT_OK  <- FIT_ALL[FIT_ALL$identifiable, , drop = FALSE]
A_ALL   <- core_load(DS_V10_PATH, analysis_only = FALSE)
A_V10   <- A_ALL[A_ALL$pbpk_basis == "fit", , drop = FALSE]

# 치밀골·해면골 열 결합
ix_f <- match(A_V10$sid, FIT_OK$sid)
for (cn in c("cort_Lp","trab_Lp","cort_Of","trab_Of","cort_L93","trab_L93",
             "blsv_Lp","blsv_Of","blsv_L93","pred26_Lp","pred26_Of","pred26_L93",
             "obs26_ext","pbb26_res","pre_hire_any","pre_hire_6m")) {
  if (cn %in% names(FIT_OK)) A_V10[[cn]] <- FIT_OK[[cn]][ix_f]
}

EP_NAG <- list(id = "nag", name = "ln NAG", var = "ln_nag", kind = "cont", adv = "up",
               bmr = list("sd", 0.5), bmr2 = list("sd", 1.0), cov = BMD_CVU,
               bmr_txt = "0.5 SD", bmr2_txt = "1 SD")
EX_Lp  <- list(id = "bone_Lp",  name = "Leggett+",           var = "bone_Lp",  restrict = "fit")
EX_Of  <- list(id = "bone_Of",  name = "O'Flaherty/Sweeney", var = "bone_Of",  restrict = "fit")
EX_L93 <- list(id = "bone_L93", name = "Leggett 1993",       var = "bone_L93", restrict = "fit")

r0_Lp  <- bmd_one(A_V10, EP_NAG, EX_Lp,  "bmr2", nboot = NBOOT, seed = SEED)
r0_Of  <- bmd_one(A_V10, EP_NAG, EX_Of,  "bmr2", nboot = NBOOT, seed = SEED)
r0_L93 <- bmd_one(A_V10, EP_NAG, EX_L93, "bmr2", nboot = NBOOT, seed = SEED)

# ==============================================================================
# [Part 1] 쟁점 ①: BMDL 경험/로그정규 백분위 표 + 교차-역산 반증 검사
# ==============================================================================
cat("\n=== [1] 쟁점 ①: BMDL 분포 백분위 & 교차-역산 반증 검사 ===\n")

S_Lp  <- bmd_subset(A_V10, EP_NAG, EX_Lp)
S_Of  <- bmd_subset(A_V10, EP_NAG, EX_Of)
S_L93 <- bmd_subset(A_V10, EP_NAG, EX_L93)

mk_pct_row <- function(mod_nm, v_all, v_bmd, r_obj) {
  gm_a <- exp(mean(log(v_all))); gsd_a <- exp(sd(log(v_all)))
  p_ln_bmdl <- 100 * pnorm((log(r_obj$bmdl) - log(gm_a)) / log(gsd_a))
  p_em_all  <- 100 * mean(v_all <= r_obj$bmdl)
  p_em_bmd  <- 100 * mean(v_bmd <= r_obj$bmdl)
  p_em_bmd0 <- 100 * mean(v_bmd <= r_obj$bmd)
  data.frame(
    모형 = mod_nm, 뼈납_GM = round(gm_a, 3), 뼈납_GSD = round(gsd_a, 3),
    BMD = round(r_obj$bmd, 3), BMDL = round(r_obj$bmdl, 3),
    BMDL_대_GM배수 = round(r_obj$bmdl / gm_a, 3),
    BMDL_로그정규백분위 = round(p_ln_bmdl, 1),
    BMDL_경험백분위_전체299 = round(p_em_all, 1),
    BMDL_경험백분위_BMD280  = round(p_em_bmd, 1),
    BMD_경험백분위_BMD280   = round(p_em_bmd0, 1),
    stringsAsFactors = FALSE
  )
}
tab1a_pct <- rbind(
  mk_pct_row("Leggett+",           A_V10$bone_Lp,  S_Lp$d,  r0_Lp),
  mk_pct_row("O'Flaherty/Sweeney", A_V10$bone_Of,  S_Of$d,  r0_Of),
  mk_pct_row("Leggett 1993",       A_V10$bone_L93, S_L93$d, r0_L93)
)

# 교차-역산 반증 행렬 (정방향 모형 BMDL × 역방향 모형 35년 역산)
cross_specs <- list(
  list("Leggett+",           r0_Lp$bmdl,  "Leggett+",           "L", "leggett_plus", "Matched (일치)"),
  list("Leggett+",           r0_Lp$bmdl,  "O'Flaherty/Sweeney", "O", "",             "Mismatched (교차 반증)"),
  list("Leggett+",           r0_Lp$bmdl,  "Leggett 1993",       "L", "leggett_1993", "Mismatched (교차 반증)"),
  list("O'Flaherty/Sweeney", r0_Of$bmdl,  "O'Flaherty/Sweeney", "O", "",             "Matched (일치)"),
  list("O'Flaherty/Sweeney", r0_Of$bmdl,  "Leggett+",           "L", "leggett_plus", "Mismatched (교차 반증)"),
  list("O'Flaherty/Sweeney", r0_Of$bmdl,  "Leggett 1993",       "L", "leggett_1993", "Mismatched (교차 반증)"),
  list("Leggett 1993",       r0_L93$bmdl, "Leggett 1993",       "L", "leggett_1993", "Matched (일치)"),
  list("Leggett 1993",       r0_L93$bmdl, "Leggett+",           "L", "leggett_plus", "Mismatched (교차 반증)"),
  list("Leggett 1993",       r0_L93$bmdl, "O'Flaherty/Sweeney", "O", "",             "Mismatched (교차 반증)")
)
tab1b_cross <- do.call(rbind, lapply(cross_specs, function(sp) {
  rv <- rev35_wide(sp[[4]], sp[[2]], sp[[5]])
  data.frame(
    정방향_BMDL모형 = sp[[1]], 입력_BMDL_ug_g = round(sp[[2]], 3),
    역방향_역산모형 = sp[[3]], 구분 = sp[[6]],
    역산_35y_흡수량 = round(rv$I, 2), 역산_35y_BPb = round(rv$bpb, 2),
    수렴상태 = rv$status, stringsAsFactors = FALSE
  )
}))
print(tab1a_pct)
print(tab1b_cross)

# ==============================================================================
# [Part 2] 쟁점 ②: Table 4 비교축 교정 + MCSE + 5명 대표자 vs 32명 대리법 검증
# ==============================================================================
cat("\n=== [2] 쟁점 ②: Table 4 비교축 교정(BMD vs BMDL) + MCSE + 5명 대리법 검증 ===\n")

# 결정론 BMD 기반 35년 역산 vs 결정론 BMDL 기반 35년 역산
det_bmd_L  <- rev35_wide("L", r0_Lp$bmd,  "leggett_plus")
det_bmdl_L <- rev35_wide("L", r0_Lp$bmdl, "leggett_plus")
det_bmd_O  <- rev35_wide("O", r0_Of$bmd)
det_bmdl_O <- rev35_wide("O", r0_Of$bmdl)

t1_raw <- read.xlsx(MC_V10_XLSX, sheet = "Track1_원시400회")

mcse_summary <- function(mod_key, det_bmd_bone, det_bmdl_bone, det_bmd_bpb, det_bmdl_bpb) {
  sub <- t1_raw[t1_raw$모형 == mod_key, ]
  boot_q <- function(vec, B = 2000L) {
    set.seed(SEED)
    qs <- quantile(vec, c(0.05, 0.50, 0.95), names = FALSE, na.rm = TRUE)
    bm <- replicate(B, quantile(sample(vec, length(vec), TRUE), c(0.05, 0.50, 0.95), names = FALSE, na.rm = TRUE))
    ses <- apply(bm, 1, sd)
    spr <- qs[3] / qs[1]; spr_se <- sd(bm[3, ] / bm[1, ])
    list(q = qs, se = ses, spr = spr, spr_se = spr_se)
  }
  qb <- boot_q(sub$pod_bone)
  ql <- boot_q(sub$bll_35)
  rbind(
    data.frame(
      모형 = mod_key, 지표 = "Bone Pb POD (µg/g)",
      결정론_BMD = round(det_bmd_bone, 3), 결정론_BMDL = round(det_bmdl_bone, 3),
      MC_P05_SE = sprintf("%.3f (±%.3f)", qb$q[1], qb$se[1]),
      MC_P50_SE = sprintf("%.3f (±%.3f)", qb$q[2], qb$se[2]),
      MC_P95_SE = sprintf("%.3f (±%.3f)", qb$q[3], qb$se[3]),
      MC_변동폭_SE = sprintf("%.2f× (±%.2f)", qb$spr, qb$spr_se),
      P50_대_결정론BMD비 = round(qb$q[2] / det_bmd_bone, 3),
      P05_대_결정론BMDL비 = round(qb$q[1] / det_bmdl_bone, 3),
      stringsAsFactors = FALSE
    ),
    data.frame(
      모형 = mod_key, 지표 = "35-y Candidate BPb (µg/dL)",
      결정론_BMD = round(det_bmd_bpb, 3), 결정론_BMDL = round(det_bmdl_bpb, 3),
      MC_P05_SE = sprintf("%.2f (±%.2f)", ql$q[1], ql$se[1]),
      MC_P50_SE = sprintf("%.2f (±%.2f)", ql$q[2], ql$se[2]),
      MC_P95_SE = sprintf("%.2f (±%.2f)", ql$q[3], ql$se[3]),
      MC_변동폭_SE = sprintf("%.2f× (±%.2f)", ql$spr, ql$spr_se),
      P50_대_결정론BMD비 = round(ql$q[2] / det_bmd_bpb, 3),
      P05_대_결정론BMDL비 = round(ql$q[1] / det_bmdl_bpb, 3),
      stringsAsFactors = FALSE
    )
  )
}

tab2a_mc <- rbind(
  mcse_summary("Leggett+",        r0_Lp$bmd, r0_Lp$bmdl, det_bmd_L$bpb, det_bmdl_L$bpb),
  mcse_summary("O'Flaherty 2000", r0_Of$bmd, r0_Of$bmdl, det_bmd_O$bpb, det_bmdl_O$bpb)
)
print(tab2a_mc)

# 5명 대표자 대리법 vs 32명 사분위 층화 표본 검증 (20개 무작위 모수 추출 비교, 병렬)
cat("  - 5명 대표자 대리법 vs 32명 층화 표본 비교 검증 (20회 × 2모형, 병렬)...\n")
cand5 <- data.frame(sid = A_V10$sid, tenure = A_V10$tenure_yr, n_obs = A_V10$n_obs,
                    bone_L = A_V10$bone_Lp, bone_O = A_V10$bone_Of, stringsAsFactors = FALSE)
cand5 <- cand5[cand5$n_obs >= 2L & is.finite(cand5$tenure), ]
cand5 <- cand5[order(cand5$tenure), ]
sids_rep5 <- cand5$sid[round(seq(0.10, 0.90, length.out = 5L) * nrow(cand5))]

set.seed(SEED)
qc32 <- cut(A_V10$bone_Lp, quantile(A_V10$bone_Lp, seq(0, 1, 0.25), na.rm = TRUE), include.lowest = TRUE)
sids_32 <- A_V10$sid[unlist(lapply(split(seq_len(nrow(A_V10)), qc32), function(v) sample(v, min(8L, length(v)))))]
sids_u  <- unique(c(sids_rep5, sids_32))

u_info <- setNames(lapply(sids_u, function(s) {
  p <- D1325$P[[s]]; ob <- D1325$obs[[s]]; hh <- D1325$hct[[s]]
  z <- fit_axis(p, ob, NULL, hh)
  s_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1) / 365.25
  ix <- match(s, A_V10$sid)
  list(sid = s, sex = p$sex, wt = p$wt, a0 = z$a0, t_hire = z$t_hire, t_obs = z$t_obs, y = z$y,
       t_sv = if (!is.na(z$t_sv)) z$t_sv else max(z$t_obs),
       hct_t = z$hct_t, hct_v = z$hct_v, start_yr = s_yr,
       bone0_L = A_V10$bone_Lp[ix], bone0_O = A_V10$bone_Of[ix])
}), sids_u)

rtrunc_norm <- function(n, mean, sd, lo, hi) {
  out <- numeric(n); need <- seq_len(n)
  while (length(need) > 0L) {
    v <- rnorm(length(need), mean, sd); ok <- v >= lo & v <= hi
    if (any(ok)) { out[need[ok]] <- v[ok]; need <- need[!ok] }
  }
  out
}
rlnorm_mult <- function(n, gsd) exp(rnorm(n, 0, log(gsd)))

N_VAL_SUR <- 20L
set.seed(20261225L)
dr_L20 <- data.frame(
  m_ucl = rtrunc_norm(N_VAL_SUR, 1, 0.3, 0.4, 1.6), m_k_rbc = rtrunc_norm(N_VAL_SUR, 1, 0.4, 0.2, 1.8),
  m_rbc_pl = rtrunc_norm(N_VAL_SUR, 1, 0.4, 0.2, 1.8), m_k_bone = rlnorm_mult(N_VAL_SUR, 1.30),
  m_bs_pl = rlnorm_mult(N_VAL_SUR, 1.25), m_bs_ex = rlnorm_mult(N_VAL_SUR, 1.25),
  m_bmass = rlnorm_mult(N_VAL_SUR, 1.10), bg_blood = 1.5 * rlnorm_mult(N_VAL_SUR, 1.30)
)
dr_O20 <- data.frame(
  v_C1 = rtrunc_norm(N_VAL_SUR, 1, 0.3, 0.4, 1.6), v_BIND = rtrunc_norm(N_VAL_SUR, 2700, 1080, 540, 4860),
  m_KBIND = rlnorm_mult(N_VAL_SUR, 1.25), m_LEAD = rlnorm_mult(N_VAL_SUR, 1.30),
  m_BASE = rlnorm_mult(N_VAL_SUR, 1.25), m_P0 = rlnorm_mult(N_VAL_SUR, 1.25),
  m_bmass = rlnorm_mult(N_VAL_SUR, 1.10), bg_blood = 1.5 * rlnorm_mult(N_VAL_SUR, 1.30)
)

cl_s <- makeCluster(N_CORES)
sur_res <- tryCatch({
  clusterExport(cl_s, c("u_info","sids_rep5","sids_32","sids_u","dr_L20","dr_O20",
                        "kr_bg_blood_yr","pre2013_occ_ratio"), envir = environment())
  clusterEvalQ(cl_s, {
    suppressPackageStartupMessages(library(deSolve))
    for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","11_pbpk_oflaherty","11b_oflaherty_fast","12_fit"))
      source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
  })
  parLapply(cl_s, seq_len(N_VAL_SUR), function(k) {
    gr <- (sqrt(5) - 1) / 2
    # Leggett+
    dL <- dr_L20[k, ]; p0 <- leg_P_plus
    lp <- list(ucl=p0$ucl*dL$m_ucl, k_rbc=p0$k_rbc*dL$m_k_rbc, rbc_pl=p0$rbc_pl*dL$m_rbc_pl,
               k_cs=p0$k_cs*dL$m_k_bone, k_ts=p0$k_ts*dL$m_k_bone,
               cs_pl=p0$cs_pl*dL$m_bs_pl, ts_pl=p0$ts_pl*dL$m_bs_pl,
               cs_ce=p0$cs_ce*dL$m_bs_ex, ts_te=p0$ts_te*dL$m_bs_ex)
    m_bgL <- leggett_new(1, 70, 20, params = lp, mode = "leggett_plus")
    bg_IL <- uniroot(function(Iv) { s <- leg_run_fast(m_bgL, function(t) Iv, 20*Y, t_eval=c(20*Y)); (s[nrow(s),"RBC"]+s[nrow(s),"PL"]+s[nrow(s),"PB"])/(m_bgL$blood_L*10) - dL$bg_blood }, c(0.05, 80), tol=1e-4)$root
    bgsL <- bg_IL / dL$bg_blood
    ratL <- setNames(numeric(length(sids_u)), sids_u)
    for (s in sids_u) {
      ri <- u_info[[s]]
      predL <- function(Iv, ext=NULL) {
        f_in <- function(t) { cy <- ri$start_yr + t/Y; if (t < ri$t_hire) kr_bg_blood_yr(cy)*(dL$bg_blood/1.5)*bgsL else if (cy < 2013) Iv*pre2013_occ_ratio(cy) else Iv }
        te <- sort(unique(c(ri$t_obs, ext))); m <- leggett_new(ri$sex, ri$wt, ri$a0, params=lp, mode="leggett_plus")
        st <- leg_run_fast(m, f_in, max(te)+1, t_eval=te); g <- leg_bone_mass_g(m)*dL$m_bmass
        list(t=st[,"time"], bl=as.numeric((st[,"RBC"]+st[,"PL"]+st[,"PB"])/(m$blood_L*10)), tot=as.numeric((st[,"CS"]+st[,"CE"]+st[,"CV"]+st[,"TS"]+st[,"TE"]+st[,"TV"])/sum(g)))
      }
      sse <- function(Iv) { pr <- predL(Iv); sum((log(pmax(pr$bl[match(ri$t_obs,pr$t)],1e-3)) - log(ri$y))^2) }
      a <- log(0.3); b <- log(2000); cc <- b-gr*(b-a); dd <- a+gr*(b-a); fc <- sse(exp(cc)); fd <- sse(exp(dd))
      for (it in 1:24) { if (b-a < 5e-3) break; if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b-gr*(b-a); fc <- sse(exp(cc)) } else { a <- cc; cc <- dd; fc <- fd; dd <- a+gr*(b-a); fd <- sse(exp(dd)) } }
      pf <- predL(exp((a+b)/2), ri$t_sv); ratL[s] <- pf$tot[match(ri$t_sv, pf$t)] / ri$bone0_L
    }
    # O'Flaherty
    dO <- dr_O20[k, ]
    op <- list(C1=dO$v_C1, BIND=dO$v_BIND, KBIND=of_P_orig$KBIND*dO$m_KBIND, LEAD=of_P_orig$LEAD*dO$m_LEAD,
               BASE=of_P_orig$BASE*dO$m_BASE, P0M=of_P_orig$P0M*dO$m_P0, P0F=of_P_orig$P0F*dO$m_P0)
    m_bgO <- oflaherty_new(1, 70, 20, params = op)
    bg_IO <- uniroot(function(Iv) { s <- of_run_fast(m_bgO, function(t) Iv, 20*Y, t_eval=c(20*Y)); s[nrow(s),"BLOOD"]/(m_bgO$VBL*10) - dO$bg_blood }, c(0.05, 80), tol=1e-4)$root
    bgsO <- bg_IO / dO$bg_blood
    ratO <- setNames(numeric(length(sids_u)), sids_u)
    for (s in sids_u) {
      ri <- u_info[[s]]
      hf <- of_make_hct_fn_fast(ri$hct_t, ri$hct_v, if (ri$sex==1) 0.46 else 0.410)
      predO <- function(Iv, ext=NULL) {
        f_in <- function(t) { cy <- ri$start_yr + t/Y; if (t < ri$t_hire) kr_bg_blood_yr(cy)*(dO$bg_blood/1.5)*bgsO else if (cy < 2013) Iv*pre2013_occ_ratio(cy) else Iv }
        te <- sort(unique(c(ri$t_obs, ext))); m <- oflaherty_new(ri$sex, ri$wt, ri$a0, hct_fn=hf, params=op)
        st <- of_run_fast(m, f_in, max(te)+1, t_eval=te); g <- of_bone_mass_g(m)*dO$m_bmass
        list(t=st[,"time"], bl=as.numeric(st[,"BLOOD"]/(m$VBL*10)), tot=as.numeric((rowSums(st[,OF_CORT_COLS,drop=FALSE]) + st[,"TRAB"])/sum(g)))
      }
      sse <- function(Iv) { pr <- predO(Iv); sum((log(pmax(pr$bl[match(ri$t_obs,pr$t)],1e-3)) - log(ri$y))^2) }
      a <- log(0.3); b <- log(2000); cc <- b-gr*(b-a); dd <- a+gr*(b-a); fc <- sse(exp(cc)); fd <- sse(exp(dd))
      for (it in 1:24) { if (b-a < 5e-3) break; if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b-gr*(b-a); fc <- sse(exp(cc)) } else { a <- cc; cc <- dd; fc <- fd; dd <- a+gr*(b-a); fd <- sse(exp(dd)) } }
      pf <- predO(exp((a+b)/2), ri$t_sv); ratO[s] <- pf$tot[match(ri$t_sv, pf$t)] / ri$bone0_O
    }
    data.frame(
      draw = k,
      r5_L  = exp(mean(log(pmax(ratL[sids_rep5], 1e-6)))),
      r32_L = exp(mean(log(pmax(ratL[sids_32],   1e-6)))),
      r5_O  = exp(mean(log(pmax(ratO[sids_rep5], 1e-6)))),
      r32_O = exp(mean(log(pmax(ratO[sids_32],   1e-6))))
    )
  })
}, finally = try(stopCluster(cl_s), silent = TRUE))
df_sur <- do.call(rbind, sur_res)
tab2b_sur <- data.frame(
  모형 = c("Leggett+", "O'Flaherty/Sweeney"),
  비교추출수 = N_VAL_SUR,
  로그상관_r = round(c(cor(log(df_sur$r5_L), log(df_sur$r32_L)), cor(log(df_sur$r5_O), log(df_sur$r32_O))), 5),
  평균편의_pct = round(100 * c(exp(mean(log(df_sur$r5_L / df_sur$r32_L))) - 1,
                               exp(mean(log(df_sur$r5_O / df_sur$r32_O))) - 1), 2),
  중앙절대차이_pct = round(100 * c(median(abs(df_sur$r5_L / df_sur$r32_L - 1)),
                                   median(abs(df_sur$r5_O / df_sur$r32_O - 1))), 2),
  최대절대차이_pct = round(100 * c(max(abs(df_sur$r5_L / df_sur$r32_L - 1)),
                                   max(abs(df_sur$r5_O / df_sur$r32_O - 1))), 2),
  stringsAsFactors = FALSE
)
print(tab2b_sur)

# ==============================================================================
# [Part 3] 쟁점 ③ & Table 1 정밀 감사: IQR + 치밀골 KXRF 대조 + 정밀 소수점 확인
# ==============================================================================
cat("\n=== [3] 쟁점 ③: Table 1 IQR · 치밀골 KXRF 대조 · 정밀 소수점 감사 ===\n")

dist_row <- function(lbl, v) {
  v <- v[is.finite(v) & v > 0]
  qs <- quantile(v, c(0, 0.05, 0.25, 0.50, 0.75, 0.95, 1.0), names = FALSE)
  data.frame(
    지표 = lbl, n = length(v),
    GM = round(exp(mean(log(v))), 3), GSD = round(exp(sd(log(v))), 3),
    P25 = round(qs[3], 3), Median = round(qs[4], 3), P75 = round(qs[5], 3),
    IQR_폭 = round(qs[5] - qs[3], 3),
    P5_P95 = sprintf("%.3f–%.3f", qs[2], qs[6]),
    Min_Max = sprintf("%.3f–%.3f", qs[1], qs[7]),
    stringsAsFactors = FALSE
  )
}
tab3a_iqr <- rbind(
  dist_row("Bone Pb (Whole) — Leggett+",           A_V10$bone_Lp),
  dist_row("Cortical Pb — Leggett+",               A_V10$cort_Lp),
  dist_row("Trabecular Pb — Leggett+",             A_V10$trab_Lp),
  dist_row("Bone Pb (Whole) — O'Flaherty/Sweeney", A_V10$bone_Of),
  dist_row("Cortical Pb — O'Flaherty/Sweeney",     A_V10$cort_Of),
  dist_row("Trabecular Pb — O'Flaherty/Sweeney",   A_V10$trab_Of),
  dist_row("Bone Pb (Whole) — Leggett 1993",       A_V10$bone_L93),
  dist_row("Cortical Pb — Leggett 1993",           A_V10$cort_L93),
  dist_row("Trabecular Pb — Leggett 1993",         A_V10$trab_L93)
)

# KXRF 문헌 대조표
bpb_gm <- exp(mean(log(A_ALL$pbb[is.finite(A_ALL$pbb) & A_ALL$pbb > 0])))
tab3b_kxrf <- data.frame(
  자료원_및_구분 = c("Kim et al. (2007) — 한국 비노출 중년 (KXRF 경골)",
                     "Weaver et al. (2005) — 한국 납근로자 (KXRF 경골)",
                     "본 코호트 — Leggett+ (전신 골미네랄 / 치밀골)",
                     "본 코호트 — O'Flaherty/Sweeney (전신 골미네랄 / 치밀골)",
                     "본 코호트 — Leggett 1993 (전신 골미네랄 / 치밀골)"),
  혈중납_GM = round(c(3.70, 32.00, bpb_gm, bpb_gm, bpb_gm), 2),
  전신뼈납_GM = c(NA_real_, NA_real_,
                  round(exp(mean(log(A_V10$bone_Lp))), 2),
                  round(exp(mean(log(A_V10$bone_Of))), 2),
                  round(exp(mean(log(A_V10$bone_L93))), 2)),
  치밀골_또는_경골_GM = c(3.49, 37.20,
                          round(exp(mean(log(A_V10$cort_Lp))), 2),
                          round(exp(mean(log(A_V10$cort_Of))), 2),
                          round(exp(mean(log(A_V10$cort_L93))), 2)),
  전신뼈_대_BPb비 = c(NA_real_, NA_real_,
                      round(exp(mean(log(A_V10$bone_Lp))) / bpb_gm, 3),
                      round(exp(mean(log(A_V10$bone_Of))) / bpb_gm, 3),
                      round(exp(mean(log(A_V10$bone_L93))) / bpb_gm, 3)),
  치밀골_대_BPb비 = c(round(3.49/3.70, 3), round(37.20/32.00, 3),
                      round(exp(mean(log(A_V10$cort_Lp))) / bpb_gm, 3),
                      round(exp(mean(log(A_V10$cort_Of))) / bpb_gm, 3),
                      round(exp(mean(log(A_V10$cort_L93))) / bpb_gm, 3)),
  stringsAsFactors = FALSE
)

# 근속 계층 소수 4자리 + 46명 vs 59명 제외 Leggett+ BMDL 소수 5자리 확인
ten_brks <- list(c(-1,3), c(3,7), c(7,12), c(12,20), c(20,1e9))
ten_lbls <- c("<3 years", "3 to <7 years", "7 to <12 years", "12 to <20 years", ">=20 years")
tab3c_audit <- do.call(rbind, lapply(seq_along(ten_brks), function(i) {
  sf <- A_V10[!is.na(A_V10$tenure_yr) & A_V10$tenure_yr >= ten_brks[[i]][1] & A_V10$tenure_yr < ten_brks[[i]][2], ]
  data.frame(
    구분 = paste0("근속 ", ten_lbls[i]), n_bone = nrow(sf),
    Leggett_GM = sprintf("%.4f", exp(mean(log(sf$bone_Lp)))),
    OFlaherty_GM = sprintf("%.4f", exp(mean(log(sf$bone_Of)))),
    비고 = "", stringsAsFactors = FALSE
  )
}))
r_no46 <- bmd_one(A_V10[!A_V10$pre_hire_6m, ],  EP_NAG, EX_Lp, "bmr2", nboot = NBOOT, seed = SEED)
r_no59 <- bmd_one(A_V10[!A_V10$pre_hire_any, ], EP_NAG, EX_Lp, "bmr2", nboot = NBOOT, seed = SEED)
tab3c_audit <- rbind(
  tab3c_audit,
  data.frame(구분 = "전직 46명 제외 (BMD n=239)", n_bone = r_no46$n,
             Leggett_GM = sprintf("BMD=%.5f", r_no46$bmd),
             OFlaherty_GM = sprintf("BMDL=%.5f", r_no46$bmdl), 비고 = "정밀 5자리 감사"),
  data.frame(구분 = "전직 59명 제외 (BMD n=227)", n_bone = r_no59$n,
             Leggett_GM = sprintf("BMD=%.5f", r_no59$bmd),
             OFlaherty_GM = sprintf("BMDL=%.5f", r_no59$bmdl), 비고 = "정밀 5자리 감사")
)
print(tab3a_iqr[, c("지표","GM","P25","Median","P75","IQR_폭")])
print(tab3b_kxrf)
print(tab3c_audit)

# ==============================================================================
# [Part 4] 쟁점 ④-3: 2026년 시간적 분리 검증 나이브 벤치마크 (과거 GM · 최근 직전값)
# ==============================================================================
cat("\n=== [4] 쟁점 ④-3: 2026년 검증 나이브 벤치마크 (개인 과거 GM · 최근 직전값) ===\n")

past_gm   <- vapply(FIT_OK$sid, function(s) exp(mean(log(D1325$obs[[s]]$y))), numeric(1))
past_last <- vapply(FIT_OK$sid, function(s) { ob <- D1325$obs[[s]]; ob$y[nrow(ob)] }, numeric(1))

val_metrics <- function(set_lbl, mod_lbl, obs_v, pred_v) {
  ok <- is.finite(obs_v) & obs_v > 0 & is.finite(pred_v) & pred_v > 0
  lo <- log(obs_v[ok]); lp <- log(pred_v[ok]); d <- lp - lo; rat <- pred_v[ok] / obs_v[ok]
  data.frame(
    검증세트 = set_lbl, 모형 = mod_lbl, n = sum(ok),
    로그편의 = round(mean(d), 4), 편의_pct = round(100 * (exp(mean(d)) - 1), 2),
    로그RMSE = round(sqrt(mean(d^2)), 4), log_r = round(cor(lo, lp), 4),
    보정기울기 = round(unname(coef(lm(lp ~ lo))[2]), 3),
    일치1.5배_pct = round(100 * mean(rat >= 1/1.5 & rat <= 1.5), 1),
    일치2.0배_pct = round(100 * mean(rat >= 0.5   & rat <= 2.0), 1),
    stringsAsFactors = FALSE
  )
}

tab4_naive <- rbind(
  val_metrics("주 검증: 2026 연구 채혈 (n=290)", "Leggett+ (PBPK)",         FIT_OK$pbb26_res, FIT_OK$blsv_Lp),
  val_metrics("주 검증: 2026 연구 채혈 (n=290)", "O'Flaherty/Sweeney (PBPK)",FIT_OK$pbb26_res, FIT_OK$blsv_Of),
  val_metrics("주 검증: 2026 연구 채혈 (n=290)", "Leggett 1993 (PBPK)",     FIT_OK$pbb26_res, FIT_OK$blsv_L93),
  val_metrics("주 검증: 2026 연구 채혈 (n=290)", "나이브 1: 개인 과거 GM",   FIT_OK$pbb26_res, past_gm),
  val_metrics("주 검증: 2026 연구 채혈 (n=290)", "나이브 2: 최근 직전 측정치",FIT_OK$pbb26_res, past_last),
  val_metrics("보조 검증: 2026 외부 검진 (n=264)","Leggett+ (PBPK)",         FIT_OK$obs26_ext, FIT_OK$pred26_Lp),
  val_metrics("보조 검증: 2026 외부 검진 (n=264)","O'Flaherty/Sweeney (PBPK)",FIT_OK$obs26_ext, FIT_OK$pred26_Of),
  val_metrics("보조 검증: 2026 외부 검진 (n=264)","Leggett 1993 (PBPK)",     FIT_OK$obs26_ext, FIT_OK$pred26_L93),
  val_metrics("보조 검증: 2026 외부 검진 (n=264)","나이브 1: 개인 과거 GM",   FIT_OK$obs26_ext, past_gm),
  val_metrics("보조 검증: 2026 외부 검진 (n=264)","나이브 2: 최근 직전 측정치",FIT_OK$obs26_ext, past_last)
)
print(tab4_naive)

# ==============================================================================
# [Part 5] 쟁점 ④-1 & ④-4: 외부 고정 BMR 3종 + 역치·하키스틱 모형 비교
# ==============================================================================
cat("\n=== [5] 쟁점 ④-1 & ④-4: 외부 고정 BMR(Q1 SD, Hybrid ER5/ER10, 로지스틱) & 하키스틱 ===\n")

run_ext_bmr_and_hockey <- function(bv, mlbl, kind, mode_L = "leggett_plus") {
  ex <- list(id = bv, name = mlbl, var = bv, restrict = "fit")
  S  <- bmd_subset(A_V10, EP_NAG, ex)
  df <- data.frame(y = S$y, d = S$d, S$X)
  f_lin <- lm(y ~ ., data = df)
  b1 <- unname(coef(f_lin)["d"])
  sig_r <- summary(f_lin)$sigma
  n_obs <- nrow(df)
  aic_lin <- n_obs * log(sum(residuals(f_lin)^2) / n_obs) + 2 * (length(coef(f_lin)) + 1)

  # Q1 (최하위 사분위) 관측 SD (공변량 집합에 완전히 독립적인 외부 고정 SD!)
  q1_cut <- unname(quantile(df$d, 0.25))
  sd_q1  <- sd(df$y[df$d <= q1_cut])
  y_p95_q1 <- unname(quantile(df$y[df$d <= q1_cut], 0.95))

  # Hybrid 5% / 10% 추가위험 (P0 = 0.05 정규 꼬리 기준: z0 = qnorm(0.95))
  z0 <- qnorm(0.95)
  d_hyb5  <- (z0 - qnorm(1 - (0.05 + 0.05 * 0.95))) * sig_r   # ~0.3489 * sigma
  d_hyb10 <- (z0 - qnorm(1 - (0.05 + 0.10 * 0.95))) * sig_r   # ~0.5870 * sigma

  # 1,000회 부트스트랩 (고정 시드)으로 각 BMR의 BMDL/BMDU 산출
  set.seed(SEED)
  bm_mat <- replicate(NBOOT, {
    ix <- sample.int(n_obs, n_obs, replace = TRUE)
    db <- df[ix, , drop = FALSE]
    fb <- lm(y ~ ., data = db)
    bb <- unname(coef(fb)["d"])
    sb <- summary(fb)$sigma
    if (!is.finite(bb) || bb <= 0) return(c(NA, NA, NA, NA))
    c(sb / bb, sd_q1 / bb, ((z0 - qnorm(1 - 0.0975)) * sb) / bb, ((z0 - qnorm(1 - 0.145)) * sb) / bb)
  })
  get_ci <- function(row_v) {
    v <- row_v[is.finite(row_v) & row_v > 0]
    if (!length(v)) return(c(lo = NA_real_, hi = NA_real_))
    c(lo = unname(quantile(v, 0.05)), hi = unname(quantile(v, 0.95)))
  }
  ci_rsd  <- get_ci(bm_mat[1, ])
  ci_q1sd <- get_ci(bm_mat[2, ])
  ci_hyb5 <- get_ci(bm_mat[3, ])
  ci_hyb10<- get_ci(bm_mat[4, ])

  # 직접 이분형 로지스틱 BMD: ln_nag > Q1 95백분위 (공변량 독립 고정 절단점)
  df$abn <- as.integer(df$y > y_p95_q1)
  f_glm <- suppressWarnings(glm(abn ~ . - y, data = df, family = binomial()))
  b_log <- unname(coef(f_glm)["d"])
  xb <- colMeans(S$X)
  get_eta0 <- function(fit_obj) {
    cf <- coef(fit_obj)
    b0 <- unname(cf[1])
    if (!is.finite(b0)) return(NA_real_)
    cx <- cf[names(xb)]
    cx[!is.finite(cx)] <- 0.0
    unname(b0 + sum(cx * xb))
  }
  eta0 <- get_eta0(f_glm)
  p0_g <- if (is.finite(eta0)) plogis(eta0) else NA_real_
  calc_log_bmd <- function(er, b_est, e0) {
    if (!is.finite(b_est) || b_est <= 0 || !is.finite(e0)) return(NA_real_)
    p0 <- plogis(e0); pt <- p0 + er * (1 - p0)
    if (!is.finite(pt) || pt <= 0 || pt >= 0.999) return(NA_real_)
    val <- (qlogis(pt) - e0) / b_est
    if (!is.finite(val) || val <= 0) NA_real_ else val
  }
  bmd_lg10 <- calc_log_bmd(0.10, b_log, eta0)
  set.seed(SEED)
  lg_boot <- replicate(NBOOT, {
    ix <- sample.int(n_obs, n_obs, replace = TRUE)
    db <- df[ix, , drop = FALSE]
    if (length(unique(db$abn)) < 2L) return(NA_real_)
    fg <- tryCatch(suppressWarnings(glm(abn ~ . - y, data = db, family = binomial())), error = function(e) NULL)
    if (is.null(fg)) return(NA_real_)
    bb <- unname(coef(fg)["d"])
    e0 <- get_eta0(fg)
    calc_log_bmd(0.10, bb, e0)
  })
  ci_lg10 <- get_ci(lg_boot)

  # 하키스틱 / 역치 모형 (Piecewise linear: f(d) = beta * max(0, d - tau))
  tau_grid <- seq(0, unname(quantile(df$d, 0.85)), length.out = 100L)
  fit_hs <- function(d_vec, y_vec, X_mat) {
    best_rss <- Inf; best_tau <- 0; best_b <- NA_real_; best_sig <- NA_real_
    for (tau in tau_grid) {
      z <- pmax(0, d_vec - tau)
      if (sum(z > 0) < 15L) next
      Z <- cbind(1, z, X_mat)
      r <- ols(Z, y_vec)
      if (r$rss < best_rss) {
        best_rss <- r$rss; best_tau <- tau; best_b <- r$beta[2]
        best_sig <- sqrt(r$rss / max(length(y_vec) - (ncol(Z) + 1L), 1L))
      }
    }
    aic_h <- length(y_vec) * log(best_rss / length(y_vec)) + 2 * (ncol(X_mat) + 2 + 1 + 1)
    bmd_h <- if (is.finite(best_b) && best_b > 0) best_tau + best_sig / best_b else NA_real_
    list(tau = best_tau, b = best_b, sig = best_sig, rss = best_rss, aic = aic_h, bmd = bmd_h)
  }
  hs0 <- fit_hs(df$d, df$y, S$X)
  set.seed(SEED)
  hs_boot <- replicate(NBOOT, {
    ix <- sample.int(n_obs, n_obs, replace = TRUE)
    fit_hs(df$d[ix], df$y[ix], S$X[ix, , drop = FALSE])$bmd
  })
  ci_hs <- get_ci(hs_boot)

  mk_row <- function(crit, bmd_v, lo_v, hi_v, note_txt) {
    rv <- rev35_wide(kind, lo_v, mode_L)
    data.frame(
      모형 = mlbl, 기준_또는_모형 = crit, n = n_obs,
      BMD = round(bmd_v, 3), BMDL = round(lo_v, 3), BMDU = round(hi_v, 3),
      흡수량_35y = round(rv$I, 2), 혈중납_35y = round(rv$bpb, 2),
      비고 = note_txt, stringsAsFactors = FALSE
    )
  }

  rbind(
    mk_row("① 주 분석: 1.0 잔차 SD (선형)", sig_r / b1, ci_rsd["lo"], ci_rsd["hi"],
           sprintf("rSD=%.3f (+%.1f%% GM NAG), AIC=%.2f", sig_r, 100*(exp(sig_r)-1), aic_lin)),
    mk_row("② [외부고정] Q1 대조군 관측 1.0 SD", sd_q1 / b1, ci_q1sd["lo"], ci_q1sd["hi"],
           sprintf("Q1 관측 SD=%.3f (공변량 독립, +%.1f%%)", sd_q1, 100*(exp(sd_q1)-1))),
    mk_row("③ [외부고정] Hybrid 5% 추가위험 (P0=5%)", d_hyb5 / b1, ci_hyb5["lo"], ci_hyb5["hi"],
           sprintf("평균이동 Δ=%.3f (0.349 rSD; 5%%→9.75%%)", d_hyb5)),
    mk_row("④ [외부고정] Hybrid 10% 추가위험 (P0=5%)", d_hyb10 / b1, ci_hyb10["lo"], ci_hyb10["hi"],
           sprintf("평균이동 Δ=%.3f (0.587 rSD; 5%%→14.5%%)", d_hyb10)),
    mk_row("⑤ [외부고정] 이분형 로지스틱 10% 추가위험 (>Q1 P95)", bmd_lg10, ci_lg10["lo"], ci_lg10["hi"],
           sprintf("절단=%.2f IU/g Cr (전체 초과 %d/%d명, p0=%.3f)", exp(y_p95_q1), sum(df$abn), n_obs, p0_g)),
    mk_row("⑥ [역치모형] 하키스틱 Piecewise Linear (1.0 SD)", hs0$bmd, ci_hs["lo"], ci_hs["hi"],
           sprintf("추정역치 τ=%.2f µg/g, ΔAIC(역치−선형)=%+.2f", hs0$tau, hs0$aic - aic_lin))
  )
}

tab5_bmr_hs <- rbind(
  run_ext_bmr_and_hockey("bone_Lp",  "Leggett+",           "L", "leggett_plus"),
  run_ext_bmr_and_hockey("bone_Of",  "O'Flaherty/Sweeney", "O", ""),
  run_ext_bmr_and_hockey("bone_L93", "Leggett 1993",       "L", "leggett_1993")
)
print(tab5_bmr_hs)

# ==============================================================================
# [Part 6] 쟁점 ④-2: 노출측정오차 2단계 전파 (30명 ODE 캘리브레이션 + 500회 + SIMEX)
# ==============================================================================
cat("\n=== [6] 쟁점 ④-2: 노출측정오차 2단계 부트스트랩(500회) & SIMEX ===\n")

# Step 6A: 30명 층화 표본에서 실제 2013-2025 BPb에 sigma=0.25 로그오차 주입 -> 뼈 납 재구성 오차 c_err 캘리브레이션
set.seed(20261226L)
sids_cal <- sample(A_V10$sid[A_V10$n_obs >= 2L], 24L)
N_REP_CAL <- 4L
SIG_CAL   <- 0.25

cl_me <- makeCluster(N_CORES)
cal_rows <- tryCatch({
  clusterExport(cl_me, c("D1325","A_V10","sids_cal","BGC_Lp","BGC_Of","kr_bg_blood_yr",
                         "pre2013_occ_ratio","bll_to_bg_intake","N_REP_CAL","SIG_CAL"),
                envir = environment())
  clusterEvalQ(cl_me, {
    suppressPackageStartupMessages(library(deSolve))
    for (f in c("00_common","10_pbpk_leggett","10b_leggett_fast","11_pbpk_oflaherty","11b_oflaherty_fast","12_fit"))
      source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
  })
  parLapply(cl_me, seq_along(sids_cal), function(idx_s) {
    s <- sids_cal[idx_s]
    p <- D1325$P[[s]]; ob <- D1325$obs[[s]]; hh <- D1325$hct[[s]]
    z <- fit_axis(p, ob, NULL, hh)
    s_yr <- as.numeric(format(z$start, "%Y")) + (as.numeric(format(z$start, "%j")) - 1) / 365.25
    t_sv <- if (!is.na(z$t_sv)) z$t_sv else max(z$t_obs)
    te_f <- sort(unique(z$t_obs)); te_a <- sort(unique(c(z$t_obs, t_sv)))
    ix_v <- match(s, A_V10$sid); b0L <- A_V10$bone_Lp[ix_v]; b0O <- A_V10$bone_Of[ix_v]
    gr <- (sqrt(5) - 1) / 2

    mL <- leggett_new(p$sex, p$wt, z$a0, mode = "leggett_plus")
    hf <- of_make_hct_fn_fast(z$hct_t, z$hct_v, if (p$sex == 1) 0.46 else 0.410)
    mO <- oflaherty_new(p$sex, p$wt, z$a0, hct_fn = hf)

    set.seed(1000L + idx_s)
    dL_v <- numeric(N_REP_CAL); dO_v <- numeric(N_REP_CAL)
    for (rep_k in seq_len(N_REP_CAL)) {
      y_pert <- z$y * exp(rnorm(length(z$y), 0, SIG_CAL))
      # Leggett+
      runL <- function(Iv, te_u) {
        f_in <- function(t) { cy <- s_yr + t/Y; if (t < z$t_hire) bll_to_bg_intake(kr_bg_blood_yr(cy), BGC_Lp) else if (cy < 2013) Iv*pre2013_occ_ratio(cy) else Iv }
        st <- leg_run_fast(mL, f_in, max(te_u)+1, t_eval=te_u)
        list(s=st, bl=as.numeric((st[,"RBC"]+st[,"PL"]+st[,"PB"])/(mL$blood_L*10)), t=st[,"time"])
      }
      sseL <- function(Iv) { r <- runL(Iv, te_f); sum((log(pmax(r$bl[match(z$t_obs,r$t)],1e-6)) - log(y_pert))^2) }
      a <- log(0.3); b <- log(2000); cc <- b-gr*(b-a); dd <- a+gr*(b-a); fc <- sseL(exp(cc)); fd <- sseL(exp(dd))
      for (it in 1:26) { if (b-a < 4e-3) break; if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b-gr*(b-a); fc <- sseL(exp(cc)) } else { a <- cc; cc <- dd; fc <- fd; dd <- a+gr*(b-a); fd <- sseL(exp(dd)) } }
      rfL <- runL(exp(0.5*(a+b)), te_a); k_sv <- match(t_sv, rfL$t); gL <- leg_bone_mass_g(mL)
      bL_p <- as.numeric((sum(rfL$s[k_sv,c("CS","CE","CV")])+sum(rfL$s[k_sv,c("TS","TE","TV")]))/sum(gL))
      dL_v[rep_k] <- log(bL_p / b0L)

      # O'Flaherty
      runO <- function(Iv, te_u) {
        f_in <- function(t) { cy <- s_yr + t/Y; if (t < z$t_hire) bll_to_bg_intake(kr_bg_blood_yr(cy), BGC_Of) else if (cy < 2013) Iv*pre2013_occ_ratio(cy) else Iv }
        st <- of_run_fast(mO, f_in, max(te_u)+1, t_eval=te_u)
        list(s=st, bl=as.numeric(st[,"BLOOD"]/(mO$VBL*10)), t=st[,"time"])
      }
      sseO <- function(Iv) { r <- runO(Iv, te_f); sum((log(pmax(r$bl[match(z$t_obs,r$t)],1e-6)) - log(y_pert))^2) }
      a <- log(0.3); b <- log(2000); cc <- b-gr*(b-a); dd <- a+gr*(b-a); fc <- sseO(exp(cc)); fd <- sseO(exp(dd))
      for (it in 1:26) { if (b-a < 4e-3) break; if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b-gr*(b-a); fc <- sseO(exp(cc)) } else { a <- cc; cc <- dd; fc <- fd; dd <- a+gr*(b-a); fd <- sseO(exp(dd)) } }
      rfO <- runO(exp(0.5*(a+b)), te_a); k_sv <- match(t_sv, rfO$t); gO <- of_bone_mass_g(mO)
      bO_p <- as.numeric((sum(rfO$s[k_sv,OF_CORT_COLS])+as.numeric(rfO$s[k_sv,"TRAB"]))/sum(gO))
      dO_v[rep_k] <- log(bO_p / b0O)
    }
    data.frame(sid = s, n_obs = nrow(ob),
               sd_ln_L = sd(dL_v), sd_ln_O = sd(dO_v),
               c_L = sd(dL_v) * sqrt(nrow(ob)) / SIG_CAL,
               c_O = sd(dO_v) * sqrt(nrow(ob)) / SIG_CAL)
  })
}, finally = try(stopCluster(cl_me), silent = TRUE))
df_cal <- do.call(rbind, cal_rows)
c_err_L <- median(df_cal$c_L, na.rm = TRUE)
c_err_O <- median(df_cal$c_O, na.rm = TRUE)
cat(sprintf("  ODE 캘리브레이션 전파계수 c_err: Leggett+ = %.3f | O'Flaherty = %.3f (SD_ln_bone ≈ c_err * sigma / sqrt(n_i))\n",
            c_err_L, c_err_O))

# Step 6B: 500회 2단계 부트스트랩 (sigma = 0.25 내부 RMSE 및 0.36 시간분리 RMSE) + SIMEX 외삽
run_me_simex <- function(bv, mlbl, kind, c_err) {
  k_ok <- !is.na(A_V10$ln_nag) & !is.na(A_V10[[bv]]) & !is.na(A_V10$n_obs)
  for (cc in BMD_CVU) k_ok <- k_ok & !is.na(A_V10[[cc]])
  df <- A_V10[k_ok, , drop = FALSE]
  f_lm <- as.formula(paste("ln_nag ~ d_use +", paste(BMD_CVU, collapse = " + ")))
  df$d_use <- df[[bv]]
  fit0 <- lm(f_lm, data = df)
  b0   <- unname(coef(fit0)["d_use"]); s0 <- summary(fit0)$sigma; bmd0 <- s0 / b0

  # 500회 2단계 부트스트랩 (표본 재추출 + 개인별 n_i 반영 뼈 납 로그오차 주입)
  run_2stage <- function(sig_obs, B = 500L) {
    set.seed(SEED)
    sd_i <- c_err * sig_obs / sqrt(pmax(df$n_obs, 1))
    res_m <- replicate(B, {
      ix <- sample.int(nrow(df), nrow(df), TRUE)
      db <- df[ix, , drop = FALSE]
      db$d_use <- db[[bv]] * exp(rnorm(nrow(db), 0, sd_i[ix]))
      fb <- lm(f_lm, data = db)
      bb <- unname(coef(fb)["d_use"]); sb <- summary(fb)$sigma
      if (!is.finite(bb) || bb <= 0) c(NA_real_, NA_real_) else c(bb, sb / bb)
    })
    bv_ok <- res_m[1, is.finite(res_m[1, ])]
    bmd_ok <- res_m[2, is.finite(res_m[2, ]) & res_m[2, ] > 0]
    list(b_med = median(bv_ok), bmd_med = median(bmd_ok),
         bmdl = unname(quantile(bmd_ok, 0.05)), bmdu = unname(quantile(bmd_ok, 0.95)))
  }
  st0  <- run_2stage(0.00, 500L)
  st25 <- run_2stage(0.25, 500L)
  st36 <- run_2stage(0.36, 500L)

  # SIMEX (lambda = 0, 0.5, 1.0, 1.5, 2.0 -> quadratic extrapolation to lambda = -1)
  lams <- c(0.0, 0.5, 1.0, 1.5, 2.0)
  sd_25 <- c_err * 0.25 / sqrt(pmax(df$n_obs, 1))
  set.seed(SEED)
  b_lam <- vapply(lams, function(lam) {
    if (lam == 0) return(b0)
    mean(replicate(200L, {
      db <- df; db$d_use <- db[[bv]] * exp(rnorm(nrow(db), 0, sqrt(lam) * sd_25))
      unname(coef(lm(f_lm, data = db))["d_use"])
    }), na.rm = TRUE)
  }, numeric(1))
  fq <- lm(b_lam ~ lams + I(lams^2))
  b_simex <- unname(predict(fq, newdata = data.frame(lams = -1.0)))
  # 보수적 잔차 SD(s0)로 SIMEX BMD 및 비례 조정 BMDL 산출
  bmd_simex  <- if (is.finite(b_simex) && b_simex > 0) s0 / b_simex else NA_real_
  bmdl_simex <- if (is.finite(b_simex) && b_simex > 0) st0$bmdl * (b0 / b_simex) else NA_real_

  mk_r <- function(sc, slp, bmdv, bmdlv, bmduv, nt) {
    rv <- rev35_wide(kind, bmdlv, "leggett_plus")
    data.frame(모형 = mlbl, 시나리오 = sc, 기울기_beta = round(slp, 5),
               기울기_변화pct = round(100 * (slp / b0 - 1), 1),
               BMD = round(bmdv, 3), BMDL = round(bmdlv, 3), BMDU = round(bmduv, 3),
               혈중납_35y = round(rv$bpb, 2), 비고 = nt, stringsAsFactors = FALSE)
  }
  rbind(
    mk_r("① 기본 부트스트랩 (σ_obs = 0, 측정오차 미전파)", b0, bmd0, st0$bmdl, st0$bmdu, "기준선 (500회)"),
    mk_r("② 2단계 부트스트랩 (σ_obs = 0.25, 내부 RMSE)", st25$b_med, st25$bmd_med, st25$bmdl, st25$bmdu,
         sprintf("c_err=%.3f, 중앙 σ_lnB=%.3f", c_err, median(c_err * 0.25 / sqrt(pmax(df$n_obs, 1))))),
    mk_r("③ 2단계 부트스트랩 (σ_obs = 0.36, 2026 검증 RMSE)", st36$b_med, st36$bmd_med, st36$bmdl, st36$bmdu,
         sprintf("c_err=%.3f, 중앙 σ_lnB=%.3f", c_err, median(c_err * 0.36 / sqrt(pmax(df$n_obs, 1))))),
    mk_r("④ SIMEX 오차 보정 외삽 (σ_obs = 0.25 → λ = −1)", b_simex, bmd_simex, bmdl_simex, NA_real_,
         sprintf("기울기 감쇠율=%.1f%% (고전적 오차 방향)", 100 * (1 - b0 / b_simex)))
  )
}

tab6_me <- rbind(
  run_me_simex("bone_Lp", "Leggett+",           "L", c_err_L),
  run_me_simex("bone_Of", "O'Flaherty/Sweeney", "O", c_err_O)
)
print(tab6_me)

# ==============================================================================
# [Part 7] Minor #4: 개인 공기 중 납 시료 대 적합 흡수량 비교 보충표 (가용 시)
# ==============================================================================
cat("\n=== [7] Minor #4: 개인 공기 중 납 vs PBPK 적합 흡수량 보충표 ===\n")
tab7_air <- data.frame(메모 = "data/personal_air_dust.csv 미발견", stringsAsFactors = FALSE)
if (file.exists(AIR_CSV_PATH)) {
  PA <- read.csv(AIR_CSV_PATH, colClasses = "character", check.names = FALSE, encoding = "UTF-8", na.strings = character(0))
  cn_t <- intersect(c("총분진, ug/m3", "tot"), names(PA))
  cn_r <- intersect(c("호흡성분진, ug/m3", "resp"), names(PA))
  cn_p <- intersect(c("개인ID", "pid", "sid"), names(PA))
  if (length(cn_t) && length(cn_p)) {
    PA$pid <- trimws(PA[[cn_p[1]]])
    PA$tot <- suppressWarnings(as.numeric(trimws(PA[[cn_t[1]]])))
    PA$resp <- if (length(cn_r)) suppressWarnings(as.numeric(trimws(PA[[cn_r[1]]]))) else NA_real_
    if ("총분진_마스터등재" %in% names(PA)) PA$tot[toupper(trimws(PA[["총분진_마스터등재"]])) == "N"] <- NA_real_
    if ("출처" %in% names(PA)) PA <- PA[!grepl("개인ID 없음", PA[["출처"]]), , drop = FALSE]
    PA <- PA[PA$pid != "", , drop = FALSE]
    pids <- unique(PA$pid)
    GA <- data.frame(
      sid  = pids,
      tot  = sapply(pids, function(s) { v <- PA$tot[PA$pid == s]; if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE) }),
      resp = sapply(pids, function(s) { v <- PA$resp[PA$pid == s]; if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE) }),
      stringsAsFactors = FALSE
    )
    MA <- merge(GA, A_V10[, c("sid","industry","pbb","I_Lp","I_Of","bone_Lp","bone_Of")], by = "sid")
    mk_air_r <- function(xcol, ycol, xlbl, ylbl) {
      ok <- is.finite(MA[[xcol]]) & MA[[xcol]] > 0 & is.finite(MA[[ycol]]) & MA[[ycol]] > 0
      lx <- log(MA[[xcol]][ok]); ly <- log(MA[[ycol]][ok])
      fm <- summary(lm(ly ~ lx))
      data.frame(공기지표 = xlbl, 체내지표 = ylbl, n = sum(ok),
                 공기_GM = round(exp(mean(lx)), 2), 체내_GM = round(exp(mean(ly)), 2),
                 로그기울기 = round(fm$coefficients[2, 1], 3),
                 Pearson_log_r = round(cor(lx, ly), 3),
                 R2_pct = round(100 * fm$r.squared, 1),
                 p값 = signif(fm$coefficients[2, 4], 3), stringsAsFactors = FALSE)
    }
    tab7_air <- rbind(
      mk_air_r("tot",  "I_Lp",    "개인 총분진 납 (µg/m³)", "적합 흡수량 — Leggett+ (µg/d)"),
      mk_air_r("tot",  "I_Of",    "개인 총분진 납 (µg/m³)", "적합 흡수량 — O'Flaherty (µg/d)"),
      mk_air_r("tot",  "pbb",     "개인 총분진 납 (µg/m³)", "2026 연구 혈중 납 (µg/dL)"),
      mk_air_r("tot",  "bone_Lp", "개인 총분진 납 (µg/m³)", "재구성 뼈 중 납 — Leggett+ (µg/g)"),
      mk_air_r("resp", "I_Lp",    "개인 호흡성 납 (µg/m³)", "적합 흡수량 — Leggett+ (µg/d)"),
      mk_air_r("resp", "I_Of",    "개인 호흡성 납 (µg/m³)", "적합 흡수량 — O'Flaherty (µg/d)")
    )
    print(tab7_air)
  }
}

# 엑셀 저장
wb <- createWorkbook()
sheets_v12 <- list(
  "1a_BMDL_분포백분위"        = tab1a_pct,
  "1b_교차역산_반증검사"      = tab1b_cross,
  "2a_Table4_비교축교정_MCSE" = tab2a_mc,
  "2b_5명대리_vs_32명검증"    = tab2b_sur,
  "3a_Table1_IQR_구획분포"    = tab3a_iqr,
  "3b_KXRF_치밀골_대조"       = tab3b_kxrf,
  "3c_근속_전직_정밀감사"     = tab3c_audit,
  "4_2026검증_나이브벤치마크" = tab4_naive,
  "5_외부고정BMR_하키스틱"    = tab5_bmr_hs,
  "6_노출측정오차_2단계SIMEX" = tab6_me,
  "7_공기중납_대_적합흡수량"  = tab7_air
)
for (sn in names(sheets_v12)) { addWorksheet(wb, sn); writeData(wb, sn, sheets_v12[[sn]]) }
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
cat(sprintf("\n[저장] %s 완료!\n", OUT_XLSX))

# ==============================================================================
# [Part 8] 개정 영문 그림 2종 (outputs/figures_step04/, 300 dpi PNG + PDF)
#   - Figure 3: 사분위(Q1–Q4) 공변량 보정 평균±SE 추가 (Minor #5)
#   - Figure 4: 결정론 BMD & BMDL 기준선·마커 표시 (쟁점 ②)
# ==============================================================================
cat("\n=== [8] 개정 영문 그림 2종 생성 (outputs/figures_step04/) ===\n")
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
      panel.grid.major.y = element_line(colour = "#ECECEC", linewidth = 0.35),
      panel.grid.minor   = element_blank(),
      legend.background  = element_rect(fill = alpha("white", 0.92), colour = "#CCCCCC", linewidth = 0.3),
      legend.text        = element_text(size = bs - 1.4),
      plot.margin        = margin(8, 12, 8, 8)
    )
}

# 8A. Figure 3 (v12): Decile means + Quartile (Q1–Q4) adjusted means + Observed range + BMD/BMDL
mk_dr_v12 <- function(bv, ttl, xl, bmd_res, show_leg = TRUE) {
  ex <- list(id = bv, name = ttl, var = bv, restrict = "fit")
  S  <- bmd_subset(A_V10, EP_NAG, ex)
  M  <- cbind(1, S$d, S$X); b <- lstsq(M, S$y); xb <- colMeans(S$X)
  adj <- S$y - as.numeric((S$X - matrix(xb, nrow(S$X), ncol(S$X), byrow = TRUE)) %*% b[-(1:2)])
  pts <- data.frame(bone = S$d, nag = exp(adj))

  pts$dec <- cut(pts$bone, quantile(pts$bone, seq(0, 1, 0.1)), include.lowest = TRUE)
  dec <- do.call(rbind, lapply(split(pts, pts$dec), function(g) {
    data.frame(bone = mean(g$bone), m = mean(g$nag), se = sd(g$nag) / sqrt(nrow(g)))
  }))
  pts$qrt <- cut(pts$bone, quantile(pts$bone, seq(0, 1, 0.25)), include.lowest = TRUE, labels = c("Q1","Q2","Q3","Q4"))
  qrt <- do.call(rbind, lapply(split(pts, pts$qrt), function(g) {
    data.frame(qlab = as.character(g$qrt[1]), bone = median(g$bone), m = mean(g$nag), se = sd(g$nag) / sqrt(nrow(g)))
  }))

  omin <- min(pts$bone); omax <- max(pts$bone); gx <- seq(0, omax * 1.03, length.out = 200)
  s2 <- sum((S$y - as.numeric(M %*% b))^2) / (nrow(M) - ncol(M)); cb <- s2 * .pinv(t(M) %*% M)
  Mg <- cbind(1, gx, matrix(xb, length(gx), length(xb), byrow = TRUE))
  eh <- as.numeric(Mg %*% b); se_e <- sqrt(pmax(0, rowSums((Mg %*% cb) * Mg)))
  ldf <- data.frame(bone = gx, pred = exp(eh), lo = exp(eh - 1.96 * se_e), hi = exp(eh + 1.96 * se_e))
  ymax <- 12.2; dx <- omax * 0.026

  ggplot() +
    annotate("rect", xmin = omin, xmax = omax, ymin = 0, ymax = Inf, fill = "#F5F7FA", alpha = 0.45) +
    geom_vline(xintercept = omin, colour = "#888888", linetype = "dotted", linewidth = 0.55) +
    geom_ribbon(data = ldf, aes(x = bone, ymin = lo, ymax = hi), fill = "#C86D3B", alpha = 0.16) +
    geom_point(data = pts, aes(x = bone, y = nag), colour = "#C8C8C8", alpha = 0.48, size = 1.4) +
    geom_line(data = ldf, aes(x = bone, y = pred, colour = "Linear fit (95% CI)"), linewidth = 1.05) +
    geom_errorbar(data = dec, aes(x = bone, ymin = m - se, ymax = m + se), width = omax * 0.014, colour = "#6C8EAD", linewidth = 0.50) +
    geom_point(data = dec, aes(x = bone, y = m, shape = "Decile mean ± SE"), size = 2.0, colour = "#6C8EAD", fill = "#6C8EAD") +
    geom_errorbar(data = qrt, aes(x = bone, ymin = m - se, ymax = m + se), width = omax * 0.022, colour = "#1B365D", linewidth = 0.85) +
    geom_point(data = qrt, aes(x = bone, y = m, shape = "Quartile mean ± SE (Q1–Q4)"), size = 3.2, colour = "#1B365D", fill = "#1B365D") +
    geom_text(data = qrt, aes(x = bone, y = m - se - 0.52, label = qlab), size = 2.6, fontface = "bold", colour = "#1B365D", family = FONT_EN) +
    geom_vline(xintercept = bmd_res$bmdl, colour = "#A62A2A", linewidth = 0.85) +
    geom_vline(xintercept = bmd_res$bmd,  colour = "#A62A2A", linewidth = 0.85, linetype = "dashed") +
    annotate("text", x = bmd_res$bmdl - dx, y = ymax * 0.80, label = sprintf("BMDL = %.2f", bmd_res$bmdl), angle = 90, hjust = 0.5, colour = "#A62A2A", fontface = "bold", size = 3.2, family = FONT_EN) +
    annotate("text", x = bmd_res$bmd  - dx, y = ymax * 0.80, label = sprintf("BMD = %.2f",  bmd_res$bmd),  angle = 90, hjust = 0.5, colour = "#A62A2A", size = 3.1, family = FONT_EN) +
    scale_colour_manual(name = NULL, values = c("Linear fit (95% CI)" = "#C86D3B")) +
    scale_shape_manual(name = NULL, values = c("Quartile mean ± SE (Q1–Q4)" = 18, "Decile mean ± SE" = 16)) +
    coord_cartesian(ylim = c(0, ymax)) +
    labs(title = ttl,
         subtitle = sprintf("n = %d | Observed range: %.2f–%.1f µg/g (BMDL at %.0fth pct)",
                            bmd_res$n, omin, omax, 100 * mean(pts$bone <= bmd_res$bmdl)),
         x = xl, y = "Covariate-Adjusted Urinary NAG (IU/g Cr)") +
    theme_ehp(10) +
    theme(legend.position = if (show_leg) c(0.74, 0.84) else "none",
          legend.spacing.y = unit(0.03, "cm"), legend.key.height = unit(0.34, "cm"))
}

p3A <- mk_dr_v12("bone_Lp", "A. Leggett+ (OEHHA 2013/2015)",          "Reconstructed Bone Lead — Leggett+ (µg/g)",          r0_Lp, TRUE)
p3B <- mk_dr_v12("bone_Of", "B. O'Flaherty (2000) / Sweeney (2021)", "Reconstructed Bone Lead — O'Flaherty/Sweeney (µg/g)", r0_Of, FALSE) + labs(y = NULL)
save_ehp(p3A + p3B, "Figure3_BonePb_UrinaryNAG_DoseResponse", 11.0, 4.9)

# 8B. Figure 4 (v12): Include Deterministic BMD & Deterministic BMDL reference markers!
t1_vd <- read.xlsx(MC_V10_XLSX, sheet = "Track1_분산분해")
mk_mc_v12 <- function(mod_key, ttl, det_bmd_bn, det_bmdl_bn, det_bmd_bp, det_bmdl_bp, show_leg = TRUE) {
  df_mc <- t1_raw[t1_raw$모형 == mod_key, ]
  vd    <- t1_vd[t1_vd$모형 == mod_key, ]
  med_b <- median(df_mc$pod_bone, na.rm = TRUE)
  med_l <- median(df_mc$bll_35,   na.rm = TRUE)
  br <- df_mc$pod_bone / med_b
  lr <- df_mc$bll_35   / med_l
  lv <- c("Reconstructed Bone Pb\nBMD Draw (µg/g)", "Inverse-Mapped 35-y\nBPb (µg/dL)")
  dv <- rbind(data.frame(kind = lv[1], val = br), data.frame(kind = lv[2], val = lr))
  dv$kind <- factor(dv$kind, levels = lv)
  qb <- quantile(br, c(0.05, 0.95), na.rm = TRUE); ql <- quantile(lr, c(0.05, 0.95), na.rm = TRUE)
  sd_df <- data.frame(kind = factor(lv, levels = lv), lo = c(qb[1], ql[1]), hi = c(qb[2], ql[2]),
                      lbl = c(sprintf("%.2f×", qb[2]/qb[1]), sprintf("%.2f×", ql[2]/ql[1])))
  ref_pts <- data.frame(
    kind = factor(rep(lv, each = 2), levels = lv),
    val  = c(det_bmd_bn/med_b, det_bmdl_bn/med_b, det_bmd_bp/med_l, det_bmdl_bp/med_l),
    ref  = factor(rep(c("Deterministic BMD", "Deterministic BMDL (≈ P5)"), 2),
                  levels = c("Deterministic BMD", "Deterministic BMDL (≈ P5)"))
  )
  pbpk_txt <- if (vd$PBPK모수_pct < 0.1) "<0.1%" else sprintf("~%.1f%%", vd$PBPK모수_pct)
  sub_t <- sprintf("Within specified distributions:\nEpi sampling ~%.0f%% | PBPK %s", vd$역학표본_pct, pbpk_txt)

  ggplot(dv, aes(x = kind, y = val, fill = kind)) +
    geom_hline(yintercept = 1, linetype = "dotted", colour = "#888888") +
    geom_violin(trim = TRUE, alpha = 0.78, colour = NA, width = 0.72) +
    geom_errorbar(data = sd_df, aes(x = kind, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.26, linewidth = 0.8, colour = "#222222") +
    geom_point(data = ref_pts, aes(x = kind, y = val, shape = ref, colour = ref), inherit.aes = FALSE, size = 3.1, stroke = 0.9) +
    geom_text(data = sd_df, aes(x = kind, y = hi * 1.22, label = lbl), inherit.aes = FALSE, fontface = "bold", size = 3.8,
              colour = c("#A64B2A", "#2C5E3B"), family = FONT_EN) +
    annotate("label", x = 2.0, y = 0.21, label = sub_t, size = 2.6, colour = "#222222", fill = "#F8F9FA", linewidth = 0.25, family = FONT_EN) +
    scale_fill_manual(values = setNames(c("#E29B74", "#7FA48B"), lv), guide = "none") +
    scale_shape_manual(name = NULL, values = c("Deterministic BMD" = 16, "Deterministic BMDL (≈ P5)" = 17)) +
    scale_colour_manual(name = NULL, values = c("Deterministic BMD" = "#1B365D", "Deterministic BMDL (≈ P5)" = "#A62A2A")) +
    scale_y_log10(breaks = c(0.1, 0.3, 0.5, 1, 2, 3, 5, 10), limits = c(0.11, 12.5)) +
    labs(title = ttl, x = NULL, y = "Ratio to Monte Carlo Median (Log Scale)") +
    theme_ehp(10.2) +
    theme(legend.position = if (show_leg) c(0.68, 0.90) else "none",
          legend.key.height = unit(0.34, "cm"))
}

p4A <- mk_mc_v12("Leggett+",        "A. Leggett+ Implementation (n = 400)",          r0_Lp$bmd, r0_Lp$bmdl, det_bmd_L$bpb, det_bmdl_L$bpb, TRUE)
p4B <- mk_mc_v12("O'Flaherty 2000", "B. O'Flaherty/Sweeney Implementation (n = 400)", r0_Of$bmd, r0_Of$bmdl, det_bmd_O$bpb, det_bmdl_O$bpb, FALSE) + labs(y = NULL)
save_ehp(p4A + p4B, "Figure4_Uncertainty_Propagation", 10.2, 5.1)

cat(sprintf("\n[완료] EHP_04 v12 심사 최종 검증 종료 (총 %.1f초)!\n  - %s\n  - %s/\n",
            as.numeric(difftime(Sys.time(), t_all0, units = "secs")), OUT_XLSX, OUT_FIG_DIR))
