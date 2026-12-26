# ==============================================================================
# R/11_pbpk_oflaherty.R
#   Published-reference adult O'Flaherty (2000) / Sweeney (2021) dodoel.csl PBPK
#   16 compartments (blood, liver, kidney, well-perfused, poorly-perfused,
#   trabecular bone, 8-shell cortical canalicular diffusion, urine, feces)
#   Units: ug, L, day | Integrator: deSolve::lsoda
#   Supports individual time-varying hematocrit via linear interpolation (hct_fn)
# ==============================================================================
suppressMessages(library(deSolve))

OF_NAMES <- c("BLOOD","LIVER","KIDNEY","WELL","POOR","TRAB",
              "AB1","AB2","AB3","AB4","AB5","AB6","AB7","AB8",
              "URINE","FECES")
OF_CORT_COLS <- paste0("AB", 1:8)
AGE_D <- 365.25

# Published adult parameters from O'Flaherty (2000) / Sweeney (2021) dodoel.csl
of_P_orig <- list(
  PL = 50.0, PK = 50.0, PW = 50.0, PP = 2.0,
  LEAD = 15000.0,
  BIND = 2700.0,   # ug/L RBC (2.7 mg/L)
  KBIND = 7.5,     # ug/L plasma (0.0075 mg/L)
  G = 1.2,
  VBLC = 0.0670, VLC = 0.0250, VKC = 0.0085, VWC = 0.160, VBLWPC = 0.0576,
  QCC = 124100.0 / 365.0,  # 340.0 L/day/kg^0.74
  QLC = 0.250, QKC = 0.170, QWC = 0.440, QBONEC = 0.0500, CON = 0.650,
  BASE = 0.10,             # Adult baseline bone remodeling rate (1/yr)
  C1 = 1.0, C2A = 0.9, C3 = 50.0,
  f_renal = 0.70,          # Renal fraction of total clearance (biliary = 0.30)
  D0 = 5.0e-7, R0 = 5.0e-7, P0M = 0.02, P0F = 0.01,
  S_CAN = 0.000126,
  RAD = c(2.7e-5, 5.2e-5, 7.9e-5, 1.06e-4, 1.33e-4, 1.60e-4, 1.87e-4, 2.14e-4)
)

# Piecewise-linear hematocrit interpolator (falls back to sex-specific default)
of_make_hct_fn <- function(t_vec, v_vec, default_hct = 0.452) {
  if (is.null(t_vec) || length(t_vec) == 0L || is.null(v_vec) || length(v_vec) == 0L) {
    force(default_hct)
    return(function(t) default_hct)
  }
  ok <- is.finite(t_vec) & is.finite(v_vec)
  t_vec <- t_vec[ok]; v_vec <- v_vec[ok]
  if (length(t_vec) == 0L) {
    force(default_hct)
    return(function(t) default_hct)
  }
  o <- order(t_vec)
  t_vec <- t_vec[o]; v_vec <- v_vec[o]
  # Average duplicate measurements taken on the same date
  if (any(duplicated(t_vec))) {
    u_t <- unique(t_vec)
    v_vec <- vapply(u_t, function(tt) mean(v_vec[t_vec == tt]), numeric(1))
    t_vec <- u_t
  }
  n <- length(t_vec)
  if (n == 1L) {
    v0 <- v_vec[1L]
    return(function(t) v0)
  }
  function(t) {
    if (t <= t_vec[1L]) return(v_vec[1L])
    if (t >= t_vec[n])  return(v_vec[n])
    i <- findInterval(t, t_vec)
    if (i >= n) return(v_vec[n])
    w <- (t - t_vec[i]) / (t_vec[i + 1L] - t_vec[i])
    v_vec[i] + w * (v_vec[i + 1L] - v_vec[i])
  }
}
of_make_hct_fn_fast <- of_make_hct_fn

oflaherty_new <- function(sex = 1, weight = 70.0, age_yr = 20.0,
                          hct_fn = NULL, params = NULL, hct = NULL) {
  p <- of_P_orig
  if (!is.null(params)) {
    for (k in intersect(names(params), names(p))) p[[k]] <- params[[k]]
  }
  default_hct <- if (!is.null(hct)) hct else if (sex == 1) 0.452 else 0.410
  if (is.null(hct_fn)) {
    hct_fn <- of_make_hct_fn(numeric(0), numeric(0), default_hct)
  }

  VBL   <- p$VBLC * weight
  VL    <- p$VLC  * weight
  VK    <- p$VKC  * weight
  VBLWP <- p$VBLWPC * weight
  VWT   <- p$VWC  * weight
  VW    <- VWT - (VL + VK + VBLWP)
  VBONE <- 0.0168 * (weight ^ 1.188)
  WBONE <- 0.0290 * (weight ^ 1.21)
  DBONE <- WBONE / VBONE
  CVBONE <- 0.80 * VBONE
  TVBONE <- VBONE - CVBONE
  WASH  <- 0.0138 * (weight ^ 1.25)
  VP    <- weight - (VWT + VBONE + (VBL - VBLWP))

  QC  <- p$QCC * (weight ^ 0.74)
  QL  <- p$QLC * QC
  QK  <- p$QKC * QC
  QW  <- p$QWC * QC
  QB  <- p$QBONEC * QC
  TQB <- p$CON * QB
  CQB <- QB - TQB
  QP  <- QC - (QL + QK + QW + QB)

  # Adult bone remodeling (L bone / day)
  base_d <- p$BASE / 365.0
  BFR  <- base_d * VBONE
  TBFR <- p$CON * BFR
  CBFR <- BFR - TBFR
  TBRR <- TBFR
  CBRR <- CBFR

  # Adult GFR (L plasma / day)
  GFR <- if (weight <= 11.7) (708.5 * (weight ^ 1.3774)) / 365.0 else (4391.9 * (weight ^ 0.636)) / 365.0

  # Cortical 8-shell canalicular diffusion geometry (dodoel.csl)
  P0 <- if (sex == 1) p$P0M else p$P0F
  P_diff <- P0 / DBONE
  R_diff <- p$R0 / DBONE
  D_diff <- p$D0 / DBONE
  rads <- p$RAD
  L_can <- 1000.0 / (pi * (rads[8L] ^ 2))
  v_cum <- pi * (rads ^ 2)
  v_sh  <- diff(c(0.0, v_cum))
  F_sh  <- v_sh / v_cum[8L]
  S_sh  <- 2.0 * pi * rads[1:7]
  k_surf <- p$S_CAN * L_can * CVBONE / 1000.0
  k_diff <- D_diff * CVBONE * L_can / 1000.0

  list(
    sex = sex, wt = weight, age0 = age_yr, p = p,
    hct_fn = hct_fn, HCTA = hct_fn(0.0),
    PL = p$PL, PK = p$PK, PW = p$PW, PP = p$PP,
    LEAD = p$LEAD, BIND = p$BIND, KBIND = p$KBIND, G = p$G,
    VBL = VBL, VL = VL, VK = VK, VW = VW, VP = VP,
    VBONE = VBONE, WBONE = WBONE, DBONE = DBONE,
    CVBONE = CVBONE, TVBONE = TVBONE, WASH = WASH,
    QC = QC, QL = QL, QK = QK, QW = QW, QP = QP, QB = QB, TQB = TQB, CQB = CQB,
    TBFR = TBFR, CBFR = CBFR, TBRR = TBRR, CBRR = CBRR,
    GFR = GFR, C1 = p$C1, C2A = p$C2A, C3 = p$C3, f_renal = p$f_renal,
    P_diff = P_diff, R_diff = R_diff, D_diff = D_diff,
    F_sh = F_sh, S_sh = S_sh, k_surf = k_surf, k_diff = k_diff
  )
}

.of_cp_from_cb <- function(cb, hct, bind, kbind, g) {
  if (cb <= 0.0) return(0.0)
  pf <- 1.0 - hct
  a  <- pf + hct * g
  b  <- hct * bind + g * hct * kbind + pf * kbind - cb
  (-b + sqrt(b * b + 4.0 * kbind * cb * a)) / (2.0 * a)
}

.of_cb_from_cp <- function(cp, hct, bind, kbind, g) {
  if (cp <= 0.0) return(0.0)
  (1.0 - hct) * cp + hct * cp * (g + bind / (kbind + cp))
}

of_deriv <- function(t, y, parms) {
  m <- parms$m; intake <- parms$intake
  hct <- m$hct_fn(t)
  CB  <- max(y[1L], 0.0) / m$VBL
  CP  <- .of_cp_from_cb(CB, hct, m$BIND, m$KBIND, m$G)

  CBPL <- max(y[2L], 0.0) / (m$VL * m$PL); CBL <- .of_cb_from_cp(CBPL, hct, m$BIND, m$KBIND, m$G)
  CBPK <- max(y[3L], 0.0) / (m$VK * m$PK); CBK <- .of_cb_from_cp(CBPK, hct, m$BIND, m$KBIND, m$G)
  CBPW <- max(y[4L], 0.0) / (m$VW * m$PW); CBW <- .of_cb_from_cp(CBPW, hct, m$BIND, m$KBIND, m$G)
  CBPP <- max(y[5L], 0.0) / (m$VP * m$PP); CBP <- .of_cb_from_cp(CBPP, hct, m$BIND, m$KBIND, m$G)

  age  <- m$age0 + t / AGE_D
  FRX  <- m$C1 * (1.0 - m$C2A / (1.0 + m$C3 * exp(-age)))
  QEG  <- FRX * m$GFR
  RAKX <- (m$f_renal * QEG) * CBPK
  RALX <- ((1.0 - m$f_renal) * QEG) * CBPL

  RAL <- m$QL * (CB - CBL) - RALX
  RAK <- m$QK * (CB - CBK) - RAKX
  RAW <- m$QW * (CB - CBW)
  RAP <- m$QP * (CB - CBP)

  # Trabecular bone (adult remodeling)
  TCMA   <- y[6L] / m$TVBONE
  TRAFBA <- m$LEAD * m$TBFR * CP
  TRARBA <- m$TBRR * TCMA
  dTRAB  <- TRAFBA - TRARBA
  TCBHA  <- CB + (TRARBA - TRAFBA) / m$TQB

  # Cortical bone (adult remodeling + 8-shell canalicular diffusion)
  ab <- y[7:14]
  CCB    <- sum(ab) / m$CVBONE
  CRAFBA <- m$LEAD * m$CBFR * CP
  CRARBA <- m$CBRR * CCB
  CCBHA  <- CB + (CRARBA - CRAFBA) / m$CQB
  CCBPHA <- .of_cp_from_cb(CCBHA, hct, m$BIND, m$KBIND, m$G)

  cb_sh <- ab / (m$CVBONE * m$F_sh)
  RDBIN <- m$k_surf * (m$P_diff * CCBPHA)
  RDBEX <- m$k_surf * (m$R_diff * cb_sh[1L])
  CBDA  <- CCBHA + (RDBEX - RDBIN) / m$CQB

  net_rem <- CRAFBA - CRARBA
  S <- m$S_sh; F_sh <- m$F_sh; kd <- m$k_diff
  dAB <- numeric(8L)
  dAB[1L] <- (RDBIN - RDBEX) - kd * S[1L] * (cb_sh[1L] - cb_sh[2L]) + F_sh[1L] * net_rem
  for (i in 2:7) {
    dAB[i] <- kd * (cb_sh[i - 1L] * S[i - 1L] + cb_sh[i + 1L] * S[i] -
                    cb_sh[i] * (S[i - 1L] + S[i])) + F_sh[i] * net_rem
  }
  dAB[8L] <- kd * (cb_sh[7L] * S[7L] - cb_sh[8L] * S[7L]) + F_sh[8L] * net_rem

  dBLOOD <- intake(t) +
    m$QL * (CBL - CB) + m$QK * (CBK - CB) + m$QW * (CBW - CB) + m$QP * (CBP - CB) +
    m$TQB * (TCBHA - CB) + m$CQB * (CBDA - CB)

  list(c(dBLOOD, RAL, RAK, RAW, RAP, dTRAB, dAB, RAKX, RALX))
}

of_run <- function(m, intake, t_end, t_eval = NULL, rtol = 1e-6, atol = 1e-9, hmax = 60) {
  y0 <- setNames(numeric(16L), OF_NAMES)
  times <- if (is.null(t_eval)) c(0, t_end) else sort(unique(c(0, t_eval)))
  lsoda(y = y0, times = times, func = of_deriv, parms = list(m = m, intake = intake),
        rtol = rtol, atol = atol, hmax = hmax)
}

of_blood <- function(m, row) unname(row[["BLOOD"]] / (m$VBL * 10.0))
of_bone_mass_g <- function(m) { ash <- m$WASH * 1000.0; c(cort = 0.80 * ash, trab = 0.20 * ash) }
of_bone <- function(m, row) {
  g <- of_bone_mass_g(m)
  cc <- sum(row[OF_CORT_COLS]) / g[["cort"]]
  tt <- row[["TRAB"]] / g[["trab"]]
  tot <- (cc * g[["cort"]] + tt * g[["trab"]]) / (g[["cort"]] + g[["trab"]])
  c(cort = unname(cc), trab = unname(tt), tot = unname(tot))
}

# Solve daily background intake (ug/day) achieving target blood lead (default 1.5 ug/dL)
of_bg_intake <- function(target_bll = 1.5, sex = 1, weight = 70.0,
                         yrs = 20.0, params = NULL, hct = NULL) {
  m <- oflaherty_new(sex = sex, weight = weight, age_yr = 20.0, params = params, hct = hct)
  runner <- if (exists("of_run_fast", mode = "function")) of_run_fast else of_run
  fn <- function(I) {
    s <- runner(m, function(t) I, yrs * AGE_D)
    s[nrow(s), "BLOOD"] / (m$VBL * 10.0) - target_bll
  }
  uniroot(fn, c(0.1, 50.0), tol = 1e-6)$root
}
