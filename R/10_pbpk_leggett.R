# ==============================================================================
# R/10_pbpk_leggett.R
#   Published-reference adult lead biokinetic model:
#     - Leggett+ (OEHHA 2013/2015 MATLAB reference code; Vork & Carlisle 2020)
#     - Leggett (1993) Table 1 adult prototype (sensitivity model)
#   25 compartments (21 internal + 4 cumulative excretion); units: ug, day
#   ODE integrator: deSolve::lsoda
#   Mode switch: options(leggett_mode = "leggett_plus" | "leggett_1993")
# ==============================================================================
suppressMessages(library(deSolve))

LEG_NAMES <- c("PL","EVF","RBC","PB",
               "CS","CE","CV","TS","TE","TV",
               "LIV1","LIV2","ST0","ST1","ST2","BRAIN","KIDO",
               "SI","KIDU","ULI","LLI",
               "URINE","FECES","SWEAT","HAIR")
AGE_D <- 365.25

# Leggett (1993) Table 1 published adult (>=25 y) parameters
leg_P_1993 <- list(
  mode = "leggett_1993",
  # Baseline Plasma-D outflow rate constants (1/day, sum ~ 2000/day)
  k_evf = 1000.0, k_rbc = 480.0, k_pb = 0.800, k_urb = 30.00, k_si = 12.00,
  k_ts = 88.96, k_cs = 71.00, k_liv1 = 80.00, k_kidu = 40.00, k_kido = 0.400,
  k_st0 = 177.5, k_st1 = 10.00, k_st2 = 2.000, k_brain = 0.300, k_sweat = 7.000,
  rbc_dep = 0.24,
  # Nonlinear RBC saturation (Leggett 1993, p. 609)
  rbc_thresh = 60.0,   # ug/dL RBC
  rbc_sat    = 350.0,  # ug/dL RBC
  rbc_pow    = 1.5,
  # Urinary clearance scaling factor (prototype = 1.0)
  ucl = 1.0,
  use_oehha_cu = FALSE,
  # Inter-compartmental transfer rate constants (1/day)
  evf_pl = 333.3, rbc_pl = 0.1390, pb_pl = 0.1390,
  cs_pl = 0.50, cs_ce = 0.50, ce_cs = 0.0185, ce_cv = 0.00462, cv_pl = 8.22e-5,
  ts_pl = 0.50, ts_te = 0.50, te_ts = 0.0185, te_tv = 0.00462, tv_pl = 4.93e-4,
  liv1_pl = 0.0312, liv1_si = 0.0312, liv1_liv2 = 0.00693, liv2_pl = 0.00190,
  kidu_ur = 0.1390, kido_pl = 0.00190,
  st0_pl = 2.079, st1_pl = 0.00416, st1_hair = 0.00277, st2_pl = 0.00038,
  brain_pl = 0.00095,
  # Enterohepatic GI kinetics (Leggett 1993 Appendix, adult F1 = 1.059/(1.059+6.0) = 0.15)
  si_pl = 1.059, si_uli = 6.0, uli_lli = 1.85, lli_fec = 1.0
)

# Leggett+ published parameters (OEHHA 2013/2015 MATLAB reference; Vork & Carlisle 2020)
leg_P_plus <- modifyList(leg_P_1993, list(
  mode = "leggett_plus",
  rbc_thresh = 0.0,                 # Threshold removed
  rbc_sat    = 270.0,               # ug/dL RBC (O'Flaherty 1996)
  ucl        = 0.25528,             # OEHHA 2015-04-06 urinary clearance scaling
  use_oehha_cu = TRUE,              # CU = 1 + ((1 - UCL)*FS/1.828)/15
  ce_cv      = 0.0825 * 0.00462,    # 3.8115e-4 /day
  te_tv      = 0.061  * 0.00462,    # 2.8182e-4 /day
  cv_pl      = 0.2    * 8.22e-5,    # 1.644e-5  /day
  tv_pl      = 0.04   * 4.93e-4     # 1.972e-5  /day
))

leg_default_mode <- function() getOption("leggett_mode", "leggett_plus")

leg_get_params <- function(mode = leg_default_mode()) {
  mode <- match.arg(mode, c("leggett_plus", "leggett_1993"))
  if (mode == "leggett_plus") leg_P_plus else leg_P_1993
}

leggett_new <- function(sex = 1, weight = 70.0, age_yr = 40.0,
                        params = NULL, mode = leg_default_mode(),
                        hct = NULL) {
  p <- leg_get_params(mode)
  if (!is.null(params)) {
    # Override only explicitly matched parameter keys
    for (k in intersect(names(params), names(p))) p[[k]] <- params[[k]]
  }
  # Sex-specific blood volume:
  #   Male  : 0.07425 L/kg (OEHHA parta.m 0.7425 dL/kg [73 kg = 5.42 L]; ICRP 23: 5.2 L / 70 kg = 0.0743)
  #   Female: 0.06500 L/kg (ICRP Publication 89 reference adult female: 3.9 L / 60 kg = 0.0650 L/kg)
  blood_L <- (if (sex == 1) 0.07425 else 0.065) * weight
  if (is.null(hct)) hct <- if (sex == 1) 0.452 else 0.410
  rbc_dL <- blood_L * hct * 10.0
  # OEHHA (2013/2015) MATLAB parta.m line 75: Sat = rbc_sat * (73/BW) * (0.3802/HCT)
  # Preserves fixed total RBC saturation capacity (~5,564 ug for male) across BW & Hct
  rbc_sat_eff <- if (p$mode == "leggett_plus") {
    p$rbc_sat * (73.0 / weight) * (0.3802 / hct)
  } else {
    p$rbc_sat
  }
  list(sex = sex, wt = weight, age0 = age_yr, mode = p$mode, p = p,
       blood_L = blood_L, hct = hct,
       plasma_L = if (p$mode == "leggett_plus") blood_L * 0.55 else blood_L * (1.0 - hct),
       rbc_dL = rbc_dL,
       rbc_sat_eff = rbc_sat_eff,
       rbc_cap_ug = rbc_sat_eff * rbc_dL)
}

leg_deriv <- function(t, y, parms) {
  m <- parms$m; intake <- parms$intake; p <- m$p; I <- parms$idx
  rbc_conc <- y[I$RBC] / m$rbc_dL
  if (rbc_conc > p$rbc_thresh) {
    frac <- max(0.0, 1.0 - (rbc_conc - p$rbc_thresh) / (m$rbc_sat_eff - p$rbc_thresh))
    sf <- p$rbc_dep * (frac ^ p$rbc_pow)
  } else {
    sf <- p$rbc_dep
  }
  fs  <- (1.0 - sf) / (1.0 - p$rbc_dep)
  sfm <- sf / p$rbc_dep
  cu  <- if (isTRUE(p$use_oehha_cu)) 1.0 + ((1.0 - p$ucl) * fs / 1.828) / 15.0 else 1.0
  ucm <- p$ucl

  a_evf   <- cu  * fs  * p$k_evf
  a_rbc   <- cu  * sfm * p$k_rbc
  a_pb    <- cu  * fs  * p$k_pb
  a_urb   <- ucm * fs  * p$k_urb
  a_si    <- cu  * fs  * p$k_si
  a_ts    <- cu  * fs  * p$k_ts
  a_cs    <- cu  * fs  * p$k_cs
  a_liv1  <- cu  * fs  * p$k_liv1
  a_kidu  <- ucm * fs  * p$k_kidu
  a_kido  <- cu  * fs  * p$k_kido
  a_st0   <- cu  * fs  * p$k_st0
  a_st1   <- cu  * fs  * p$k_st1
  a_st2   <- cu  * fs  * p$k_st2
  a_brain <- cu  * fs  * p$k_brain
  a_sweat <- cu  * fs  * p$k_sweat

  pl_out <- a_evf + a_rbc + a_pb + a_urb + a_si + a_ts + a_cs +
            a_liv1 + a_kidu + a_kido + a_st0 + a_st1 + a_st2 + a_brain + a_sweat
  PL <- y[I$PL]

  d <- numeric(length(y))
  d[I$PL] <- intake(t) +
    p$evf_pl*y[I$EVF] + p$rbc_pl*y[I$RBC] + p$pb_pl*y[I$PB] +
    p$cs_pl*y[I$CS] + p$cv_pl*y[I$CV] + p$ts_pl*y[I$TS] + p$tv_pl*y[I$TV] +
    p$liv1_pl*y[I$LIV1] + p$liv2_pl*y[I$LIV2] +
    p$st0_pl*y[I$ST0] + p$st1_pl*y[I$ST1] + p$st2_pl*y[I$ST2] +
    p$brain_pl*y[I$BRAIN] + p$kido_pl*y[I$KIDO] + p$si_pl*y[I$SI] - pl_out*PL
  d[I$EVF]   <- a_evf*PL   - p$evf_pl*y[I$EVF]
  d[I$RBC]   <- a_rbc*PL   - p$rbc_pl*y[I$RBC]
  d[I$PB]    <- a_pb*PL    - p$pb_pl*y[I$PB]
  d[I$CS]    <- a_cs*PL    + p$ce_cs*y[I$CE] - (p$cs_pl + p$cs_ce)*y[I$CS]
  d[I$CE]    <- p$cs_ce*y[I$CS] - (p$ce_cs + p$ce_cv)*y[I$CE]
  d[I$CV]    <- p$ce_cv*y[I$CE] - p$cv_pl*y[I$CV]
  d[I$TS]    <- a_ts*PL    + p$te_ts*y[I$TE] - (p$ts_pl + p$ts_te)*y[I$TS]
  d[I$TE]    <- p$ts_te*y[I$TS] - (p$te_ts + p$te_tv)*y[I$TE]
  d[I$TV]    <- p$te_tv*y[I$TE] - p$tv_pl*y[I$TV]
  d[I$LIV1]  <- a_liv1*PL  - (p$liv1_pl + p$liv1_si + p$liv1_liv2)*y[I$LIV1]
  d[I$LIV2]  <- p$liv1_liv2*y[I$LIV1] - p$liv2_pl*y[I$LIV2]
  d[I$ST0]   <- a_st0*PL   - p$st0_pl*y[I$ST0]
  d[I$ST1]   <- a_st1*PL   - (p$st1_pl + p$st1_hair)*y[I$ST1]
  d[I$ST2]   <- a_st2*PL   - p$st2_pl*y[I$ST2]
  d[I$BRAIN] <- a_brain*PL - p$brain_pl*y[I$BRAIN]
  d[I$KIDO]  <- a_kido*PL  - p$kido_pl*y[I$KIDO]
  d[I$SI]    <- a_si*PL    + p$liv1_si*y[I$LIV1] - (p$si_pl + p$si_uli)*y[I$SI]
  d[I$KIDU]  <- a_kidu*PL  - p$kidu_ur*y[I$KIDU]
  d[I$ULI]   <- p$si_uli*y[I$SI] - p$uli_lli*y[I$ULI]
  d[I$LLI]   <- p$uli_lli*y[I$ULI] - p$lli_fec*y[I$LLI]
  d[I$URINE] <- a_urb*PL   + p$kidu_ur*y[I$KIDU]
  d[I$FECES] <- p$lli_fec*y[I$LLI]
  d[I$SWEAT] <- a_sweat*PL
  d[I$HAIR]  <- p$st1_hair*y[I$ST1]
  list(d)
}

leg_run <- function(m, intake, t_end, t_eval = NULL, rtol = 1e-6, atol = 1e-9, hmax = 60) {
  idx <- as.list(setNames(seq_along(LEG_NAMES), LEG_NAMES))
  y0 <- setNames(numeric(length(LEG_NAMES)), LEG_NAMES)
  times <- if (is.null(t_eval)) c(0, t_end) else sort(unique(c(0, t_eval)))
  lsoda(y = y0, times = times, func = leg_deriv,
        parms = list(m = m, intake = intake, idx = idx),
        rtol = rtol, atol = atol, hmax = hmax)
}

leg_blood <- function(m, row) unname((row[["RBC"]] + row[["PL"]] + row[["PB"]]) / (m$blood_L * 10.0))
leg_bone_mass_g <- function(m) { ash <- 0.0138 * (m$wt ^ 1.25) * 1000.0; c(cort = 0.80 * ash, trab = 0.20 * ash) }
leg_bone <- function(m, row) {
  g <- leg_bone_mass_g(m)
  cc <- (row[["CS"]] + row[["CE"]] + row[["CV"]]) / g[["cort"]]
  tt <- (row[["TS"]] + row[["TE"]] + row[["TV"]]) / g[["trab"]]
  tot <- (cc * g[["cort"]] + tt * g[["trab"]]) / (g[["cort"]] + g[["trab"]])
  c(cort = unname(cc), trab = unname(tt), tot = unname(tot))
}

# Solve daily background intake (ug/day) achieving target blood lead (default 1.5 ug/dL)
leg_bg_intake <- function(target_bll = 1.5, sex = 1, weight = 70.0,
                          yrs = 20.0, mode = leg_default_mode(), params = NULL) {
  m <- leggett_new(sex = sex, weight = weight, age_yr = 20.0, params = params, mode = mode)
  runner <- if (exists("leg_run_fast", mode = "function")) leg_run_fast else leg_run
  fn <- function(I) {
    s <- runner(m, function(t) I, yrs * AGE_D)
    row <- s[nrow(s), ]
    (row[["RBC"]] + row[["PL"]] + row[["PB"]]) / (m$blood_L * 10.0) - target_bll
  }
  uniroot(fn, c(0.1, 50.0), tol = 1e-6)$root
}
