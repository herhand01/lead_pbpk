# ==============================================================================
# R/10b_leggett_fast.R
#   Fast closure-based ODE derivative wrapper for Leggett+ and Leggett (1993)
#   (algebraically identical to R/10_pbpk_leggett.R)
# ==============================================================================
leg_make_deriv <- function(m, intake) {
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
  brain_pl <- p$brain_pl
  si_pl <- p$si_pl; si_uli <- p$si_uli; uli_lli <- p$uli_lli; lli_fec <- p$lli_fec

  cs_out <- cs_pl + cs_ce; ce_out <- ce_cs + ce_cv
  ts_out <- ts_pl + ts_te; te_out <- te_ts + te_tv
  liv1_out <- liv1_pl + liv1_si + liv1_liv2
  st1_out <- st1_pl + st1_hair
  si_out <- si_pl + si_uli

  function(t, y, parms) {
    rbc_conc <- y[3L] / rbc_dL
    if (rbc_conc > rbc_thresh) {
      frac <- 1.0 - (rbc_conc - rbc_thresh) * inv_span
      if (frac < 0.0) frac <- 0.0
      sf <- rbc_dep * (frac ^ rbc_pow)
    } else {
      sf <- rbc_dep
    }
    fs  <- (1.0 - sf) * inv_1mdep
    sfm <- sf / rbc_dep
    cu  <- if (use_cu) 1.0 + cu_coef * fs else 1.0
    cf  <- cu * fs
    uf  <- ucl * fs

    a_evf <- cf*k_evf; a_rbc <- cu*sfm*k_rbc; a_pb <- cf*k_pb; a_urb <- uf*k_urb
    a_si  <- cf*k_si;  a_ts  <- cf*k_ts;  a_cs <- cf*k_cs; a_liv1 <- cf*k_liv1
    a_kidu <- uf*k_kidu; a_kido <- cf*k_kido
    a_st0 <- cf*k_st0; a_st1 <- cf*k_st1; a_st2 <- cf*k_st2
    a_brain <- cf*k_brain; a_sweat <- cf*k_sweat

    pl_out <- a_evf + a_rbc + a_pb + a_urb + a_si + a_ts + a_cs +
              a_liv1 + a_kidu + a_kido + a_st0 + a_st1 + a_st2 + a_brain + a_sweat
    PL <- y[1L]

    list(c(
      intake(t) + evf_pl*y[2L] + rbc_pl*y[3L] + pb_pl*y[4L] +
        cs_pl*y[5L] + cv_pl*y[7L] + ts_pl*y[8L] + tv_pl*y[10L] +
        liv1_pl*y[11L] + liv2_pl*y[12L] + st0_pl*y[13L] + st1_pl*y[14L] +
        st2_pl*y[15L] + brain_pl*y[16L] + kido_pl*y[17L] + si_pl*y[18L] - pl_out*PL,
      a_evf*PL   - evf_pl*y[2L],
      a_rbc*PL   - rbc_pl*y[3L],
      a_pb*PL    - pb_pl*y[4L],
      a_cs*PL    + ce_cs*y[6L] - cs_out*y[5L],
      cs_ce*y[5L] - ce_out*y[6L],
      ce_cv*y[6L] - cv_pl*y[7L],
      a_ts*PL    + te_ts*y[9L] - ts_out*y[8L],
      ts_te*y[8L] - te_out*y[9L],
      te_tv*y[9L] - tv_pl*y[10L],
      a_liv1*PL  - liv1_out*y[11L],
      liv1_liv2*y[11L] - liv2_pl*y[12L],
      a_st0*PL   - st0_pl*y[13L],
      a_st1*PL   - st1_out*y[14L],
      a_st2*PL   - st2_pl*y[15L],
      a_brain*PL - brain_pl*y[16L],
      a_kido*PL  - kido_pl*y[17L],
      a_si*PL    + liv1_si*y[11L] - si_out*y[18L],
      a_kidu*PL  - kidu_ur*y[19L],
      si_uli*y[18L] - uli_lli*y[20L],
      uli_lli*y[20L] - lli_fec*y[21L],
      a_urb*PL   + kidu_ur*y[19L],
      lli_fec*y[21L],
      a_sweat*PL,
      st1_hair*y[14L]
    ))
  }
}

leg_run_fast <- function(m, intake, t_end, t_eval = NULL, rtol = 1e-6, atol = 1e-9, hmax = 60) {
  f <- leg_make_deriv(m, intake)
  y0 <- setNames(numeric(25L), LEG_NAMES)
  times <- if (is.null(t_eval)) c(0, t_end) else sort(unique(c(0, t_eval)))
  lsoda(y = y0, times = times, func = f, parms = NULL, rtol = rtol, atol = atol, hmax = hmax)
}
