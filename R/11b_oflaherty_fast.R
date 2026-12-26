# ==============================================================================
# R/11b_oflaherty_fast.R
#   Fast closure-based ODE derivative wrapper for O'Flaherty (2000)/Sweeney (2021)
#   (algebraically identical to R/11_pbpk_oflaherty.R)
# ==============================================================================
of_make_deriv <- function(m, intake) {
  hct_fn <- m$hct_fn
  VBL <- m$VBL; VL <- m$VL; VK <- m$VK; VW <- m$VW; VP <- m$VP
  inv_VBL <- 1.0 / VBL
  inv_VLPL <- 1.0 / (VL * m$PL); inv_VKPK <- 1.0 / (VK * m$PK)
  inv_VWPW <- 1.0 / (VW * m$PW); inv_VPPP <- 1.0 / (VP * m$PP)
  BIND <- m$BIND; KBIND <- m$KBIND; G <- m$G; LEAD <- m$LEAD
  QL <- m$QL; QK <- m$QK; QW <- m$QW; QP <- m$QP
  TQB <- m$TQB; CQB <- m$CQB; inv_TQB <- 1.0 / TQB; inv_CQB <- 1.0 / CQB
  CVBONE <- m$CVBONE; TVBONE <- m$TVBONE; inv_CV <- 1.0 / CVBONE; inv_TV <- 1.0 / TVBONE
  LEAD_TBFR <- LEAD * m$TBFR; TBRR <- m$TBRR
  LEAD_CBFR <- LEAD * m$CBFR; CBRR <- m$CBRR
  age0 <- m$age0; inv_AGE_D <- 1.0 / AGE_D
  GFR <- m$GFR; C1 <- m$C1; C2A <- m$C2A; C3 <- m$C3
  f_ren <- m$f_renal; f_bil <- 1.0 - f_ren

  ks_P <- m$k_surf * m$P_diff; ks_R <- m$k_surf * m$R_diff
  kd <- m$k_diff
  F1 <- m$F_sh[1L]; F2 <- m$F_sh[2L]; F3 <- m$F_sh[3L]; F4 <- m$F_sh[4L]
  F5 <- m$F_sh[5L]; F6 <- m$F_sh[6L]; F7 <- m$F_sh[7L]; F8 <- m$F_sh[8L]
  inv_V1 <- 1.0 / (CVBONE * F1); inv_V2 <- 1.0 / (CVBONE * F2)
  inv_V3 <- 1.0 / (CVBONE * F3); inv_V4 <- 1.0 / (CVBONE * F4)
  inv_V5 <- 1.0 / (CVBONE * F5); inv_V6 <- 1.0 / (CVBONE * F6)
  inv_V7 <- 1.0 / (CVBONE * F7); inv_V8 <- 1.0 / (CVBONE * F8)
  S1 <- m$S_sh[1L]; S2 <- m$S_sh[2L]; S3 <- m$S_sh[3L]; S4 <- m$S_sh[4L]
  S5 <- m$S_sh[5L]; S6 <- m$S_sh[6L]; S7 <- m$S_sh[7L]
  S12 <- S1 + S2; S23 <- S2 + S3; S34 <- S3 + S4
  S45 <- S4 + S5; S56 <- S5 + S6; S67 <- S6 + S7

  function(t, y, parms) {
    hct <- hct_fn(t)
    pf  <- 1.0 - hct
    a_q <- pf + hct * G
    b_0 <- hct * BIND + G * hct * KBIND + pf * KBIND
    inv_2a <- 0.5 / a_q
    four_ka <- 4.0 * KBIND * a_q

    y1 <- y[1L]; CB <- if (y1 > 0.0) y1 * inv_VBL else 0.0
    b  <- b_0 - CB
    CP <- if (CB > 0.0) (-b + sqrt(b * b + four_ka * CB)) * inv_2a else 0.0

    y2 <- y[2L]; CBPL <- if (y2 > 0.0) y2 * inv_VLPL else 0.0
    CBL <- if (CBPL > 0.0) pf * CBPL + hct * CBPL * (G + BIND / (KBIND + CBPL)) else 0.0
    y3 <- y[3L]; CBPK <- if (y3 > 0.0) y3 * inv_VKPK else 0.0
    CBK <- if (CBPK > 0.0) pf * CBPK + hct * CBPK * (G + BIND / (KBIND + CBPK)) else 0.0
    y4 <- y[4L]; CBPW <- if (y4 > 0.0) y4 * inv_VWPW else 0.0
    CBW <- if (CBPW > 0.0) pf * CBPW + hct * CBPW * (G + BIND / (KBIND + CBPW)) else 0.0
    y5 <- y[5L]; CBPP <- if (y5 > 0.0) y5 * inv_VPPP else 0.0
    CBP <- if (CBPP > 0.0) pf * CBPP + hct * CBPP * (G + BIND / (KBIND + CBPP)) else 0.0

    age  <- age0 + t * inv_AGE_D
    QEG  <- (C1 * (1.0 - C2A / (1.0 + C3 * exp(-age)))) * GFR
    RAKX <- (f_ren * QEG) * CBPK
    RALX <- (f_bil * QEG) * CBPL

    RAL <- QL * (CB - CBL) - RALX
    RAK <- QK * (CB - CBK) - RAKX
    RAW <- QW * (CB - CBW)
    RAP <- QP * (CB - CBP)

    TRAFBA <- LEAD_TBFR * CP
    TRARBA <- TBRR * (y[6L] * inv_TV)
    dTRAB  <- TRAFBA - TRARBA
    TCBHA  <- CB + (TRARBA - TRAFBA) * inv_TQB

    CAB    <- y[7L] + y[8L] + y[9L] + y[10L] + y[11L] + y[12L] + y[13L] + y[14L]
    CRAFBA <- LEAD_CBFR * CP
    CRARBA <- CBRR * (CAB * inv_CV)
    CCBHA  <- CB + (CRARBA - CRAFBA) * inv_CQB
    if (CCBHA > 0.0) {
      bc <- b_0 - CCBHA
      CCBPHA <- (-bc + sqrt(bc * bc + four_ka * CCBHA)) * inv_2a
    } else {
      CCBPHA <- 0.0
    }

    c1 <- y[7L]*inv_V1;  c2 <- y[8L]*inv_V2;  c3 <- y[9L]*inv_V3;  c4 <- y[10L]*inv_V4
    c5 <- y[11L]*inv_V5; c6 <- y[12L]*inv_V6; c7 <- y[13L]*inv_V7; c8 <- y[14L]*inv_V8

    RDBIN <- ks_P * CCBPHA
    RDBEX <- ks_R * c1
    CBDA  <- CCBHA + (RDBEX - RDBIN) * inv_CQB

    nr <- CRAFBA - CRARBA
    d1 <- (RDBIN - RDBEX) - kd * S1 * (c1 - c2) + F1 * nr
    d2 <- kd * (c1*S1 + c3*S2 - c2*S12) + F2 * nr
    d3 <- kd * (c2*S2 + c4*S3 - c3*S23) + F3 * nr
    d4 <- kd * (c3*S3 + c5*S4 - c4*S34) + F4 * nr
    d5 <- kd * (c4*S4 + c6*S5 - c5*S45) + F5 * nr
    d6 <- kd * (c5*S5 + c7*S6 - c6*S56) + F6 * nr
    d7 <- kd * (c6*S6 + c8*S7 - c7*S67) + F7 * nr
    d8 <- kd * (c7*S7 - c8*S7)          + F8 * nr

    dBLOOD <- intake(t) +
      QL * (CBL - CB) + QK * (CBK - CB) + QW * (CBW - CB) + QP * (CBP - CB) +
      TQB * (TCBHA - CB) + CQB * (CBDA - CB)

    list(c(dBLOOD, RAL, RAK, RAW, RAP, dTRAB, d1, d2, d3, d4, d5, d6, d7, d8, RAKX, RALX))
  }
}

of_run_fast <- function(m, intake, t_end, t_eval = NULL, rtol = 1e-6, atol = 1e-9, hmax = 60) {
  f <- of_make_deriv(m, intake)
  y0 <- setNames(numeric(16L), OF_NAMES)
  times <- if (is.null(t_eval)) c(0, t_end) else sort(unique(c(0, t_eval)))
  lsoda(y = y0, times = times, func = f, parms = NULL, rtol = rtol, atol = atol, hmax = hmax)
}
