# ==============================================================================
# R/21_bmd.R
#   Benchmark dose (BMD, BMDL, BMDU) estimation and nonparametric bootstrap
#   wrapper supporting continuous and dichotomous endpoints.
# ==============================================================================
SHAPES <- c("lin","pow","log","hill")
SD_MODE <- "model"; CEIL_MULT <- 1.5; DAIC_TIE <- 2.0; MIN_EVENTS_PER_PARAM <- 5.0
BMD_CVG <- c('age_yr','female','smoke_now','smoke_ex','lnalc','bmi')
BMD_CVC <- c(BMD_CVG, 'edu')
BMD_CVU <- c(BMD_CVG, 'ln_ucr')

bmd_subset <- function(D, ep, ex, allsrc=FALSE) {
  k <- rep(TRUE, nrow(D))
  if (!is.null(ep$pop) && ep$pop == "KOR") k <- k & !is.na(D$foreign) & D$foreign == 0
  if (ex$restrict == "fit" && !allsrc) k <- k & !is.na(D$pbpk_basis) & D$pbpk_basis == "fit"
  k <- k & !is.na(D[[ex$var]]) & !is.na(D[[ep$var]])
  for (c in ep$cov) k <- k & !is.na(D[[c]])
  if (sum(k) < 30) return(NULL)
  list(d=D[[ex$var]][k], y=D[[ep$var]][k],
       X=as.matrix(D[k, ep$cov, drop=FALSE]), idx=which(k))
}
bmd_sigma0 <- function(d, y, X) {
  Z <- cbind(1, X); b <- lstsq(Z, y); r <- y - Z %*% b
  sqrt(sum(r*r)/max(length(y) - ncol(Z), 1))
}
bmr_abs <- function(spec, fit, sig0) {
  k <- spec[[1]]; v <- as.numeric(spec[[2]])
  if (k == "sd")  return(v*(if (SD_MODE == "model") fit$sigma else sig0))
  if (k == "abs") return(v)
  if (k == "rel_log") return(log1p(v))  # Relative GM increase on ln-scale outcome
  if (k == "rel") { m <- fit$mu0
    if (!is.finite(m) || abs(m) < 1e-6) return(NaN)
    return(if (m > 0) v*m else NaN) }
  stop(k)
}
set_of_fits <- function(d, y, X, shapes=SHAPES) {
  ceil <- CEIL_MULT*max(d); out <- list()
  for (s in shapes) {
    f <- try(fit_cont(d, y, X, s), silent=TRUE)
    if (inherits(f, "try-error") || is.null(f)) next
    out[[length(out)+1]] <- list(fit=f, shape=s, ceil=ceil)
  }
  out
}

# which: "bmr" or "bmr2". Set nboot = 0 for point estimate only.
bmd_one <- function(D, ep, ex, which="bmr", nboot=1000L, allsrc=FALSE, seed=NULL) {
  S <- bmd_subset(D, ep, ex, allsrc); if (is.null(S)) return(NULL)
  d <- S$d; y <- S$y; X <- S$X; n <- length(y)
  diag <- character(0); note <- character(0)
  spec <- if (which == "bmr") ep$bmr else ep$bmr2
  if (ep$kind == "cont") {
    fits <- set_of_fits(d, y, X); if (!length(fits)) return(NULL)
    bnd <- sapply(fits, function(t) isTRUE(t$fit$bound))
    okf <- fits[!bnd]
    if (!length(okf)) { diag <- c(diag, "All candidate models at grid boundary (non-identifiable)")
      okf <- fits[sapply(fits, function(t) t$shape == "lin")]; if (!length(okf)) okf <- fits }
    else { dr <- sapply(fits[bnd], function(t) t$shape)
           if (length(dr)) note <- c(note, paste0("Excluded grid-boundary shapes: ", paste(dr, collapse=","))) }
    best <- okf[[which.min(sapply(okf, function(t) t$fit$aic))]]
    f <- best$fit; shape <- best$shape; ceil <- best$ceil
    allm <- lapply(fits, function(t) list(shape=t$shape, aic=t$fit$aic, b=t$fit$b,
                                          nl=t$fit$nl, bound=isTRUE(t$fit$bound)))
    sig <- bmd_sigma0(d, y, X)
    sgn <- if (ep$adv == "down") -1.0 else 1.0
    tgt <- bmr_abs(spec, f, sig)
    if (!is.finite(tgt)) return(NULL)
    bb <- bmd_cont(f, sgn*tgt, ceiling=ceil)
    boot <- numeric(0)
    if (nboot > 0) {
      if (!is.null(seed)) set.seed(seed)
      for (i in seq_len(nboot)) {
        ii <- sample.int(n, n, replace=TRUE)
        ff <- try(fit_cont(d[ii], y[ii], X[ii, , drop=FALSE], shape), silent=TRUE)
        if (inherits(ff, "try-error") || is.null(ff)) next
        tt <- bmr_abs(spec, ff, sig)
        if (is.finite(tt)) boot <- c(boot, bmd_cont(ff, sgn*tt, ceiling=ceil))
      }
    }
  } else {
    yb <- as.numeric(y > 0.5); nev <- sum(yb)
    f <- try(fit_dich(d, yb, X, "lin"), silent=TRUE)
    if (inherits(f, "try-error") || is.null(f)) return(NULL)
    npar <- if (!is.null(f$p)) f$p else ncol(X) + 2
    if (!isTRUE(f$conv)) diag <- c(diag, "Logistic regression did not converge")
    if (isTRUE(f$sep))   diag <- c(diag, "Quasi-separation detected")
    if (nev/max(npar,1) < MIN_EVENTS_PER_PARAM)
      diag <- c(diag, sprintf("Events/param %.1f (<%.0f) - non-estimable", nev/max(npar,1), MIN_EVENTS_PER_PARAM))
    allm <- NULL; ceil <- CEIL_MULT*max(d); shape <- "lin"
    er <- if (which == "bmr") ep$er else ep$er2
    bb <- bmd_dich(f, er, ceiling=ceil)
    boot <- numeric(0)
    if (nboot > 0) {
      if (!is.null(seed)) set.seed(seed)
      for (i in seq_len(nboot)) {
        ii <- sample.int(n, n, replace=TRUE)
        ff <- try(fit_dich(d[ii], as.numeric(y[ii] > 0.5), X[ii, , drop=FALSE], "lin"), silent=TRUE)
        if (!inherits(ff, "try-error") && !is.null(ff)) boot <- c(boot, bmd_dich(ff, er, ceiling=ceil))
      }
    }
    sig <- NA_real_
  }
  bl <- if (length(boot)) pct_boot(boot, 5) else NA_real_
  bu <- if (length(boot)) pct_boot(boot, 95) else NA_real_
  if (!is.finite(bb)) { bl <- NA_real_; bu <- NA_real_ }
  fin <- sum(is.finite(boot))
  if (length(boot) && fin/length(boot) < 0.80)
    diag <- c(diag, sprintf("Finite bootstrap share %.0f%% (<80%%)", 100*fin/length(boot)))
  tie <- NULL
  if (ep$kind == "cont" && !is.null(allm)) {
    nb <- Filter(function(m) !m$bound, allm)
    a0 <- if (length(nb)) min(sapply(nb, function(m) m$aic)) else min(sapply(allm, function(m) m$aic))
    cand <- list()
    for (t in fits) {
      if (isTRUE(t$fit$bound)) next
      if (t$fit$aic - a0 > DAIC_TIE) next
      tt <- bmr_abs(spec, t$fit, sig); if (!is.finite(tt)) next
      vv <- bmd_cont(t$fit, sgn*tt, ceiling=t$ceil)
      if (is.finite(vv)) cand[[length(cand)+1]] <- list(shape=t$shape, v=vv)
    }
    if (length(cand) > 1) {
      lo <- min(sapply(cand, function(c) c$v)); hi <- max(sapply(cand, function(c) c$v))
      tie <- list(n=length(cand), lo=lo, hi=hi, ratio=if (lo > 0) hi/lo else NA_real_,
                  models=paste(sapply(cand, function(c) sprintf("%s=%.3g", c$shape, c$v)), collapse=","))
      if (lo > 0 && hi/lo > 3)
        note <- c(note, sprintf("dAIC<2 tied models differ by %.0fx in BMD - model uncertainty", hi/lo))
    }
  }
  if (is.finite(bb) && bb > max(d))
    diag <- c(diag, sprintf("BMD exceeds max observed dose (%.3g) - extrapolation", max(d)))
  list(ep=ep$id, ep_name=ep$name, ex=ex$id, ex_name=ex$name, which=which,
       bmr_txt=if (which == "bmr") ep$bmr_txt else ep$bmr2_txt,
       n=n, shape=shape, bmd=if (is.finite(bb)) bb else NA_real_, bmdl=bl, bmdu=bu,
       models=allm, slope=if (ep$kind == "cont") f$b else NA_real_,
       bound=isTRUE(f$bound), n_events=if (ep$kind == "dich") sum(y > 0.5) else NA_integer_,
       diag=paste(diag, collapse="; "), note=paste(note, collapse="; "),
       reliable=(!length(diag)) && is.finite(bb), tie=tie,
       nboot=length(boot), boot_finite=fin, d_med=median(d), d_max=max(d))
}
