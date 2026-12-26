# ==============================================================================
# R/20_bmd_engine.R
#   Restricted continuous & dichotomous benchmark dose (BMD) modeling engine
#   4 functional shapes (lin, pow, log, hill), 25-point log-grid profiling,
#   OLS/IRLS concentrated estimation.
#   Continuous AIC = n*log(RSS/n) + 2*(p+1); Dichotomous AIC = -2*ll + 2*p
# ==============================================================================
EPS <- 1e-12
RESTRICTED <- TRUE

# Minimum-norm SVD least-squares solver
lstsq <- function(Z, y) {
  s <- svd(Z)
  tol <- max(dim(Z)) * .Machine$double.eps * max(s$d)
  di <- ifelse(s$d > tol, 1/s$d, 0)
  as.numeric(s$v %*% (di * as.numeric(crossprod(s$u, y))))
}
ols <- function(Z, y) { b <- lstsq(Z, y); r <- y - Z %*% b; list(beta=b, rss=sum(r*r)) }

dose_basis <- function(d, shape, nl) switch(shape,
  lin  = d,
  pow  = pmax(d, 0)^nl,
  log  = log(pmax(d, 0) + nl),
  hill = d/(nl + d),
  stop(shape))

effect <- function(d, shape, nl, b) switch(shape,
  lin  = b*d,
  pow  = b*pmax(d, 0)^nl,
  log  = b*(log(pmax(d, 0) + nl) - log(nl)),
  hill = b*d/(nl + d))

nl_grid <- function(shape, d, restricted=RESTRICTED) {
  pos <- d[d > 0]
  dm <- if (length(pos)) median(pos) else 1.0
  dmin <- if (length(pos)) min(pos) else 0.01
  if (shape == "lin") return(list(NULL))
  if (shape == "pow") { lo <- if (restricted) 1.0 else 0.15
                        return(as.list(exp(seq(log(lo), log(3.0), length.out=25)))) }
  if (shape == "log") { lo <- if (restricted) max(dmin, 1e-4) else 0.02*dm
                        return(as.list(exp(seq(log(lo), log(20*dm), length.out=25)))) }
  if (shape == "hill") { lo <- (if (restricted) 0.10 else 0.05)*dm
                         return(as.list(exp(seq(log(lo), log(100*dm), length.out=25)))) }
}

fit_cont <- function(d, y, X, shape, restricted=RESTRICTED) {
  n <- length(y); best <- NULL
  G <- nl_grid(shape, d, restricted)
  for (nl in G) {
    z <- if (shape == "lin") d else dose_basis(d, shape, nl)
    Z <- if (length(X) && NCOL(X) > 0) cbind(1, X, z) else cbind(1, z)
    r <- try(ols(Z, y), silent=TRUE); if (inherits(r, "try-error")) next
    if (is.null(best) || r$rss < best$rss) best <- list(nl=nl, rss=r$rss, beta=r$beta, Z=Z)
  }
  if (is.null(best)) return(NULL)
  nl <- best$nl; rss <- best$rss; beta <- best$beta; Z <- best$Z
  k_nl <- if (shape == "lin") 0L else 1L
  p <- ncol(Z) + k_nl
  aic <- n*log(max(rss, EPS)/n) + 2*(p + 1)
  b <- beta[length(beta)]
  sig <- sqrt(rss/max(n - p, 1))
  xb <- if (length(X) && NCOL(X) > 0) mean(X %*% beta[2:(length(beta)-1)]) else 0.0
  mu0 <- beta[1] + xb + (if (shape != "log") 0.0 else b*log(nl))
  bd <- (shape != "lin") && (identical(nl, G[[1]]) || identical(nl, G[[length(G)]]))
  list(shape=shape, nl=nl, b=b, rss=rss, aic=aic, sigma=sig, mu0=mu0,
       p=p, n=n, beta=beta, bound=bd)
}

bmd_cont <- function(fit, target, ceiling=NULL) {
  s <- fit$shape; nl <- fit$nl; b <- fit$b
  if (abs(b) < 1e-10) return(Inf)
  rat <- target/b
  if (rat <= 0) return(Inf)
  v <- if (s == "lin") rat
       else if (s == "pow") rat^(1/nl)
       else if (s == "log") { if (rat > 50) return(Inf); nl*(exp(rat) - 1) }
       else if (s == "hill") { if (rat >= 1) return(Inf); nl*rat/(1 - rat) }
       else return(Inf)
  if (!is.finite(v) || v <= 0) return(Inf)
  if (!is.null(ceiling) && v > ceiling) return(Inf)
  v
}

logit_fit <- function(Z, yb, maxit=30L) {
  beta <- numeric(ncol(Z)); m <- mean(yb)
  beta[1] <- log(max(m, 1e-3)/max(1 - m, 1e-3))
  conv <- FALSE
  for (k in seq_len(maxit)) {
    eta <- pmin(pmax(as.numeric(Z %*% beta), -30), 30); p <- 1/(1 + exp(-eta))
    W <- pmax(p*(1 - p), 1e-8)
    st <- try(solve(crossprod(Z*W, Z) + 1e-8*diag(ncol(Z)), crossprod(Z, yb - p)), silent=TRUE)
    if (inherits(st, "try-error")) return(list(beta=NULL, ll=-Inf, conv=FALSE, sep=TRUE))
    beta <- beta + as.numeric(st)
    if (max(abs(st)) < 1e-7) { conv <- TRUE; break }
  }
  eta <- pmin(pmax(as.numeric(Z %*% beta), -30), 30); p <- 1/(1 + exp(-eta))
  ll <- sum(yb*log(pmax(p, 1e-12)) + (1 - yb)*log(pmax(1 - p, 1e-12)))
  sep <- (mean((p < 1e-4) | (p > 1 - 1e-4)) > 0.02) || (max(abs(beta)) > 50)
  list(beta=beta, ll=ll, conv=conv, sep=sep)
}

fit_dich <- function(d, yb, X, shape, restricted=RESTRICTED) {
  n <- length(yb); best <- NULL; G <- nl_grid(shape, d, restricted)
  for (nl in G) {
    z <- if (shape == "lin") d else dose_basis(d, shape, nl)
    Z <- if (length(X) && NCOL(X) > 0) cbind(1, X, z) else cbind(1, z)
    r <- logit_fit(Z, yb)
    if (is.null(r$beta)) next
    if (is.null(best) || r$ll > best$ll)
      best <- list(nl=nl, ll=r$ll, beta=r$beta, Z=Z, conv=r$conv, sep=r$sep)
  }
  if (is.null(best)) return(NULL)
  k_nl <- if (shape == "lin") 0L else 1L
  p <- ncol(best$Z) + k_nl
  aic <- -2*best$ll + 2*p
  bb <- best$beta
  xb <- if (length(X) && NCOL(X) > 0) mean(X %*% bb[2:(length(bb)-1)]) else 0.0
  bd <- (shape != "lin") && (identical(best$nl, G[[1]]) || identical(best$nl, G[[length(G)]]))
  list(shape=shape, nl=best$nl, b=bb[length(bb)], ll=best$ll, aic=aic,
       a=bb[1] + xb, p=p, n=n, beta=bb, bound=bd, conv=best$conv, sep=best$sep)
}

bmd_dich <- function(fit, er, ceiling=NULL) {
  a <- fit$a; s <- fit$shape; nl <- fit$nl; b <- fit$b
  base <- a + (if (s == "log") b*log(nl) else 0.0)
  P0 <- 1/(1 + exp(-max(min(base, 30), -30)))
  Pt <- P0 + er*(1 - P0)
  if (Pt >= 1 - 1e-9) return(Inf)
  target <- log(Pt/(1 - Pt)) - base
  bmd_cont(list(shape=s, nl=nl, b=b), target, ceiling)
}

# Bootstrap empirical percentile (order-statistic index)
pct_boot <- function(v, q) {
  v <- sort(v[!is.na(v)]); n <- length(v)
  if (n < 100) return(NA_real_)
  k <- min(max(ceiling(q/100*n) - 1L, 0L), n - 1L)
  val <- v[k + 1L]
  if (!is.finite(val)) NA_real_ else val
}
