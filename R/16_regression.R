# ==============================================================================
# R/16_regression.R
#   Regression utilities: Mundlak decomposition (between/within workplace),
#   OLS single-exposure regression, and Benjamini-Hochberg FDR adjustment.
#   Standardized beta = raw * IQR(exposure) / SD(outcome)
# ==============================================================================
ncdf <- function(z) 0.5*(1 + erf_(z/sqrt(2)))
erf_ <- function(x) 2*pnorm(x*sqrt(2)) - 1
.std0 <- function(x) sqrt(mean((x - mean(x))^2))            # population SD (ddof=0)
.pinv <- function(M, rcond=1e-15) {                          # Moore-Penrose pseudoinverse
  s <- svd(M); tol <- rcond*max(s$d)
  di <- ifelse(s$d > tol, 1/s$d, 0)
  s$v %*% (di * t(s$u))
}
.rank <- function(M) { s <- svd(M)$d; sum(s > max(dim(M))*.Machine$double.eps*max(s)) }

# Mundlak decomposition: cluster mean (between) + individual deviation (within)
#   lvl  : cluster variable (default "site")
#   minn : minimum cluster size (default 4)
mund <- function(D, yv, dv, cov, lvl="site", minn=4L) {
  cnt <- table(D[[lvl]])
  k <- !is.na(D[[yv]]) & !is.na(D[[dv]]) & !is.na(D[[lvl]])
  for (c in cov) k <- k & !is.na(D[[c]])
  k <- k & (as.integer(cnt[D[[lvl]]]) >= minn) & !is.na(cnt[D[[lvl]]])
  rr <- D[k, , drop=FALSE]
  if (nrow(rr) < 40) return(NULL)
  y <- rr[[yv]]; d <- rr[[dv]]; g <- rr[[lvl]]
  bw <- as.numeric(tapply(d, g, mean)[g])
  X <- as.matrix(rr[, cov, drop=FALSE])
  XB <- sapply(seq_len(ncol(X)), function(j) as.numeric(tapply(X[,j], g, mean)[g]))
  if (!is.matrix(XB)) XB <- matrix(XB, nrow=length(y))
  Z <- cbind(1, X, XB, bw, d - bw)
  keep <- c(1L, 1L + which(apply(Z[,-1,drop=FALSE], 2, .std0) > 1e-12))
  Z <- Z[, keep, drop=FALSE]
  if (.rank(Z) < ncol(Z)) {
    Z <- cbind(1, X, bw, d - bw)
    if (.rank(Z) < ncol(Z)) return(NULL)
  }
  b <- lstsq(Z, y); r <- y - Z %*% b
  df <- length(y) - ncol(Z)
  if (df < 5) return(NULL)
  s2 <- sum(r*r)/df; V <- s2*.pinv(crossprod(Z))
  iq <- diff(quantile(d, c(.25,.75), type=7, names=FALSE)); sdy <- sd(y)
  if (iq <= 0 || sdy <= 0) return(NULL)
  p <- ncol(Z)
  o <- list(n=nrow(rr), ngrp=length(unique(g)), iqr=iq, sdy=sdy, df=df)
  for (t in list(c(p-1, "bt"), c(p, "wi"))) {
    i <- as.integer(t[1]); nm <- t[2]
    e <- b[i]; se <- sqrt(max(V[i,i], 0))
    o[[nm]] <- list(raw=e, sd=e*iq/sdy, se=se*iq/sdy,
                    p=if (se > 0) 2*(1 - ncdf(abs(e/se))) else NA_real_)
  }
  dd <- b[p-1] - b[p]; vv <- V[p-1,p-1] + V[p,p] - 2*V[p-1,p]
  o$diff_p <- if (vv > 0) 2*(1 - ncdf(abs(dd/sqrt(vv)))) else NA_real_
  o
}

# Single-exposure OLS with IQR-standardized effect size
ols_one <- function(D, yv, dv, cov) {
  k <- !is.na(D[[yv]]) & !is.na(D[[dv]])
  for (c in cov) k <- k & !is.na(D[[c]])
  rr <- D[k, , drop=FALSE]
  if (nrow(rr) < length(cov) + 10) return(NULL)
  y <- rr[[yv]]; d <- rr[[dv]]
  if (.std0(d) < 1e-12) return(NULL)
  X <- if (length(cov)) as.matrix(rr[, cov, drop=FALSE]) else matrix(0, nrow(rr), 0)
  if (ncol(X)) X <- X[, apply(X, 2, .std0) > 1e-12, drop=FALSE]
  Z <- cbind(1, X, d)
  b <- lstsq(Z, y); r <- y - Z %*% b
  df <- length(y) - ncol(Z)
  if (df < 5) return(NULL)
  s2 <- sum(r*r)/df; V <- s2*.pinv(crossprod(Z))
  p <- ncol(Z); se <- sqrt(max(V[p,p], 0)); e <- b[p]
  iq <- diff(quantile(d, c(.25,.75), type=7, names=FALSE)); sdy <- sd(y)
  if (se <= 0 || sdy <= 0 || iq <= 0) return(NULL)
  list(n=length(y), df=df, raw=e, raw_se=se, sd=e*iq/sdy, se=se*iq/sdy,
       p=2*(1 - ncdf(abs(e/se))), iqr=iq, sdy=sdy)
}

# Benjamini-Hochberg FDR q-values
bh <- function(ps) {
  m <- length(ps); idx <- order(ps); q <- numeric(m); prev <- 1.0
  for (rank in m:1) { i <- idx[rank]; v <- min(prev, ps[i]*m/rank); q[i] <- v; prev <- v }
  q
}
