# ==============================================================================
# R/00_common.R
#   Common statistical utility functions (geometric mean, GSD, 95% CI, quantile)
#   used across the PBPK reconstruction and BMD analysis pipeline.
# ==============================================================================

gm <- function(v) exp(mean(log(v)))                         # Geometric mean
gsd <- function(v) exp(sd(log(v)))                          # Geometric SD (sample, ddof=1)
gm_ci <- function(v) {
  n <- length(v); g <- gm(v); s <- sd(log(v))
  c(gm = g, lo = g * exp(-1.96 * s / sqrt(n)), hi = g * exp(1.96 * s / sqrt(n)))
}
pctl <- function(v, p) quantile(v, p, type = 7, names = FALSE)
