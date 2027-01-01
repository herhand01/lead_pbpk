# ==============================================================================
# R/30_reverse_dosimetry.R
#   Model-based reverse dosimetry for published adult PBPK models
#   Reference worker: male, 70 kg, initialized at age 20 y, background 1.5 ug/dL
#   Target bone/blood Pb -> constant daily systemic uptake -> end & mean BPb via
#   bisection (60 iterations, convergence b/a < 1.001).
# ==============================================================================
rev_career <- function(kind, I, hire_age=25.0, end_age=60.0, sex=1, wt=70.0,
                       start_age=20.0, LP=NULL) {
  t_hire <- (hire_age - start_age)*Y
  t_end  <- (end_age  - start_age)*Y
  bg <- BG[[kind]]
  f <- function(t) if (t < t_hire) bg else I
  te <- sort(unique(c(seq(0, t_end, by=30.0), t_hire, t_end)))
  if (kind == "L") {
    m <- leggett_new(sex, wt, start_age, params=LP)
    s <- leg_run_fast(m, f, t_end + 1.0, t_eval=te)
    bl <- (s[, "RBC"] + s[, "PL"] + s[, "PB"]) / (m$blood_L * 10.0)
    g <- leg_bone_mass_g(m)
    cc <- (s[,"CS"] + s[,"CE"] + s[,"CV"])/g[["cort"]]
    tt <- (s[,"TS"] + s[,"TE"] + s[,"TV"])/g[["trab"]]
  } else {
    m <- oflaherty_new(sex, wt, start_age)
    s <- of_run_fast(m, f, t_end + 1.0, t_eval=te)
    bl <- s[,"BLOOD"]/(m$VBL*10.0)
    cg <- 0.80*m$WASH*1000.0; tg <- 0.20*m$WASH*1000.0
    cc <- rowSums(s[, OF_CORT_COLS, drop=FALSE])/cg
    tt <- s[,"TRAB"]/tg
    g <- c(cort=cg, trab=tg)
  }
  tot <- (cc*g[["cort"]] + tt*g[["trab"]])/(g[["cort"]] + g[["trab"]])
  list(yrs=(s[,"time"] - t_hire)/Y, bl=as.numeric(bl),
       tot=as.numeric(tot), cort=as.numeric(cc), trab=as.numeric(tt))
}
.interp1 <- function(x0, xs, ys) {
  if (x0 <= xs[1]) return(ys[1])
  if (x0 >= xs[length(xs)]) return(ys[length(ys)])
  approx(xs, ys, xout=x0)$y
}
rev_intake_for <- function(kind, target, what=c("bone","blood"), yrs_exposed=35.0,
                           hire_age=25.0, sex=1, wt=70.0, lo=0.5, hi=3000.0,
                           tol=1e-3, LP=NULL) {
  what <- match.arg(what)
  at <- function(I) { r <- rev_career(kind, I, hire_age, hire_age+yrs_exposed, sex, wt, LP=LP)
                      .interp1(yrs_exposed, r$yrs, if (what == "bone") r$tot else r$bl) }
  a <- lo; b <- hi
  if (at(a) > target) return(list(I=a, status="below_lo"))
  if (at(b) < target) return(list(I=b, status="above_hi"))
  for (k in 1:60) {
    mid <- sqrt(a*b)
    if (at(mid) < target) a <- mid else b <- mid
    if (b/a < 1 + tol) break
  }
  list(I=sqrt(a*b), status="ok")
}
rev_blood_at <- function(kind, I, yrs_exposed, hire_age=25.0, sex=1, wt=70.0, LP=NULL) {
  r <- rev_career(kind, I, hire_age, hire_age+yrs_exposed, sex, wt, LP=LP)
  .interp1(yrs_exposed, r$yrs, r$bl)
}
rev_bone_at <- function(kind, I, yrs_exposed, hire_age=25.0, sex=1, wt=70.0, LP=NULL) {
  r <- rev_career(kind, I, hire_age, hire_age+yrs_exposed, sex, wt, LP=LP)
  .interp1(yrs_exposed, r$yrs, r$tot)
}

rev_blood_mean <- function(kind, I, yrs_exposed, hire_age=25.0, sex=1, wt=70.0, LP=NULL) {
  r <- rev_career(kind, I, hire_age, hire_age+yrs_exposed, sex, wt, LP=LP)
  sel <- r$yrs >= -1e-9 & r$yrs <= yrs_exposed + 1e-9
  ys <- r$yrs[sel]; bs <- r$bl[sel]
  sum(0.5 * (bs[-length(bs)] + bs[-1L]) * diff(ys)) / (ys[length(ys)] - ys[1L])
}
