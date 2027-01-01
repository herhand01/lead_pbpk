# ==============================================================================
# R/12_fit.R
#   Individual longitudinal BPb fitting helpers for published adult PBPK models
#   (Leggett+ / Leggett 1993 and O'Flaherty 2000 / Sweeney 2021)
#   Golden-section search on log intake [0.3, 2000] ug/day (tol = 1e-3, max 40)
# ==============================================================================
Y <- 365.25; AGE_START <- 20.0
BG_BLOOD <- 1.5
BG <- c(
  L = if (exists("leg_bg_intake", mode = "function")) leg_bg_intake(BG_BLOOD) else 1.657,
  O = if (exists("of_bg_intake",  mode = "function")) of_bg_intake(BG_BLOOD)  else 1.968
)

# Backward-compatibility stub: returns NULL so published reference parameters are always used
fit_params <- function(path = NULL) NULL

# Date parser supporting %Y%m%d, %Y-%m-%d, and %Y-%m-%d %H:%M:%S
pdate <- function(s) {
  s <- trimws(as.character(s))
  out <- as.Date(rep(NA_character_, length(s)))
  bad <- is.na(s) | s == "" | s == "None"
  for (f in c("%Y%m%d", "%Y-%m-%d", "%Y-%m-%d %H:%M:%S")) {
    i <- which(is.na(out) & !bad)
    if (!length(i)) break
    out[i] <- as.Date(s[i], format=f)
  }
  out
}
.num <- function(s) suppressWarnings(as.numeric(trimws(as.character(s))))

# Load historical surveillance BPb, hematocrit, and participant baseline tables
fit_load <- function(HISTORY, BASE, fit_min=2016L, fit_max=2025L, hct_max=fit_max) {
  h <- read.csv(HISTORY, colClasses="character", check.names=FALSE, encoding="UTF-8")
  d <- pdate(h$date1); b <- .num(h$pbb); yy <- as.integer(.num(h$year))
  ok <- !is.na(d) & !is.na(b) & b > 0 & !is.na(yy)
  up <- ok & yy > fit_max                      # Held-out validation window (2026)
  fx <- ok & yy <= fit_max & yy >= fit_min     # Fitting window
  mk <- function(sel) {
    o <- order(h$subj_id[sel], d[sel])
    split(data.frame(d=d[sel][o], y=b[sel][o]), h$subj_id[sel][o])
  }
  obs <- mk(fx); obs26 <- mk(up)
  # Observed hematocrit records (restricted to year <= hct_max by default)
  hc <- .num(h$hct)/100
  sel <- !is.na(d) & !is.na(hc) & hc > 0.20 & hc < 0.65
  if (!is.null(hct_max)) sel <- sel & !is.na(yy) & yy <= hct_max
  o <- order(h$subj_id[sel], d[sel])
  hct <- split(data.frame(d=d[sel][o], h=hc[sel][o]), h$subj_id[sel][o])

  bs <- read.csv(BASE, colClasses="character", check.names=FALSE, encoding="UTF-8")
  ex <- trimws(ifelse(is.na(bs$exclude_reason), "", bs$exclude_reason))
  ch <- trimws(ifelse(is.na(bs$chelation), "", bs$chelation))
  # "\uC608" is UTF-8 for Korean "Yes" in original survey records
  keep <- ex %in% c("", "None") & !(ch %in% c("1", "1.0", "Y", "\uC608"))
  bb <- pdate(bs$birth); hh <- pdate(bs$hire_date); sv <- pdate(bs$survey_date)
  keep <- keep & !is.na(bb) & !is.na(hh)
  wt <- .num(bs$weight_kg); wt[is.na(wt)] <- 70.0
  sx <- .num(bs$sex); sx[is.na(sx)] <- 1
  P <- lapply(which(keep), function(i)
    list(sid=bs$sid[i], site=bs$site[i], key=bs$proc_key[i], sex=as.integer(sx[i]),
         birth=bb[i], hire=hh[i], survey=sv[i], wt=wt[i], pbb26=.num(bs$pbb[i])))
  names(P) <- bs$sid[keep]
  list(P=P, obs=obs, obs26=obs26, hct=hct)
}

# Construct individual simulation timeline (days from simulation start)
fit_axis <- function(p, ob, ob26, hh) {
  expo <- min(p$hire, ob$d[1])
  start <- p$birth + as.integer(AGE_START*Y)          # birth + 7305 days
  if (expo < start) start <- expo - 30L
  list(a0 = as.numeric(start - p$birth)/Y,
       t_hire = max(as.numeric(expo - start), 1.0),
       t_obs = as.numeric(ob$d - start),
       y = ob$y,
       t_sv = if (!is.na(p$survey)) as.numeric(p$survey - start) else NA_real_,
       t26 = if (is.null(ob26)) numeric(0) else as.numeric(ob26$d - start),
       y26 = if (is.null(ob26)) numeric(0) else ob26$y,
       hct_t = if (is.null(hh)) numeric(0) else as.numeric(hh$d - start),
       hct_v = if (is.null(hh)) numeric(0) else hh$h,
       start = start)
}

# Forward blood and bone lead prediction
fit_predict <- function(kind, sex, wt, a0, t_hire, t_obs, I, t_extra=NULL, LP=NULL, hct_fn=NULL) {
  bg <- BG[[kind]]
  f <- function(t) if (t < t_hire) bg else I
  te <- sort(unique(c(t_obs, t_extra)))
  if (kind == "L") {
    m <- leggett_new(sex, wt, a0, params=LP)
    s <- leg_run_fast(m, f, max(te)+1.0, t_eval=te)
    bl <- (s[, "RBC"] + s[, "PL"] + s[, "PB"]) / (m$blood_L * 10.0)
    g <- leg_bone_mass_g(m)
    cc <- (s[, "CS"] + s[, "CE"] + s[, "CV"])/g[["cort"]]
    tt <- (s[, "TS"] + s[, "TE"] + s[, "TV"])/g[["trab"]]
  } else {
    m <- oflaherty_new(sex, wt, a0, hct_fn=hct_fn)
    s <- of_run_fast(m, f, max(te)+1.0, t_eval=te)
    bl <- s[, "BLOOD"]/(m$VBL*10.0)
    cg <- 0.80*m$WASH*1000.0; tg <- 0.20*m$WASH*1000.0
    cc <- rowSums(s[, OF_CORT_COLS, drop=FALSE])/cg
    tt <- s[, "TRAB"]/tg
    g <- c(cort=cg, trab=tg)
  }
  tot <- (cc*g[["cort"]] + tt*g[["trab"]])/(g[["cort"]] + g[["trab"]])
  list(t=s[, "time"], bl=as.numeric(bl), cort=as.numeric(cc),
       trab=as.numeric(tt), tot=as.numeric(tot))
}

# Log-residual objective function and golden-section minimization
fit_sse <- function(kind, sex, wt, a0, t_hire, t_obs, obs, I, LP=NULL, hct_fn=NULL) {
  r <- fit_predict(kind, sex, wt, a0, t_hire, t_obs, I, NULL, LP, hct_fn)
  j <- match(t_obs, r$t)
  sum((log(pmax(r$bl[j], 1e-3)) - log(obs))^2)
}
fit_one <- function(kind, sex, wt, a0, t_hire, t_obs, obs, LP=NULL, hct_fn=NULL,
                    lo=0.3, hi=2000.0, tol=1e-3) {
  S <- function(I) fit_sse(kind, sex, wt, a0, t_hire, t_obs, obs, I, LP, hct_fn)
  gr <- (sqrt(5)-1)/2
  a <- log(lo); b <- log(hi)
  cc <- b - gr*(b-a); dd <- a + gr*(b-a)
  fc <- S(exp(cc)); fd <- S(exp(dd))
  for (k in 1:40) {
    if (b - a < tol) break
    if (fc < fd) { b <- dd; dd <- cc; fd <- fc; cc <- b - gr*(b-a); fc <- S(exp(cc)) }
    else         { a <- cc; cc <- dd; fc <- fd; dd <- a + gr*(b-a); fd <- S(exp(dd)) }
  }
  exp((a+b)/2)
}

# Fit one participant under both PBPK models
fit_subject <- function(sid, D, LP=NULL) {
  p <- D$P[[sid]]; ob <- D$obs[[sid]]
  if (is.null(ob) || nrow(ob) < 1) return(NULL)
  z <- fit_axis(p, ob, D$obs26[[sid]], D$hct[[sid]])
  rec <- list(sid=sid, site=p$site, key=p$key, sex=p$sex, wt=p$wt, n=nrow(ob),
              first=as.character(ob$d[1]), last=as.character(ob$d[nrow(ob)]),
              pbb26=p$pbb26, n26=length(z$y26), n_hct=length(z$hct_t))
  extra <- c(if (!is.na(z$t_sv)) z$t_sv else NULL, z$t26)
  for (kind in c("L", "O")) {
    hf <- if (kind == "O")
            of_make_hct_fn_fast(z$hct_t, z$hct_v, if (p$sex == 1) 0.46 else 0.41) else NULL
    I <- fit_one(kind, p$sex, p$wt, z$a0, z$t_hire, z$t_obs, z$y, LP, hf)
    r <- fit_predict(kind, p$sex, p$wt, z$a0, z$t_hire, z$t_obs, I,
                     if (length(extra)) extra else NULL, LP, hf)
    j <- match(z$t_obs, r$t)
    res <- log(r$bl[j]) - log(z$y)
    k <- if (!is.na(z$t_sv)) match(z$t_sv, r$t) else length(r$t)
    rec[[kind]] <- list(I=I, at_bound=(I > 1900 || I < 0.35),
                        rmse_log=sqrt(mean(res^2)), bias=mean(res),
                        bl_sv=r$bl[k], cort=r$cort[k], trab=r$trab[k], tot=r$tot[k],
                        pred26=if (length(z$t26)) r$bl[match(z$t26, r$t)] else numeric(0))
  }
  rec
}
