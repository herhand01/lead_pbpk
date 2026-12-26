# ==============================================================================
# R/15_data.R
#   Analytical dataset loader and standardized covariate / derived-variable
#   definitions (single source: data/analysis_dataset.csv)
# ==============================================================================
CORE_STRC <- c('sid','site','industry','affil','proc_code','proc_name','proc_key','nationality','chelation',
  'exclude','exclude_reason','grp','pbpk_basis','activity','shift','lev_text','rpe_issued','impactor',
  'prior_lead_cat','rpe_type','rpe_mode','alc_unit','lab_note','site_v','acr_cat','upcr_cat','gfr_cat',
  'anemia','pbb_cat','ref_out','b_cd_cat','b_cd_qc','b_cd_lab','b_cd_time','draw_date','survey_date',
  'birth','hire_date','pbpk_first_obs','pbpk_last_obs','pbpk_expo_start','pbpk_prehire',
  'hx_first_date','hx_last_date','bp_sbp_date','u_cr_post_qc','u_cr_pre_qc','cog_edu_level',
  'cog_test_language','cog_age_grp_2026','cog_edu_grp_2026','cog_norm_cell_extrap','cog_total_judg_2026',
  'cog_moca_cutoff_flag','cog_OIS_judg','cog_AIS_judg','cog_LIS_judg','cog_VIS_judg','cog_MIS_judg',
  'cog_EIS_judg','cog_index_below16_list','cog_km_orig_id','cog_master_status','cog_km_memo','air_src',
  'mppd_air_src','q_ventilation','task_intensity')

CORE_GEN <- c('age_yr','female','smoke_now','smoke_ex','lnalc','bmi')
CORE_UR  <- c(CORE_GEN, 'ln_ucr')
CORE_COG <- c(CORE_GEN, 'edu')

core_load <- function(path, analysis_only=TRUE, drop_excluded=FALSE) {
  D <- read.csv(path, colClasses="character", check.names=FALSE, encoding="UTF-8",
                na.strings=character(0))
  nul <- function(v) { v <- trimws(v); v[v %in% c("", "None")] <- NA_character_; v }
  for (k in names(D)) {
    v <- nul(D[[k]])
    if (k %in% CORE_STRC) { D[[k]] <- v }
    else { n <- suppressWarnings(as.numeric(v)); D[[k]] <- if (all(is.na(n) | !is.na(v))) n else n }
  }
  g <- function(k) if (k %in% names(D)) D[[k]] else rep(NA_real_, nrow(D))
  gs <- function(k) if (k %in% names(D)) D[[k]] else rep(NA_character_, nrow(D))
  sex <- g('sex')
  D$female <- ifelse(is.na(sex), NA_real_, ifelse(sex == 2, 1, 0))
  sm <- g('smoking')
  D$smoke_now <- ifelse(is.na(sm), NA_real_, ifelse(sm == 1, 1, 0))
  D$smoke_ex  <- ifelse(is.na(sm), NA_real_, ifelse(sm == 2, 1, 0))
  f <- g('alc_freq_wk'); f[is.na(f)] <- 0
  q <- g('alc_amount');  q[is.na(q)] <- 0
  k7 <- ifelse(!is.na(gs('alc_unit')) & trimws(gs('alc_unit')) == "2", 7.0, 1.0)
  D$alc <- f*q*k7
  D$lnalc <- log1p(D$alc)
  nat <- gs('nationality')
  # "\uD55C\uAD6D" is UTF-8 for "Korea" in original survey records
  D$foreign <- ifelse(is.na(nat) | nat == "", NA_real_, ifelse(nat == "\uD55C\uAD6D", 0, 1))
  ey <- g('edu_years'); cey <- g('cog_edu_years')
  D$edu <- ifelse(!is.na(ey) & ey != 0, ey, cey)
  for (p in list(c('u_nag','ln_nag'), c('u_b2m_ria','ln_b2m_ria'), c('u_b2m_tia','ln_b2m_tia'),
                 c('acr','ln_acr'), c('u_prot','ln_prot'), c('u_malb','ln_malb'), c('u_ala','ln_ala'),
                 c('u_cr_basis','ln_ucr'), c('b_cd','ln_cd'), c('u_nmp22','ln_nmp22'))) {
    v <- g(p[1]); D[[p[2]]] <- ifelse(!is.na(v) & v > 0, log(v), NA_real_)
  }
  fo <- !is.na(D$foreign) & D$foreign == 1
  for (k in c('cog_moca_total_adj','cog_moca_total_raw','cog_total_z_2026',
              'cog_OIS','cog_AIS','cog_LIS','cog_VIS','cog_MIS','cog_EIS'))
    if (k %in% names(D)) D[[k]][fo] <- NA
  D$moca <- g('cog_moca_total_adj'); D$moca_z <- g('cog_total_z_2026')
  D$sbp <- g('bp_sbp_mean'); D$dbp <- g('bp_dbp_mean')
  ok <- !is.na(D$sbp) & D$sbp != 0 & !is.na(D$dbp) & D$dbp != 0
  D$htn <- ifelse(ok, ifelse(D$sbp >= 140 | D$dbp >= 90, 1, 0), NA_real_)
  D$map_mmhg <- ifelse(ok, round(D$dbp + (D$sbp - D$dbp)/3, 1), NA_real_)
  ch <- gs('chelation')
  # "\uC608" is UTF-8 for "Yes" in original survey records
  D$flag_chelation <- ifelse(!is.na(ch) & trimws(ch) %in% c("1","1.0","Y","\uC608"), 1, 0)
  ex <- gs('exclude_reason')
  D$flag_exclude <- ifelse(!is.na(ex) | D$flag_chelation == 1, 1, 0)
  if (analysis_only) D <- D[is.na(D$pbpk_basis) | D$pbpk_basis != "none", , drop=FALSE]
  if (drop_excluded) D <- D[D$flag_exclude == 0, , drop=FALSE]
  # Binary endpoint indicators
  acr <- g('acr'); D$acr30 <- ifelse(is.na(acr), NA_real_, ifelse(acr >= 30, 1, 0))
  D$moca_mci <- ifelse(is.na(D$moca_z), NA_real_, ifelse(D$moca_z < -1.5, 1, 0))
  un <- g('u_nag'); D$nag_hi <- ifelse(is.na(un), NA_real_, ifelse(un >= 5.0, 1, 0))
  rownames(D) <- NULL
  D
}
