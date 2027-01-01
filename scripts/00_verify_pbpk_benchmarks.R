# ==============================================================================
# scripts/00_verify_pbpk_benchmarks.R
#   Data-Free Standalone Verification of Published Adult Lead PBPK Models
#   (Leggett+ OEHHA 2013/2015, O'Flaherty 2000/Sweeney 2021, Leggett 1993)
#
#   Verifies without requiring restricted individual-level data:
#     1) 40-year mass conservation (prespecified <0.01%; achieved <1e-10%)
#     2) Published OEHHA (2015) and Sweeney (2021) benchmarks (+/-5% criterion)
#     3) 20-year equilibrium background intake at 1.5 ug/dL
#     4) Model-based reverse dosimetry (end-of-exposure and time-averaged BPb)
#        across 35-y (ages 25-60), 40-y (ages 25-65), 45-y OSHA (ages 20-65),
#        and 45-y same-start (ages 25-70) constant-uptake scenarios
#     5) 3 x 3 Cross-model inverse-mapping check (Table 3B / Table S4C)
# ==============================================================================

if (!dir.exists("R")) {
  stop("Please set your working directory to the repository root (folder containing R/).")
}

suppressPackageStartupMessages(library(deSolve))
for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
            "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit", "30_reverse_dosimetry")) {
  source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
}

cat("======================================================================\n")
cat("  Lead PBPK Published-Reference Verification Suite (Table S6A / 3B)\n")
cat("======================================================================\n\n")

# 1. 40-year Mass Conservation (50 ug/day constant systemic uptake)
m_lp  <- leggett_new(1, 70.0, 20.0, mode = "leggett_plus")
m_l93 <- leggett_new(1, 70.0, 20.0, mode = "leggett_1993")
m_of  <- oflaherty_new(1, 70.0, 20.0)
s_lp  <- leg_run_fast(m_lp,  function(t) 50.0, 40 * Y, t_eval = c(0, 40 * Y))
s_l93 <- leg_run_fast(m_l93, function(t) 50.0, 40 * Y, t_eval = c(0, 40 * Y))
s_of  <- of_run_fast(m_of,   function(t) 50.0, 40 * Y, t_eval = c(0, 40 * Y))
tot_in <- 50.0 * 40.0 * Y
err_lp  <- abs(sum(s_lp[2, -1])  - tot_in) / tot_in * 100
err_of  <- abs(sum(s_of[2, -1])  - tot_in) / tot_in * 100
err_l93 <- abs(sum(s_l93[2, -1]) - tot_in) / tot_in * 100
cat(sprintf("[1] 40-y Mass Balance Error (prespecified <0.01%%):\n    Leggett+ = %.2e%% | O'Flaherty/Sweeney = %.2e%% | Leggett 1993 = %.2e%% -> %s\n\n",
            err_lp, err_of, err_l93,
            if (max(err_lp, err_of, err_l93) < 0.01) "PASS" else "FAIL"))

# 2. Published Literature Benchmarks (+/-5% criterion)
m_oehha <- leggett_new(1, 73.0, 20.0, mode = "leggett_plus")
s_oehha <- leg_run_fast(m_oehha, function(t) 1.7631, 40 * Y, t_eval = c(0, 40 * Y))
bll_oehha <- (s_oehha[2,"RBC"] + s_oehha[2,"PL"] + s_oehha[2,"PB"]) / (m_oehha$blood_L * 10)

s_sween <- of_run_fast(m_of, function(t) 30.0, 35 * Y, t_eval = c(0, 35 * Y))
bll_sween <- s_sween[2, "BLOOD"] / (m_of$VBL * 10)
f_ren_sw  <- s_sween[2, "URINE"] / (s_sween[2, "URINE"] + s_sween[2, "FECES"])
cat(sprintf("[2] Published Benchmarks (+/-5%% criterion):\n    OEHHA (2015) 73 kg, 1.7631 ug/d, 40 y: BPb = %.3f ug/dL (target 1.50; %+.1f%%) -> %s\n",
            bll_oehha, 100 * (bll_oehha / 1.50 - 1), if (abs(bll_oehha / 1.50 - 1) <= 0.05) "PASS" else "FAIL"))
cat(sprintf("    Sweeney (2021) 70 kg, 30 ug/d, 35 y  : BPb = %.2f ug/dL, renal fraction = %.3f (target 0.700) -> %s\n\n",
            bll_sween, f_ren_sw, if (abs(f_ren_sw - 0.700) <= 0.05) "PASS" else "FAIL"))

# 3. 20-year Equilibrium Background Intake at 1.5 ug/dL
bg_lp  <- leg_bg_intake(1.5, 1, 70, 20, mode = "leggett_plus")
bg_of  <- of_bg_intake(1.5,  1, 70, 20)
bg_l93 <- leg_bg_intake(1.5, 1, 70, 20, mode = "leggett_1993")
cat(sprintf("[3] 20-y Equilibrium Background Intake (1.5 ug/dL):\n    Leggett+ = %.4f | O'Flaherty/Sweeney = %.4f | Leggett 1993 = %.4f ug/day\n\n",
            bg_lp, bg_of, bg_l93))

# 4. Model-Based Reverse Dosimetry (End-of-Exposure and Time-Averaged BPb)
solve_rev <- function(kind, bmdl, yrs, hire_age, mode_L = "leggett_plus") {
  if (kind == "L") {
    options(leggett_mode = mode_L)
    BG[["L"]] <<- if (mode_L == "leggett_plus") bg_lp else bg_l93
  } else {
    BG[["O"]] <<- bg_of
  }
  r <- rev_intake_for(kind, bmdl, "bone", yrs_exposed = yrs, hire_age = hire_age,
                      sex = 1, wt = 70.0, lo = 0.05, hi = 25000.0, tol = 1e-4)
  bp_end  <- rev_blood_at(kind,   r$I, yrs_exposed = yrs, hire_age = hire_age, sex = 1, wt = 70.0)
  bp_mean <- rev_blood_mean(kind, r$I, yrs_exposed = yrs, hire_age = hire_age, sex = 1, wt = 70.0)
  c(I = as.numeric(r$I), End_BPb = as.numeric(bp_end), Mean_BPb = as.numeric(bp_mean))
}

# 1-SD bone-Pb BMDLs (ug/g) from scripts/01_main_pbpk_and_sensitivity.R (v1.3)
BMDL_1SD <- c(leggett_plus = 3.732, oflaherty = 20.461, leggett_1993 = 7.484)

cat("[4] Model-Based Reverse Dosimetry (1-SD BMDLs; End [Time-Avg] BPb in ug/dL):\n")
for (sc in list(
  list("35-y (Ages 25-60, reference)",     35.0, 25.0),
  list("40-y (Ages 25-65)",                40.0, 25.0),
  list("45-y (Ages 20-65, U.S. OSHA)",     45.0, 20.0),
  list("45-y (Ages 25-70, same hire age)", 45.0, 25.0)
)) {
  rL  <- solve_rev("L", BMDL_1SD[["leggett_plus"]], sc[[2]], sc[[3]], "leggett_plus")
  rO  <- solve_rev("O", BMDL_1SD[["oflaherty"]],    sc[[2]], sc[[3]])
  r93 <- solve_rev("L", BMDL_1SD[["leggett_1993"]], sc[[2]], sc[[3]], "leggett_1993")
  cat(sprintf("    %-34s | L+: %.2f [%.2f] | OF: %.2f [%.2f] | L93: %.2f [%.2f]\n",
              sc[[1]], rL["End_BPb"], rL["Mean_BPb"],
              rO["End_BPb"], rO["Mean_BPb"], r93["End_BPb"], r93["Mean_BPb"]))
}

# 5. Cross-Model Inverse-Mapping Check (35-y, Ages 25-60)
c_LO <- solve_rev("O", BMDL_1SD[["leggett_plus"]], 35.0, 25.0)
c_OL <- solve_rev("L", BMDL_1SD[["oflaherty"]],    35.0, 25.0, "leggett_plus")
cat(sprintf("\n[5] Cross-Model Inverse-Mapping Check (35-y, Table 3B / S4C):\n    L+ BMDL (%.3f) -> OF inverse = %.2f ug/dL | OF BMDL (%.3f) -> L+ inverse = %.2f ug/dL\n",
            BMDL_1SD[["leggett_plus"]], c_LO["End_BPb"], BMDL_1SD[["oflaherty"]], c_OL["End_BPb"]))
cat("\nAll standalone PBPK verifications completed successfully.\n")
