# ==============================================================================
# synthetic_demo/run_synthetic_demo.R
#   Fully Synthetic, Non-Identifiable Demonstration of the Forward PBPK ->
#   Urinary NAG BMD -> Inverse Reverse Dosimetry Workflow (20 Synthetic Workers)
#
#   Note: All values are simulated in-memory with a fixed seed; no real
#   participant records or statutory health examination data are used.
# ==============================================================================

if (!dir.exists("R")) {
  stop("Please run from the repository root (folder containing R/).")
}

suppressPackageStartupMessages(library(deSolve))
for (f in c("00_common", "10_pbpk_leggett", "10b_leggett_fast",
            "11_pbpk_oflaherty", "11b_oflaherty_fast", "12_fit",
            "20_bmd_engine", "21_bmd", "30_reverse_dosimetry")) {
  source(file.path("R", paste0(f, ".R")), encoding = "UTF-8")
}

cat("=== Synthetic 20-Worker Forward-Inverse PBPK Demonstration ===\n")
set.seed(20261226L)
N_SYN <- 20L
bg_lp <- leg_bg_intake(1.5, 1, 70, 20, mode = "leggett_plus")
bg_of <- of_bg_intake(1.5,  1, 70, 20)
BG[["L"]] <- bg_lp; BG[["O"]] <- bg_of

true_I  <- exp(rnorm(N_SYN, log(20), log(1.8)))
tenures <- round(runif(N_SYN, 2, 20), 1)
ages    <- pmin(pmax(round(25 + tenures + rnorm(N_SYN, 4, 5)), 24), 62)

# Forward simulation under Leggett+ and O'Flaherty/Sweeney
bone_lp <- numeric(N_SYN); bone_of <- numeric(N_SYN); bpb_cur <- numeric(N_SYN)
for (i in seq_len(N_SYN)) {
  t_hire <- 5 * Y
  t_end  <- (5 + tenures[i]) * Y
  f_in   <- function(t) if (t < t_hire) bg_lp else true_I[i]
  mL <- leggett_new(1, 70.0, 20.0, mode = "leggett_plus")
  sL <- leg_run_fast(mL, f_in, t_end, t_eval = c(0, t_end))
  gL <- leg_bone_mass_g(mL)
  bone_lp[i] <- (sum(sL[2, c("CS","CE","CV")]) + sum(sL[2, c("TS","TE","TV")])) / sum(gL)
  bpb_cur[i] <- (sL[2, "RBC"] + sL[2, "PL"] + sL[2, "PB"]) / (mL$blood_L * 10)

  f_of <- function(t) if (t < t_hire) bg_of else true_I[i] * 1.15
  mO <- oflaherty_new(1, 70.0, 20.0)
  sO <- of_run_fast(mO, f_of, t_end, t_eval = c(0, t_end))
  gO <- of_bone_mass_g(mO)
  bone_of[i] <- (sum(sO[2, OF_CORT_COLS]) + sO[2, "TRAB"]) / sum(gO)
}

# Simulate synthetic ln(urinary NAG) with positive bone-Pb slope
ln_nag <- 0.70 + 0.09 * bone_lp + 0.008 * ages + rnorm(N_SYN, 0, 0.35)
fL <- fit_cont(bone_lp, ln_nag, matrix(ages, ncol = 1), "lin")
fO <- fit_cont(bone_of, ln_nag, matrix(ages, ncol = 1), "lin")
bmd_L <- bmd_cont(fL, fL$sigma)
bmd_O <- bmd_cont(fO, fO$sigma)

options(leggett_mode = "leggett_plus")
iL35 <- rev_intake_for("L", bmd_L, "bone", yrs_exposed = 35, hire_age = 25)$I
bL35 <- rev_blood_at("L", iL35, yrs_exposed = 35, hire_age = 25)
iO35 <- rev_intake_for("O", bmd_O, "bone", yrs_exposed = 35, hire_age = 25)$I
bO35 <- rev_blood_at("O", iO35, yrs_exposed = 35, hire_age = 25)

cat(sprintf("  Synthetic bone-Pb GM: Leggett+ = %.2f ug/g | O'Flaherty/Sweeney = %.2f ug/g (ratio %.2fx)\n",
            exp(mean(log(bone_lp))), exp(mean(log(bone_of))), exp(mean(log(bone_of))) / exp(mean(log(bone_lp)))))
cat(sprintf("  Synthetic 1-SD BMD  : Leggett+ = %.2f ug/g | O'Flaherty/Sweeney = %.2f ug/g (ratio %.2fx)\n",
            bmd_L, bmd_O, bmd_O / bmd_L))
cat(sprintf("  Inverse 35-y BPb    : Leggett+ = %.2f ug/dL | O'Flaherty/Sweeney = %.2f ug/dL (ratio %.2fx)\n",
            bL35, bO35, bO35 / bL35))
cat("Synthetic demonstration completed cleanly.\n")
