# ==============================================================================
# run_all.R - Master Pipeline Orchestrator
#   "Modeled Bone Lead, Urinary N-Acetyl-beta-D-Glucosaminidase, and Simulated
#    Blood Lead Concentrations in South Korean Lead Workers"
#
#   Usage:
#     1) Set your R working directory to the repository root (folder containing R/).
#     2) Run: source("run_all.R", encoding = "UTF-8")
#
#   Modes:
#     - FULL COHORT MODE: Runs automatically when restricted inputs exist in data/
#       (data/surveillance_history_2013_2025.csv, data/cohort_baseline.csv,
#        data/analysis_dataset.csv).
#     - PUBLIC VERIFICATION MODE: Runs automatically when data/ is absent
#       (GitHub/Zenodo public archive). Executes data-free PBPK benchmark QA/QC
#       and the synthetic cohort workflow demonstration.
# ==============================================================================

if (!dir.exists("R")) {
  stop("Please set your working directory to the repository root (folder containing R/).")
}

cat("=== Lead PBPK EHP Reproducibility Pipeline ===\n")
t_start <- Sys.time()

# Step 0: Always run data-free published PBPK QA/QC & benchmark verification
source("scripts/00_verify_pbpk_benchmarks.R", encoding = "UTF-8")

has_private_data <- all(file.exists(c(
  "data/surveillance_history_2013_2025.csv",
  "data/cohort_baseline.csv",
  "data/analysis_dataset.csv"
)))

if (has_private_data) {
  cat("\n[FULL COHORT MODE] Restricted study inputs detected in data/.\n")
  cat("Executing consolidated final pipeline (Scripts 01 through 07)...\n\n")

  dir.create("intermediate", showWarnings = FALSE, recursive = TRUE)
  dir.create("outputs",      showWarnings = FALSE, recursive = TRUE)

  source("scripts/01_main_pbpk_and_sensitivity.R",        encoding = "UTF-8")
  source("scripts/02_mc400_menopause_and_fig1.R",         encoding = "UTF-8")
  source("scripts/03_prehire_2seg_stom_pre85_fig2_s3.R",  encoding = "UTF-8")
  source("scripts/04_cross_inverse_naive_me_fig3_4.R",    encoding = "UTF-8")
  source("scripts/05_me_1000boot_and_external_bmr.R",     encoding = "UTF-8")
  source("scripts/06_cbli_cd_tenure_survival.R",          encoding = "UTF-8")
  source("scripts/07_supplementary_audit_tables.R",       encoding = "UTF-8")

  # Assemble unified final figures directory
  fin_dir <- file.path("outputs", "figures_final")
  dir.create(fin_dir, showWarnings = FALSE, recursive = TRUE)
  fig_copy_map <- list(
    c("outputs/figures_step02/Figure1_Surveillance_Validation.png",        "Figure1_Surveillance_Validation.png"),
    c("outputs/figures_step02/Figure1_Surveillance_Validation.pdf",        "Figure1_Surveillance_Validation.pdf"),
    c("outputs/figures_step03/Figure2_Mundlak_DualModel.png",              "Figure2_Mundlak_DualModel.png"),
    c("outputs/figures_step03/Figure2_Mundlak_DualModel.pdf",              "Figure2_Mundlak_DualModel.pdf"),
    c("outputs/figures_step04/Figure3_BonePb_UrinaryNAG_DoseResponse.png", "Figure3_BonePb_UrinaryNAG_DoseResponse.png"),
    c("outputs/figures_step04/Figure3_BonePb_UrinaryNAG_DoseResponse.pdf", "Figure3_BonePb_UrinaryNAG_DoseResponse.pdf"),
    c("outputs/figures_step04/Figure4_Uncertainty_Propagation.png",        "Figure4_Uncertainty_Propagation.png"),
    c("outputs/figures_step04/Figure4_Uncertainty_Propagation.pdf",        "Figure4_Uncertainty_Propagation.pdf"),
    c("outputs/figures_step03/FigureS3_Blood_ZPP_Threshold.png",           "FigureS3_Blood_ZPP_Threshold.png"),
    c("outputs/figures_step03/FigureS3_Blood_ZPP_Threshold.pdf",           "FigureS3_Blood_ZPP_Threshold.pdf")
  )
  for (pair in fig_copy_map) {
    if (file.exists(pair[1])) file.copy(pair[1], file.path(fin_dir, pair[2]), overwrite = TRUE)
  }
  cat(sprintf("\n[DONE] Full cohort pipeline completed in %.1f minutes.\n",
              as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
} else {
  cat("\n[PUBLIC VERIFICATION MODE] Restricted individual-level data (data/) are not included in this public archive.\n")
  if (file.exists("synthetic_demo/run_synthetic_demo.R")) {
    cat("Executing synthetic cohort workflow demonstration...\n\n")
    source("synthetic_demo/run_synthetic_demo.R", encoding = "UTF-8")
  }
  cat(sprintf("\n[DONE] Public verification completed in %.1f seconds.\n",
              as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
}
