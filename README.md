# Modeled Bone Lead, Urinary NAG & Reverse Dosimetry (v1.3.0)

Reproducible R implementation accompanying the Environmental Health Perspectives manuscript:

> Modeled Bone Lead, Urinary N-Acetyl-β-D-Glucosaminidase, and Simulated Blood Lead Concentrations in South Korean Lead Workers: An Observational Study Using Two Published Physiologically Based Pharmacokinetic Models  
> Yong Lim Won* and Hwa-Yeon Lee  
> Occupational Safety and Health Research Institute (OSHRI), Korea Occupational Safety and Health Agency (KOSHA), Ulsan, Republic of Korea  
> *Correspondence: herhand@gmail.com | IRB: OSHRI-260311-BR-08-01 | Project No.: 2026-OSHRI-1007

---

## 1. Repository Structure (100% ASCII Filenames & Public Execution Path)

```text
.
├── run_all.R                                # Master runner (auto-detects public demo vs. full cohort mode)
├── R/                                       # Core published-reference PBPK, BMD, and reverse-dosimetry modules
│   ├── 00_common.R                          # Common statistical utilities (GM, GSD, CI, quantiles)
│   ├── 10_pbpk_leggett.R                    # 25-compartment Leggett+ (OEHHA 2013/2015, exact BW/Hct Sat scaling) & Leggett (1993)
│   ├── 10b_leggett_fast.R                   # Fast ODE derivative wrapper for Leggett models
│   ├── 11_pbpk_oflaherty.R                  # 16-compartment O'Flaherty (2000) / Sweeney (2021) dodoel.csl (fallback Hct 0.46/0.41)
│   ├── 11b_oflaherty_fast.R                 # Fast ODE derivative wrapper for O'Flaherty/Sweeney
│   ├── 12_fit.R                             # Longitudinal BPb fitting helpers (Hct restricted to year <= fit_max)
│   ├── 15_data.R                            # Dataset loader & covariate definitions
│   ├── 16_regression.R                      # Mundlak decomposition & OLS utilities
│   ├── 20_bmd_engine.R                      # Restricted continuous & dichotomous BMD engine
│   ├── 21_bmd.R                             # Bootstrap BMD/BMDL/BMDU wrapper (including log1p rel_log BMR)
│   └── 30_reverse_dosimetry.R               # Constant-uptake reverse dosimetry (end-of-exposure & period-mean BPb)
├── scripts/                                 # Consolidated analysis pipeline (Scripts 00-07)
│   ├── 00_verify_pbpk_benchmarks.R          # Data-free PBPK QA/QC, OEHHA/Sweeney benchmarks, 35-y/45-y & cross-model check
│   ├── 01_main_pbpk_and_sensitivity.R       # 2013-2025 PBPK fitting, Tables 1-3, 2026 validation, sensitivities, 8-group stress
│   ├── 02_mc400_menopause_and_fig1.R        # Track 1 & 2 Monte Carlo (400 draws), female/postmenopausal scenarios, Fig 1
│   ├── 03_prehire_2seg_stom_pre85_fig2_s3.R # 2-segment pre-hire separation, -STOM audit, pre-1985 BG sensitivity, Fig 2 & S3
│   ├── 04_cross_inverse_naive_me_fig3_4.R   # 3x3 cross-model inverse check, MCSE, surrogate check, KXRF, benchmarks, Fig 3 & 4
│   ├── 05_me_1000boot_and_external_bmr.R    # 1,000-boot 2-stage ME & SIMEX (indep. & corr. upper bound), external BMRs
│   ├── 06_cbli_cd_tenure_survival.R         # CBLI 3-metric comparison, industry blood Cd, tenure adjustment & within-site VIF
│   └── 07_supplementary_audit_tables.R      # Supplementary tables: log1p relative BMRs, mean BPb, S1A/S1B, CR2 CIs, n=275 FE BMD, S6E AM
├── synthetic_demo/                          # Non-identifiable synthetic demo & published summary table
│   ├── run_synthetic_demo.R                 # 20-worker fully synthetic forward-inverse demonstration
│   └── published_summary_benchmarks.csv     # Verified summary numerical reference table (v1.3.0)
├── session_info_R432.txt                    # Frozen R 4.3.2 & package version specification
├── CITATION.cff                             # Citation metadata
└── LICENSE                                  # MIT License
```

## 2. Quick Verification (No Restricted Data Required)

Any reviewer or reader can verify all PBPK ODE implementations, 40-year mass conservation (`<10^-10%`; prespecified `<0.01%`), published OEHHA (2015) (`+2.1%`) and Sweeney (2021) (`renal fraction 0.700`) benchmarks (`+/-5%`), 35-year and 45-year end-of-exposure and time-averaged BPb translations (`13.70 [13.39]` / `15.22 [13.18]` and `11.95 [11.70]` / `14.59 [12.69] µg/dL`), the 3 × 3 cross-model inverse-mapping check (`3.04` vs. `41.10 µg/dL`), and the synthetic cohort demonstration in ~10 minutes (depending on CPU cores):

```r
# From the repository root in R (>= 4.3.2):
source("run_all.R", encoding = "UTF-8")
```

### Key Primary-Source Implementation Notes (v1.3.0)
- Leggett+ RBC saturation: Implements OEHHA `Leggettplus_parta_2015.m` line 75 (`Sat = 270 * (73/BW) * (0.3802/HCT)`), preserving invariant total saturable RBC capacity (`~5,564 µg` in males).
- Harmonized skeletal ash mass denominator: All three models share O'Flaherty's skeletal ash mass (`0.0138 * BW^1.25`, 80% cortical / 20% trabecular) solely for `µg -> µg/g` reporting so multi-age cross-model epidemiological comparisons are free of denominator-induced age coupling.
- Blood volume & fallback Hct: Leggett models use `0.07425 L/kg` for males (OEHHA `parta.m` / ICRP 23) and `0.065 L/kg` for females (ICRP 89: 3.9 L / 60 kg). O'Flaherty/Sweeney uses individual longitudinal measured Hct when available and falls back to `dodoel.csl` defaults (`0.46` male, `0.41` female).

## 3. Data Availability & Access

Individual-level statutory occupational health surveillance records (`data/surveillance_history_2013_2025.csv`, `data/cohort_baseline.csv`, `data/analysis_dataset.csv`) are not included in this public repository under the Korean Personal Information Protection Act and Institutional Review Board restrictions (`OSHRI-260311-BR-08-01`). Qualified researchers may request controlled access through the corresponding author (`herhand@gmail.com`) following institutional ethics review. Optional single-shift personal airborne lead measurements (`data/personal_air_dust.csv`) are used by `scripts/04` to reproduce the survey air-to-fitted-intake log–log slope audit (0.12–0.17) and are skipped automatically if absent. When authorized data are placed in `data/`, executing `source("run_all.R", encoding = "UTF-8")` automatically writes intermediate caches to `intermediate/` and all Excel workbooks (`01_*.xlsx`–`07_*.xlsx`) and publication figures to `outputs/figures_final/`. Note that `scripts/01` also generates a derived file `data/analysis_dataset_ehp_v10.csv` read by `scripts/02`–`07`; delete both `intermediate/pbpk_refit_2013_2025_3models.csv` and `data/analysis_dataset_ehp_v10.csv` before running a clean full-cohort re-analysis after any code change.

## 4. Software Environment & Encoding

Tested on R 4.3.2 (`x86_64-w64-mingw32`, fixed seed `20261017`; `synthetic_demo/run_synthetic_demo.R` uses a separate demo seed `20261226L`). Required CRAN packages: `deSolve`, `nlme`, `sandwich`, `lmtest`, `clubSandwich`, `openxlsx`, `ggplot2`, `patchwork`, `scales` (optional `ragg` for high-DPI PNG rendering). No script calls `install.packages()` automatically; missing packages are reported cleanly via `stop()`.

The public execution path (`run_all.R`, all 11 modules in `R/`, `scripts/00_verify_pbpk_benchmarks.R`, and `synthetic_demo/run_synthetic_demo.R`) runs without restricted data. These files—and `scripts/07_supplementary_audit_tables.R`—are 100% pure ASCII English, ensuring trouble-free execution across Windows, macOS, and Linux locales; the restricted cohort scripts (`scripts/01`–`06`) are UTF-8 encoded (`encoding = "UTF-8"`).
