# Lead PBPK Skeletal Reconstruction & Reverse Dosimetry (EHP Submission v1.0)

Reproducible R implementation accompanying the manuscript:

> **Reconstructed Skeletal Lead Burden, Urinary *N*-Acetyl-β-D-Glucosaminidase, and Model-Derived Candidate Blood Lead Levels in South Korean Lead Workers: An Observational Study Using Two Published Physiologically Based Pharmacokinetic Models**  
> Yong Lim Won* and Hwa-Yeon Lee  
> Occupational Safety and Health Research Institute (OSHRI), Korea Occupational Safety and Health Agency (KOSHA), Ulsan, Republic of Korea  
> *Correspondence: herhand@gmail.com | IRB: OSHRI-260311-BR-08-01 | Project No.: 2026-OSHRI-1007

---

## 1. Repository Structure (100% ASCII Filenames & Paths)

```text
.
├── run_all.R                                # Master runner (auto-detects public demo vs. full cohort mode)
├── R/                                       # Core published-reference PBPK, BMD, and reverse-dosimetry modules
│   ├── 00_common.R                          # Common statistical and formatting utilities
│   ├── 10_pbpk_leggett.R                    # 25-compartment Leggett+ (OEHHA 2013/2015) & Leggett (1993)
│   ├── 10b_leggett_fast.R                   # Fast ODE derivative wrapper for Leggett models
│   ├── 11_pbpk_oflaherty.R                  # 16-compartment O'Flaherty (2000) / Sweeney (2021) dodoel.csl
│   ├── 11b_oflaherty_fast.R                 # Fast ODE derivative wrapper for O'Flaherty/Sweeney
│   ├── 12_fit.R                             # Longitudinal BPb fitting helpers
│   ├── 15_data.R                            # Dataset loader & covariate definitions
│   ├── 16_regression.R                      # Mundlak decomposition & OLS utilities
│   ├── 20_bmd_engine.R                      # Restricted continuous & dichotomous BMD engine
│   ├── 21_bmd.R                             # Bootstrap BMD/BMDL/BMDU wrapper
│   └── 30_reverse_dosimetry.R               # Forward-inverse working-lifetime reverse dosimetry
├── scripts/                                 # Complete numbered analysis pipeline (Scripts 00-06)
│   ├── 00_verify_pbpk_benchmarks.R          # Data-free PBPK QA/QC, OEHHA/Sweeney benchmarks, 35-y/45-y OSHA & cross-inverse
│   ├── 01_main_pbpk_and_sensitivity.R       # 2013-2025 PBPK fitting, Tables 1-3, 2026 validation, 22 sensitivities, 8-group stress
│   ├── 02_mc400_menopause_and_fig1.R        # Track 1 & 2 Monte Carlo (400 draws), female/postmenopausal/reproductive scenarios, Fig 1
│   ├── 03_prehire_2seg_stom_pre85_fig2_s3.R # 2-segment pre-hire separation, -STOM audit, pre-1985 BG sensitivity, Fig 2 & Fig S3
│   ├── 04_cross_inverse_naive_me_fig3_4.R   # Cross-inverse 3x3, MCSE, 5- vs 32-worker surrogate, KXRF cortical, naive checks, Fig 3 & 4
│   ├── 05_me_1000boot_and_external_bmr.R    # 1,000-boot 2-stage ME & SIMEX (indep. & corr. upper bound), aligned 5% & 10% ER BMRs
│   └── 06_cbli_cd_tenure_survival.R         # CBLI 3-metric comparison, industry blood Cd, tenure adjustment, survivor diagnostics
├── synthetic_demo/                          # Non-identifiable synthetic demo & published summary table
│   ├── run_synthetic_demo.R                 # 20-worker fully synthetic forward-inverse demonstration
│   └── published_summary_benchmarks.csv     # Published headline numerical reference table
├── session_info_R432.txt                    # Frozen R 4.3.2 & package version specification
├── CITATION.cff                             # Citation metadata
└── LICENSE                                  # MIT License
```

## 2. Quick Verification (No Restricted Data Required)

Any reviewer or reader can verify all PBPK ODE implementations, 40-year mass conservation (`<10^-11%`), published OEHHA (2015) and Sweeney (2021) benchmarks (`±5%`), canonical 35-year & 45-year OSHA reverse dosimetry (`13.37 / 14.96` and `11.63 / 14.34 µg/dL`), cross-inverse falsification (`2.81` vs. `43.87 µg/dL`), and the synthetic workflow demo in **~15 seconds**:

```r
# From the repository root in R (>= 4.3.2):
source("run_all.R", encoding = "UTF-8")
```

## 3. Full-Cohort Output Folders (When Authorized Data Are Supplied)

Individual-level statutory occupational health surveillance records (`data/surveillance_history_2013_2025.csv`, `data/cohort_baseline.csv`, `data/analysis_dataset.csv`) are **not** included in this public repository under the Korean Personal Information Protection Act and Institutional Review Board restrictions (`OSHRI-260311-BR-08-01`). Qualified researchers may request controlled access through the corresponding author (`herhand@gmail.com`) following institutional ethics review. When authorized data are placed in `data/`, executing `source("run_all.R", encoding = "UTF-8")` automatically writes intermediate caches to `intermediate/` and all Excel workbooks (`01_*.xlsx`–`06_*.xlsx`) and publication figures to `outputs/figures_final/`.

## 4. Software Environment

Tested on **R 4.3.2** (`x86_64-w64-mingw32`, fixed seed `20261017`). Required CRAN packages: `deSolve`, `nlme`, `sandwich`, `lmtest`, `clubSandwich`, `openxlsx`, `ggplot2`, `patchwork`, `scales` (optional `ragg` for high-DPI PNG rendering).

### Encoding & Language Note

All files in the public execution path (`run_all.R`, all 11 core modules in `R/`, `scripts/00_verify_pbpk_benchmarks.R`, and `synthetic_demo/run_synthetic_demo.R`) are **100% pure ASCII English**, ensuring trouble-free execution across Windows, macOS, and Linux locales without special encoding setup. Cohort-specific scripts (`scripts/01`–`06`, executed only when authorized restricted Korean IRB inputs are placed in `data/`) are UTF-8 encoded (`encoding = "UTF-8"`) and retain Korean console/workbook sheet labels matching the internal institutional audit trail.
