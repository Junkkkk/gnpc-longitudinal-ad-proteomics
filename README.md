# Longitudinal plasma proteomics in Alzheimer's disease — GNPC analysis code

Analysis code for the GNPC (Global Neurodegeneration Proteomics Consortium) portion of
*Longitudinal plasma proteomics prioritizes progression-linked proteins in Alzheimer's disease*.

These scripts reproduce the GNPC plasma analyses from the preprocessed SomaScan matrices.
GNPC SomaScan data are controlled-access (Alzheimer's Disease Data Initiative AD Workbench,
under a Data Use Agreement) and are **not** included here. Place the preprocessed input files
in a `./data/` folder and run from the project root.

## Scripts

| Script | Analysis | Outputs |
|---|---|---|
| `01_discovery_LMM.R` | Discovery linear mixed-effects model (baseline AD + AD-by-time, per-term FDR) and APOE-adjusted variant; derives the 30-protein signature | `lmm_baseline_dx_interaction_ad.csv`, `lmm_baseline_dx_interaction_ad_apoe4.csv`, `lmm_signature_30.csv` |
| `02_CDR_worsening_Cox.py` | GNPC plasma Cox proportional-hazards for CDR worsening, 30 signature aptamers across three diagnostic scopes | `B2_gnpc_cox_cdr_worsening_30aptamer*.csv` |
| `03_sensitivity_analyses.R` | Sensitivity suite (no-site, measured-CDR diagnosis, control-and-AD sites, APOE-adjusted) on the discovery model | `signature_<spec>.csv`, `lmm_<spec>.csv`, summaries |

Baseline diagnosis is defined at each participant's **true first visit** (before restricting to
control/AD); the discovery cohort is 8,730 participants / 10,938 samples, yielding the 30-aptamer
signature (11 Q1 / 19 Q3).

## Requirements
- R ≥ 4.3: `lme4`, `lmerTest`, `dplyr`, `data.table` (and `sandwich` + `lmtest` only if the robust spec is used)
- Python ≥ 3.11: `pandas`, `numpy`, `lifelines`, `statsmodels`

## Other analyses
Code for the replication analyses (Stanford ADRC, UK Biobank, plasma/CSF pQTL Mendelian
randomization, and rare-variant burden), which depend on separately controlled-access datasets,
is available from the corresponding author on request.
