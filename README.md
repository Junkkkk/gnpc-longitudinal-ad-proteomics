# Longitudinal plasma proteomics in Alzheimer's disease — GNPC analysis code

Analysis code for the GNPC (Global Neurodegeneration Proteomics Consortium) portion of
*Longitudinal plasma proteomics prioritizes progression-linked proteins in Alzheimer's disease*.

These scripts reproduce the GNPC plasma analyses from the preprocessed SomaScan matrices.
GNPC SomaScan data are controlled-access (Alzheimer's Disease Data Initiative AD Workbench,
under a Data Use Agreement) and are **not** included here. Place the preprocessed input files
in a `./data/` folder and run from the project root.

## Requirements
- R ≥ 4.3: `lme4`, `lmerTest`, `dplyr`, `data.table` (and `sandwich` + `lmtest` only if the robust spec is used)
- Python ≥ 3.11: `pandas`, `numpy`, `lifelines`, `statsmodels`
