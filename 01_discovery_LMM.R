# install.packages('lme4')
# install.packages('patchwork')

library(dplyr)
library(lme4)
library(lmerTest)
# (ggrepel / ggplot2 / patchwork are not needed for the discovery LMM; removed)

# setwd to the project root that contains ./data/ (edit as needed)
# setwd('.')
m=read.csv('./data/SomalogicMeta_clean_EDTA_plasma_v4.1_remove_outlier_iqr_with_imputed_cdr_cdr_based_dx.csv')
p=read.csv('./data/SomalogicProteins_clean_EDTA_plasma_v4.1_remove_outlier_iqr_log2.csv')
pca=read.csv('./data/SomalogicProteins_clean_EDTA_plasma_v4.1_remove_outlier_iqr_log2_knn_imput_PCA.csv')

protein_cols=colnames(p)[2:dim(p)[2]]

m <- m %>%
  group_by(person_id) %>%
  mutate(
    baseline_age = min(age_at_visit, na.rm = TRUE),
    time_years = age_at_visit - baseline_age
  ) %>%
  ungroup()

merged=cbind(m,p[,protein_cols],pca)

# ---- CORRECTED baseline definition (D20) -----------------------------------
# baseline_dx is each person's diagnosis at their TRUE first visit, computed on
# ALL visits BEFORE any diagnosis filter; only people who were control or AD at
# that true baseline are then retained (all of their visits are kept for the
# longitudinal model). The earlier version filtered to AD/control rows first and
# then took the earliest remaining visit as baseline, which mis-assigned baseline
# for people whose true first visit was MCI and inflated the cohort to 8,841
# (yielding 46). The corrected true-baseline cohort is 8,730 participants /
# 10,938 samples and yields the 30-aptamer signature.
merged <- merged %>%
  group_by(person_id) %>%
  mutate(
    baseline_dx = dx_based_cdr[which.min(time_years)]
  ) %>%
  ungroup()

merged <- merged[merged$baseline_dx %in% c('ad','control'), ]

merged$baseline_dx_factor <- factor(
  merged$baseline_dx,
  levels = c("control", "ad")
)

# ---- APOE block (for the APOE e4-adjusted sensitivity = Supplementary Table ST2) ----
# Reads GeneticsV1 and adds apoe_e4_carrier to build `mergedd`. Adjust GENETICS_PATH
# to wherever GeneticsV1_anonymized.csv lives on this server (it is a RAW file, not a
# scripts-1/2 output; on this server it is typically under ./raw_data/).
GENETICS_PATH <- './data/GeneticsV1_anonymized.csv'  # path to APOE genotype file (controlled access)

apoe=read.csv(GENETICS_PATH)
apoe=apoe[apoe$gene=='APOE',]
apoe=apoe[apoe$variant!=-1,]

mergedd<-merge(merged,apoe,by='sample_id')

mergedd$apoe_e4_carrier <- ifelse(mergedd$variant %in% c(24, 34, 44), 1, 0)

mergedd$apoe_e4_dosage <- dplyr::case_when(
  mergedd$variant %in% c(22, 23, 32, 33) ~ 0,  # no e4 allele
  mergedd$variant %in% c(24, 34) ~ 1,          # one e4 allele
  mergedd$variant == 44 ~ 2                    # two e4 alleles
)

mergedd$apoe_e2_carrier <- ifelse(mergedd$variant %in% c(22, 23, 24), 1, 0)

mergedd$apoe_e2_dosage <- dplyr::case_when(
  mergedd$variant %in% c(33, 34, 44) ~ 0,  # no e4 allele
  mergedd$variant %in% c(23, 32) ~ 1,          # one e4 allele
  mergedd$variant == 22 ~ 2                    # two e4 alleles
)

run_lmm_time_dx <- function(data, protein_cols, output_file, dx_var = "baseline_dx_group") {
  stopifnot(is.data.frame(data))
  stopifnot(all(protein_cols %in% colnames(data)))
  stopifnot(dx_var %in% colnames(data))
  stopifnot(all(c("person_id","time_years","sex","baseline_age","contributor_code_meta",
                  "PC1","PC2","PC3","PC4","PC5") %in% colnames(data)))


  # make sure factor + reference
  data[[dx_var]] <- as.factor(data[[dx_var]])
  data[[dx_var]] <- stats::relevel(data[[dx_var]], ref = "control")

  rhs_fixed <- paste0(
    dx_var, "*time_years + ",
    "sex + baseline_age + contributor_code_meta + ",
    "PC1 + PC2 + PC3 + PC4 + PC5"
  )

  out_list <- vector("list", length(protein_cols))
  pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)

  for (i in seq_along(protein_cols)) {
    protein_name <- protein_cols[i]
    form_str <- paste0(protein_name, " ~ ", rhs_fixed, " + (1 | person_id)")
    fit <- tryCatch(lmerTest::lmer(stats::as.formula(form_str), data = data), error = function(e) NULL)

    if (is.null(fit)) {
      out_list[[i]] <- data.frame(
        protein = protein_name,
        term = NA_character_,
        estimate = NA_real_,
        se = NA_real_,
        p = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      ct <- summary(fit)$coefficients
      rn <- rownames(ct)

      # interaction terms: baseline_dx_group<level>:time_years
      int_pat <- paste0("^", dx_var, ".+:time_years$")
      int_rows <- grep(int_pat, rn, value = TRUE)

      # (optional) also keep main effects for dx levels (vs control)
      main_pat <- paste0("^", dx_var, ".+$")
      main_rows <- setdiff(grep(main_pat, rn, value = TRUE), int_rows)

      keep_rows <- c(int_rows, main_rows, "time_years", "baseline_age")
      keep_rows <- keep_rows[keep_rows %in% rn]

      out_list[[i]] <- data.frame(
        protein  = protein_name,
        term     = keep_rows,
        estimate = ct[keep_rows, "Estimate"],
        se       = ct[keep_rows, "Std. Error"],
        p        = ct[keep_rows, "Pr(>|t|)"],
        stringsAsFactors = FALSE
      )
    }

    setTxtProgressBar(pb, i)
  }
  close(pb)

  # ---- per-term BH FDR (each model term is its own testing family) ----------
  # CHANGED: FDR is now computed WITHIN each term (group_by(term)) instead of
  # pooled across all term rows. The baseline-AD main effect and the AD-by-time
  # interaction are distinct hypothesis families with different signal densities,
  # so per-term control is required; this is the FDR used for the signature.
  results <- dplyr::bind_rows(out_list) %>%
    group_by(term) %>%
    mutate(
      fdr = p.adjust(p, method = "BH"),
      sig_fdr = !is.na(fdr) & fdr < 0.05
    ) %>%
    ungroup() %>%
    arrange(fdr)

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  write.csv(results, output_file, row.names = FALSE)
  results
}
run_lmm_time_dx_apoe <- function(data, protein_cols, output_file, dx_var = "baseline_dx_group") {
  stopifnot(is.data.frame(data))
  stopifnot(all(protein_cols %in% colnames(data)))
  stopifnot(dx_var %in% colnames(data))
  stopifnot(all(c("person_id","time_years","sex","baseline_age","contributor_code_meta", "apoe_e4_carrier",
                  "PC1","PC2","PC3","PC4","PC5") %in% colnames(data)))

  # make sure factor + reference
  data[[dx_var]] <- as.factor(data[[dx_var]])
  data[[dx_var]] <- stats::relevel(data[[dx_var]], ref = "control")

  rhs_fixed <- paste0(
    dx_var, "*time_years + ",
    "sex + baseline_age + contributor_code_meta + apoe_e4_carrier +",
    "PC1 + PC2 + PC3 + PC4 + PC5"
  )

  out_list <- vector("list", length(protein_cols))
  pb <- txtProgressBar(min = 0, max = length(protein_cols), style = 3)

  for (i in seq_along(protein_cols)) {
    protein_name <- protein_cols[i]
    form_str <- paste0(protein_name, " ~ ", rhs_fixed, " + (1 | person_id)")
    fit <- tryCatch(lmerTest::lmer(stats::as.formula(form_str), data = data), error = function(e) NULL)

    if (is.null(fit)) {
      out_list[[i]] <- data.frame(
        protein = protein_name,
        term = NA_character_,
        estimate = NA_real_,
        se = NA_real_,
        p = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      ct <- summary(fit)$coefficients
      rn <- rownames(ct)

      # interaction terms: baseline_dx_group<level>:time_years
      int_pat <- paste0("^", dx_var, ".+:time_years$")
      int_rows <- grep(int_pat, rn, value = TRUE)

      # (optional) also keep main effects for dx levels (vs control)
      main_pat <- paste0("^", dx_var, ".+$")
      main_rows <- setdiff(grep(main_pat, rn, value = TRUE), int_rows)

      keep_rows <- c(int_rows, main_rows, "time_years", "baseline_age", "apoe_e4_carrier")
      keep_rows <- keep_rows[keep_rows %in% rn]

      out_list[[i]] <- data.frame(
        protein  = protein_name,
        term     = keep_rows,
        estimate = ct[keep_rows, "Estimate"],
        se       = ct[keep_rows, "Std. Error"],
        p        = ct[keep_rows, "Pr(>|t|)"],
        stringsAsFactors = FALSE
      )
    }

    setTxtProgressBar(pb, i)
  }
  close(pb)

  # ---- per-term BH FDR (see note in run_lmm_time_dx) ------------------------
  results <- dplyr::bind_rows(out_list) %>%
    group_by(term) %>%
    mutate(
      fdr = p.adjust(p, method = "BH"),
      sig_fdr = !is.na(fdr) & fdr < 0.05
    ) %>%
    ungroup() %>%
    arrange(fdr)

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  write.csv(results, output_file, row.names = FALSE)
  results
}


## ST1 — main longitudinal LMM (no APOE)  ->  lmm_baseline_dx_interaction_ad.csv
results<-run_lmm_time_dx(
  data=merged,
  protein_cols=protein_cols,
  output_file='./results/lmm_baseline_dx_interaction_ad.csv',
  dx_var = "baseline_dx_factor")

## ST2 — APOE e4-adjusted sensitivity  ->  lmm_baseline_dx_interaction_ad_apoe4.csv
results_apoe<-run_lmm_time_dx_apoe(
  data=mergedd,
  protein_cols=protein_cols,
  output_file='./results/lmm_baseline_dx_interaction_ad_apoe4.csv',
  dx_var = "baseline_dx_factor")


# ============================================================================
# Derive the longitudinal discovery signature (Q1/Q3 dual-significant)
# An aptamer enters the signature only if BOTH the baseline AD main effect and
# the AD-by-time interaction pass per-term FDR < 0.05 with CONCORDANT signs:
#   Q1 = beta_main > 0 & beta_int > 0  (higher in AD, rising over time)
#   Q3 = beta_main < 0 & beta_int < 0  (lower  in AD, declining over time)
# TFF3.SL006119.1 (redundant secondary aptamer of TFF3) is dropped to keep a
# 1:1 gene-aptamer signature. Expected: 30 aptamers (11 Q1 + 19 Q3).
# ============================================================================
TERM_MAIN <- "baseline_dx_factorad"
TERM_INT  <- "baseline_dx_factorad:time_years"

main_tbl <- results %>%
  filter(term == TERM_MAIN) %>%
  select(protein, beta_main = estimate, fdr_main = fdr)
int_tbl <- results %>%
  filter(term == TERM_INT) %>%
  select(protein, beta_int = estimate, fdr_int = fdr)

signature <- dplyr::inner_join(main_tbl, int_tbl, by = "protein") %>%
  mutate(quadrant = dplyr::case_when(
    fdr_main < 0.05 & fdr_int < 0.05 & beta_main > 0 & beta_int > 0 ~ "Q1",
    fdr_main < 0.05 & fdr_int < 0.05 & beta_main < 0 & beta_int < 0 ~ "Q3",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(quadrant), protein != "TFF3.SL006119.1") %>%
  arrange(quadrant, fdr_main)

write.csv(signature, './results/lmm_signature_30.csv', row.names = FALSE)
cat(sprintf("Longitudinal signature: %d aptamers (Q1=%d, Q3=%d)\n",
            nrow(signature), sum(signature$quadrant == "Q1"),
            sum(signature$quadrant == "Q3")))
