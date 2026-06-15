library(dplyr)
library(lme4)
library(lmerTest)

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

# baseline_dx = diagnosis at each person's true first visit (before restricting to control/AD).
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

# APOE e4-adjusted sensitivity: add apoe_e4_carrier from the genotype file (GENETICS_PATH).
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

  # Per-term BH FDR (baseline main effect and AD-by-time interaction are separate families).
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


## Main longitudinal LMM (no APOE)
results<-run_lmm_time_dx(
  data=merged,
  protein_cols=protein_cols,
  output_file='./results/lmm_baseline_dx_interaction_ad.csv',
  dx_var = "baseline_dx_factor")

## APOE e4-adjusted sensitivity
results_apoe<-run_lmm_time_dx_apoe(
  data=mergedd,
  protein_cols=protein_cols,
  output_file='./results/lmm_baseline_dx_interaction_ad_apoe4.csv',
  dx_var = "baseline_dx_factor")


# Discovery signature: aptamers passing per-term FDR < 0.05 on both terms with
# concordant signs (Q1: both > 0; Q3: both < 0); redundant TFF3.SL006119.1 dropped.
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
