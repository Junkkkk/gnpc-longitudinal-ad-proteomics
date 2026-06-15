#!/usr/bin/env Rscript
# FAST single-driver sensitivity suite -- loads data ONCE, runs every spec
# sequentially using ALL cores per spec (mclapply over 7,362 aptamers).
# base = CORRECTED true-baseline (8,730) + SITE-ADJUSTED (contributor fixed).
#   primary  : prot ~ baseline_dx*time + sex + baseline_age + contributor_code_meta + PC1..5 + (1|person)
#   nosite   : same minus contributor (under-adjustment comparator)
#   cdr_only : measured baseline CDR only (CN=0/AD>=1), site-adjusted
#   site_cn_ad: sites with both CN and AD, site-adjusted
#   apoe_e4  : + APOE e4 carrier, site-adjusted
#   loso_<S> : drop site S, site-adjusted (one per site)
#   robust   : cluster-robust SE (marginal OLS, person clusters) on primary signature
# Outputs in OUT/: lmm_<tag>.csv, signature_<tag>.csv, robust_signature.csv, SENSITIVITY_SUMMARY.csv
suppressMessages({library(data.table); library(lme4); library(lmerTest); library(dplyr); library(parallel)})
args <- commandArgs(trailingOnly=TRUE)
getarg <- function(k,d=NA){ x<-grep(paste0('^--',k,'='),args,value=TRUE); if(length(x)) sub(paste0('^--',k,'='),'',x) else d }
MF <- 'SomalogicMeta_clean_EDTA_plasma_v4.1_remove_outlier_iqr_with_imputed_cdr_cdr_based_dx.csv'
DATA_CANDS <- c(getarg('data', file.path(getwd(),'data')),
                file.path(getwd(),'data'))
DATA <- DATA_CANDS[which(file.exists(file.path(DATA_CANDS, MF)))[1]]
if(is.na(DATA)) stop('data dir not found')
OUT <- getarg('out', file.path(getwd(),'out')); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
NCORE <- as.integer(getarg('cores', detectCores()))
TM<-'baseline_dx_factorad'; TI<-'baseline_dx_factorad:time_years'
ctrl <- lmerControl(calc.derivs=FALSE)
t0 <- Sys.time(); say <- function(...) cat(sprintf('[%4.0fs] ', as.numeric(Sys.time()-t0,'secs')), ..., '\n')

## ---- load ONCE -----------------------------------------------------------
say('loading data from', DATA)
m   <- fread(file.path(DATA, MF), data.table=FALSE)
p   <- fread(file.path(DATA,'SomalogicProteins_clean_EDTA_plasma_v4.1_remove_outlier_iqr_log2.csv'), data.table=FALSE)
pca <- fread(file.path(DATA,'SomalogicProteins_clean_EDTA_plasma_v4.1_remove_outlier_iqr_log2_knn_imput_PCA.csv'), data.table=FALSE)
colnames(p) <- make.names(colnames(p), unique=TRUE)
stopifnot('sample_id_new' %in% colnames(p), nrow(m)==nrow(pca))
pcols <- setdiff(colnames(p), 'sample_id_new')
m <- cbind(m, pca[,c('PC1','PC2','PC3','PC4','PC5')])
m <- m %>% group_by(person_id) %>%
  mutate(baseline_age=min(age_at_visit,na.rm=TRUE), time_years=age_at_visit-baseline_age,
         baseline_dx=dx_based_cdr[which.min(sequential_visit_number)],
         baseline_cdr=cdr[which.min(sequential_visit_number)]) %>% ungroup()
base <- merge(m, p, by='sample_id_new'); stopifnot(nrow(base)==nrow(m))
say('loaded:', nrow(base), 'samples,', length(pcols), 'aptamers')

NOSITE  <- 'baseline_dx_factor*time_years + sex + baseline_age + PC1+PC2+PC3+PC4+PC5'
SITERHS <- paste0(NOSITE,' + contributor_code_meta')

build <- function(spec, drop=NA){
  d <- base; rhs <- SITERHS
  if(spec=='nosite') rhs <- NOSITE
  if(spec=='cdr_only'){
    d <- d[!is.na(d$baseline_cdr) & d$baseline_cdr!=-1, ]
    d$bdx <- ifelse(d$baseline_cdr==0,'control', ifelse(d$baseline_cdr>=1,'ad', NA)); d <- d[!is.na(d$bdx), ]
    d <- d[!is.na(d$cdr) & d$cdr!=-1, ]; d$baseline_dx <- d$bdx
  } else d <- d[d$baseline_dx %in% c('ad','control') & d$dx_based_cdr %in% c('ad','control'), ]
  if(spec=='site_cn_ad'){
    ok <- d %>% distinct(person_id,.keep_all=TRUE) %>% group_by(contributor_code_meta) %>%
      summarise(has=all(c('ad','control') %in% baseline_dx)) %>% filter(has) %>% pull(contributor_code_meta)
    d <- d[d$contributor_code_meta %in% ok, ]
  }
  if(spec=='loso') d <- d[d$contributor_code_meta != drop, ]
  if(spec=='apoe_e4'){
    g <- fread(file.path(DATA,'GeneticsV1_anonymized.csv'), data.table=FALSE)
    g <- g[g$gene=='APOE' & g$variant!=-1, c('sample_id','variant')]
    d <- merge(d, g, by='sample_id'); d$apoe_e4_carrier <- as.integer(d$variant %in% c(24,34,44))
    rhs <- paste0(SITERHS,' + apoe_e4_carrier')
  }
  d$baseline_dx_factor <- relevel(factor(d$baseline_dx, levels=c('control','ad')), ref='control')
  list(d=d, rhs=rhs)
}
fit_panel <- function(d, rhs){
  one <- function(pn){
    f <- as.formula(sprintf('`%s` ~ %s + (1 | person_id)', pn, rhs))
    fit <- tryCatch(suppressWarnings(lmerTest::lmer(f,data=d,control=ctrl)), error=function(e) NULL)
    if(is.null(fit)) return(data.frame(protein=pn,term=NA,estimate=NA_real_,se=NA_real_,p=NA_real_))
    ct<-summary(fit)$coefficients; k<-intersect(c(TM,TI),rownames(ct))
    data.frame(protein=pn, term=k, estimate=ct[k,'Estimate'], se=ct[k,'Std. Error'], p=ct[k,'Pr(>|t|)'])
  }
  bind_rows(mclapply(pcols, one, mc.cores=NCORE)) %>% group_by(term) %>% mutate(fdr=p.adjust(p,'BH')) %>% ungroup()
}
derive_sig <- function(res){
  mn<-res%>%filter(term==TM)%>%select(protein,bm=estimate,fm=fdr); it<-res%>%filter(term==TI)%>%select(protein,bi=estimate,fi=fdr)
  inner_join(mn,it,by='protein') %>%
    mutate(quadrant=case_when(fm<.05&fi<.05&bm>0&bi>0~'Q1', fm<.05&fi<.05&bm<0&bi<0~'Q3', TRUE~NA_character_)) %>%
    filter(!is.na(quadrant), protein!='TFF3.SL006119.1')
}
run_spec <- function(spec, drop=NA){
  tag <- if(spec=='loso') paste0('loso_',drop) else spec
  bb <- build(spec, drop); res <- fit_panel(bb$d, bb$rhs)
  fwrite(res, file.path(OUT, paste0('lmm_',tag,'.csv')))
  sig <- derive_sig(res); fwrite(sig, file.path(OUT, paste0('signature_',tag,'.csv')))
  say(sprintf('%-14s persons=%d sig=%d (Q1 %d/Q3 %d)', tag, length(unique(bb$d$person_id)), nrow(sig),
              sum(sig$quadrant=='Q1'), sum(sig$quadrant=='Q3')))
  sig$protein
}

## ---- run all specs --------------------------------------------------------
sites <- sort(unique(as.character(base$contributor_code_meta[base$baseline_dx %in% c('ad','control')])))
SPECS <- c('main','nosite','cdr_only','site_cn_ad','apoe_e4')
sigsets <- list()
for(s in SPECS) sigsets[[s]] <- run_spec(s)
for(si in sites) sigsets[[paste0('loso_',si)]] <- run_spec('loso', si)

## ---- robust: cluster-robust SE on primary signature -----------------------
if(all(requireNamespace('sandwich',quietly=TRUE), requireNamespace('lmtest',quietly=TRUE))){
  prim <- sigsets[['main']]; d <- build('main')$d
  rb <- bind_rows(mclapply(prim, function(pn){
    fit <- lm(as.formula(sprintf('`%s` ~ %s', pn, SITERHS)), data=d)
    V <- sandwich::vcovCL(fit, cluster=d$person_id, type='HC1'); ct <- lmtest::coeftest(fit, vcov.=V)
    g <- ct[rownames(ct) %in% c(TM,TI),,drop=FALSE]
    data.frame(protein=pn, term=rownames(g), beta=g[,'Estimate'], p_robust=g[,'Pr(>|t|)'])
  }, mc.cores=NCORE))
  fwrite(rb, file.path(OUT,'robust_signature.csv'))
  rk <- rb %>% group_by(protein) %>% summarise(keep=all(p_robust<0.05))
  say(sprintf('robust (cluster-robust SE): %d/%d keep both terms p<0.05', sum(rk$keep), nrow(rk)))
  sigsets[['robust']] <- rk$protein[rk$keep]
} else say('robust SKIPPED: install sandwich + lmtest')

## ---- robustness matrix vs primary 30 --------------------------------------
prim <- sigsets[['main']]; specnames <- setdiff(names(sigsets),'main')
M <- data.frame(protein=prim)
for(sn in specnames) M[[sn]] <- as.integer(M$protein %in% sigsets[[sn]])
loso_cols <- grep('^loso_', specnames, value=TRUE)
M$loso_kept <- rowSums(M[,loso_cols,drop=FALSE]); M$n_specs_kept <- rowSums(M[,specnames,drop=FALSE])
fwrite(M, file.path(OUT,'SENSITIVITY_SUMMARY.csv'))
# per-spec sizes vs primary
per <- data.frame(spec=specnames,
  size=sapply(specnames, function(s) length(sigsets[[s]])),
  shared_with_primary=sapply(specnames, function(s) length(intersect(prim, sigsets[[s]]))),
  primary_lost=sapply(specnames, function(s) length(setdiff(prim, sigsets[[s]]))))
fwrite(per, file.path(OUT,'SENSITIVITY_perspec.csv'))
say('DONE. primary 30 retention -> robust core (kept in all same-cohort specs) printed below:')
core <- M$protein[M$nosite & M[['cdr_only']] & (M$loso_kept==length(loso_cols)) & (if('robust' %in% names(M)) M$robust else TRUE)]
say('core size:', length(core))
print(sort(core))
