suppressPackageStartupMessages({
  library(survival)
  library(data.table)
  library(dplyr)
})

# Load 3 adult RNA-seq cohorts + 3 independent adult microarray cohorts (GSE6891, GSE37642_GPL96, GSE37642_GPL570)
load_rna <- function(name) {
  meta <- fread(sprintf("data/processed/%s_meta.csv", tolower(name)))
  sig  <- fread(sprintf("data/processed/%s_sig.csv", tolower(name)))
  expr <- fread(sprintf("data/processed/%s_targets_expr.csv", tolower(name)))
  m <- merge(meta[, .(sample_id, OS_days, OS_event, Age, NPM1_mut, TP53_mut, CBFB_MYH11, RUNX1_RUNX1T1)],
             sig, by = "sample_id", all.x = TRUE)
  m <- merge(m, expr, by = "sample_id", all.x = TRUE)
  m[, cohort := name]
  m
}

rna_all <- rbindlist(list(load_rna("BeatAML2"), load_rna("GSE146173"), load_rna("TCGA_LAML")), fill = TRUE)
ma_all  <- fread("data/processed/adult_microarray_cbf_npm1_survival.csv")
# Keep independent cohorts (drop GSE10358_Indep which has 0 OS after TCGA dedup)
ma_all <- ma_all[cohort %in% c("GSE6891", "GSE37642_GPL96", "GSE37642_GPL570")]
combined <- rbindlist(list(rna_all, ma_all), fill = TRUE)

cat("=== Combined Independent Adult AML Survival Cohorts (6 cohorts, zero overlap) ===\n")
print(combined[, .(
  total_OS = sum(is.finite(OS_days) & OS_days > 0 & !is.na(OS_event)),
  NPM1_OS  = sum(NPM1_mut == 1 & is.finite(OS_days) & OS_days > 0 & !is.na(OS_event), na.rm = TRUE),
  CBFB_OS  = sum(CBFB_MYH11 == 1 & is.finite(OS_days) & OS_days > 0 & !is.na(OS_event), na.rm = TRUE),
  RUNX1T1_OS = sum(RUNX1_RUNX1T1 == 1 & is.finite(OS_days) & OS_days > 0 & !is.na(OS_event), na.rm = TRUE),
  TP53_OS  = sum(TP53_mut == 1 & is.finite(OS_days) & OS_days > 0 & !is.na(OS_event), na.rm = TRUE)
), by = cohort])

fit_cox <- function(df_sub, feat, age_adj = TRUE) {
  if (!(feat %in% names(df_sub))) return(NULL)
  x <- as.numeric(df_sub[[feat]])
  t <- as.numeric(df_sub$OS_days)
  e <- as.numeric(df_sub$OS_event)
  ok <- is.finite(x) & is.finite(t) & t > 0 & !is.na(e)
  if (sum(ok) < 7 || sum(e[ok] == 1) < 3 || sd(x[ok]) < 1e-6) return(NULL)
  z <- as.numeric(scale(x[ok]))
  fit <- tryCatch(coxph(Surv(t[ok], e[ok]) ~ z), error = function(err) NULL)
  if (is.null(fit)) return(NULL)
  b <- coef(fit)[1]; se <- sqrt(vcov(fit)[1, 1])
  if (!is.finite(se) || se > 3.5) return(NULL)
  p <- summary(fit)$coefficients[1, "Pr(>|z|)"]
  grp <- ifelse(x[ok] >= median(x[ok]), 1, 0)
  p_lr <- if (length(unique(grp)) == 2) 1 - pchisq(survdiff(Surv(t[ok], e[ok]) ~ grp)$chisq, 1) else NA_real_
  data.table(n = sum(ok), events = sum(e[ok] == 1), beta = b, se = se, hr = exp(b), p_cox = p, p_lr = p_lr)
}

meta_iv <- function(betas, ses) {
  ok <- is.finite(betas) & is.finite(ses) & ses > 0 & ses < 3.5
  if (sum(ok) == 0) return(list(k = 0L, meta_hr = NA_real_, lci = NA_real_, uci = NA_real_, meta_p = NA_real_, same_dir = 0L))
  w <- 1 / (ses[ok]^2)
  bm <- sum(w * betas[ok]) / sum(w)
  sem <- sqrt(1 / sum(w))
  list(k = as.integer(sum(ok)), meta_hr = exp(bm), lci = exp(bm - 1.96 * sem), uci = exp(bm + 1.96 * sem),
       meta_p = 2 * pnorm(-abs(bm / sem)), same_dir = as.integer(sum(sign(betas[ok]) == sign(bm))))
}

eval_specs <- list(
  CBFB_MYH11 = c("MYH11", "CBFB", "HOXA10-AS", "HOXA9", "HOXA10", "MEIS1", "SIG_HOXA_MEIS1",
                 "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb", "PROGENy_MAPK", "SIG_LSC_Primitive",
                 "SIG_Myeloid_Mature", "FGD5-AS1", "SNHG12", "NEAT1", "GAS5", "FTX"),
  RUNX1_RUNX1T1 = c("RUNX1T1", "RUNX1", "FTX", "CASC15", "PROSER2-AS1", "ENTPD1-AS1", "MCM3AP-AS1",
                    "KCNQ1OT1", "HCG18", "HOTTIP", "HOXA10-AS", "SIG_HOXA_MEIS1", "HALLMARK_MYC_TARGETS_V1",
                    "HALLMARK_E2F_TARGETS", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "PROGENy_TGFb",
                    "SIG_LSC_Primitive", "SIG_Myeloid_Mature", "NEAT1", "GAS5"),
  NPM1_mut = c("NPM1", "NEAT1", "MALAT1", "MEG3", "GAS5", "ZFAS1", "SNHG8", "HOTAIRM1", "HOXA10-AS",
               "SIG_LSC_Primitive", "SIG_Myeloid_Mature", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_APOPTOSIS", "BCL2", "MCL1")
)

per_rows <- list()
for (st in names(eval_specs)) {
  for (co in unique(combined$cohort)) {
    sub <- combined[cohort == co & get(st) == 1]
    if (nrow(sub) < 7) next
    for (ft in eval_specs[[st]]) {
      r <- fit_cox(sub, ft)
      if (!is.null(r)) {
        r[, `:=`(subtype = st, cohort = co, feature = ft)]
        per_rows[[length(per_rows) + 1]] <- r
      }
    }
  }
}
per_dt <- rbindlist(per_rows)
fwrite(per_dt, "results/tables/12a_adult_6cohort_meta_os_per_cohort.csv")

meta_dt <- per_dt[, {
  m <- meta_iv(beta, se)
  list(n_cohorts = m$k, total_n = sum(n), total_events = sum(events),
       meta_hr = m$meta_hr, lci = m$lci, uci = m$uci, meta_p = m$meta_p, same_dir = m$same_dir)
}, by = .(subtype, feature)]
meta_dt[, meta_fdr := p.adjust(meta_p, method = "BH"), by = subtype]
fwrite(meta_dt, "results/tables/12b_adult_6cohort_meta_os_summary.csv")

for (st in names(eval_specs)) {
  cat(sprintf("\n=== LARGE-N ADULT META-OS: %s ===\n", st))
  print(meta_dt[subtype == st][order(meta_p), .(feature, n_cohorts, total_n, total_events,
                                                meta_hr = round(meta_hr, 3), lci = round(lci, 2), uci = round(uci, 2),
                                                meta_p = signif(meta_p, 3), meta_fdr = signif(meta_fdr, 3), same_dir)])
}

# Also check Finland_VENHMA OS for NEAT1, BCL2, MCL1, NPM1, GAS5!
cat("\n=== Finland_VENHMA (Venetoclax+HMA Clinical Cohort) OS Survival ===\n")
vh <- fread("data/processed/finland_venhma_raw_lncrna_merged.csv")
vh[, OS_days := as.numeric(OS_time_months) * 30.4375]
vh[, OS_event := ifelse(tolower(as.character(status)) %in% c("dead", "1", "deceased"), 1,
                 ifelse(tolower(as.character(status)) %in% c("alive", "0", "living"), 0, NA_real_))]
vh_rows <- list()
for (ft in c("NEAT1", "MALAT1", "BCL2", "MCL1", "NPM1", "GAS5", "ZFAS1", "SNHG6", "NEAT1_minus_NPM1", "Monocytic_Score", "HOXA10-AS")) {
  r <- fit_cox(vh, ft)
  if (!is.null(r)) {
    r[, feature := ft]
    vh_rows[[length(vh_rows) + 1]] <- r
  }
}
vh_dt <- rbindlist(vh_rows)[order(p_cox)]
fwrite(vh_dt, "results/tables/12c_finland_venhma_os_cox.csv")
print(vh_dt[, .(feature, n, events, hr = round(hr, 3), p_cox = signif(p_cox, 3), p_lr = signif(p_lr, 3))])
