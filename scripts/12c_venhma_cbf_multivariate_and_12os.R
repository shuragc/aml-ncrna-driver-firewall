suppressPackageStartupMessages({
  library(survival)
  library(data.table)
})

base_dir <- "d:/onedrive/01-研究/2026-33 ncRNA_mRNA"
proc_dir <- file.path(base_dir, "data/processed")
tab_dir  <- file.path(base_dir, "results/tables")

cat("=== 1. FINLAND VEN-HMA MULTIVARIATE CONFOUNDER AUDIT (n=74) ===\n")
fin <- fread(file.path(proc_dir, "finland_venhma_full_clinical_merged.csv"))
fin[, os_event := ifelse(status == "Dead", 1L, 0L)]
fin[, is_resp := ifelse(Response_group == "responder", 1L, ifelse(Response_group == "refractory", 0L, NA_integer_))]
fin[, z_NEAT1 := as.numeric(scale(NEAT1))]
fin[, z_MALAT1 := as.numeric(scale(MALAT1))]
fin[, z_BCL2 := as.numeric(scale(BCL2))]
fin[, z_MCL1 := as.numeric(scale(MCL1))]
fin[, z_NPM1 := as.numeric(scale(NPM1))]
fin[, z_Mono := as.numeric(scale(Monocytic_Score))]
fin[, is_IDH2 := as.integer(IDH2 == "Yes")]
fin[, is_IDH1 := as.integer(IDH1 == "Yes")]
fin[, is_NPM1 := as.integer(NPM1_mut_flag == "Yes")]
fin[, is_TP53 := as.integer(TP53_mut_flag == "Yes")]
fin[, is_del17p := as.integer(del_17p == "Yes")]
fin[, is_complex := as.integer(complex == "Yes")]
fin[, is_FLT3 := as.integer(FLT3_itd == "Yes")]
fin[, is_SRSF2 := as.integer(SRSF2 == "Yes")]
fin[, batch2 := as.integer(RNASeq_Batch == 2)]
fin[, enrich_CD34 := as.integer(Enriched_cells_RNA == "CD34+")]
fin[, blasts_z := as.numeric(scale(blasts_bm_scr))]

# Helper to extract Cox row
get_cox <- function(df, formula_str, label, term="z_NEAT1") {
  fit <- coxph(as.formula(formula_str), data = df)
  s <- summary(fit)
  if (!(term %in% rownames(s$coefficients))) return(NULL)
  b <- s$coefficients[term, "coef"]
  se <- s$coefficients[term, "se(coef)"]
  p <- s$coefficients[term, "Pr(>|z|)"]
  data.table(model = label, endpoint = "OS_Cox", n = fit$n, events = fit$nevent,
             term = term, hr_or_or = exp(b), lci = exp(b - 1.96*se), uci = exp(b + 1.96*se), p = p)
}

get_glm <- function(df, formula_str, label, term="z_NEAT1") {
  sub <- df[!is.na(is_resp)]
  fit <- glm(as.formula(formula_str), data = sub, family = binomial())
  s <- summary(fit)
  if (!(term %in% rownames(s$coefficients))) return(NULL)
  b <- s$coefficients[term, "Estimate"]
  se <- s$coefficients[term, "Std. Error"]
  p <- s$coefficients[term, "Pr(>|z|)"]
  data.table(model = label, endpoint = "Response_Logit", n = nobs(fit), events = sum(fit$y),
             term = term, hr_or_or = exp(b), lci = exp(b - 1.96*se), uci = exp(b + 1.96*se), p = p)
}

mv_res <- rbindlist(list(
  # OS models
  get_cox(fin, "Surv(OS_time_months, os_event) ~ z_NEAT1", "M0_Univariate_All"),
  get_cox(fin, "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2", "M1_Adj_RNASeq_Batch"),
  get_cox(fin, "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2 + enrich_CD34", "M2_Adj_Batch_EnrichedCell"),
  get_cox(fin, "Surv(OS_time_months, os_event) ~ z_NEAT1 + is_IDH2", "M3_Adj_IDH2"),
  get_cox(fin, "Surv(OS_time_months, os_event) ~ z_NEAT1 + is_IDH2 + is_TP53 + is_NPM1 + is_complex", "M4_Adj_Genomics_IDH2_TP53_NPM1_Complex"),
  get_cox(fin, "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2 + enrich_CD34 + is_IDH2 + is_TP53 + is_NPM1 + is_complex", "M5_Full_Tech_Plus_Genomics"),
  get_cox(fin, "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2 + is_IDH2 + is_TP53 + is_NPM1 + z_BCL2 + z_MCL1 + z_Mono + z_NPM1", "M6_Full_Tech_Genomics_BCL2_MCL1_Mono_NPM1"),
  get_cox(fin[!is.na(blasts_z)], "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2 + is_IDH2 + is_TP53 + is_NPM1 + blasts_z", "M7_Full_Plus_BMBlasts"),
  # Stratified OS checks
  get_cox(fin[is_IDH2 == 0], "Surv(OS_time_months, os_event) ~ z_NEAT1", "Strat_IDH2_WT_only"),
  get_cox(fin[is_IDH2 == 0], "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2 + is_TP53", "Strat_IDH2_WT_Adj_Batch_TP53"),
  get_cox(fin[is_IDH2 == 1], "Surv(OS_time_months, os_event) ~ z_NEAT1", "Strat_IDH2_mut_only"),
  get_cox(fin[batch2 == 0], "Surv(OS_time_months, os_event) ~ z_NEAT1", "Strat_Batch1_only"),
  get_cox(fin[batch2 == 1], "Surv(OS_time_months, os_event) ~ z_NEAT1", "Strat_Batch2_only"),
  get_cox(fin[is_TP53 == 0], "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2 + is_IDH2", "Strat_TP53_WT_Adj_Batch_IDH2"),
  get_cox(fin[is_NPM1 == 1], "Surv(OS_time_months, os_event) ~ z_NEAT1", "Strat_NPM1_mut_only"),
  get_cox(fin[Response_group != "Ex_vivo_VEN_res"], "Surv(OS_time_months, os_event) ~ z_NEAT1 + batch2 + is_IDH2 + is_TP53 + is_NPM1", "Strat_Treated_Only_FullAdj"),
  # Clinical Response (Responder vs Refractory, n=68)
  get_glm(fin, "is_resp ~ z_NEAT1", "Resp_M0_Univariate"),
  get_glm(fin, "is_resp ~ z_NEAT1 + batch2", "Resp_M1_Adj_Batch"),
  get_glm(fin, "is_resp ~ z_NEAT1 + is_IDH2", "Resp_M2_Adj_IDH2"),
  get_glm(fin, "is_resp ~ z_NEAT1 + batch2 + is_IDH2 + is_TP53 + is_NPM1", "Resp_M3_Full_Tech_Genomics"),
  get_glm(fin, "is_resp ~ z_NEAT1 + batch2 + is_IDH2 + is_TP53 + z_BCL2 + z_MCL1 + z_Mono", "Resp_M4_Full_Plus_BCL2_MCL1_Mono"),
  get_glm(fin[is_IDH2 == 0], "is_resp ~ z_NEAT1", "Resp_Strat_IDH2_WT")
))
fwrite(mv_res, file.path(tab_dir, "12d_finland_venhma_multivariate_audit.csv"))
print(mv_res[, .(model, endpoint, n, events, hr_or_or = round(hr_or_or, 3), lci = round(lci, 3), uci = round(uci, 3), p = signif(p, 3))])

cat("\n=== 2. CBFB-MYH11 HOXA10-AS MULTIVARIATE & CO-MUTATION AUDIT ===\n")
cbf_bm <- fread(file.path(proc_dir, "beataml2_cbfb_myh11_clinical.csv"))
cbf_bm <- cbf_bm[!is.na(OS_days) & OS_days > 0 & !is.na(OS_event)]
cbf_bm[, z_HOXA10AS := as.numeric(scale(`HOXA10-AS`))]
cbf_bm[, z_HOXA9 := as.numeric(scale(HOXA9))]
cbf_bm[, z_MYH11 := as.numeric(scale(MYH11))]
cbf_bm[, z_CBFB := as.numeric(scale(CBFB))]
cbf_bm[, z_Age := as.numeric(scale(Age))]
cbf_bm[, z_LSC := as.numeric(scale(SIG_LSC_Primitive))]
cbf_bm[, z_PI3K := as.numeric(scale(HALLMARK_PI3K_AKT_MTOR_SIGNALING))]
cbf_bm[, is_KIT := as.integer(as.logical(KIT_wes_mut))]
cbf_bm[, is_RAS := as.integer(as.logical(NRAS_wes_mut) | as.logical(KRAS_wes_mut))]
cbf_bm[, is_relapse := as.integer(toupper(as.character(isRelapse)) == "TRUE")]
cbf_bm[, is_male := as.integer(consensus_sex == "Male")]

get_cbf_cox <- function(df, fstr, label, term="z_HOXA10AS") {
  fit <- coxph(as.formula(fstr), data = df)
  s <- summary(fit)
  b <- s$coefficients[term, "coef"]
  se <- s$coefficients[term, "se(coef)"]
  p <- s$coefficients[term, "Pr(>|z|)"]
  data.table(cohort = "BeatAML2", model = label, n = fit$n, events = fit$nevent,
             hr = exp(b), lci = exp(b - 1.96*se), uci = exp(b + 1.96*se), p = p)
}

cbf_mv <- rbindlist(list(
  get_cbf_cox(cbf_bm, "Surv(OS_days, OS_event) ~ z_HOXA10AS", "M0_Univariate"),
  get_cbf_cox(cbf_bm[!is.na(z_Age)], "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_Age", "M1_Adj_Age"),
  get_cbf_cox(cbf_bm[!is.na(z_Age)], "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_Age + is_male + is_relapse", "M2_Adj_Age_Sex_Relapse"),
  get_cbf_cox(cbf_bm, "Surv(OS_days, OS_event) ~ z_HOXA10AS + is_KIT + is_RAS", "M3_Adj_KIT_RAS"),
  get_cbf_cox(cbf_bm, "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_MYH11 + z_CBFB", "M4_Adj_MYH11_CBFB"),
  get_cbf_cox(cbf_bm, "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_LSC", "M5_Adj_LSC_Primitive"),
  get_cbf_cox(cbf_bm, "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_PI3K", "M6_Adj_PI3K_mTOR"),
  get_cbf_cox(cbf_bm[!is.na(z_Age)], "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_Age + is_KIT + z_MYH11 + z_CBFB", "M7_Full_Age_KIT_Drivers")
))

# Also check GSE6891 CBFB-MYH11 multivariate (with Age / CBFB / HOXA9)
mic <- fread(file.path(proc_dir, "adult_microarray_cbf_npm1_survival.csv"))
g6 <- mic[cohort == "GSE6891" & as.logical(CBFB_MYH11) == TRUE & !is.na(OS_days) & OS_days > 0 & !is.na(OS_event)]
cat("GSE6891 CBFB_MYH11 n=", nrow(g6), " events=", sum(g6$OS_event), "\n")
if ("HOXA10-AS" %in% names(g6) && nrow(g6) >= 15) {
  g6[, z_HOXA10AS := as.numeric(scale(`HOXA10-AS`))]
  g6[, z_CBFB := as.numeric(scale(CBFB))]
  g6[, z_HOXA9 := as.numeric(scale(HOXA9))]
  g6[, z_Age := as.numeric(scale(Age))]
  add_g6 <- function(df, fstr, label) {
    fit <- coxph(as.formula(fstr), data = df)
    s <- summary(fit)$coefficients["z_HOXA10AS", ]
    data.table(cohort="GSE6891", model=label, n=fit$n, events=fit$nevent,
               hr=exp(s["coef"]), lci=exp(s["coef"]-1.96*s["se(coef)"]),
               uci=exp(s["coef"]+1.96*s["se(coef)"]), p=s["Pr(>|z|)"])
  }
  cbf_mv <- rbindlist(list(
    cbf_mv,
    add_g6(g6, "Surv(OS_days, OS_event) ~ z_HOXA10AS", "M0_Univariate"),
    add_g6(g6[!is.na(z_Age)], "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_Age", "M1_Adj_Age"),
    add_g6(g6, "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_CBFB", "M4_Adj_CBFB"),
    add_g6(g6, "Surv(OS_days, OS_event) ~ z_HOXA10AS + z_HOXA9", "M8_Adj_HOXA9")
  ))
}
fwrite(cbf_mv, file.path(tab_dir, "12e_cbfb_myh11_hoxa10as_multivariate.csv"))
print(cbf_mv[, .(cohort, model, n, events, hr = round(hr, 3), lci = round(lci, 3), uci = round(uci, 3), p = signif(p, 3))])

cat("\n=== 3. EXPANDED 6 DRIVER TARGETS ADULT OS META-ANALYSIS ===\n")
ex <- fread(file.path(proc_dir, "expanded6_adult_driver_os.csv"))
per_c <- list()
for (st in unique(ex$subtype)) {
  for (dg in unique(ex[subtype == st]$driver_gene)) {
    for (co in unique(ex[subtype == st & driver_gene == dg]$cohort)) {
      sub <- ex[subtype == st & driver_gene == dg & cohort == co]
      if (nrow(sub) >= 10 && sum(sub$os_event) >= 4) {
        sub[, z_e := as.numeric(scale(expr))]
        fit <- tryCatch(coxph(Surv(os_time, os_event) ~ z_e, data = sub), error = function(e) NULL)
        if (!is.null(fit)) {
          s <- summary(fit)$coefficients["z_e", ]
          per_c[[length(per_c) + 1]] <- data.table(
            subtype = st, driver_gene = dg, cohort = co, n = fit$n, events = fit$nevent,
            beta = s["coef"], se = s["se(coef)"], hr = exp(s["coef"]), p = s["Pr(>|z|)"]
          )
        }
      }
    }
  }
}
per_dt <- rbindlist(per_c)
meta_dt <- per_dt[, {
  w <- 1 / (se^2)
  b <- sum(w * beta) / sum(w)
  s <- sqrt(1 / sum(w))
  p <- 2 * pnorm(-abs(b / s))
  .(n_cohorts = .N, total_n = sum(n), total_events = sum(events),
    meta_hr = exp(b), lci = exp(b - 1.96*s), uci = exp(b + 1.96*s), meta_p = p)
}, by = .(subtype, driver_gene)]
fwrite(meta_dt, file.path(tab_dir, "12f_expanded6_driver_os_meta.csv"))
print(meta_dt[, .(subtype, driver_gene, n_cohorts, total_n, total_events, meta_hr = round(meta_hr, 3), lci = round(lci, 3), uci = round(uci, 3), meta_p = signif(meta_p, 3))])
