suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(readr)
})

ROOT <- "d:/onedrive/01-研究/2026-33 Multi-Omics Audit of ncRNA-Driver Regulation in AML"
PROC <- file.path(ROOT, "data/processed")
TAB  <- file.path(ROOT, "results/tables")

df <- read_csv(file.path(PROC, "pan_aml_neat1_therapy_and_cbf_master.csv"), show_col_types = FALSE) %>%
  filter(therapy_group != "Chemo_Era_ExcludedOverlap")

fit_cox_one <- function(sub, col, label, cohort_name, group_name) {
  d <- sub %>% filter(!is.na(.data[[col]]), !is.na(OS_days), OS_days > 0, !is.na(OS_event))
  if (nrow(d) < 8 || sum(d$OS_event) < 3 || sd(d[[col]]) == 0) {
    return(tibble(
      analysis = label, cohort = cohort_name, group = group_name, feature = col,
      n = nrow(d), deaths = sum(d$OS_event), beta = NA_real_, se = NA_real_,
      HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_, p = NA_real_
    ))
  }
  # Re-standardize strictly inside subgroup if desired? No, keep within-cohort z-score for cross-cohort comparability,
  # except for small within-subtype checks we also report exact cohort z.
  f <- as.formula(paste0("Surv(OS_days, OS_event) ~ `", col, "`"))
  m <- coxph(f, data = d)
  s <- summary(m)$coefficients[1, ]
  ci <- summary(m)$conf.int[1, ]
  tibble(
    analysis = label, cohort = cohort_name, group = group_name, feature = col,
    n = nrow(d), deaths = sum(d$OS_event),
    beta = unname(s["coef"]), se = unname(s["se(coef)"]),
    HR = unname(ci["exp(coef)"]), CI_low = unname(ci["lower .95"]), CI_high = unname(ci["upper .95"]),
    p = unname(s["Pr(>|z|)"])
  )
}

meta_iv <- function(res_df, label, group_name, feat) {
  d <- res_df %>% filter(!is.na(beta), !is.na(se), se > 0)
  w <- 1 / (d$se^2)
  b <- sum(w * d$beta) / sum(w)
  se <- sqrt(1 / sum(w))
  z <- b / se
  p <- 2 * pnorm(-abs(z))
  tibble(
    analysis = label, cohort = paste0("META (", nrow(d), " cohorts)"), group = group_name, feature = feat,
    n = sum(d$n), deaths = sum(d$deaths),
    beta = b, se = se, HR = exp(b), CI_low = exp(b - 1.96 * se), CI_high = exp(b + 1.96 * se), p = p
  )
}

cat("================ 1. PER-COHORT PAN-AML NEAT1 / MALAT1 / NPM1 OS ================\n")
per_cohort <- list()
chemo_rnaseq <- c("BeatAML2", "GSE146173", "TCGA_LAML")
chemo_micro  <- c("GSE6891", "GSE37642_GPL96", "GSE37642_GPL570")

for (feat in c("NEAT1_z", "MALAT1_z", "NPM1_z", "BCL2_z")) {
  # BeatAML2 non-VEN (all chemo-era), intensive chemo only, HMA-only, and real-world VEN subsets
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="BeatAML2", therapy_group=="Chemo_Era"), feat, "PanAML_ChemoEra", "BeatAML2_nonVEN", "Chemo_RNAseq")
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="BeatAML2", therapy_detail=="Chemo_Intensive"), feat, "PanAML_IntensiveChemo", "BeatAML2_IntensiveChemo", "Chemo_Intensive")
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="BeatAML2", therapy_detail=="HMA_Mono"), feat, "PanAML_HMA_Mono", "BeatAML2_HMA_Mono", "HMA_Mono")
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="BeatAML2", therapy_group=="VEN_BeatAML2"), feat, "PanAML_BeatAML2_VEN", "BeatAML2_AnyVEN", "VEN_BeatAML2")
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="BeatAML2", ven_hma_strict==TRUE), feat, "PanAML_BeatAML2_VEN", "BeatAML2_VENHMA_Cum", "VEN_BeatAML2")
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="BeatAML2", ven_cur_hma==TRUE), feat, "PanAML_BeatAML2_VEN", "BeatAML2_VENHMA_Cur", "VEN_BeatAML2")

  # GSE146173 & TCGA_LAML
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="GSE146173"), feat, "PanAML_ChemoEra", "GSE146173", "Chemo_RNAseq")
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="TCGA_LAML"), feat, "PanAML_ChemoEra", "TCGA_LAML", "Chemo_RNAseq")

  # Microarrays
  for (mc in chemo_micro) {
    per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort==mc), feat, "PanAML_ChemoEra", mc, "Chemo_Microarray")
  }

  # Finland VEN+HMA
  per_cohort[[length(per_cohort)+1]] <- fit_cox_one(df %>% filter(cohort=="Finland_VENHMA"), feat, "PanAML_VENHMA", "Finland_VENHMA", "VEN_HMA")
}

per_df <- bind_rows(per_cohort)

# Meta summaries for NEAT1, MALAT1, NPM1, BCL2
meta_rows <- list()
for (feat in c("NEAT1_z", "MALAT1_z", "NPM1_z", "BCL2_z")) {
  r3 <- per_df %>% filter(feature==feat, group=="Chemo_RNAseq")
  r6 <- per_df %>% filter(feature==feat, group %in% c("Chemo_RNAseq", "Chemo_Microarray"))
  ri <- per_df %>% filter(feature==feat, cohort %in% c("BeatAML2_IntensiveChemo", "GSE146173", "TCGA_LAML"))
  meta_rows[[length(meta_rows)+1]] <- meta_iv(r3, "Meta_PanAML_Chemo_3RNAseq", "Chemo_3RNAseq", feat)
  meta_rows[[length(meta_rows)+1]] <- meta_iv(r6, "Meta_PanAML_Chemo_6Adult", "Chemo_6Adult", feat)
  meta_rows[[length(meta_rows)+1]] <- meta_iv(ri, "Meta_PanAML_IntensiveChemo_3RNAseq", "IntensiveChemo_3RNAseq", feat)
}
meta_df <- bind_rows(meta_rows)

print(per_df %>% filter(feature == "NEAT1_z") %>% select(cohort, group, n, deaths, HR, CI_low, CI_high, p), n = 30)
cat("\n--- Pan-AML Meta-Cox Summaries ---\n")
print(meta_df %>% select(analysis, feature, n, deaths, HR, CI_low, CI_high, p), n = 30)

cat("\n================ 2. FORMAL GENE x THERAPY INTERACTION TESTS ================\n")
run_interaction <- function(dat, feat, label, covars = NULL) {
  d <- dat %>% filter(!is.na(.data[[feat]]), !is.na(OS_days), OS_days > 0, !is.na(OS_event))
  if (!is.null(covars)) {
    for (cv in covars) d <- d %>% filter(!is.na(.data[[cv]]))
  }
  rhs <- paste0("`", feat, "` * is_venhma")
  if (!is.null(covars) && length(covars) > 0) {
    rhs <- paste(rhs, "+", paste(covars, collapse = " + "))
  }
  # Cohort-stratified Cox model (allows separate baseline hazard per cohort, estimates main effect in Chemo + exact interaction in VEN+HMA)
  f_full <- as.formula(paste0("Surv(OS_days, OS_event) ~ ", rhs, " + strata(cohort)"))
  f_red  <- as.formula(paste0("Surv(OS_days, OS_event) ~ ", gsub("\\* is_venhma", "+ is_venhma", rhs), " + strata(cohort)"))
  m_full <- coxph(f_full, data = d)
  m_red  <- coxph(f_red, data = d)
  # Note: is_venhma main effect is collinear with strata(cohort) when cohort maps 1-to-1 to therapy, which is exact & expected in Cox stratified models!
  coefs <- summary(m_full)$coefficients
  int_idx <- grep(":is_venhma|is_venhma:", rownames(coefs))[1]
  int_row <- coefs[int_idx, ]
  lrt_p <- anova(m_red, m_full, test = "Chisq")[2, "Pr(>|Chi|)"]
  # Also compute Cochran Q between Chemo and VEN+HMA directly
  m_ch <- coxph(as.formula(paste0("Surv(OS_days, OS_event) ~ `", feat, "` + strata(cohort)")), data = d %>% filter(is_venhma == 0))
  m_vn <- coxph(as.formula(paste0("Surv(OS_days, OS_event) ~ `", feat, "` + strata(cohort)")), data = d %>% filter(is_venhma == 1))
  b1 <- coef(m_ch)[1]; se1 <- sqrt(vcov(m_ch)[1,1])
  b2 <- coef(m_vn)[1]; se2 <- sqrt(vcov(m_vn)[1,1])
  z_diff <- (b2 - b1) / sqrt(se1^2 + se2^2)
  p_q <- 2 * pnorm(-abs(z_diff))
  tibble(
    model = label, feature = feat,
    n_total = nrow(d), deaths_total = sum(d$OS_event),
    n_chemo = sum(d$is_venhma == 0), n_ven = sum(d$is_venhma == 1),
    HR_chemo = exp(b1), p_chemo = summary(m_ch)$coefficients[1, "Pr(>|z|)"],
    HR_ven = exp(b2), p_ven = summary(m_vn)$coefficients[1, "Pr(>|z|)"],
    HR_interaction = exp(unname(int_row["coef"])),
    CI_low_int = exp(unname(int_row["coef"]) - 1.96 * unname(int_row["se(coef)"])),
    CI_high_int = exp(unname(int_row["coef"]) + 1.96 * unname(int_row["se(coef)"])),
    p_interaction_wald = unname(int_row["Pr(>|z|)"]),
    p_interaction_lrt = unname(lrt_p),
    p_cochran_q = unname(p_q)
  )
}

int_rows <- list()

# A. Pan-AML 3 RNA-seq Chemo-era vs Finland_VENHMA
d_rna <- df %>%
  filter((cohort %in% c("BeatAML2", "GSE146173", "TCGA_LAML") & therapy_group == "Chemo_Era") | cohort == "Finland_VENHMA") %>%
  mutate(is_venhma = ifelse(cohort == "Finland_VENHMA", 1L, 0L))
for (feat in c("NEAT1_z", "MALAT1_z", "NPM1_z", "BCL2_z")) {
  int_rows[[length(int_rows)+1]] <- run_interaction(d_rna, feat, "PanAML_3RNAseq_Chemo_vs_FinlandVENHMA")
}

# B. Pan-AML 3 RNA-seq Chemo-era vs Finland_VENHMA adjusted for Mono_z, BCL2_z, MCL1_z, NPM1_z, TP53_mut, IDH2_mut, NPM1_mut
int_rows[[length(int_rows)+1]] <- run_interaction(
  d_rna, "NEAT1_z", "PanAML_3RNAseq_vs_FinlandVENHMA_Adj_BCL2_MCL1_Mono_NPM1_TP53_IDH2",
  covars = c("Mono_z", "BCL2_z", "MCL1_z", "NPM1_z", "TP53_mut", "IDH2_mut", "NPM1_mut")
)

# C. Pan-AML ALL 6 adult Chemo-era cohorts (3 RNA-seq + 3 microarrays) vs Finland_VENHMA
d_all6 <- df %>%
  filter(therapy_group %in% c("Chemo_Era", "VEN_HMA")) %>%
  mutate(is_venhma = ifelse(therapy_group == "VEN_HMA", 1L, 0L))
for (feat in c("NEAT1_z", "MALAT1_z", "NPM1_z")) {
  int_rows[[length(int_rows)+1]] <- run_interaction(d_all6, feat, "PanAML_6AdultCohorts_Chemo_vs_FinlandVENHMA")
}

# D. Strictly Intensive Chemo (BeatAML2 Intensive + GSE146173 + TCGA) vs Finland_VENHMA
d_int <- df %>%
  filter((cohort == "BeatAML2" & therapy_detail == "Chemo_Intensive") |
         cohort %in% c("GSE146173", "TCGA_LAML", "Finland_VENHMA")) %>%
  mutate(is_venhma = ifelse(cohort == "Finland_VENHMA", 1L, 0L))
int_rows[[length(int_rows)+1]] <- run_interaction(d_int, "NEAT1_z", "PanAML_IntensiveChemo3RNAseq_vs_FinlandVENHMA")

# E. NPM1-mutated only (3 RNA-seq Chemo-era vs Finland_VENHMA NPM1-mut)
d_npm1_rna <- d_rna %>% filter(NPM1_mut == TRUE)
int_rows[[length(int_rows)+1]] <- run_interaction(d_npm1_rna, "NEAT1_z", "NPM1mut_3RNAseq_Chemo_vs_FinlandVENHMA")
d_npm1_all4 <- d_all6 %>% filter(NPM1_mut == TRUE)
int_rows[[length(int_rows)+1]] <- run_interaction(d_npm1_all4, "NEAT1_z", "NPM1mut_4AdultCohorts_Chemo_vs_FinlandVENHMA")

# F. Within-BeatAML2: Intensive Chemo vs HMA-mono vs Any-VEN
d_bm_ven <- df %>%
  filter(cohort == "BeatAML2", therapy_group %in% c("Chemo_Era", "VEN_BeatAML2")) %>%
  mutate(is_venhma = ifelse(therapy_group == "VEN_BeatAML2", 1L, 0L),
         cohort = ifelse(is_venhma == 1L, "BeatAML2_VEN", "BeatAML2_Chemo"))
int_rows[[length(int_rows)+1]] <- run_interaction(d_bm_ven, "NEAT1_z", "Within_BeatAML2_Chemo_vs_AnyVEN")

# G. Pooled VEN (Finland_VENHMA + BeatAML2 VEN+HMA cumulative, n=92) vs 3 RNA-seq Chemo-era
d_ven2 <- df %>%
  filter((cohort %in% c("BeatAML2", "GSE146173", "TCGA_LAML") & therapy_group == "Chemo_Era") |
         cohort == "Finland_VENHMA" | (cohort == "BeatAML2" & ven_hma_strict == TRUE)) %>%
  mutate(is_venhma = ifelse(cohort == "Finland_VENHMA" | ven_hma_strict == TRUE, 1L, 0L),
         cohort = ifelse(cohort == "BeatAML2" & ven_hma_strict == TRUE, "BeatAML2_VENHMA", cohort))
int_rows[[length(int_rows)+1]] <- run_interaction(d_ven2, "NEAT1_z", "PanAML_3RNAseq_Chemo_vs_Pooled2Cohort_VENHMA")

int_df <- bind_rows(int_rows)
print(int_df %>% select(model, feature, n_chemo, n_ven, HR_chemo, HR_ven, HR_interaction, p_interaction_wald, p_interaction_lrt), n = 30, width = 180)

cat("\n================ 3. EXPANDED CBFB-MYH11 HOXA10-AS SENSITIVITY META-ANALYSIS ================\n")
# Check ALL cohorts with CBFB_MYH11 patients (including TCGA_LAML, GSE37642_GPL570, GSE146173, plus GSE10358_Indep sensitivity)
df_all_inc <- read_csv(file.path(PROC, "pan_aml_neat1_therapy_and_cbf_master.csv"), show_col_types = FALSE)
cbf_rows <- list()
for (cn in c("BeatAML2", "GSE6891", "TCGA_LAML", "GSE37642_GPL570", "GSE146173", "GSE10358_Indep")) {
  sub <- df_all_inc %>% filter(cohort == cn, CBFB_MYH11 == TRUE, !is.na(HOXA10AS_z), !is.na(OS_days), OS_days > 0, !is.na(OS_event))
  if (nrow(sub) > 0) {
    # Standardize HOXA10-AS within CBFB-MYH11 subset (same convention as primary script 11b!)
    sub <- sub %>% mutate(HOXA10AS_sub_z = as.numeric(scale(HOXA10AS_z)),
                          HOXA9_sub_z = as.numeric(scale(HOXA9_z)))
    if (nrow(sub) >= 5 && sum(sub$OS_event) >= 2 && !all(is.na(sub$HOXA10AS_sub_z))) {
      m <- coxph(Surv(OS_days, OS_event) ~ HOXA10AS_sub_z, data = sub)
      s <- summary(m)$coefficients[1, ]
      ci <- summary(m)$conf.int[1, ]
      cbf_rows[[length(cbf_rows)+1]] <- tibble(
        cohort = cn, n = nrow(sub), deaths = sum(sub$OS_event),
        beta = unname(s["coef"]), se = unname(s["se(coef)"]),
        HR = unname(ci["exp(coef)"]), CI_low = unname(ci["lower .95"]), CI_high = unname(ci["upper .95"]),
        p = unname(s["Pr(>|z|)"])
      )
    } else {
      cbf_rows[[length(cbf_rows)+1]] <- tibble(
        cohort = cn, n = nrow(sub), deaths = sum(sub$OS_event),
        beta = NA_real_, se = NA_real_, HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_, p = NA_real_
      )
    }
  }
}
cbf_df <- bind_rows(cbf_rows)
# Meta 1: Primary 2 cohorts (BeatAML2 + GSE6891)
# Meta 2: All non-overlapping adult cohorts with >=2 deaths (BeatAML2 + GSE6891 + TCGA_LAML + GSE37642_GPL570 if present)
# Meta 3: Stratified pooled Cox across ALL non-overlapping adult CBFB-MYH11 (including zero-death GSE146173 via strata)
cbf_nonov <- cbf_df %>% filter(cohort != "GSE10358_Indep", !is.na(beta))
w <- 1 / (cbf_nonov$se^2)
b_all <- sum(w * cbf_nonov$beta) / sum(w); se_all <- sqrt(1 / sum(w))
p_all <- 2 * pnorm(-abs(b_all / se_all))

sub_pool <- df_all_inc %>%
  filter(cohort %in% c("BeatAML2", "GSE6891", "TCGA_LAML", "GSE37642_GPL570", "GSE146173"),
         CBFB_MYH11 == TRUE, !is.na(HOXA10AS_z), !is.na(OS_days), OS_days > 0, !is.na(OS_event)) %>%
  group_by(cohort) %>%
  mutate(HOXA10AS_sub_z = as.numeric(scale(HOXA10AS_z)),
         HOXA9_sub_z = as.numeric(scale(HOXA9_z))) %>%
  ungroup() %>%
  filter(!is.na(HOXA10AS_sub_z))

m_pool <- coxph(Surv(OS_days, OS_event) ~ HOXA10AS_sub_z + strata(cohort), data = sub_pool)
sp <- summary(m_pool)$coefficients[1, ]; cip <- summary(m_pool)$conf.int[1, ]

m_pool_hoxa9 <- coxph(Surv(OS_days, OS_event) ~ HOXA10AS_sub_z + HOXA9_sub_z + strata(cohort), data = sub_pool %>% filter(!is.na(HOXA9_sub_z)))
sp9 <- summary(m_pool_hoxa9)$coefficients[1, ]; cip9 <- summary(m_pool_hoxa9)$conf.int[1, ]

cbf_out <- bind_rows(
  cbf_df,
  tibble(cohort = paste0("META_NonOverlap_", nrow(cbf_nonov), "cohorts"),
         n = sum(cbf_nonov$n), deaths = sum(cbf_nonov$deaths),
         beta = b_all, se = se_all, HR = exp(b_all),
         CI_low = exp(b_all - 1.96 * se_all), CI_high = exp(b_all + 1.96 * se_all), p = p_all),
  tibble(cohort = "POOLED_Stratified_AllNonOverlap_Unadj",
         n = nrow(sub_pool), deaths = sum(sub_pool$OS_event),
         beta = unname(sp["coef"]), se = unname(sp["se(coef)"]), HR = unname(cip["exp(coef)"]),
         CI_low = unname(cip["lower .95"]), CI_high = unname(cip["upper .95"]), p = unname(sp["Pr(>|z|)"])),
  tibble(cohort = "POOLED_Stratified_AllNonOverlap_AdjHOXA9",
         n = sum(!is.na(sub_pool$HOXA9_sub_z)), deaths = sum(sub_pool$OS_event[!is.na(sub_pool$HOXA9_sub_z)]),
         beta = unname(sp9["coef"]), se = unname(sp9["se(coef)"]), HR = unname(cip9["exp(coef)"]),
         CI_low = unname(cip9["lower .95"]), CI_high = unname(cip9["upper .95"]), p = unname(sp9["Pr(>|z|)"]))
)
print(cbf_out, n = 20, width = 160)

write_csv(bind_rows(per_df, meta_df), file.path(TAB, "20a_pan_aml_neat1_per_cohort_and_meta_os.csv"))
write_csv(int_df, file.path(TAB, "20b_pan_aml_neat1_therapy_interaction.csv"))
write_csv(cbf_out, file.path(TAB, "20c_cbfb_myh11_hoxa10as_expanded_sensitivity.csv"))
cat("\nSaved 20a, 20b, 20c CSV tables successfully.\n")
