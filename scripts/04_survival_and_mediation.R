suppressPackageStartupMessages({
  library(survival)
  library(data.table)
  library(dplyr)
})

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Load survival cohorts (BeatAML2, GSE146173, TCGA_LAML)
load_cohort <- function(name) {
  meta <- fread(sprintf("data/processed/%s_meta.csv", tolower(name)))
  sig  <- fread(sprintf("data/processed/%s_sig.csv", tolower(name)))
  expr <- fread(sprintf("data/processed/%s_targets_expr.csv", tolower(name)))
  list(name = name, meta = meta, sig = sig, expr = expr)
}

cohorts <- list(
  BeatAML2  = load_cohort("BeatAML2"),
  GSE146173 = load_cohort("GSE146173"),
  TCGA_LAML = load_cohort("TCGA_LAML")
)

# Helper: Univariate Cox (per 1-SD) + Median-split Log-Rank + Adjusted Cox (Age)
fit_cox_feature <- function(time, event, x, age = NULL, extra_cov = NULL) {
  ok <- is.finite(time) & time > 0 & !is.na(event) & is.finite(x)
  if (sum(ok) < 8 || sum(event[ok] == 1) < 3 || sd(x[ok]) < 1e-6) {
    return(list(n = sum(ok), events = sum(event[ok] == 1, na.rm = TRUE),
                hr = NA_real_, se = NA_real_, lci = NA_real_, uci = NA_real_, p_cox = NA_real_,
                p_logrank = NA_real_, hr_adj = NA_real_, p_adj = NA_real_))
  }
  t_u <- time[ok]; e_u <- as.numeric(event[ok]); z_u <- as.numeric(scale(x[ok]))
  fit <- tryCatch(coxph(Surv(t_u, e_u) ~ z_u), error = function(e) NULL)
  if (is.null(fit)) {
    return(list(n = length(t_u), events = sum(e_u == 1), hr = NA_real_, se = NA_real_, lci = NA_real_, uci = NA_real_, p_cox = NA_real_, p_logrank = NA_real_, hr_adj = NA_real_, p_adj = NA_real_))
  }
  s <- summary(fit)
  coef_v <- coef(fit)[1]
  se_v <- sqrt(vcov(fit)[1, 1])
  p_v <- s$coefficients[1, "Pr(>|z|)"]

  # Median split log-rank
  grp <- ifelse(x[ok] >= median(x[ok]), 1, 0)
  p_lr <- if (length(unique(grp)) == 2) {
    sd_test <- survdiff(Surv(t_u, e_u) ~ grp)
    1 - pchisq(sd_test$chisq, df = 1)
  } else NA_real_

  # Adjusted Cox (Age + extra_cov if provided & enough events)
  hr_a <- NA_real_; p_a <- NA_real_
  if (!is.null(age)) {
    a_u <- as.numeric(age[ok])
    ok_a <- is.finite(a_u)
    if (sum(ok_a) >= 12 && sum(e_u[ok_a] == 1) >= 6 && sd(a_u[ok_a]) > 0) {
      df_a <- data.frame(t = t_u[ok_a], e = e_u[ok_a], z = z_u[ok_a], age = as.numeric(scale(a_u[ok_a])))
      fml <- Surv(t, e) ~ z + age
      if (!is.null(extra_cov)) {
        ec_u <- as.numeric(extra_cov[ok][ok_a])
        if (sum(is.finite(ec_u)) == length(ec_u) && sd(ec_u) > 0 && sum(e_u[ok_a] == 1) >= 10) {
          df_a$ec <- as.numeric(scale(ec_u))
          fml <- Surv(t, e) ~ z + age + ec
        }
      }
      fit_a <- tryCatch(coxph(fml, data = df_a), error = function(e) NULL)
      if (!is.null(fit_a)) {
        sa <- summary(fit_a)
        hr_a <- exp(coef(fit_a)["z"])
        p_a  <- sa$coefficients["z", "Pr(>|z|)"]
      }
    }
  }

  list(n = length(t_u), events = sum(e_u == 1),
       hr = exp(coef_v), se = se_v, lci = exp(coef_v - 1.96 * se_v), uci = exp(coef_v + 1.96 * se_v),
       p_cox = p_v, p_logrank = p_lr, hr_adj = hr_a, p_adj = p_a)
}

# Inverse-variance meta-analysis of log(HR)
meta_hr <- function(hrs, ses) {
  ok <- is.finite(hrs) & hrs > 0 & is.finite(ses) & ses > 0 & ses < 5
  if (sum(ok) == 0) return(list(meta_hr = NA_real_, meta_lci = NA_real_, meta_uci = NA_real_, meta_p = NA_real_, k = 0L))
  b <- log(hrs[ok]); w <- 1 / (ses[ok]^2)
  b_m <- sum(w * b) / sum(w)
  se_m <- sqrt(1 / sum(w))
  z <- b_m / se_m
  list(meta_hr = exp(b_m), meta_lci = exp(b_m - 1.96 * se_m), meta_uci = exp(b_m + 1.96 * se_m),
       meta_p = 2 * pnorm(-abs(z)), k = as.integer(sum(ok)))
}

tasks <- list(
  list(subtype = "NPM1_mut", driver = "NPM1"),
  list(subtype = "TP53_mut", driver = "TP53"),
  list(subtype = "CBFB_MYH11", driver = "MYH11"),
  list(subtype = "CBFB_MYH11", driver = "CBFB"),
  list(subtype = "RUNX1_RUNX1T1", driver = "RUNX1T1"),
  list(subtype = "RUNX1_RUNX1T1", driver = "RUNX1")
)

shortlist <- fread("results/tables/05_bulk_shortlisted_candidates.csv")

# ---------------------------------------------------------------------------
# PART 1: Driver Expression & Signaling Pathways vs OS Survival within each subtype
# ---------------------------------------------------------------------------
cat("=== PART 1: Driver Expression & Signaling Pathways -> OS Survival within Subtypes ===\n")
key_pathways <- c(
  "HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_DNA_REPAIR", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_P53_PATHWAY", "HALLMARK_APOPTOSIS", "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "PROGENy_MAPK", "PROGENy_PI3K", "PROGENy_TGFb", "PROGENy_Hypoxia", "PROGENy_p53",
  "PROGENy_NFkB", "PROGENy_JAK-STAT", "PROGENy_Trail", "PROGENy_Estrogen",
  "SIG_HOXA_MEIS1", "SIG_LSC_Primitive", "SIG_Myeloid_Mature", "SIG_T_NK_Immune"
)

drv_surv_rows <- list()
for (tk in tasks) {
  st <- tk$subtype; drv <- tk$driver
  for (cname in names(cohorts)) {
    co <- cohorts[[cname]]
    idx <- which(co$meta[[st]] == 1)
    if (length(idx) < 7) next
    tm <- as.numeric(co$meta$OS_days[idx])
    ev <- as.numeric(co$meta$OS_event[idx])
    age <- if ("Age" %in% names(co$meta)) as.numeric(co$meta$Age[idx]) else NULL
    # Extra subtype-specific clinical covariate
    ec <- NULL
    if (st == "NPM1_mut" && "FLT3_ITD_mut" %in% names(co$meta)) ec <- co$meta$FLT3_ITD_mut[idx]
    if (st == "TP53_mut" && "del17p" %in% names(co$meta)) ec <- co$meta$del17p[idx]

    # Test driver gene itself
    if (drv %in% names(co$expr)) {
      res <- fit_cox_feature(tm, ev, as.numeric(co$expr[[drv]][idx]), age = age, extra_cov = ec)
      drv_surv_rows[[length(drv_surv_rows) + 1]] <- data.table(
        subtype = st, feature_type = "Driver_mRNA", feature = drv, cohort = cname,
        n = res$n, events = res$events, hr = res$hr, se = res$se, lci = res$lci, uci = res$uci,
        p_cox = res$p_cox, p_logrank = res$p_logrank, hr_adj_age = res$hr_adj, p_adj_age = res$p_adj
      )
    }
    # Test signaling pathways
    for (pw in key_pathways) {
      if (pw %in% names(co$sig)) {
        res <- fit_cox_feature(tm, ev, as.numeric(co$sig[[pw]][idx]), age = age, extra_cov = ec)
        drv_surv_rows[[length(drv_surv_rows) + 1]] <- data.table(
          subtype = st, feature_type = "Signaling", feature = pw, cohort = cname,
          n = res$n, events = res$events, hr = res$hr, se = res$se, lci = res$lci, uci = res$uci,
          p_cox = res$p_cox, p_logrank = res$p_logrank, hr_adj_age = res$hr_adj, p_adj_age = res$p_adj
        )
      }
    }
  }
}
drv_surv_dt <- unique(rbindlist(drv_surv_rows))
fwrite(drv_surv_dt, "results/tables/07a_driver_and_signaling_os_per_cohort.csv")

# Meta-HR across cohorts for drivers & pathways
drv_meta <- drv_surv_dt[, {
  m <- meta_hr(hr, se)
  list(n_cohorts = m$k, total_n = sum(n, na.rm = TRUE), total_events = sum(events, na.rm = TRUE),
       meta_hr = m$meta_hr, meta_lci = m$meta_lci, meta_uci = m$meta_uci, meta_p = m$meta_p,
       same_dir = sum(is.finite(hr) & sign(log(hr)) == sign(log(m$meta_hr)), na.rm = TRUE))
}, by = .(subtype, feature_type, feature)]
fwrite(drv_meta, "results/tables/07b_driver_and_signaling_os_meta.csv")

cat("\n--- Driver mRNA Expression -> OS Meta-Analysis (Within Each Subtype) ---\n")
print(drv_meta[feature_type == "Driver_mRNA"][order(subtype, meta_p)])
cat("\n--- Per-Cohort Driver mRNA Expression -> OS Details ---\n")
print(drv_surv_dt[feature_type == "Driver_mRNA", .(subtype, feature, cohort, n, events, hr = round(hr, 3), p_cox = signif(p_cox, 3), p_lr = signif(p_logrank, 3), hr_adj = round(hr_adj_age, 3), p_adj = signif(p_adj_age, 3))])

cat("\n--- Top Prognostic Signaling Pathways (meta_p < 0.05) per Subtype ---\n")
print(drv_meta[feature_type == "Signaling" & meta_p < 0.05][order(subtype, meta_p)])

# ---------------------------------------------------------------------------
# PART 2: Shortlisted Candidate ncRNAs -> OS Survival + Driver-Mediation Check!
# ---------------------------------------------------------------------------
cat("\n=== PART 2: Shortlisted Candidate ncRNAs -> OS Survival & Mediation by Driver mRNA ===\n")
nc_surv_rows <- list()
for (tk in tasks) {
  st <- tk$subtype; drv <- tk$driver
  cands <- unique(shortlist[subtype == st & driver_gene == drv]$ncRNA)
  for (cname in names(cohorts)) {
    co <- cohorts[[cname]]
    idx <- which(co$meta[[st]] == 1)
    if (length(idx) < 7) next
    tm <- as.numeric(co$meta$OS_days[idx])
    ev <- as.numeric(co$meta$OS_event[idx])
    age <- if ("Age" %in% names(co$meta)) as.numeric(co$meta$Age[idx]) else NULL
    drv_vec <- if (drv %in% names(co$expr)) as.numeric(co$expr[[drv]][idx]) else NULL

    for (g in cands) {
      if (!(g %in% names(co$expr))) next
      xg <- as.numeric(co$expr[[g]][idx])
      res <- fit_cox_feature(tm, ev, xg, age = age, extra_cov = drv_vec)
      # Also test Cox of ncRNA adjusted ONLY for driver mRNA (mediation attenuation check!)
      hr_med <- NA_real_; p_med <- NA_real_
      if (!is.null(drv_vec)) {
        ok2 <- is.finite(tm) & tm > 0 & !is.na(ev) & is.finite(xg) & is.finite(drv_vec)
        if (sum(ok2) >= 10 && sum(ev[ok2] == 1) >= 5 && sd(xg[ok2]) > 1e-6 && sd(drv_vec[ok2]) > 1e-6) {
          f_m <- tryCatch(coxph(Surv(tm[ok2], ev[ok2]) ~ scale(xg[ok2]) + scale(drv_vec[ok2])), error = function(e) NULL)
          if (!is.null(f_m)) {
            hr_med <- exp(coef(f_m)[1])
            p_med <- summary(f_m)$coefficients[1, "Pr(>|z|)"]
          }
        }
      }
      nc_surv_rows[[length(nc_surv_rows) + 1]] <- data.table(
        subtype = st, driver_gene = drv, ncRNA = g, cohort = cname,
        n = res$n, events = res$events, hr = res$hr, se = res$se,
        p_cox = res$p_cox, p_logrank = res$p_logrank,
        hr_adj_drv = hr_med, p_adj_drv = p_med,
        hr_adj_age_drv = res$hr_adj, p_adj_age_drv = res$p_adj
      )
    }
  }
}
nc_surv_dt <- rbindlist(nc_surv_rows)
fwrite(nc_surv_dt, "results/tables/07c_ncrna_os_per_cohort.csv")

nc_meta <- nc_surv_dt[, {
  m <- meta_hr(hr, se)
  list(n_cohorts = m$k, total_n = sum(n, na.rm = TRUE), total_events = sum(events, na.rm = TRUE),
       meta_hr = m$meta_hr, meta_lci = m$meta_lci, meta_uci = m$meta_uci, meta_p = m$meta_p,
       same_dir = sum(is.finite(hr) & sign(log(hr)) == sign(log(m$meta_hr)), na.rm = TRUE),
       med_hr_adj_drv = median(hr_adj_drv, na.rm = TRUE))
}, by = .(subtype, driver_gene, ncRNA)]
nc_meta[, meta_fdr := p.adjust(meta_p, method = "BH"), by = .(subtype, driver_gene)]
fwrite(nc_meta, "results/tables/07d_ncrna_os_meta.csv")

for (tk in tasks) {
  sub_nm <- nc_meta[subtype == tk$subtype & driver_gene == tk$driver & meta_p < 0.05][order(meta_p)]
  cat(sprintf("\n[%s -> %s] Candidate ncRNAs with Meta-OS p < 0.05 (count=%d):\n", tk$subtype, tk$driver, nrow(sub_nm)))
  if (nrow(sub_nm) > 0) {
    print(head(sub_nm[, .(ncRNA, n_cohorts, total_n, total_events, meta_hr = round(meta_hr, 3), meta_p = signif(meta_p, 3), meta_fdr = signif(meta_fdr, 3), same_dir, med_hr_adj_drv = round(med_hr_adj_drv, 3))], 10))
  }
}

# ---------------------------------------------------------------------------
# PART 3: Also check GSE146173 EFS & RFS for NPM1 and TP53!
# ---------------------------------------------------------------------------
cat("\n=== PART 3: GSE146173 EFS & RFS Check for Drivers ===\n")
gse <- cohorts$GSE146173
for (tk in tasks) {
  st <- tk$subtype; drv <- tk$driver
  idx <- which(gse$meta[[st]] == 1)
  if (length(idx) < 7 || !(drv %in% names(gse$expr))) next
  r_efs <- fit_cox_feature(as.numeric(gse$meta$EFS_days[idx]), as.numeric(gse$meta$EFS_event[idx]), as.numeric(gse$expr[[drv]][idx]))
  r_rfs <- fit_cox_feature(as.numeric(gse$meta$RFS_days[idx]), as.numeric(gse$meta$RFS_event[idx]), as.numeric(gse$expr[[drv]][idx]))
  cat(sprintf("  GSE146173 [%s -> %s]: EFS n=%d(ev=%d) HR=%.3f p=%.4g | RFS n=%d(ev=%d) HR=%.3f p=%.4g\n",
              st, drv, r_efs$n, r_efs$events, r_efs$hr, r_efs$p_cox, r_rfs$n, r_rfs$events, r_rfs$hr, r_rfs$p_cox))
}
cat("\n=== SURVIVAL & MEDIATION ANALYSIS COMPLETE ===\n")
