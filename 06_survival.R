# Figure2 / SuppFigure4A–B：死亡比例、KM、log-rank和3/5年landmark Cox。
source("scripts/00_functions.R", encoding = "UTF-8")
library(survival)
d <- read_input("04_prognosis.xlsx")
folder <- out_dir("04_prognosis")
d$cl <- cluster_factor(d$S025_KAMILA_0_3, reference = TRUE)
all_patients <- d
eligible <- with(d, !is.na(allcause_analysis_ready) & allcause_analysis_ready == 1 & is.finite(allcause_followup_days) &
  allcause_followup_days > 0 & allcause_death %in% 0:1)
save_table(data.frame(patient_id = d$patient_id, dataset = d$dataset, included = eligible, event = d$allcause_death,
  days = d$allcause_followup_days, time_basis = d$time_basis), folder, "survival_flow.csv")
d <- d[eligible, ]
d$sex <- factor(d$sex)
d$cad <- factor(d$cad)
d$htn <- factor(d$hypertension_discharge_diagnosis)
d$age10 <- d$age_years/10
d$ef10 <- d$preop_lvef/10
d$egfr10 <- d$egfr_ckd_epi_creatinine/10
covariates <- list(M0 = character(), M1 = c("age10", "sex"), M2 = c("age10", "sex", "cad", "htn"), M3 = c("age10",
  "sex", "cad", "htn", "ef10", "egfr10"))
results <- list()
ph <- list()
km <- list()
lr <- list()
risk <- list()
mortality <- list()
for (ds in c("training", "validation")) {
  cohort <- d[d$dataset == ds, ]
  for (year in c(0, 3, 5)) {
    # year=0为全随访；year>0只纳入界点时仍在随访的患者。
    z <- cohort[cohort$allcause_followup_days > year * 365.25, ]
    z$t <- z$allcause_followup_days - year * 365.25
    z$e <- z$allcause_death
    for (model in names(covariates)) {
      cv <- covariates[[model]]
      complete <- complete.cases(z[, c("cl", "t", "e", cv)])
      a <- z[complete, ]
      if (sum(a$e) < 10)
        next
      f <- as.formula(paste("Surv(t,e) ~", paste(c("cl", cv), collapse = "+")))
      fit <- coxph(f, a, ties = "efron", x = TRUE)
      results[[length(results) + 1]] <- cbind(dataset = ds, landmark_year = year, model = model,
        n = nrow(a), events = sum(a$e), cox_table(fit))
      zz <- cox.zph(fit)
      ph[[length(ph) + 1]] <- data.frame(dataset = ds, landmark_year = year, model = model, term = rownames(zz$table),
        p = zz$table[, "p"])
    }
    sf <- survfit(Surv(t, e) ~ cl, z)
    ss <- summary(sf, censored = TRUE)
    km[[length(km) + 1]] <- data.frame(dataset = ds, landmark_year = year, stratum = ss$strata, time = ss$time/365.25 +
      year, survival = ss$surv, censor = ss$n.censor)
    test <- survdiff(Surv(t, e) ~ cl, z)
    lr[[length(lr) + 1]] <- data.frame(dataset = ds, landmark_year = year, n = nrow(z), events = sum(z$e),
      p = pchisq(test$chisq, length(test$n) - 1, lower.tail = FALSE))
  }
  for (cl in levels(cohort$cl)) for (y in c(1, 3, 5, 7, 10, 12)) {
    risk[[length(risk) + 1]] <- data.frame(dataset = ds, cluster = cl, year = y, n = sum(cohort$cl ==
      cl & cohort$allcause_followup_days >= y * 365.25))
  }
  # 3/5年环图是已知时点状态比例，不是KM死亡概率。
  for (year in c(0, 3, 5)) {
    horizon <- year * 365.25
    a <- if (year == 0)
      all_patients[all_patients$dataset == ds & all_patients$allcause_death %in% 0:1, ] else cohort[cohort$allcause_followup_days >= horizon | (cohort$allcause_death == 1 & cohort$allcause_followup_days <=
      horizon), ]
    event <- if (year == 0)
      a$allcause_death else as.integer(a$allcause_death == 1 & a$allcause_followup_days <= horizon)
    tab <- table(a$cl, event)
    p <- suppressWarnings(chisq.test(tab))$p.value
    for (cl in levels(a$cl)) {
      ix <- a$cl == cl
      mortality[[length(mortality) + 1]] <- data.frame(dataset = ds, horizon_year = year, cluster = cl,
        n = sum(ix), deaths = sum(event[ix]), percent = 100 * mean(event[ix]), chisq_p = p)
    }
  }
}
save_table(do.call(rbind, results), folder, "cox_HR.csv")
save_table(do.call(rbind, ph), folder, "PH_tests.csv")
save_table(do.call(rbind, km), folder, "KM_coordinates.csv")
save_table(do.call(rbind, lr), folder, "logrank.csv")
save_table(do.call(rbind, risk), folder, "risk_table.csv")
save_table(do.call(rbind, mortality), folder, "ascertainable_mortality_proportions.csv")

