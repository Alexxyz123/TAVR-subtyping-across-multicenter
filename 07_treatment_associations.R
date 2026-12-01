# Figure3A–D / SuppFigure4C：不同亚型内手术和药物与死亡的调整后关联。
# 手术从手术日计时；住院/出院药物用entry_days延迟进入，未知药物状态保留NA。
source("scripts/00_functions.R", encoding = "UTF-8")
library(survival)
folder <- out_dir("04b_treatment")
procedures <- read_input("04b_treatment.xlsx", "procedures")
medications <- read_input("04b_treatment.xlsx", "medications")
results <- list()
interactions <- list()
flow <- list()
for (kind in c("procedures", "medications")) {
  d <- if (kind == "procedures")
    procedures else medications
  d <- d[with(d, !is.na(allcause_analysis_ready) & allcause_analysis_ready == 1 & allcause_followup_days >
    0 & allcause_death %in% 0:1), ]
  d$cl <- cluster_factor(d$S025_KAMILA_0_3, reference = TRUE)
  d$sex <- factor(d$sex)
  d$cad <- factor(d$cad)
  d$htn <- factor(d$hypertension_discharge_diagnosis)
  d$age10 <- d$age_years/10
  d$ef10 <- d$preop_lvef/10
  d$egfr10 <- d$egfr_ckd_epi_creatinine/10
  d$t <- d$allcause_followup_days
  d$e <- d$allcause_death
  if (kind == "procedures") {
    d$entry <- 0
    # 原转换规则以reference_code/procedure_missing_as_no.R为准。
    d$balloon_vs_self <- ifelse(d$prosthetic_valve_type %in% c(1, 2), as.integer(d$prosthetic_valve_type ==
      2), NA)
    d$multiple_valves <- as.integer(!is.na(d$prosthetic_valve_count) & d$prosthetic_valve_count >=
      2)
    strategies <- intersect(c("predilatation", "postdilatation", "balloon_vs_self", "multiple_valves"),
      names(d))
  } else {
    d$entry <- d$entry_days
    d <- d[which(is.finite(d$entry) & d$entry >= 0 & d$t > d$entry & is.finite(d$procedure_year)),
      ]
    strategies <- c("acei_arb", "beta_blocker", "digoxin", "arni_recorded", "mra_recorded", "diuretic")
  }
  for (ds in c("overall", "training", "validation")) for (st in strategies) {
    z <- if (ds == "overall")
      d else d[d$dataset == ds, ]
    z$x <- z[[st]]
    z <- z[complete.cases(z[, c("cl", "x", "entry", "t", "e", "age10", "sex", "cad", "htn", "ef10",
      "egfr10")]), ]
    if (length(unique(z$x)) < 2)
      next
    full <- tryCatch(coxph(Surv(entry, t, e) ~ cl * x + age10 + sex + cad + htn + ef10 + egfr10,
      z), error = function(e) NULL)
    reduced <- tryCatch(coxph(Surv(entry, t, e) ~ cl + x + age10 + sex + cad + htn + ef10 + egfr10,
      z), error = function(e) NULL)
    ip <- NA_real_
    if (!is.null(full) && !is.null(reduced)) {
      df <- attr(logLik(full), "df") - attr(logLik(reduced), "df")
      ip <- pchisq(2 * (as.numeric(logLik(full)) - as.numeric(logLik(reduced))), df, lower.tail = FALSE)
    }
    interactions[[length(interactions) + 1]] <- data.frame(kind, dataset = ds, strategy = st, n = nrow(z),
      events = sum(z$e), interaction_p = ip)
    for (cl in levels(z$cl)) {
      a <- z[z$cl == cl, ]
      n0 <- sum(a$x == 0)
      n1 <- sum(a$x == 1)
      e0 <- sum(a$e[a$x == 0])
      e1 <- sum(a$e[a$x == 1])
      row <- data.frame(kind, dataset = ds, strategy = st, cluster = cl, n0, n1, deaths0 = e0,
        deaths1 = e1, HR = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, interaction_p = ip,
        status = "NE")
      if (n0 > 0 && n1 > 0 && e0 > 0 && e1 > 0) {
        if (kind == "procedures" && !is.null(full)) {
          # 原手术分析从整体交互模型取亚型内线性对比，不能换成独立组内模型。
          nd <- z[rep(1, 2), ]
          nd$cl <- factor(rep(cl, 2), levels = levels(z$cl))
          nd$x <- 0:1
          mm <- model.matrix(delete.response(terms(full)), nd)
          contrast <- (mm[2, ] - mm[1, ])[names(coef(full))]
          b <- sum(contrast * coef(full))
          se <- sqrt(as.numeric(t(contrast) %*% vcov(full) %*% contrast))
          row[, c("HR", "lower", "upper", "p")] <- list(exp(b), exp(b - 1.96 * se), exp(b + 1.96 *
          se), 2 * pnorm(abs(b/se), lower.tail = FALSE))
          row$status <- if (min(e0, e1) < 5)
          "sparse events" else "OK"
          results[[length(results) + 1]] <- row
          next
        }
        warning_text <- character()
        fit <- tryCatch(withCallingHandlers(coxph(Surv(entry, t, e) ~ x + age10 + sex + cad +
          htn + ef10 + egfr10, a), warning = function(w) {
          warning_text <<- c(warning_text, conditionMessage(w))
          invokeRestart("muffleWarning")
        }), error = function(e) NULL)
        if (!is.null(fit)) {
          t <- cox_table(fit)
          t <- t[t$term == "x", ]
          row[, c("HR", "lower", "upper", "p")] <- t[, c("HR", "lower", "upper", "p")]
          row$status <- if (length(warning_text))
          paste(warning_text, collapse = "; ") else if (min(e0, e1) < 5)
          "sparse events" else "OK"
        }
      }
      results[[length(results) + 1]] <- row
    }
  }
}
save_table(do.call(rbind, results), folder, "treatment_HR.csv")
save_table(do.call(rbind, interactions), folder, "interaction_tests.csv")
# 组内P显著不代表组间治疗交互作用显著；不将观察性关联称为因果治疗效果。

