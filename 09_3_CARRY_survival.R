# Figure4：外部验证；输入为保存的多重插补数据而非已经计算的模型结果。
Sys.setlocale("LC_CTYPE", ".UTF-8")
library(survival)
library(mice)
library(ggplot2)
library(grid)
root <- normalizePath(getwd(), winslash = "/")
out <- file.path(root, "figures/Figure4")
d <- read.csv("data/CARRY/pooled_857_patients.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
sets <- readRDS("data/CARRY/completed_all857.rds")
d$cluster <- factor(d$cluster_imputed, levels = c("C1", "C2", "C3"))
d$years <- d$time_midpoint/365.25
counts <- follow <- models <- list()
warnings <- character()
for (co in "Combined") {
  a <- if (co == "Combined")
    d else d[d$cohort == co, ]
  title <- switch(co, CARRY = "CARRY I", CARRY_II = "CARRY II", Combined = "CARRY I + CARRY II")
  stopifnot(nrow(a) == switch(co, CARRY = 409, CARRY_II = 448, Combined = 857), sum(a$event) == switch(co,
    CARRY = 21, CARRY_II = 28, Combined = 49))
  ff <- survfit(Surv(years, 1 - event) ~ 1, a)
  for (g in c("Overall", "C1", "C2", "C3")) {
    b <- if (g == "Overall")
      a else a[a$cluster == g, ]
    rv <- survfit(Surv(years, 1 - event) ~ 1, b)
    follow[[paste(co, g)]] <- data.frame(cohort = title, cluster = g, n = nrow(b), deaths = sum(b$event),
      mean_observed_years = mean(b$years), SD_observed_years = sd(b$years), median_observed_years = median(b$years),
      reverse_KM_median_years = unname(summary(rv)$table["median"]))
  }
  for (nm in "six_creatinine") for (type in c("OR", "HR")) {
    fits <- lapply(sets, function(z) {
      z <- z[match(a$patient_id, z$patient_id), ]
      stopifnot(identical(z$patient_id, a$patient_id))
      z$cluster <- relevel(a$cluster, "C2")
      z$event <- a$event
      z$time <- a$years
      z$age10 <- z$age_years/10
      z$sex <- factor(z$sex_female)
      z$lvef10 <- z$preop_lvef/10
      z$scr10 <- z$scr_umol_L/10
      z$cohort <- factor(a$cohort)
      rhs <- paste0("cluster+age10+sex+coronary_artery_disease+hypertension_discharge_diagnosis+lvef10+scr10",
        if (co == "Combined")
          "+cohort" else "")
      withCallingHandlers(if (type == "OR")
        glm(as.formula(paste("event~", rhs)), z, family = binomial()) else coxph(as.formula(paste("Surv(time,event)~", rhs)), z), warning = function(w) {
        warnings <<- c(warnings, paste(co, nm, type, conditionMessage(w)))
        invokeRestart("muffleWarning")
      })
    })
    stopifnot(all(vapply(fits, function(f) all(is.finite(coef(f))) && all(is.finite(vcov(f))), logical(1))))
    dfc <- if (type == "OR")
      df.residual(fits[[1]]) else sum(a$event) - length(coef(fits[[1]]))
    tt <- summary(pool(as.mira(fits), dfcom = dfc), conf.int = TRUE, exponentiate = TRUE)
    tt$cohort <- title
    tt$model <- nm
    tt$effect <- type
    models[[paste(co, nm, type)]] <- tt
  }
  m <- do.call(rbind, models)
  getrow <- function(type) m[m$cohort == title & m$model == "six_creatinine" & m$effect == type & m$term ==
    "clusterC3", ]
  or <- getrow("OR")
  hr <- getrow("HR")
  hr1 <- m[m$cohort == title & m$model == "six_creatinine" & m$effect == "HR" & m$term == "clusterC1",
    ]
  ct <- do.call(rbind, lapply(c("C1", "C2", "C3"), function(g) {
    b <- a[a$cluster == g, ]
    data.frame(cluster = g, n = nrow(b), deaths = sum(b$event), percent = 100 * mean(b$event))
  }))
  ct$cohort <- title
  counts[[co]] <- ct
  tab <- table(a$cluster, factor(a$event, levels = c(0, 1)))
  ch <- suppressWarnings(chisq.test(tab, correct = FALSE))
  fish <- fisher.test(tab)
  lr <- survdiff(Surv(years, event) ~ cluster, a)
  lp <- pchisq(lr$chisq, 2, lower.tail = FALSE)
  ct$chi_square_P <- ch$p.value
  ct$Fisher_P <- fish$p.value
  ct$logrank_P <- lp
  counts[[co]] <- ct
  # Left: three overall observed death donuts; denominators remain explicit.
  left <- ggplot() + xlim(0, 4.6) + ylim(-0.1, 5.1) + coord_fixed() + theme_void(base_family = "Arial")
  for (j in 1:3) {
    y <- 3.8 - (j - 1) * 1.12
    p <- ct$deaths[j]/ct$n[j]
    theta <- seq(0, 2 * pi, length.out = 501)
    sector <- function(t1, t2) {
      tt <- seq(t1, t2, length.out = 501)
      data.frame(x = 2.55 + c(0.49 * sin(tt), 0.23 * sin(rev(tt))), y = y + c(0.49 * cos(tt), 0.23 *
        cos(rev(tt))))
    }
    left <- left + geom_polygon(data = sector(0, 2 * pi), aes(x, y), fill = "#6276b2", colour = NA) +
      geom_polygon(data = sector(0, 2 * pi * p), aes(x, y), fill = "#d9706f", colour = NA)
    for (rad in c(0.23, 0.49)) left <- left + geom_path(data = data.frame(x = 2.55 + rad * sin(theta),
      y = y + rad * cos(theta)), aes(x, y), colour = "black", linewidth = 0.22)
    left <- left + annotate("text", x = 0.2, y = y, label = sprintf("%s\n(n = %d)", ct$cluster[j],
      ct$n[j]), hjust = 0, size = 4.3, family = "Arial") + annotate("text", x = 2.55, y = y, label = sprintf("%.1f%%",
      ct$percent[j]), size = 4, family = "Arial") + annotate("text", x = 3.3, y = y, label = sprintf("%d deaths",
      ct$deaths[j]), hjust = 0, size = 4, family = "Arial")
  }
  fu <- follow[[paste(co, "Overall")]]
  left <- left + annotate("point", x = 1.15, y = 4.55, colour = "#6276b2", shape = 15, size = 2) +
    annotate("text", x = 1.3, y = 4.55, label = "Alive/censored", hjust = 0, size = 3, family = "Arial") +
    annotate("point", x = 3.3, y = 4.55, colour = "#d9706f", shape = 15, size = 2) + annotate("text",
    x = 3.45, y = 4.55, label = "Death", hjust = 0, size = 3, family = "Arial") + annotate("text",
    x = 2.25, y = 4.9, label = title, size = 6, family = "Arial") + annotate("text", x = 2.25, y = 0.83,
    label = sprintf("Mean observed follow-up: %.2f years\nReverse-KM median follow-up: %.2f years",
      fu$mean_observed_years, fu$reverse_KM_median_years), size = 3.6, lineheight = 1.2, family = "Arial") +
    annotate("text", x = 2.25, y = 0.3, label = sprintf("Chi-square P = %.3f | Fisher P = %.3f",
      ch$p.value, fish$p.value), size = 3.5, family = "Arial") + annotate("text", x = 2.25, y = -0.02,
    label = sprintf("Adjusted C3 vs C2 OR %.2f (%.2f–%.2f), P = %.3f", or$estimate, or$conf.low,
      or$conf.high, or$p.value), size = 3.5, family = "Arial")
  fit <- survfit(Surv(years, event) ~ cluster, a)
  ss <- summary(fit, censored = TRUE)
  curve <- data.frame(time = ss$time, surv = ss$surv, cluster = sub("cluster=", "", ss$strata), censor = ss$n.censor)
  curve <- rbind(data.frame(time = 0, surv = 1, cluster = c("C1", "C2", "C3"), censor = 0), curve)
  curve <- curve[order(curve$cluster, curve$time), ]
  xmax <- 3
  breaks <- if (xmax <= 4)
    seq(0, xmax, 0.5) else seq(0, xmax, 1)
  pal <- c(C1 = "#f6dbd0", C2 = "#4695be", C3 = "#b85441")
  km <- ggplot(curve, aes(time, surv, colour = cluster)) + geom_step(linewidth = 0.4) + geom_point(data = curve[curve$censor >
    0, ], shape = 3, size = 1, stroke = 0.3) + scale_colour_manual(values = pal, name = "Subtype") +
    scale_x_continuous(breaks = breaks, expand = expansion(mult = 0.035)) + coord_cartesian(xlim = c(0,
    xmax), ylim = c(0.5, 1)) + scale_y_continuous(breaks = seq(0.5, 1, 0.1), labels = function(x) paste0(100 *
    x, "%"), expand = c(0, 0)) + labs(title = title, x = "Years since TAVR", y = "Survival probability") +
    annotate("text", x = 0.04 * xmax, y = 0.68, label = sprintf("Overall log-rank P = %.3f", lp),
      hjust = 0, size = 3.7, colour = "black", family = "Arial") + annotate("label", x = 0.04 *
    xmax, y = 0.58, label = sprintf("Adjusted HR; C2 Ref.\nC1 %.2f (%.2f–%.2f), P = %.3f\nC3 %.2f (%.2f–%.2f), P = %.3f",
    hr1$estimate, hr1$conf.low, hr1$conf.high, hr1$p.value, hr$estimate, hr$conf.low, hr$conf.high,
    hr$p.value), hjust = 0, size = 3.5, colour = "black", fill = "white", linewidth = 0.2, family = "Arial") +
    theme_classic(base_size = 13, base_family = "Arial") + theme(aspect.ratio = 0.75, axis.line = element_line(linewidth = 0.3),
    axis.text = element_text(colour = "black", size = 11), plot.title = element_text(hjust = 0.5,
      size = 16, face = "plain"), legend.position = "top", legend.text = element_text(size = 11),
    plot.margin = margin(12, 16, 5, 12))
  risk <- expand.grid(time = breaks, cluster = c("C1", "C2", "C3"))
  risk$n <- mapply(function(t, g) sum(a$years[a$cluster == g] >= t), risk$time, risk$cluster)
  write.csv(risk, file.path("results/09_CARRY", paste0(co, "_risk_table.csv")), row.names = FALSE)
  rg <- ggplot(risk, aes(time, cluster, label = n)) + geom_text(size = 3.6, family = "Arial") + scale_y_discrete(limits = c("C3",
    "C2", "C1")) + scale_x_continuous(breaks = breaks, expand = expansion(mult = 0.035)) + coord_cartesian(xlim = c(0,
    xmax)) + labs(x = "Number at risk", y = NULL) + theme_classic(base_family = "Arial") + theme(axis.line = element_blank(),
    axis.ticks = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(size = 11,
      colour = "black"), axis.title.x = element_text(size = 12), plot.margin = margin(0, 16, 12,
      12))
  # Match main and risk plot-panel widths exactly.
  kg <- ggplotGrob(km)
  rr <- ggplotGrob(rg)
  width <- unit.pmax(kg$widths, rr$widths)
  kg$widths <- rr$widths <- width
  cairo_pdf(file.path(out, "06_9_CARRY_combined_display_to_3years.pdf"), width = 11.5, height = 6.7,
    family = "Arial")
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2, widths = unit(c(0.43, 0.57), "null"), heights = unit(c(0.8,
    0.2), "null"))))
  print(left, vp = viewport(layout.pos.row = 1:2, layout.pos.col = 1))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid.draw(kg)
  popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
  grid.draw(rr)
  popViewport(2)
  dev.off()
}
write.csv(do.call(rbind, counts), "results/09_CARRY/death_counts_tests.csv", row.names = FALSE)
write.csv(do.call(rbind, follow), "results/09_CARRY/followup_summary.csv", row.names = FALSE)
write.csv(do.call(rbind, models), "results/09_CARRY/adjusted_OR_HR.csv", row.names = FALSE)
writeLines(warnings, "results/09_CARRY/model_warnings.txt")
print(do.call(rbind, counts))
print(do.call(rbind, follow))
m <- do.call(rbind, models)
print(m[m$term %in% c("clusterC1", "clusterC3"), c("cohort", "model", "effect", "estimate", "conf.low",
  "conf.high", "p.value")])
cat("SURVIVAL FIGURES COMPLETE\n")


capture.output(warnings(), file = "results/09_CARRY/graphics_warnings.txt")



