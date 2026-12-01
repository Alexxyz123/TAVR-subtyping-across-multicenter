# Figure5D–E：基线代谢物Welch检验及单变量死亡Cox回归。
# 基线外周静脉57例；先同患者重复样本均值，再用各代谢物最小正值/2作伪计数。
source("scripts/00_functions.R", encoding = "UTF-8")
library(survival)
baseline <- read_input("06_metabolomics.xlsx", "baseline_long")
patients <- read_input("06_metabolomics.xlsx", "patients")
folder <- out_dir("06_metabolomics")
stopifnot(!anyDuplicated(patients$patient_id), !anyDuplicated(baseline[c("patient_id", "metabolite_id")]))
baseline$log2_recomputed <- NA_real_
for (id in unique(baseline$metabolite_id)) {
  ii <- which(baseline$metabolite_id == id)
  a <- baseline$abundance[ii]
  pc <- min(a[a > 0], na.rm = TRUE)/2
  baseline$log2_recomputed[ii] <- log2(ifelse(a >= 0, a, NA) + pc)
}
stopifnot(max(abs(baseline$log2 - baseline$log2_recomputed), na.rm = TRUE) < 1e-10)
d <- merge(baseline, patients, by = "patient_id")
comparisons <- list(`C2 vs C1` = c(2, 1), `C2 vs C3` = c(2, 3), `C2 vs rest` = c(2, 0))
differences <- list()
prognosis <- list()
for (id in unique(d$metabolite_id)) {
  z <- d[d$metabolite_id == id & is.finite(d$log2), ]
  for (nm in names(comparisons)) {
    pair <- comparisons[[nm]]
    a <- z$log2[z$patient_cluster == pair[1]]
    b <- z$log2[if (pair[2] == 0)
      z$patient_cluster != pair[1] else z$patient_cluster == pair[2]]
    test <- t.test(a, b)  # Welch检验，不是Wilcoxon。
    differences[[length(differences) + 1]] <- data.frame(metabolite_id = id, name = z$metabolite_name[1],
      contrast = nm, n_target = length(a), n_reference = length(b), estimate = mean(a) - mean(b),
      p = test$p.value)
  }
  # SD在全部可用基线样本计算，再限制到有可用生存结局者。
  z$value <- as.numeric(scale(z$log2))
  a <- z[which(!is.na(z$event_extended) & z$days_extended > 0), ]
  fit <- coxph(Surv(days_extended, event_extended) ~ value, a)
  row <- cox_table(fit)
  prognosis[[length(prognosis) + 1]] <- data.frame(metabolite_id = id, name = z$metabolite_name[1],
    n = nrow(a), events = sum(a$event_extended), row[, c("HR", "lower", "upper", "p")])
}
de <- do.call(rbind, differences)
de$FDR <- ave(de$p, de$contrast, FUN = function(p) p.adjust(p, "BH"))
hr <- do.call(rbind, prognosis)
hr$FDR <- p.adjust(hr$p, "BH")
save_table(de, folder, "all_metabolite_differences.csv")
save_table(hr, folder, "all_metabolite_mortality_HR.csv")
significant <- hr[hr$p < 0.05, ]
for (nm in c("C2 vs C1", "C2 vs C3")) {
  ids <- de$metabolite_id[de$contrast == nm & de$p < 0.05]
  significant[[gsub(" ", "_", nm)]] <- significant$metabolite_id %in% ids
}
save_table(significant, folder, "forest_with_comparison_boxes.csv")
save_table(data.frame(baseline_patients = length(unique(d$patient_id)), metabolites = length(unique(d$metabolite_id)),
  survival_patients = length(unique(d$patient_id[!is.na(d$event_extended) & d$days_extended > 0])),
  deaths = sum(patients$event_extended[patients$patient_id %in% unique(d$patient_id) & !is.na(patients$event_extended)],
    na.rm = TRUE)), folder, "sample_counts.csv")

