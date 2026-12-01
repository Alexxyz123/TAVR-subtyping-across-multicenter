# Figure5A：按亚型汇总临床代谢指标和实际记录用药比例。
# Figure4A：全队列临床指标的中位数/比例，药物使用非缺失记录作为分母。
source("scripts/00_functions.R", encoding = "UTF-8")
d <- read_input("06_metabolomics.xlsx", "clinical_heatmap")
m <- read_input("06_metabolomics.xlsx", "medication_heatmap")
folder <- out_dir("06b_clinical_heatmap")
variables <- setdiff(names(d), "cluster")
rows <- list()
for (v in variables) {
  p <- if (v == "diabetes_mellitus")
    chisq.test(table(d$cluster, d[[v]]))$p.value else kruskal.test(d[[v]], factor(d$cluster))$p.value
  for (cl in 1:3) {
    x <- d[d$cluster == cl, v]
    value <- if (v == "diabetes_mellitus")
      100 * mean(x == 1, na.rm = TRUE) else median(x, na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(variable = v, cluster = cl, n = sum(!is.na(x)), value,
      p)
  }
}
for (v in c("statin", "any_glucose", "any_lipid")) {
  p <- chisq.test(table(m$S025_KAMILA_0_3, m[[v]]))$p.value
  for (cl in 1:3) {
    x <- m[m$S025_KAMILA_0_3 == cl, v]
    rows[[length(rows) + 1]] <- data.frame(variable = v, cluster = cl, n = sum(!is.na(x)), value = 100 *
      mean(x == 1, na.rm = TRUE), p)
  }
}
summary <- do.call(rbind, rows)
summary$z <- ave(summary$value, summary$variable, FUN = function(v) if (sd(v) > 0) as.numeric(scale(v)) else rep(0,
  length(v)))
save_table(summary, folder, "clinical_heatmap_values.csv")
