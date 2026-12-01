# SuppFigure6C：从原始丰度得到模块分数，计算自身基线变化、mean±SEM及组间Wilcoxon。
source("scripts/14a_calculate_module_scores.R", encoding = "UTF-8")
source("scripts/00_functions.R", encoding = "UTF-8")
library(ggplot2)

# 每位患者只与自己的同模块基线相减；不插补缺失的基线或术后观察。
baseline <- module_scores |>
  filter(time_index == 0) |>
  select(patient_id, module, baseline_score = score)
changes <- module_scores |>
  inner_join(baseline, by = c("patient_id", "module")) |>
  mutate(change = score - baseline_score) |>
  filter(is.finite(change))
changes$cluster <- factor(paste0("C", changes$patient_cluster), levels = names(palette))

# 分模块、时间点和临床亚型计算均值、有效样本数及SEM。
summary <- changes |>
  group_by(module, time_index, cluster) |>
  summarise(n = n(), mean = mean(change), SEM = sd(change)/sqrt(n()), .groups = "drop")

# 仅比较术后四个时间点的不同亚型；不是配对Wilcoxon，也不是三组总体检验。
tests <- list()
for (m in 1:3) {
  for (t in 1:4) {
    z <- changes[changes$module == m & changes$time_index == t, ]
    pairs <- combn(names(palette), 2, simplify = FALSE)
    for (pair in pairs) {
      a <- z$change[z$cluster == pair[1]]
      b <- z$change[z$cluster == pair[2]]
      test <- wilcox.test(a, b, paired = FALSE, alternative = "two.sided", exact = FALSE, correct = TRUE)
      tests[[length(tests) + 1]] <- data.frame(module = m, time_index = t, contrast = paste(pair,
        collapse = " vs "), n1 = length(a), n2 = length(b), P = test$p.value)
    }
  }
}
tests <- do.call(rbind, tests)

# 均值略微错开以避免误差棒重叠；连线保持同一临床亚型。
summary$x <- summary$time_index + (match(summary$cluster, names(palette)) - 2) * 0.045
tests$comparison_row <- match(tests$contrast, c("C1 vs C2", "C1 vs C3", "C2 vs C3"))
upper <- max(summary$mean + summary$SEM, na.rm = TRUE)
span <- diff(range(summary$mean - summary$SEM, summary$mean + summary$SEM, na.rm = TRUE))
tests$y <- upper + span * (0.4 - 0.09 * tests$comparison_row)
tests$label <- paste0(tests$contrast, ": ", ifelse(tests$P < 0.001, "<0.001", sprintf("%.3f", tests$P)))
summary$module <- factor(summary$module, labels = paste("Module", 1:3))
tests$module <- factor(tests$module, labels = paste("Module", 1:3))
plot <- ggplot(summary, aes(x, mean, colour = cluster, group = cluster)) + geom_hline(yintercept = 0,
  linetype = "dashed", colour = "grey65") + geom_line(linewidth = 0.35) + geom_errorbar(aes(ymin = mean -
  SEM, ymax = mean + SEM), width = 0.08, colour = "grey60", linewidth = 0.25) + geom_point(size = 1.5) +
  geom_text(data = tests, aes(time_index, y, label = label), inherit.aes = FALSE, colour = "black",
    size = 2.2) + facet_wrap(~module, nrow = 1) + scale_colour_manual(values = palette) + scale_x_continuous(breaks = 0:4,
  labels = c("0", "0.5 h", "1 d", "3 d", "7 d")) + labs(x = "Time after TAVR", y = "Module score change from baseline",
  colour = NULL) + analysis_theme() + theme(legend.position = "right", panel.spacing = unit(1, "cm"))

# 仅保存本子图和必要的结果表。
folder <- out_dir("14_module_changes")
save_table(as.data.frame(changes), folder, "paired_module_changes.csv")
save_table(as.data.frame(summary), folder, "change_mean_SEM.csv")
save_table(tests, folder, "pairwise_timepoint_tests.csv")
save_panel(plot, "SuppFigure6", "SuppFigure6C", 12, 5.3)
