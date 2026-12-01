# Figure1B–D / SuppFigure3：训练和验证集临床特征与分型。
# 输入：固定分群标签与原单位临床数据。分群输入变量P仅用于描述。
source("scripts/00_functions.R", encoding = "UTF-8")
library(ggplot2)
d <- read_input("03_cluster_profiles.xlsx")
d$cl <- cluster_factor(d$cluster)
folder <- out_dir("03_cluster_profiles")
summaries <- list()
tests <- list()
for (dataset in c("training", "validation")) {
  b <- d[d$dataset == dataset, ]
  for (v in cfg$selected9) {
    catvar <- v %in% cfg$categorical
    if (catvar) {
      tab <- table(b$cl, b[[v]])
      chi <- suppressWarnings(chisq.test(tab))
      if (any(chi$expected < 5)) {
        set.seed(20261014)
        test <- fisher.test(tab, simulate.p.value = TRUE, B = 10000)
        method <- "Fisher Monte Carlo"
      } else {
        test <- chi
        method <- "Pearson chi-square"
      }
      s <- as.data.frame(tab)
      names(s) <- c("cluster", "category", "n")
      s$percent <- 100 * s$n/as.numeric(rowSums(tab)[as.character(s$cluster)])
      s$variable <- v
      s$dataset <- dataset
      save_table(s, folder, paste0(dataset, "_", v, "_categories.csv"))
    } else {
      test <- kruskal.test(b[[v]], b$cl)
      method <- "Kruskal-Wallis"
      g <- ggplot(b, aes(cl, .data[[v]], colour = cl)) + geom_point(position = position_jitter(width = 0.12,
        seed = 20261014), size = 0.7) + geom_boxplot(width = 0.28, outlier.shape = NA, fill = "white",
        colour = "#444444") + scale_colour_manual(values = palette) + labs(x = "Subtype", y = v) +
        analysis_theme() + theme(legend.position = "none")
      invisible(g)
    }
    tests[[length(tests) + 1]] <- data.frame(dataset, variable = v, method, p = test$p.value)
    for (cl in levels(b$cl)) {
      values <- b[b$cl == cl, v]
      summaries[[length(summaries) + 1]] <- data.frame(dataset, cluster = cl, variable = v, n = sum(!is.na(values)),
        median = median(values, na.rm = TRUE), q25 = quantile(values, 0.25, na.rm = TRUE), q75 = quantile(values,
          0.75, na.rm = TRUE), mean = mean(values, na.rm = TRUE), sd = sd(values, na.rm = TRUE))
    }
  }
}
save_table(do.call(rbind, summaries), folder, "profiles.csv")
save_table(do.call(rbind, tests), folder, "profile_tests.csv")
save_table(as.data.frame(table(d$dataset, d$cl)), folder, "subtype_counts.csv")

