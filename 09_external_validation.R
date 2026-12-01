# Figure4：按顺序计算外部PCA、冻结模型分类和多重插补生存回归。
dir.create("results/09_CARRY", recursive = TRUE, showWarnings = FALSE)
source("scripts/09_1_CARRY_PCA.R", encoding = "UTF-8")
carry_pca_plot <- g
carry_pie_plot <- pie
source("scripts/09_2_CARRY_classifier.R", encoding = "UTF-8")
carry_ROC_plot <- g1
carry_confusion_plot <- g2
source("scripts/09_3_CARRY_survival.R", encoding = "UTF-8")
saveRDS(list(PCA = carry_pca_plot, proportions = carry_pie_plot, ROC = carry_ROC_plot, confusion = carry_confusion_plot),
  "results/09_CARRY/plots.rds")
