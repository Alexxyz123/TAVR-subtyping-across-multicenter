# 首次运行且缺包时安装；不会自动重跑分析。
packages <- c("readxl", "jsonlite", "psych", "GPArotation", "kamila", "clustMixType", "uwot", "mclust",
  "survival", "glmnet", "pROC", "ggplot2", "patchwork", "ggrepel", "mice", "mgcv", "cluster", "dplyr",
  "tidyr", "stringr", "purrr", "tibble", "readr", "scales", "formatR")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) install.packages(missing, repos = "https://cloud.r-project.org")
if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("ComplexHeatmap", ask = FALSE, update = FALSE)
}
