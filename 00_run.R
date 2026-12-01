# Run from this folder / 从本目录运行：
# Rscript 00_run.R training.csv categorical1,categorical2 output [validation.csv]
# Input: numeric candidate predictors and optional patient_id, followup_days, death.
# 输入：数值编码候选指标，可附匿名编号、随访天数和死亡状态（0/1）。
# Supply cleaned numeric predictors; apply identical coding to validation.
# 请先清洗和编码；验证集须使用相同编码。所需包 / Packages:
# install.packages(c("psych", "GPArotation", "kamila", "cluster", "glmnet", "survival"))
library(psych)
args <- commandArgs(TRUE)
if (length(args) < 3) stop("Usage: Rscript 00_run.R training.csv categorical_columns output [validation.csv]")
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(textConnection(readLines("00_preprocessing.R", encoding = "UTF-8")))
source(textConnection(readLines("01_feature_selection.R", encoding = "UTF-8")))
source(textConnection(readLines("02_clustering_and_validation.R", encoding = "UTF-8")))
train <- read.csv(args[1], check.names = FALSE)
categorical <- strsplit(args[2], ",", fixed = TRUE)[[1]]
x <- train[, setdiff(names(train), c("patient_id", "followup_days", "death")), drop = FALSE]
stopifnot(all(vapply(x, is.numeric, logical(1))), !any(is.infinite(as.matrix(x))),
          all(categorical %in% names(x)))
set.seed(2026)
prepared <- impute_from_training(x, x, categorical)
vars <- select_features(prepared, categorical, out, seed = 2026)
result <- fit_subtypes(prepared[, vars, drop = FALSE], categorical, out)
write.csv(data.frame(patient_id = if ("patient_id" %in% names(train)) train$patient_id else seq_len(nrow(train)), subtype = result$labels),
          file.path(out, "training_subtypes.csv"), row.names = FALSE)
if (length(args) >= 4) {
  validation <- read.csv(args[4], check.names = FALSE)
  predictors <- validation[, names(x), drop = FALSE]
  stopifnot(all(vapply(predictors, is.numeric, logical(1))), !any(is.infinite(as.matrix(predictors))))
  predictors <- impute_from_training(predictors, x, categorical)
  labels <- assign_subtypes(predictors, result)
  write.csv(data.frame(patient_id = if ("patient_id" %in% names(validation)) validation$patient_id else seq_len(nrow(validation)),
                       subtype = labels), file.path(out, "validation_subtypes.csv"), row.names = FALSE)
  analyse_survival(validation, labels, out, "validation")
}
analyse_survival(train, result$labels, out, "training")

