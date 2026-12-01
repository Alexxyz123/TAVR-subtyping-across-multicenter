# Figure3E–F / SuppFigure5：从九项变量拟合多项岭回归并评价分类性能。
# 多项ridge分类器用于预测固定的临床亚型，不是死亡风险评分。
source("scripts/00_functions.R", encoding = "UTF-8")
library(glmnet)
library(pROC)
d <- read_input("05_classifier.xlsx")
folds <- read_input("05_classifier.xlsx", "folds")
folder <- out_dir("05_classifier")
features <- setdiff(names(d), c("patient_id", "dataset", "cluster"))
x <- as.matrix(d[, features])
y <- cluster_factor(d$cluster)
tr <- d$dataset == "training"
fold <- folds$fold[match(d$patient_id[tr], folds$patient_id)]
stopifnot(!anyNA(fold))
set.seed(cfg$seed_ridge)
grid <- 10^seq(3, -4, length.out = 140)
cv <- cv.glmnet(x[tr, ], y[tr], family = "multinomial", alpha = 0, standardize = TRUE, lambda = grid,
  foldid = fold, type.measure = "deviance", keep = TRUE, thresh = 1e-09, maxit = 1e+06)
saveRDS(cv, file.path(folder, "ridge_cv_model.rds"))
prob <- predict(cv, x, s = "lambda.min", type = "response")[, , 1]
pred <- colnames(prob)[max.col(prob, ties.method = "first")]
save_table(data.frame(patient_id = d$patient_id, dataset = d$dataset, reference = y, predicted = pred,
  prob), folder, "predictions.csv")
save_table(data.frame(lambda_min = cv$lambda.min, lambda_1se = cv$lambda.1se), folder, "lambda.csv")
co <- coef(cv, s = "lambda.min")
B <- sapply(co, function(v) as.numeric(v)[-1])
a <- sapply(co, function(v) as.numeric(v)[1])
mu <- colMeans(x[tr, ])
sdv <- apply(x[tr, ], 2, sd)
save_table(data.frame(variable = c("(Intercept)", features), rbind(a + colSums(B * mu), B * sdv)), folder,
  "beta_standardized.csv")

# 内外10折：只训练分类器，KAMILA标签保持固定；不是整个聚类流程嵌套验证。
make_folds <- function(labels) {
  f <- integer(length(labels))
  for (cl in levels(labels)) {
    ix <- which(labels == cl)
    f[ix] <- sample(rep(1:10, length.out = length(ix)))
  }
  f
}
oof <- matrix(NA_real_, sum(tr), 3, dimnames = list(NULL, levels(y)))
xt <- x[tr, ]
yt <- y[tr]
set.seed(cfg$seed_ridge)
# 消耗与旧代码folds(yt)同样的随机数，再进入内层CV。
invisible(make_folds(yt))
for (k in 1:10) {
  train_fold <- fold != k
  inner <- cv.glmnet(xt[train_fold, ], yt[train_fold], family = "multinomial", alpha = 0, standardize = TRUE,
    lambda = grid, foldid = make_folds(yt[train_fold]), type.measure = "deviance", thresh = 1e-09,
    maxit = 1e+06)
  oof[!train_fold, ] <- predict(inner, xt[!train_fold, ], s = "lambda.min", type = "response")[, ,
    1]
}
save_table(data.frame(patient_id = d$patient_id[tr], reference = yt, oof), folder, "nested_OOF.csv")
performance <- list()
roc_rows <- list()
confusion <- list()
for (ds in c("training_apparent", "training_nested_OOF", "validation")) {
  ix <- if (ds == "validation")
    !tr else tr
  pp <- if (ds == "training_nested_OOF")
    oof else prob[ix, ]
  yy <- y[ix]
  hh <- factor(colnames(pp)[max.col(pp)], levels = levels(y))
  tb <- table(reference = yy, predicted = hh)
  cm <- as.data.frame(tb)
  cm$dataset <- ds
  cm$row_percent <- 100 * cm$Freq/as.numeric(rowSums(tb)[as.character(cm$reference)])
  confusion[[ds]] <- cm
  for (j in 1:3) {
    rr <- roc(as.integer(yy == levels(y)[j]), pp[, j], levels = c(0, 1), direction = "<", quiet = TRUE)
    performance[[length(performance) + 1]] <- data.frame(dataset = ds, cluster = levels(y)[j], n = length(yy),
      accuracy = sum(diag(tb))/sum(tb), AUC = as.numeric(auc(rr)))
    roc_rows[[length(roc_rows) + 1]] <- data.frame(dataset = ds, cluster = levels(y)[j], FPR = 1 -
      rr$specificities, TPR = rr$sensitivities)
  }
}
save_table(do.call(rbind, performance), folder, "performance.csv")
save_table(do.call(rbind, confusion), folder, "confusion.csv")
save_table(do.call(rbind, roc_rows), folder, "ROC.csv")

