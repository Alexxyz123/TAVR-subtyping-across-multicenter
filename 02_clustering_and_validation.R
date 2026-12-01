# 中文：比较不同 K 的轮廓系数，使用数据选 K；聚类编号由拟合产生。
# English: compare candidate K by silhouette; labels are assigned by the fitted model.
fit_subtypes <- function(x, categorical, out) {
  cat_vars <- intersect(names(x), categorical)
  cont_vars <- setdiff(names(x), cat_vars)
  stopifnot(length(cat_vars) > 0, length(cont_vars) > 0, nrow(x) >= 10)
  continuous <- as.data.frame(scale(x[, cont_vars, drop = FALSE]))
  categories <- as.data.frame(lapply(x[, cat_vars, drop = FALSE], factor))
  distance <- cluster::daisy(cbind(continuous, categories), metric = "gower")
  ks <- 2:min(6, nrow(x) - 1)
  fits <- lapply(ks, function(k) kamila::kamila(continuous, categories,
                                              numClust = k, numInit = 50, maxIter = 100))
  scores <- vapply(fits, function(fit) {
    labels <- as.integer(factor(fit$finalMemb))
    if (min(table(labels)) < 2 || length(unique(labels)) < 2) return(-Inf)
    mean(cluster::silhouette(labels, distance)[, "sil_width"])
  }, numeric(1))
  write.csv(data.frame(k = ks, silhouette = scores), file.path(out, "cluster_comparison.csv"), row.names = FALSE)
  if (!any(is.finite(scores))) stop("No valid clustering")
  labels <- factor(fits[[which.max(scores)]]$finalMemb)
  # 中文：岭回归学习本次聚类标签。 English: ridge regression learns the new labels.
  model <- glmnet::cv.glmnet(as.matrix(x), labels, family = "multinomial",
                             alpha = 0, nfolds = min(5, nrow(x)))
  list(labels = labels, variables = names(x), model = model)
}
assign_subtypes <- function(d, result) {
  x <- as.matrix(d[, result$variables, drop = FALSE])
  stopifnot(is.numeric(x), all(is.finite(x)))
  drop(predict(result$model, x, s = "lambda.min", type = "class"))
}
# 中文：若提供随访，报告未调整 Cox 结果。 English: optional crude Cox analysis.
analyse_survival <- function(d, labels, out, cohort) {
  if (!all(c("followup_days", "death") %in% names(d))) return(invisible(NULL))
  d$subtype <- factor(labels)
  d <- subset(d, followup_days > 0 & death %in% 0:1)
  if (nrow(d) == 0 || sum(d$death) == 0 || nlevels(droplevels(d$subtype)) < 2) return(invisible(NULL))
  fit <- survival::coxph(survival::Surv(followup_days, death) ~ subtype, data = d)
  s <- summary(fit)
  write.csv(cbind(s$conf.int, P = s$coefficients[, "Pr(>|z|)"]),
            file.path(out, paste0(cohort, "_cox.csv")))
}
