# Figure1A：43项候选变量依次进行Spearman、VIF、PCA和混合EFA筛选。
# 输入：43项候选变量的已插补快照。所有筛选只在训练集进行。
source("scripts/00_functions.R", encoding = "UTF-8")
library(psych)
d <- readRDS("results/01_preprocessing/prepared_data.rds")
folder <- out_dir("01_variable_selection")
x <- d[d$dataset == "training", cfg$candidate43]
stopifnot(nrow(x) == 982, all(complete.cases(x)))
keep <- names(x)
rho <- cor(x, method = "spearman")
preferences <- list(c("bmi", "weight_kg"), c("sex", "height_m"), c("lv_mass_index_g_m2", "lv_mass_g"),
  c("ldl_cholesterol", "total_cholesterol"), c("egfr_ckd_epi_creatinine", "creatinine"), c("preop_lvesd_mm",
    "preop_lvedd_processed_mm"), c("preop_lvesd_mm", "preop_lvef"), c("preop_lvesd_mm", "lv_mass_g"),
  c("preop_aortic_gradient", "preop_aortic_velocity"), c("total_bilirubin", "direct_bilirubin"), c("total_bilirubin",
    "indirect_bilirubin"))
binary <- names(x)[vapply(x, function(v) length(unique(v)) == 2, logical(1))]
continuous <- setdiff(names(x), cfg$categorical)
removed <- list()
while (length(keep) > 1) {
  r <- rho[keep, keep]
  u <- abs(r)
  u[!upper.tri(u)] <- 0
  mx <- max(u)
  if (mx <= 0.6)
    break
  # 同值时沿用原 Python 行优先次序，防止改变保留变量。
  hits <- which(abs(u - mx) <= 1e-12, arr.ind = TRUE)
  hits <- hits[order(hits[, 1], hits[, 2]), , drop = FALSE]
  pair <- keep[hits[1, ]]
  pref <- Filter(function(v) setequal(v, pair), preferences)
  if (length(pref)) {
    lose <- pref[[1]][2]
    reason <- "existing pair preference"
  } else if (sum(pair %in% binary) == 1 && sum(pair %in% continuous) == 1) {
    lose <- intersect(pair, binary)
    reason <- "continuous over binary"
  } else {
    av <- (rowSums(abs(r)) - 1)/(nrow(r) - 1)
    order_pair <- order(round(av[pair], 12), match(pair, names(x)), decreasing = TRUE)
    lose <- pair[order_pair[1]]
    reason <- "higher mean absolute correlation"
  }
  removed[[length(removed) + 1]] <- data.frame(stage = "Spearman", removed = lose, retained = setdiff(pair,
    lose), value = r[pair[1], pair[2]], reason = reason)
  keep <- setdiff(keep, lose)
}
after_spearman <- keep
repeat {
  zz <- scale(x[, keep, drop = FALSE])
  r <- cor(zz)
  if (min(eigen(r, symmetric = TRUE)$values) > 1e-10) {
    vif <- diag(solve(r))
  } else {
    vif <- vapply(seq_along(keep), function(j) {
      yy <- zz[, j]
      fit <- lm.fit(cbind(1, zz[, -j, drop = FALSE]), yy)
      sum(yy^2)/sum(fit$residuals^2)
    }, numeric(1))
  }
  if (max(vif) <= 5)
    break
  j <- which.max(vif)
  removed[[length(removed) + 1]] <- data.frame(stage = "VIF", removed = keep[j], retained = "", value = vif[j],
    reason = "maximum VIF >5")
  keep <- keep[-j]
}
save_table(do.call(rbind, removed), folder, "redundancy_log.csv")
save_table(data.frame(variable = keep, VIF = vif), folder, "VIF.csv")
stopifnot(setequal(keep, cfg$after35))

# PCA使用原数值编码，贡献=100×特征向量平方；不是FAMD。
pca <- prcomp(x[, keep], center = TRUE, scale. = TRUE)
contribution <- 100 * pca$rotation^2
selected <- rownames(contribution)[apply(contribution[, 1:4, drop = FALSE], 1, max) > 10]
save_table(data.frame(variable = rownames(contribution), contribution), folder, "PCA_contribution.csv")
save_table(data.frame(PC = seq_along(pca$sdev), explained = pca$sdev^2/sum(pca$sdev^2)), folder, "PCA_variance.csv")
stopifnot(setequal(selected, cfg$pca11))

# 混合EFA：Pearson / polychoric / tetrachoric相关，一次拟合后按模式载荷筛选。
e <- x[, selected]
binary <- names(e)[vapply(e, function(v) length(unique(v)) == 2, logical(1))]
ordinal <- setdiff(intersect(names(e), cfg$categorical), binary)
continuous <- setdiff(names(e), c(binary, ordinal))
mixed_r <- function(a) suppressWarnings(suppressMessages(mixedCor(a, c = match(continuous, names(a)),
  p = match(ordinal, names(a)), d = match(binary, names(a)), smooth = FALSE, correct = 0.5, global = TRUE)$rho))
smooth_r <- function(r) if (min(eigen(r, symmetric = TRUE)$values) <= 1e-08) cor.smooth(r) else r
r <- smooth_r(mixed_r(e))
reduced_eigen <- function(a) {
  diag(a) <- smc(a)
  eigen(a, symmetric = TRUE)$values
}
observed <- reduced_eigen(r)
set.seed(cfg$seed_EFA)
null <- replicate(200, reduced_eigen(smooth_r(mixed_r(as.data.frame(lapply(e, sample))))))
null95 <- apply(null, 1, quantile, 0.95)
nf <- which(observed <= null95)[1] - 1
if (is.na(nf)) nf <- ncol(e)
if (nf < 1) stop("平行分析未支持因子，需检查原始输入")
efa <- fa(r, n.obs = nrow(e), nfactors = nf, fm = "minres", rotate = "oblimin", max.iter = 1000)
loading <- unclass(efa$loadings)
max_loading <- apply(abs(loading), 1, max)
selected9 <- names(max_loading)[max_loading >= 0.4]
save_table(data.frame(variable = rownames(loading), loading, max_loading = max_loading, uniqueness = efa$uniquenesses,
  selected = max_loading >= 0.4), folder, "EFA_loadings.csv")
save_table(data.frame(nfactors = nf, KMO = KMO(r)$MSA, min_uniqueness = min(efa$uniquenesses)), folder,
  "EFA_diagnostics.csv")
save_table(data.frame(factor = seq_along(observed), observed, null95), folder, "parallel_analysis.csv")
save_table(data.frame(variable = selected9), folder, "selected9.csv")
stopifnot(setequal(selected9, cfg$selected9))
saveRDS(list(pca = pca, efa = efa, selected9 = selected9), file.path(folder, "selection_models.rds"))

