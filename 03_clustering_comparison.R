# Figure1A / SuppFigure1：从九项临床变量重新拟合三类聚类方法及参数网格。
# 重拟合三种方法；固定标签用于后续模块，不用新随机标签覆盖发表结果。
source("scripts/00_functions.R", encoding = "UTF-8")
library(kamila)
library(clustMixType)
library(uwot)
library(cluster)
library(mclust)
d <- readRDS("results/01_preprocessing/prepared_data.rds")
# 论文固定标签仅用于ARI核对，不作为聚类输入。
reference <- read_input("02_model_selection.xlsx")
d$cluster <- reference$cluster[match(d$patient_id, reference$patient_id)]
folder <- out_dir("03_clustering_comparison")
tr <- which(d$dataset == "training")
va <- which(d$dataset == "validation")
continuous <- setdiff(cfg$selected9, cfg$categorical)
categorical <- intersect(cfg$selected9, cfg$categorical)
mu <- colMeans(d[tr, continuous])
sdv <- vapply(d[tr, continuous], sd, numeric(1))
X <- as.data.frame(sweep(sweep(as.matrix(d[, continuous]), 2, mu, "-"), 2, sdv, "/"))
C <- as.data.frame(lapply(d[, categorical], function(v) factor(v, levels = sort(unique(v[tr])))))
Z <- cbind(X, C)
M <- cbind(X, d[, categorical])
nearest <- function(x, centers) {
  dist <- outer(rowSums(x^2), rowSums(centers^2), "+") - 2 * tcrossprod(x, centers)
  max.col(-dist, ties.method = "first")
}
mixed_distance <- function(ids) {
  a <- matrix(0, length(ids), length(ids))
  for (v in continuous) a <- a + abs(outer(X[ids, v], X[ids, v], "-"))/diff(range(X[tr, v]))
  for (v in categorical) a <- a + outer(as.character(C[ids, v]), as.character(C[ids, v]), "!=")
  as.dist(a/length(cfg$selected9))
}
D <- mixed_distance(tr)
# 展示版本排除lambda=0.01和1；原始全网格保存在reference_code中。
settings <- rbind(data.frame(method = "KAMILA", parameter = 0), data.frame(method = "kprototype", parameter = c(10,
  20, 50)), data.frame(method = "kUMAP", parameter = c(50, 100, 200, 300)))
if (exists("model_methods")) settings <- settings[settings$method %in% model_methods, ]
metrics <- list()
assignments <- d[, c("patient_id", "dataset", "cluster")]
for (i in seq_len(nrow(settings))) {
  method <- settings$method[i]
  parameter <- settings$parameter[i]
  if (method == "kUMAP") {
    set.seed(20261020 + parameter)
    u <- umap(M[tr, ], metric = list(euclidean = continuous, hamming = categorical), n_neighbors = parameter,
      n_components = 2, min_dist = 0.1, n_epochs = 300, ret_model = TRUE, n_threads = 1, n_sgd_threads = 1,
      verbose = FALSE)
    set.seed(20261021)
    uv <- umap_transform(M[va, ], u, n_threads = 1, n_sgd_threads = 1)
  }
  for (k in 2:6) {
    set.seed(20261100 + k)
    if (method == "KAMILA") {
      fit <- kamila(X[tr, ], C[tr, ], numClust = k, numInit = 50, maxIter = 100)
      gt <- fit$finalMemb
      gv <- classifyKamila(fit, list(X[va, ], C[va, ]))
    } else if (method == "kprototype") {
      fit <- kproto(Z[tr, ], k = k, lambda = parameter, nstart = 50, iter.max = 100, verbose = FALSE)
      gt <- fit$cluster
      centers <- as.matrix(fit$centers[, continuous])
      dd <- outer(rowSums(as.matrix(X[va, ])^2), rowSums(centers^2), "+") - 2 * tcrossprod(as.matrix(X[va,
        ]), centers)
      for (v in categorical) dd <- dd + parameter * outer(as.character(C[va, v]), as.character(fit$centers[,
        v]), "!=")
      gv <- max.col(-dd, ties.method = "first")
    } else {
      fit <- kmeans(u$embedding, k, nstart = 50, iter.max = 100)
      gt <- fit$cluster
      gv <- nearest(uv, fit$centers)
    }
    key <- paste(method, parameter, k, sep = "_")
    assignments[[key]] <- integer(nrow(d))
    assignments[tr, key] <- gt
    assignments[va, key] <- gv
    metrics[[key]] <- data.frame(method, parameter, k, train_silhouette = mean(silhouette(gt, D)[,
      3]), minimum_train = min(tabulate(gt, k)), ARI_to_fixed_K3 = if (k == 3)
      adjustedRandIndex(gt, d$cluster[tr]) else NA_real_)
    # 训练glmnet与分类结果只负责复现KAMILA标签，不预测死亡。
    message(key, " fitted")
  }
}
save_table(do.call(rbind, metrics), folder, "model_metrics.csv")
save_table(assignments, folder, "new_assignments.csv")

# 综合稳定性、群大小和临床解释采用KAMILA K=3；不是单一指标自动寻优。
# 04脚本计算各K的共识诊断；新标签独立保存，后续论文分析使用已确认的固定标签。
chosen_method <- "KAMILA"
chosen_K <- 3L
new_labels <- assignments[, c("patient_id", "dataset", "KAMILA_0_3")]
names(new_labels)[3] <- "new_cluster"
save_table(new_labels, folder, "chosen_KAMILA_K3_labels.csv")
