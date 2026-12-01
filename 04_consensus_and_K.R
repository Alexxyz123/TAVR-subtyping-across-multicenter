# SuppFigure1–2：从患者数据计算共识矩阵、Jaccard、CDF和方法间ARI，不读取旧分析结果。
# 默认从患者变量计算100次共识重采样，耗时较长。
# 与原实现一样：固定预处理/变量，80%、90%、100%无放回抽样，再重拟合。
source("scripts/00_functions.R", encoding = "UTF-8")
library(kamila)
library(clustMixType)
library(uwot)
library(mclust)
folder <- out_dir("04_consensus_and_K")
d <- readRDS("results/01_preprocessing/prepared_data.rds")
d <- d[d$dataset == "training", ]
continuous <- setdiff(cfg$selected9, cfg$categorical)
categorical <- intersect(cfg$selected9, cfg$categorical)
X <- as.data.frame(scale(d[, continuous]))
C <- as.data.frame(lapply(d[, categorical], factor))
Z <- cbind(X, C)
M <- cbind(X, d[, categorical])
N <- nrow(d)
settings <- rbind(data.frame(method = "KAMILA", parameter = 0, original_config = 1), data.frame(method = "kprototype",
  parameter = c(10, 20, 50), original_config = 4:6), data.frame(method = "kUMAP", parameter = c(50,
  100, 200, 300), original_config = 7:10))
B <- if (exists("consensus_replicates")) consensus_replicates else 100L
all_summary <- list()
all_labels <- list()
all_jaccard <- list()
all_delta <- list()
# 可设置consensus_methods、consensus_pitems仅做小规模检查，须与正式100次结果区别。
if (exists("consensus_methods")) settings <- settings[settings$method %in% consensus_methods, ]
pitems <- if (exists("consensus_pitems")) consensus_pitems else c(1, 0.9, 0.8)
for (pitem in pitems) for (i in seq_len(nrow(settings))) {
  method <- settings$method[i]
  parameter <- settings$parameter[i]
  original_job <- settings$original_config[i] + 10 * (match(pitem, c(1, 0.9, 0.8)) - 1)
  counts <- matrix(0, N, N)
  numerator <- lapply(2:7, function(k) matrix(0, N, N))
  memberships <- list()
  success <- 0L
  for (b in seq_len(B)) {
    set.seed(20271007 + 1000 * match(pitem, c(1, 0.9, 0.8)) + b)
    ids <- sort(sample.int(N, floor(N * pitem)))
    if (method == "kUMAP") {
      set.seed(20272000 + original_job * 1000 + b)
      embedding <- umap(M[ids, ], metric = list(euclidean = continuous, hamming = categorical),
        n_neighbors = parameter, n_components = 2, min_dist = 0.1, n_epochs = 300, n_threads = 1,
        n_sgd_threads = 1)
    }
    fits <- list()
    for (k in 2:7) {
      set.seed(20273000 + original_job * 10000 + b * 10 + k)
      g <- tryCatch({
        if (method == "KAMILA")
          kamila(X[ids, ], C[ids, ], numClust = k, numInit = 10, maxIter = 100)$finalMemb else if (method == "kprototype")
          kproto(Z[ids, ], k = k, lambda = parameter, nstart = 10, iter.max = 100, verbose = FALSE)$cluster else kmeans(embedding, k, nstart = 50, iter.max = 100)$cluster
      }, error = function(e) NULL)
      if (!is.null(g) && length(unique(g)) == k)
        fits[[as.character(k)]] <- g
    }
    if (length(fits) != 6)
      next  # 各K使用相同成功重采样分母。
    success <- success + 1L
    counts[ids, ids] <- counts[ids, ids] + 1
    memberships[[success]] <- list(ids = ids, fits = fits)
    for (k in 2:7) numerator[[k - 1]][ids, ids] <- numerator[[k - 1]][ids, ids] + outer(fits[[as.character(k)]],
      fits[[as.character(k)]], "==")
    message(method, " parameter=", parameter, " pItem=", pitem, " replicate=", b, "/", B)
  }
  if (success == 0)
    stop("No successful resamples")
  previous_area <- NA_real_
  for (k in 2:7) {
    cc <- numerator[[k - 1]]/counts
    diag(cc) <- 1
    if (anyNA(cc))
      stop("患者对未共同入样；增加重采样次数，不能把NA填0")
    group <- cutree(hclust(as.dist(1 - cc), method = "average"), k = k)
    size <- tabulate(group, k)
    within <- vapply(1:k, function(cl) {
      ids <- which(group == cl)
      m <- cc[ids, ids]
      if (length(ids) < 2)
        NA_real_ else mean(m[upper.tri(m)])
    }, numeric(1))
    score <- weighted.mean(within[is.finite(within)], size[is.finite(within)])
    all_summary[[length(all_summary) + 1]] <- data.frame(method, parameter, pitem, k, replicates = B,
      successful_replicates = success, consensus = score)
    all_labels[[length(all_labels) + 1]] <- data.frame(patient_id = d$patient_id, method, parameter,
      pitem, k, cluster = group)
    pairvalues <- cc[upper.tri(cc)]
    grid <- seq(0, 1, length.out = 1001)
    cdf <- vapply(grid, function(t) mean(pairvalues <= t), numeric(1))
    area <- sum(diff(grid) * (head(cdf, -1) + tail(cdf, -1))/2)
    all_delta[[length(all_delta) + 1]] <- data.frame(method, parameter, pitem, k, CDF_area = area,
      delta_area = if (k == 2)
        area else (area - previous_area)/previous_area)
    previous_area <- area
    for (b in seq_along(memberships)) for (cl in 1:k) {
      ids <- memberships[[b]]$ids
      g <- memberships[[b]]$fits[[as.character(k)]]
      ref <- group[ids] == cl
      jaccard <- max(vapply(1:k, function(h) sum(ref & g == h)/sum(ref | g == h), numeric(1)))
      all_jaccard[[length(all_jaccard) + 1]] <- data.frame(method, parameter, pitem, k, replicate = b,
        cluster = cl, jaccard)
    }
  }
}
summary <- do.call(rbind, all_summary)
labels <- do.call(rbind, all_labels)
save_table(summary, folder, "new_consensus.csv")
save_table(labels, folder, "new_consensus_labels.csv")
save_table(do.call(rbind, all_delta), folder, "new_delta_area.csv")
save_table(do.call(rbind, all_jaccard), folder, "new_Jaccard.csv")
ari <- list()
for (k in 2:5) {
  a <- labels[labels$k == k, ]
  a$condition <- paste(a$method, a$parameter, a$pitem)
  conditions <- unique(a$condition)
  for (r in conditions) for (c in conditions) {
    row <- a[a$condition == r, ]
    col <- a[a$condition == c, ]
    col <- col[match(row$patient_id, col$patient_id), ]
    ari[[length(ari) + 1]] <- data.frame(k, row_condition = r, col_condition = c, ARI = adjustedRandIndex(row$cluster,
      col$cluster))
  }
}
save_table(do.call(rbind, ari), folder, "new_pairwise_ARI.csv")
