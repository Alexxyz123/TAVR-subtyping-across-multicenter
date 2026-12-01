# 中文：仅使用训练集完整病例作供体。English: use complete training rows as donors.
impute_from_training <- function(x, training, categorical, k = 10) {
  if (all(is.finite(as.matrix(x)))) return(x)
  donors <- training[complete.cases(training), , drop = FALSE]
  if (!nrow(donors)) stop("No complete training donors")
  spread <- vapply(training, sd, numeric(1), na.rm = TRUE)
  usable <- names(spread)[is.finite(spread) & spread > 0]
  for (i in which(!complete.cases(x))) {
    observed <- usable[!is.na(x[i, usable, drop = TRUE])]
    if (!length(observed)) stop("No observed predictors for donor matching")
    delta <- sweep(as.matrix(donors[, observed, drop = FALSE]), 2,
                   as.numeric(x[i, observed]), "-")
    distance <- sqrt(rowSums(sweep(delta, 2, spread[observed], "/")^2))
    nearest <- head(order(distance), k)
    weights <- exp(-(distance[nearest] - min(distance[nearest])))
    weights <- weights / sum(weights)
    for (v in names(x)[is.na(x[i, ])]) {
      values <- donors[nearest, v]
      if (v %in% categorical) {
        votes <- tapply(weights, values, sum)
        x[i, v] <- as.numeric(names(votes)[which.max(votes)])
      } else {
        x[i, v] <- sum(weights * values)
      }
    }
  }
  x
}
