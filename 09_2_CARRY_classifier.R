# Figure4：外部验证；输入为保存的多重插补数据而非已经计算的模型结果。
Sys.setlocale("LC_CTYPE", ".UTF-8")
library(kamila)
library(jsonlite)
library(ggplot2)
library(grid)
root <- normalizePath(getwd(), winslash = "/")
out <- file.path(root, "figures/Figure4")
d <- read.csv("data/CARRY/pooled_857_patients.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
sets <- readRDS("data/CARRY/completed_all857.rds")
f <- readRDS(file.path(root, "models/S025_KAMILA_0_3.rds"))
par <- fromJSON(file.path(root, "models/classifier_parameters.json"))
stopifnot(all(f$map[classifyKamila(f$fit, list(f$fit$input$conVar, f$fit$input$catFactor))] == f$map[f$fit$finalMemb]))
roc <- function(response, predictor, ...) {
  o <- order(predictor, decreasing = TRUE)
  y <- response[o]
  s <- predictor[o]
  ends <- c(which(diff(s) != 0), length(s))
  tp <- c(0, cumsum(y)[ends])
  fp <- c(0, cumsum(1 - y)[ends])
  np <- sum(y)
  nn <- sum(1 - y)
  list(specificities = 1 - fp/nn, sensitivities = tp/np, area = (sum(rank(predictor)[response == 1]) -
    np * (np + 1)/2)/(np * nn))
}
auc <- function(r) r$area
classes <- c("C1", "C2", "C3")
features <- par$features
bet <- sapply(classes, function(g) unlist(par$normalized_beta[[g]][features]))
inter <- unlist(par$normalized_intercepts[classes])
metrics <- list()
patients <- list()
plots <- list()
matrices <- list()
for (k in seq_along(sets)) {
  z <- sets[[k]][match(d$patient_id, sets[[k]]$patient_id), ]
  stopifnot(identical(z$patient_id, d$patient_id))
  x <- sweep(sweep(as.matrix(z[, features]), 2, unlist(par$training_means[features]), "-"), 2, unlist(par$training_sd[features]),
    "/")
  eta <- sweep(x %*% bet, 2, inter, "+")
  prob <- exp(eta - apply(eta, 1, max))
  prob <- prob/rowSums(prob)
  pred <- classes[max.col(prob, ties.method = "first")]
  z$aortic_valve_leaflet_type <- ifelse(z$bicuspid_aortic_valve == 1, 2, 3)
  xc <- as.data.frame(sweep(sweep(as.matrix(z[, f$continuous]), 2, f$train_mean[f$continuous], "-"),
    2, f$train_sd[f$continuous], "/"))
  ca <- as.data.frame(lapply(f$categorical, function(v) factor(z[[v]], levels = f$categorical_levels[[v]])))
  names(ca) <- f$categorical
  stopifnot(!anyNA(xc), !anyNA(ca), all(abs(rowSums(prob) - 1) < 1e-10))
  ref <- classes[f$map[classifyKamila(f$fit, list(xc, ca))]]
  patients[[k]] <- data.frame(patient_id = d$patient_id, cohort = d$cohort, imputation = k, reference_KAMILA = ref,
    predicted_formula = pred, prob)
  for (co in "Combined") {
    ix <- rep(TRUE, nrow(d))
    tab <- table(factor(ref[ix], levels = classes), factor(pred[ix], levels = classes))
    rec <- diag(tab)/rowSums(tab)
    prec <- diag(tab)/colSums(tab)
    f1 <- 2 * diag(tab)/(rowSums(tab) + colSums(tab))
    acc <- sum(diag(tab))/sum(tab)
    aucs <- sapply(classes, function(g) as.numeric(auc(roc(as.integer(ref[ix] == g), prob[ix, g],
      levels = c(0, 1), direction = "<", quiet = TRUE))))
    metrics[[length(metrics) + 1]] <- data.frame(cohort = co, imputation = k, n = sum(ix), accuracy = acc,
      macro_F1 = mean(f1), AUC_C1 = aucs[1], AUC_C2 = aucs[2], AUC_C3 = aucs[3])
    if (k != 1)
      next
    title <- "CARRY I + II"
    matrices[[co]] <- tab
    curves <- do.call(rbind, lapply(classes, function(g) {
      r <- roc(as.integer(ref[ix] == g), prob[ix, g], levels = c(0, 1), direction = "<", quiet = TRUE)
      data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities, cluster = g)
    }))
    palette <- c(C1 = "#f6dbd0", C2 = "#4695be", C3 = "#b85441")
    g1 <- ggplot(curves, aes(FPR, TPR, colour = cluster)) + geom_abline(slope = 1, intercept = 0,
      linetype = "longdash", colour = "#bdbdbd", linewidth = 0.3) + geom_path(linewidth = 0.4) +
      scale_colour_manual(values = palette, labels = sprintf("%s  AUC %.3f", classes, aucs), name = NULL) +
      scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%.2f",
        x)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%.2f",
      x)) + coord_fixed() + labs(title = title, x = "1 - Specificity", y = "Sensitivity") + theme_classic(base_size = 13,
      base_family = "Arial") + theme(axis.line = element_line(linewidth = 0.3), axis.text = element_text(colour = "black",
      size = 11), plot.title = element_text(size = 18, hjust = 0.5, face = "plain"), legend.position = "inside",
      legend.position.inside = c(0.97, 0.03), legend.justification = c(1, 0), legend.text = element_text(size = 13),
      plot.margin = margin(12, 12, 12, 12))
    cells <- as.data.frame(tab)
    names(cells) <- c("reference", "predicted", "n")
    cells$pct <- 100 * cells$n/rep(rowSums(tab), 3)
    g2 <- ggplot(cells, aes(predicted, reference, fill = pct)) + geom_tile(colour = "white", linewidth = 0.3) +
      geom_text(aes(label = sprintf("%d\n%.1f%%", n, pct)), family = "Arial", size = 4.6, lineheight = 1.25) +
      scale_y_discrete(limits = rev(classes), expand = c(0, 0)) + scale_x_discrete(expand = c(0,
      0)) + scale_fill_gradient(low = "#f7f3f1", high = "#4695be", limits = c(0, 100), breaks = c(0,
      25, 50, 75, 100), name = "Row %") + coord_fixed() + labs(title = title, x = "Predicted subtype",
      y = "Reference KAMILA subtype", caption = sprintf("Accuracy %.1f%% | Macro F1 %.3f", 100 *
        acc, mean(f1))) + theme_classic(base_size = 13, base_family = "Arial") + theme(axis.line = element_blank(),
      axis.ticks = element_blank(), axis.text = element_text(colour = "black", size = 12), plot.title = element_text(size = 18,
        hjust = 0.5, face = "plain"), plot.caption = element_text(size = 12, hjust = 0.5), legend.key.height = unit(13,
        "mm"), plot.margin = margin(12, 12, 12, 12))
    draw <- function() {
      grid.newpage()
      pushViewport(viewport(layout = grid.layout(1, 2)))
      print(g1, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
      print(g2, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
      popViewport()
    }
    name <- "06_8_CARRY_combined_ROC_KAMILA_agreement"
    cairo_pdf(file.path(out, paste0(name, ".pdf")), width = 10, height = 5.1, family = "Arial")
    draw()
    dev.off()
    write.csv(cells, file.path("results/09_CARRY", paste0(co, "_confusion.csv")), row.names = FALSE)
  }
}
m <- do.call(rbind, metrics)
write.csv(m, "results/09_CARRY/metrics_20_imputations.csv", row.names = FALSE)
write.csv(do.call(rbind, patients), "results/09_CARRY/patient_predictions.csv", row.names = FALSE)
print(m[m$imputation == 1, ])
print(matrices)
cat("FROZEN KAMILA AGREEMENT COMPLETE\n")

