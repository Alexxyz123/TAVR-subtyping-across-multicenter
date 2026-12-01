# Figure4：外部验证；输入为保存的多重插补数据而非已经计算的模型结果。
Sys.setlocale("LC_CTYPE", ".UTF-8")
library(ggplot2)
library(ggrepel)
library(jsonlite)
library(grid)
root <- normalizePath(getwd(), winslash = "/")
out <- file.path(root, "figures/Figure4")
dir.create(out, showWarnings = FALSE)
d <- read.csv("data/CARRY/pooled_857_patients.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
sets <- readRDS("data/CARRY/completed_all857.rds")
z <- sets[[1]][match(d$patient_id, sets[[1]]$patient_id), ]
stopifnot(identical(z$patient_id, d$patient_id), nrow(d) == 857, !anyDuplicated(d$patient_id))
par <- fromJSON(file.path(root, "models/classifier_parameters.json"))
pca <- readRDS(file.path(root, "models/PCA_training.rds"))
features <- rownames(pca$rotation)
x <- as.matrix(z[, features])
stopifnot(!anyNA(x))
x <- sweep(sweep(x, 2, unlist(par$training_means[features]), "-"), 2, unlist(par$training_sd[features]),
  "/")
sc <- predict(pca, x)
sgn <- c(ifelse(pca$rotation["bmi", 1] < 0, -1, 1), ifelse(pca$rotation["preop_lvef", 2] < 0, -1, 1))
v <- 100 * pca$sdev^2/sum(pca$sdev^2)
scores <- data.frame(patient_id = d$patient_id, cohort = d$cohort, cluster = factor(d$cluster_imputed,
  levels = c("C1", "C2", "C3")), PC1 = sc[, 1] * sgn[1], PC2 = sc[, 2] * sgn[2])
corr <- sweep(sweep(pca$rotation[, 1:2], 2, pca$sdev[1:2], "*"), 2, sgn, "*")
nm <- c(age_years = "Age", aortic_regurgitation_grade_revised = "AR grade", bicuspid_aortic_valve = "Bicuspid aortic valve",
  bmi = "BMI", diabetes_mellitus = "Diabetes", egfr_ckd_epi_creatinine = "eGFR", hypertension_discharge_diagnosis = "Hypertension",
  mitral_regurgitation_grade_revised = "MR grade", preop_lvef = "LVEF")
load <- data.frame(variable = features, label = unname(nm[features]), x = 3 * corr[, 1], y = 3 * corr[,
  2])
cols <- c(C1 = "#f6dbd0", C2 = "#4695be", C3 = "#b85441")
xl <- range(c(scores$PC1, load$x))
yl <- range(c(scores$PC2, load$y))
xl <- xl + c(-0.6, 0.9)
yl <- yl + c(-0.6, 0.6)
tables <- list()
for (co in "Combined") {
  a <- scores
  title <- "CARRY I + II"
  counts <- as.data.frame(table(a$cluster))
  names(counts) <- c("cluster", "n")
  counts$percent <- 100 * counts$n/sum(counts$n)
  counts$cohort <- title
  tables[[co]] <- counts
  g <- ggplot(a, aes(PC1, PC2)) + geom_hline(yintercept = 0, linetype = "dashed", colour = "#999999",
    linewidth = 0.28) + geom_vline(xintercept = 0, linetype = "dashed", colour = "#999999", linewidth = 0.28) +
    geom_point(aes(colour = cluster, shape = cluster), size = 1.25, alpha = 1) + stat_ellipse(aes(colour = cluster),
    type = "norm", level = 0.68, linewidth = 0.5, show.legend = FALSE) + geom_segment(data = load,
    aes(x = 0, y = 0, xend = x, yend = y), inherit.aes = FALSE, colour = "#525252", linewidth = 0.35,
    arrow = arrow(length = unit(0.12, "cm"), type = "closed")) + geom_text_repel(data = load, aes(x = x,
    y = y, label = label), inherit.aes = FALSE, seed = 20261021, size = 4.2, box.padding = 0.35,
    max.overlaps = Inf, min.segment.length = 0, colour = "#262626") + scale_colour_manual(values = cols,
    name = "Subtypes") + scale_shape_manual(values = c(C1 = 16, C2 = 17, C3 = 15), name = "Subtypes") +
    coord_equal(xlim = xl, ylim = yl, clip = "off") + labs(title = title, x = sprintf("PC1 (%.1f%%)",
    v[1]), y = sprintf("PC2 (%.1f%%)", v[2])) + theme_classic(base_size = 15, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.3), panel.border = element_rect(fill = NA, colour = "#777777",
      linewidth = 0.3), axis.text = element_text(colour = "black", size = 12), plot.title = element_text(hjust = 0.5,
      size = 18, face = "plain"), legend.position = "inside", legend.position.inside = c(0.025,
      0.98), legend.justification = c(0, 1), legend.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(12, 20, 12, 12))
  pie <- ggplot(counts, aes(x = 1, y = n, fill = cluster)) + geom_col(width = 1, colour = NA) + coord_polar(theta = "y",
    start = 0) + geom_text(aes(label = sprintf("%s\n%.1f%%", cluster, percent)), position = position_stack(vjust = 0.5),
    family = "Arial", size = 5) + scale_fill_manual(values = cols) + scale_x_continuous(limits = c(0.5,
    1.5), expand = c(0, 0)) + theme_void(base_family = "Arial") + labs(title = title, subtitle = paste0("n = ",
    nrow(a))) + theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 18,
    face = "plain"), plot.subtitle = element_text(hjust = 0.5, size = 14), plot.margin = margin(15,
    10, 15, 10))
  draw <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(0.64, 0.36), "null"))))
    print(g, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(pie, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
    popViewport()
  }
  prefix <- "06_7_CARRY_combined_PCA_subtype_proportions"
  cairo_pdf(file.path(out, paste0(prefix, ".pdf")), width = 11.5, height = 6.4, family = "Arial")
  draw()
  dev.off()
  png(file.path("results/09_CARRY", paste0(prefix, "_QA.png")), width = 1725, height = 960, res = 150,
    type = "cairo")
  draw()
  dev.off()
}
write.csv(scores, "results/09_CARRY/PCA_scores.csv", row.names = FALSE)
write.csv(load, "results/09_CARRY/PCA_loadings.csv", row.names = FALSE)
write.csv(do.call(rbind, tables), "results/09_CARRY/subtype_proportions.csv", row.names = FALSE)
write.csv(data.frame(component = paste0("PC", seq_along(v)), training_variance_percent = v), "results/09_CARRY/PCA_variance.csv",
  row.names = FALSE)
capture.output(sessionInfo(), file = "results/09_CARRY/sessionInfo.txt")
cat("CARRY PCA FIGURES COMPLETE\n")
print(do.call(rbind, tables))
print(v[1:2])
