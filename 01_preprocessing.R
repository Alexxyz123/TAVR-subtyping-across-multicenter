# Figure1A：训练供体KNN插补与训练参数标准化。 可选模块：从数值清洗表复算既有训练供体
# KNN。默认分析直接读各模块的固定快照。 不重新随机拆分；患者 ID、训练/验证归属已锁定。
source("scripts/00_functions.R", encoding = "UTF-8")
d <- read_input("00_preprocessing.xlsx", "raw_numeric")
p <- read_input("00_preprocessing.xlsx", "protected_cells")
reference <- read_input("00_preprocessing.xlsx", "prepared_snapshot")
folder <- out_dir("01_preprocessing")
stopifnot(identical(d$patient_id, p$patient_id), sum(d$dataset == "training") == 982)
variables <- setdiff(names(d), c("patient_id", "dataset"))
x <- as.matrix(d[, variables])
storage.mode(x) <- "double"
protected <- as.matrix(p[, variables])
storage.mode(protected) <- "logical"
protected[is.na(protected)] <- FALSE
a <- x
a[protected] <- NA
training <- d$dataset == "training"
mu <- colMeans(a[training, , drop = FALSE], na.rm = TRUE)
sdv <- apply(a[training, , drop = FALSE], 2, sd, na.rm = TRUE)
sdv[!is.finite(sdv) | sdv == 0] <- 1
z <- sweep(sweep(a, 2, mu, "-"), 2, sdv, "/")
post <- c("predilatation", "prosthetic_valve_type", "prosthetic_valve_count", "postdilatation", "postop_vmax",
  "postop_ar_grade_revised", "new_pacemaker", "major_stroke", "life_threatening_or_major_bleeding",
  "stage3_acute_kidney_injury", "postop_length_of_stay_days", "hospital_length_of_stay_days")
distance_vars <- setdiff(variables, post)
distance_vars <- distance_vars[apply(a[training, distance_vars, drop = FALSE], 2, sd, na.rm = TRUE) >
  0]
donors <- which(training & complete.cases(a))
stopifnot(length(donors) == 385)
y <- x
for (i in which(!complete.cases(x))) {
  use <- distance_vars[is.finite(z[i, distance_vars])]
  delta <- sweep(z[donors, use, drop = FALSE], 2, z[i, use], "-")
  distance <- sqrt(rowSums(delta^2))
  nearest <- order(distance, seq_along(distance))[1:10]
  donor_rows <- donors[nearest]
  weights <- exp(-(distance[nearest] - min(distance[nearest])))
  weights <- weights/sum(weights)
  for (v in variables[is.na(x[i, ])]) {
    values <- x[donor_rows, v]
    if (v %in% cfg$categorical) {
      levels <- sort(unique(values))
      votes <- vapply(levels, function(k) sum(weights[values == k]), numeric(1))
      y[i, v] <- levels[which.max(votes)]
    } else y[i, v] <- sum(weights * values)
  }
}
# 与原流程相同：组成指标插补后重新计算派生量。
y <- as.data.frame(y)
y$bmi <- y$weight_kg/y$height_m^2
y$bsa_mosteller_m2 <- sqrt(y$height_m * 100 * y$weight_kg/3600)
dd <- y$preop_lvedd_processed_mm/10
iv <- y$preop_ivs_processed_mm/10
pw <- y$preop_lvpw_processed_mm/10
y$lv_mass_g <- 0.8 * 1.04 * ((dd + iv + pw)^3 - dd^3) + 0.6
y$lv_mass_index_g_m2 <- y$lv_mass_g/y$bsa_mosteller_m2
result <- cbind(d[, c("patient_id", "dataset")], y)
ref <- reference[match(result$patient_id, reference$patient_id), ]
error <- vapply(variables, function(v) max(abs(result[[v]] - ref[[v]]), na.rm = TRUE), numeric(1))
save_table(data.frame(variable = variables, max_abs_error = error), folder, "snapshot_comparison.csv")
save_table(result, folder, "recomputed_imputed_data.csv")
# 原流程是一次确定性插补，不是多重插补。结果不会覆盖固定 Excel。


# 下面筛选模块从本步骤生成的插补数据继续，不读取预先筛好的九变量结果。
saveRDS(result, file.path(folder, "prepared_data.rds"))
