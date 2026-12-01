# 所有模块共用的少量函数；主分析步骤写在各模块中。
if (.Platform$OS.type == "windows") suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8"))
if (dir.exists("R_library")) .libPaths(c(normalizePath("R_library"), .libPaths()))
root <- getwd()
if (!file.exists("data/config.json")) stop("请先把工作目录设为本代码包根目录")
cfg <- jsonlite::fromJSON("data/config.json")
read_input <- function(file, sheet = "data") {
  d <- as.data.frame(readxl::read_excel(file.path("data", file), sheet = sheet, na = c("", "NA"), .name_repair = "minimal"))
  idcols <- intersect(c("patient_id", "metabolite_id", "remote_id"), names(d))
  for (v in idcols) d[[v]] <- as.character(d[[v]])
  d
}
out_dir <- function(module) {
  p <- file.path("results", module)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}
save_table <- function(d, folder, name) write.csv(d, file.path(folder, name), row.names = FALSE, na = "")
cluster_factor <- function(x, reference = FALSE) {
  factor(paste0("C", as.integer(x)), levels = if (reference)
    c("C2", "C1", "C3") else c("C1", "C2", "C3"))
}
palette <- c(C1 = "#f6dbd0", C2 = "#4695be", C3 = "#b85441")
cox_table <- function(fit) {
  s <- summary(fit)
  data.frame(term = rownames(s$coefficients), HR = s$conf.int[, "exp(coef)"], lower = s$conf.int[,
    "lower .95"], upper = s$conf.int[, "upper .95"], p = s$coefficients[, "Pr(>|z|)"], row.names = NULL)
}
analysis_theme <- function() ggplot2::theme_classic(base_size = 14, base_family = "Arial") + ggplot2::theme(axis.line = ggplot2::element_line(linewidth = 0.3),
  axis.text = ggplot2::element_text(colour = "black"))


# 将实际筛选出的变量传给后续聚类，不把已筛选结果作为聚类输入。
if (file.exists("results/01_variable_selection/selected9.csv")) {
  cfg$selected9 <- read.csv("results/01_variable_selection/selected9.csv")$variable
}

# 数据分析与绘图结果均由本包脚本生成；不读取上一次分析的统计表。
read_result <- function(module, name) {
  path <- file.path("results", module, name)
  if (!file.exists(path))
    stop("请先运行对应分析模块：", path)
  read.csv(path, check.names = FALSE)
}

save_panel <- function(plot, figure, name, width = 8, height = 6) {
  folder <- file.path("figures", figure)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(folder, paste0(name, ".pdf")), plot, width = width, height = height, device = grDevices::cairo_pdf,
    bg = "white", limitsize = FALSE)
}

# 九项变量在图中的显示名称，不改变原数据列名或编码。
labels9 <- c(bmi = "BMI", age_years = "Age", diabetes_mellitus = "Diabetes", aortic_valve_leaflet_type = "Aortic valve morphology",
  hypertension_discharge_diagnosis = "Hypertension", aortic_regurgitation_grade_revised = "Aortic regurgitation",
  mitral_regurgitation_grade_revised = "Mitral regurgitation", preop_lvef = "LVEF", egfr_ckd_epi_creatinine = "eGFR")
