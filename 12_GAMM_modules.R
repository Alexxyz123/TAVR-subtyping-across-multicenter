# SuppFigure6A：从纵向矩阵拟合GAMM并对预测轨迹进行K-means；名义P<0.05，固定K=3。
# 
# 静脉血纵向代谢组：GAMM拟合 + 轨迹聚类
# 时间点：基线、术后0.5 h、1 d、3 d、7 d
#
# 方法概述：
# 1. 从Excel中读取代谢物矩阵和样本注释；
# 2. 仅保留peripheral vein及指定的5个时间点；
# 3. 技术重复先取均值；
# 4. 每个代谢物拟合：标准化丰度 ~ 时间平滑项 + 受试者随机截距；
# 5. 对GAMM估计的群体平均轨迹进行K-means聚类。
#
# mgcv::gam() 中加入 s(subject_id, bs = "re") 后即为GAMM。
# 不建议在分析脚本中清空全局环境；请在干净的 R session 中运行本脚本。
INPUT_FILE <- "data/longitudinal/metabolomics.xlsx"
OUTPUT_DIR <- "results/12_GAMM"

# 建议仅使用“gold_standard_recommended = 是”的代谢物
ONLY_GOLD_STANDARD <- TRUE

# 缺失率过滤阈值；0.20表示代谢物最多允许20%的样本缺失
MAX_MISSING_RATE <- 0.20

# 用log1p(小时)作为GAMM时间变量，使0.5 h与后期时间点均可分辨
USE_LOG_TIME <- TRUE

# 用于进入聚类的轨迹筛选条件
FDR_CUTOFF <- 0.05
MIN_TRAJECTORY_AMPLITUDE <- 0.50  # 拟合Z值最大值-最小值

# 固定分为3类；轮廓系数仅作为参考，不覆盖手动设置。
# 注意：N_CLUSTER是聚类数，与GAMM平滑项的k=4不是同一参数。
N_CLUSTER <- 3L
MAX_K <- 10
RANDOM_SEED <- 20260829

# ------------------------ 1. 加载包与创建输出目录 -----------------

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ggplot2)
library(mgcv)
library(cluster)
library(readr)


dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(RANDOM_SEED)

# -------------------------- 2. 读取数据 ---------------------------
met_raw <- read_excel(INPUT_FILE, sheet = "Metabolites_Samples")
meta_raw <- read_excel(INPUT_FILE, sheet = "Sample_Metadata_Followup")

required_met_cols <- c("metabolite_id", "metabolite_name", "metabolite_class", "gold_standard_recommended")
required_meta_cols <- c("sample_id", "original_sample_id", "patient_id", "blood_source",
                        "standardized_timepoint", "hours_from_procedure")
missing_met_cols <- setdiff(required_met_cols, names(met_raw))
missing_meta_cols <- setdiff(required_meta_cols, names(meta_raw))

time_key <- tibble(
  time_label = c("基线", "术后0.5小时", "术后1天", "术后3天", "术后7天"),
  time_hour  = c(0, 0.5, 24, 72, 168),
  time_index = 0:4
)

# 默认使用元数据中的patient_id；同时从original_sample_id提取编号，仅用于质控。
# 不在代码中静默“修正”patient_id，避免把命名规则误当成真实患者ID。
meta <- meta_raw %>%
  transmute(
    sample_id = as.character(`sample_id`),
    original_sample_id = as.character(`original_sample_id`),
    subject_id_recorded = as.character(`patient_id`),
    subject_id_from_name = str_extract(original_sample_id, "^[0-9]+"),
    subject_id = subject_id_recorded,
    source = as.character(`blood_source`),
    time_label = as.character(`standardized_timepoint`),
    time_hour_recorded = as.numeric(`hours_from_procedure`)
  ) %>%
  inner_join(time_key, by = "time_label") %>%
  filter(source == "peripheral vein")

id_mismatch <- meta %>%
  filter(!is.na(subject_id_from_name), subject_id_from_name != subject_id_recorded) %>%
  distinct(original_sample_id, subject_id_recorded, subject_id_from_name)


# 按样本注释中的sample_id识别丰度列，不依赖注释列的位置或数量。
all_sample_cols <- intersect(names(met_raw), as.character(meta_raw$sample_id))
annotation_cols <- setdiff(names(met_raw), all_sample_cols)
sample_cols <- intersect(names(met_raw), meta$sample_id)

met_selected <- met_raw

long_raw <- met_selected %>%
  select(all_of(annotation_cols), all_of(sample_cols)) %>%
  pivot_longer(cols = all_of(sample_cols),
               names_to = "sample_id", values_to = "abundance") %>%
  transmute(
    metabolite_id = as.character(`metabolite_id`),
    metabolite_name = as.character(`metabolite_name`),
    metabolite_class = as.character(`metabolite_class`),
    sample_id,
    abundance = suppressWarnings(as.numeric(abundance))
  ) %>%
  inner_join(meta, by = "sample_id")

# ------------------------- 3. 数据预处理 --------------------------
# 每个代谢物使用其最小正值的一半作为伪计数，再做log2转换。
# 同一患者同一时间点若有技术重复，则在log2尺度取均值。
long_clean <- long_raw %>%
  group_by(metabolite_id) %>%
  mutate(
    min_positive = suppressWarnings(min(abundance[is.finite(abundance) & abundance > 0],
                                         na.rm = TRUE)),
    min_positive = if_else(is.finite(min_positive), min_positive, 1),
    pseudocount = min_positive / 2,
    log2_abundance = if_else(is.finite(abundance) & abundance >= 0,
                             log2(abundance + pseudocount), NA_real_)
  ) %>%
  ungroup() %>%
  group_by(metabolite_id, metabolite_name, metabolite_class,
           subject_id, time_label, time_hour, time_index) %>%
  summarise(log2_abundance = mean(log2_abundance, na.rm = TRUE),
            n_technical = n(), .groups = "drop") %>%
  mutate(log2_abundance = if_else(is.nan(log2_abundance), NA_real_, log2_abundance))

qc <- long_clean %>%
  group_by(metabolite_id) %>%
  summarise(
    missing_rate = mean(is.na(log2_abundance)),
    abundance_iqr = IQR(log2_abundance, na.rm = TRUE),
    n_observed = sum(!is.na(log2_abundance)),
    n_subjects = n_distinct(subject_id[!is.na(log2_abundance)]),
    .groups = "drop"
  )

keep_ids <- qc %>%
  filter(missing_rate <= MAX_MISSING_RATE,
         is.finite(abundance_iqr), abundance_iqr > 0) %>%
  pull(metabolite_id)

dat <- long_clean %>%
  filter(metabolite_id %in% keep_ids, !is.na(log2_abundance)) %>%
  group_by(metabolite_id) %>%
  mutate(value_z = as.numeric(scale(log2_abundance))) %>%
  ungroup() %>%
  mutate(
    subject_id = factor(subject_id),
    time_model = if (USE_LOG_TIME) log1p(time_hour) else time_index
  )

# -------------------------- 4. 拟合GAMM ---------------------------
prediction_grid <- time_key %>%
  mutate(time_model = if (USE_LOG_TIME) log1p(time_hour) else time_index)

fit_one_metabolite <- function(df) {
  # k=4的时间平滑项至少需要4个不同时间点，同时至少10名受试者。
  if (n_distinct(df$time_index) < 4 || n_distinct(df$subject_id) < 10) return(NULL)

  fit <- tryCatch(
    mgcv::gam(
      value_z ~
        s(time_model, k = 4, bs = "cr") +
        s(subject_id, bs = "re"),
      data = df,
      family = mgcv::scat(link = "identity"),
      method = "REML",
      na.action = na.exclude
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)

  sm <- summary(fit)$s.table
  time_row <- grep("^s\\(time_model\\)", rownames(sm))
  if (length(time_row) != 1) return(NULL)

  # exclude随机效应：预测群体平均时间轨迹
  pred <- predict(fit, newdata = prediction_grid %>%
                    mutate(subject_id = factor(levels(df$subject_id)[1],
                                               levels = levels(df$subject_id))),
                  type = "response", exclude = "s(subject_id)")

  list(
    statistics = tibble(
      metabolite_id = df$metabolite_id[1],
      metabolite_name = df$metabolite_name[1],
      metabolite_class = df$metabolite_class[1],
      edf = unname(sm[time_row, "edf"]),
      p_value = unname(sm[time_row, "p-value"]),
      trajectory_amplitude = max(pred) - min(pred),
      n_observations = nrow(df),
      n_subjects = n_distinct(df$subject_id)
    ),
    prediction = prediction_grid %>%
      transmute(metabolite_id = df$metabolite_id[1],
                metabolite_name = df$metabolite_name[1],
                metabolite_class = df$metabolite_class[1],
                time_label, time_hour, time_index,
                fitted_z = as.numeric(pred))
  )
}

fits <- dat %>%
  group_split(metabolite_id) %>%
  map(fit_one_metabolite) %>%
  compact()


gamm_stats <- map_dfr(fits, "statistics") %>%
  mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  arrange(FDR)
gamm_pred <- map_dfr(fits, "prediction")


# -------------------- 5. 对拟合轨迹进行聚类 -----------------------
cluster_ids <- gamm_stats %>%
  filter(p_value < 0.05) %>%
  pull(metabolite_id)


trajectory_matrix <- gamm_pred %>%
  filter(metabolite_id %in% cluster_ids) %>%
  select(metabolite_id, time_index, fitted_z) %>%
  pivot_wider(names_from = time_index, values_from = fitted_z,
              names_prefix = "T") %>%
  column_to_rownames("metabolite_id") %>%
  as.matrix()

# 对每条拟合曲线再次按行标准化，使聚类主要反映“形状”而非振幅。
trajectory_shape <- t(scale(t(trajectory_matrix)))


n_distinct_shapes <- nrow(unique(as.data.frame(trajectory_shape)))

max_diagnostic_k <- min(MAX_K, nrow(trajectory_shape) - 1L, n_distinct_shapes)
possible_k <- seq.int(2L, max_diagnostic_k)

silhouette_table <- map_dfr(possible_k, function(k) {
  km <- kmeans(trajectory_shape, centers = k, nstart = 100,
               iter.max = 1000)
  sil <- cluster::silhouette(km$cluster, dist(trajectory_shape))
  tibble(k = k, mean_silhouette = mean(sil[, "sil_width"]))
})

best_k <- if (is.null(N_CLUSTER)) {
  silhouette_table$k[which.max(silhouette_table$mean_silhouette)]
} else {
  as.integer(N_CLUSTER)
}
final_km <- kmeans(trajectory_shape, centers = best_k, nstart = 200,
                   iter.max = 1000)

cluster_result <- tibble(
  metabolite_id = names(final_km$cluster),
  cluster = as.integer(final_km$cluster)
) %>%
  left_join(gamm_stats, by = "metabolite_id") %>%
  arrange(cluster, FDR)

cluster_trajectory <- gamm_pred %>%
  filter(metabolite_id %in% cluster_ids) %>%
  left_join(cluster_result %>% select(metabolite_id, cluster),
            by = "metabolite_id")


# -------------------------- 6. 作图 -------------------------------
p_sil <- ggplot(silhouette_table, aes(k, mean_silhouette)) +
  geom_line(linewidth = 0.8, colour = "#2C7FB8") +
  geom_point(size = 2.5, colour = "#2C7FB8") +
  geom_vline(xintercept = best_k, linetype = 2, colour = "#D7301F") +
  scale_x_continuous(breaks = possible_k) +
  theme_classic(base_size = 12) +
  labs(x = "Number of clusters (K)", y = "Mean silhouette width",
       title = paste0("Selection of GAMM trajectory clusters: K = ", best_k))

cluster_summary <- cluster_trajectory %>%
  group_by(cluster, time_label, time_index) %>%
  summarise(mean_fitted_z = mean(fitted_z),
            se = sd(fitted_z) / sqrt(n()), .groups = "drop")

p_cluster <- ggplot() +
  geom_line(data = cluster_trajectory,
            aes(time_index, fitted_z, group = metabolite_id),
            colour = "grey70", alpha = 0.35, linewidth = 0.35) +
  geom_ribbon(data = cluster_summary,
              aes(time_index, ymin = mean_fitted_z - se,
                  ymax = mean_fitted_z + se),
              fill = "#2C7FB8", alpha = 0.20) +
  geom_line(data = cluster_summary,
            aes(time_index, mean_fitted_z),
            colour = "#08589E", linewidth = 1.1) +
  facet_wrap(~cluster, scales = "free_y") +
  scale_x_continuous(breaks = 0:4,
                     labels = c("Baseline", "0.5 h", "1 d", "3 d", "7 d")) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = "GAMM-fitted abundance (Z-score)",
       title = "GAMM trajectory clusters of venous metabolites")
p_cluster

# -------------------- 7. ComplexHeatmap热图 ----------------------
# 热图矩阵使用trajectory_shape：每个代谢物的GAMM拟合轨迹再次按行Z标准化，
# 因此颜色反映该代谢物自身在5个时间点的相对升降，而非代谢物间绝对丰度。


library(ComplexHeatmap)
library(circlize)
library(grid)

heatmap_annotation <- cluster_result %>%
  filter(metabolite_id %in% rownames(trajectory_shape)) %>%
  arrange(cluster, FDR)

heatmap_matrix <- trajectory_shape[
  heatmap_annotation$metabolite_id,
  ,
  drop = FALSE
]
time_axis_labels <- c("Baseline", "0.5 h", "1 d", "3 d", "7 d")
colnames(heatmap_matrix) <- time_axis_labels
stopifnot(identical(rownames(heatmap_matrix), heatmap_annotation$metabolite_id))

metabolite_labels <- make.unique(ifelse(
  is.na(heatmap_annotation$metabolite_name) |
    heatmap_annotation$metabolite_name == "",
  heatmap_annotation$metabolite_id,
  heatmap_annotation$metabolite_name
))
show_metabolite_names <- nrow(heatmap_matrix) <= 80

row_split_factor <- factor(
  as.integer(heatmap_annotation$cluster),
  levels = seq_len(best_k),
  labels = paste0("Module ", seq_len(best_k))
)

# 参考图配色：低值为蓝色，中间为近白色，高值为紫红色。
trajectory_col_fun <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("#3F60B5", "#F7F7F7", "#C23878")
)

# 右侧轨迹面板：灰线为单个代谢物，红线为该Module的平均轨迹。
# anno_block的panel_fun会为每个row_split模块分别绘制一个小面板。
trajectory_panel <- rowAnnotation(
  Pattern = anno_block(
    width = unit(35, "mm"),
    panel_fun = function(index, nm) {
      module_mat <- heatmap_matrix[index, , drop = FALSE]
      module_mean <- colMeans(module_mat, na.rm = TRUE)
      is_bottom_module <- identical(as.character(nm), paste0("Module ", best_k))
      
      x_pos <- seq(0.08, 0.92, length.out = ncol(module_mat))
      y_limit <- c(-2.2, 2.2)
      convert_y <- function(y) {
        y <- pmax(y_limit[1], pmin(y_limit[2], y))
        # The bottom module contains the shared x-axis labels.
        y_bottom <- if (is_bottom_module) 0.28 else 0.15
        y_bottom + (0.80 - y_bottom) * (y - y_limit[1]) / diff(y_limit)
      }
      
      grid.rect(gp = gpar(fill = "white", col = "black", lwd = 0.8))
      
      # 0值参考线
      grid.lines(
        x = unit(c(0.06, 0.94), "npc"),
        y = unit(rep(convert_y(0), 2), "npc"),
        gp = gpar(col = "#E6E6E6", lwd = 0.6)
      )
      
      # 单个代谢物轨迹
      for (i in seq_len(nrow(module_mat))) {
        grid.lines(
          x = unit(x_pos, "npc"),
          y = unit(convert_y(module_mat[i, ]), "npc"),
          gp = gpar(col = "#D3D3D3", lwd = 0.55)
        )
      }
      
      # Module平均轨迹
      grid.lines(
        x = unit(x_pos, "npc"),
        y = unit(convert_y(module_mean), "npc"),
        gp = gpar(col = "#E31A1C", lwd = 2.2)
      )
      
      # Shared x-axis shown under the bottom module, matching the reference layout.
      if (is_bottom_module) {
        for (j in seq_along(x_pos)) {
          grid.lines(
            x = unit(rep(x_pos[j], 2), "npc"),
            y = unit(c(0.20, 0.23), "npc"),
            gp = gpar(col = "black", lwd = 0.6)
          )
          grid.text(
            time_axis_labels[j],
            x = unit(x_pos[j], "npc"),
            y = unit(0.14, "npc"),
            rot = 45,
            just = "right",
            gp = gpar(fontsize = 6.5)
          )
        }
      }
      
      grid.text(
        nm,
        x = unit(0.5, "npc"),
        y = unit(0.93, "npc"),
        gp = gpar(fontsize = 10, fontface = "bold")
      )
    }
  )
)

ht <- Heatmap(
  heatmap_matrix,
  name = "Trajectory Z",
  col = trajectory_col_fun,
  na_col = "#D9D9D9",
  column_title = paste0(
    "Temporal Modules of Venous Metabolites by GAMM (K = ", best_k, ")"
  ),
  column_title_gp = gpar(fontsize = 13, fontface = "bold"),
  column_names_gp = gpar(fontsize = 10),
  row_split = row_split_factor,
  row_title = "%s",
  # 热图主体宽度
  width = unit(85, "mm"),
  
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 10, fontface = "bold"),
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  cluster_row_slices = FALSE,
  show_row_names = show_metabolite_names,
  row_labels = metabolite_labels,
  row_names_gp = gpar(fontsize = 6),
  right_annotation = trajectory_panel,
  border = TRUE,
  heatmap_legend_param = list(
    title = "Trajectory Z-score",
    at = c(-2, 0, 2),
    labels = c("Relative decrease", "Mean", "Relative increase")
  )
)

# PDF矢量图，适合论文排版。

pdf(
  file.path(OUTPUT_DIR,
            paste0("GAMM_heatmap_trajectory_combined_K", best_k, ".pdf")),
  width = 10.5,
  height = 10
)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
# 清洗metabolite_name，便于后续脚本按名称辅助匹配。
cluster_result_clean <- cluster_result %>%
  mutate(
    cluster = as.character(cluster),
    
    metabolite_name_raw = metabolite_name,
    
    metabolite_name_std = metabolite_name %>%
      # 清理首尾及重复空格
      str_squish() %>%
      
      # 删除重复检测峰后缀：*1、*2……
      str_remove("\\s*\\*[0-9]+$") %>%
      
      # 统一醚脂符号大小写
      str_replace_all(
        regex("\\b(LPC|PC|PE|LPE)\\s+O-", ignore_case = TRUE),
        "\\1 O-"
      ) %>%
      
      # 统一游离脂肪酸格式
      str_replace(
        regex("^FFA\\s*", ignore_case = TRUE),
        "FFA "
      ) %>%
      
      # 统一酰基肉碱格式
      str_replace(
        regex("^Carnitine\\s+C", ignore_case = TRUE),
        "Carnitine C"
      ) %>%
      
      # 统一 sn 位点格式
      str_replace(
        regex("\\s*sn\\s*-?\\s*([12])$", ignore_case = TRUE),
        " sn-\\1"
      ) %>%
      
      str_squish(),
    
    cluster_label = factor(
      cluster,
      levels = as.character(seq_len(best_k)),
      labels = paste0("Module ", seq_len(best_k))
    )
  )%>%
  mutate(
    metabolite_name_merge = metabolite_name_std %>%
      # 删除 sn-1/sn-2，仅用于类别汇总
      str_remove("\\s+sn-[12]$") %>%
      str_squish()
  )

# 保留英文工作簿的全部代谢物注释（平台、通路、鉴定限制等）。
extra_annotation <- setdiff(annotation_cols, names(cluster_result_clean))
cluster_result_clean <- cluster_result_clean %>%
  left_join(met_raw %>% select(metabolite_id, all_of(extra_annotation)), by = "metabolite_id")
# 输出CSV使用带BOM的UTF-8编码，便于Windows Excel直接识别中文。
# 输出文件统一保存到本次K=3结果目录。
readr::write_excel_csv(cluster_result_clean, file.path(OUTPUT_DIR, "01_gamm_module_clusters_metabolites.csv"))

















# 将生成的A面板写入指定补充图文件夹。
module_pdf <- list.files(OUTPUT_DIR, pattern = "GAMM_heatmap_trajectory_combined.*pdf$", full.names = TRUE)
if (length(module_pdf) > 0) file.copy(module_pdf[1], "figures/SuppFigure6/SuppFigure6A.pdf", overwrite = TRUE)
