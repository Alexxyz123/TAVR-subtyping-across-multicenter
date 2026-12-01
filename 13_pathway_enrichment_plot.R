# 三个GAMM模块的SMPDB通路富集点状热图
# 读取已有pathway_results.csv，不重新计算富集，也不改变原分析背景。
# 蓝色—紫色—玫红色对应参考图色系；颜色越偏玫红，P值越小。

# ---------- 1. 可以修改的参数 ----------
INPUT_DIR <- "data/pathways"
OUTPUT_DIR <- "figures/SuppFigure6"
MODULES <- 1:3
TOP_N <- 8L                    # 每个模块取P值最小的8条，再取并集
SIGNIFICANCE_COLUMN <- "Raw p" # 可改为"FDR"；不额外做多重校正
SIGNIFICANCE_CUTOFF <- 0.05
BLUE <- "#405FC1"
PURPLE <- "#9360AE"
PINK <- "#CC3288"

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (!SIGNIFICANCE_COLUMN %in% c("Raw p", "FDR")) stop("显著性列须为Raw p或FDR")

# ---------- 2. 读取并检查已有富集结果 ----------
tables <- lapply(MODULES, function(i) {
  f <- file.path(INPUT_DIR, paste0("module ", i, "_pathway"), "pathway_results.csv")
  if (!file.exists(f)) stop("找不到文件：", f)
  # 第一列列名为空，它实际保存通路名称；必须保留带空格的其余列名。
  x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE,
                fileEncoding = "UTF-8-BOM")
  names(x)[1] <- "Pathway"
  needed <- c("Pathway", "Total", "Expected", "Hits", "Raw p", "FDR", "Impact")
  if (!all(needed %in% names(x))) stop("富集结果缺少必要列：", f)
  x$Pathway <- trimws(x$Pathway)
  if (anyNA(x$Pathway) || any(x$Pathway == "") || anyDuplicated(x$Pathway))
    stop("通路名称为空或重复：", f)
  for (nm in setdiff(needed, "Pathway")) {
    old <- x[[nm]]
    x[[nm]] <- suppressWarnings(as.numeric(old))
    if (any(is.na(x[[nm]]) & !is.na(old) & old != "")) stop("存在非数值：", nm)
  }
  if (any(x[[SIGNIFICANCE_COLUMN]] < 0 | x[[SIGNIFICANCE_COLUMN]] > 1, na.rm = TRUE))
    stop("P值不在0至1之间：", f)
  if (any(x$Hits < 0 | x$Hits > x$Total, na.rm = TRUE)) stop("Hits范围异常：", f)
  x$Module <- paste0("Module ", i)
  x$source_file <- f
  x
})
results <- bind_rows(tables) %>%
  mutate(score_p = .data[[SIGNIFICANCE_COLUMN]],
         neg_log10_p = -log10(pmax(score_p, 1e-300)),
         significant = !is.na(score_p) & score_p < SIGNIFICANCE_CUTOFF,
         fold_enrichment = ifelse(Expected > 0, Hits / Expected, NA_real_))

# ---------- 3. 选择显示通路 ----------
# 不仅显示显著通路：每模块取前8条，以便看到模块间的模式。
# 并集中的每条通路，在所有模块均展示其已有结果。
selected <- results %>% filter(is.finite(score_p), Hits > 0) %>%
  arrange(Module, score_p, desc(Hits), Pathway) %>%
  group_by(Module) %>% slice_head(n = TOP_N) %>% ungroup() %>%
  distinct(Pathway) %>% pull(Pathway)
if (!length(selected)) stop("没有可绘制的通路。")
module_levels <- paste0("Module ", MODULES)
# 按最显著的模块分组，并在组内按P值排序。
path_order <- results %>% filter(Pathway %in% selected) %>%
  mutate(Module = factor(Module, levels = module_levels)) %>%
  arrange(Pathway, score_p, Module) %>% group_by(Pathway) %>%
  slice_head(n = 1) %>% ungroup() %>% arrange(Module, score_p, Pathway) %>%
  pull(Pathway)
plot_data <- expand_grid(Pathway = path_order, Module = module_levels) %>%
  left_join(results, by = c("Pathway", "Module")) %>%
  mutate(Pathway = factor(Pathway, levels = rev(path_order)),
         Module = factor(Module, levels = module_levels))
# 原文件没有出现的通路保持NA，不擅自赋值为P=1或Hits=0。
visible <- plot_data %>% filter(is.finite(neg_log10_p), Hits > 0)
max_score <- max(visible$neg_log10_p)
color_title <- if (SIGNIFICANCE_COLUMN == "Raw p") expression(-log[10](italic(P))) else expression(-log[10](FDR))
significance_text <- if (SIGNIFICANCE_COLUMN == "Raw p") "Raw P" else "FDR"

# ---------- 4. 绘图 ----------
p <- ggplot(plot_data, aes(Module, Pathway)) +
  geom_tile(fill = "white", colour = "white", linewidth = 0.7,
            width = 0.98, height = 0.98) +
  geom_point(data = visible,
             aes(size = Hits, fill = neg_log10_p), shape = 21,
             colour = "white", stroke = 0.35) +
  # 显著通路增加深色外圈，不改变点的大小或颜色含义。
  geom_point(data = visible %>% filter(significant),
             aes(size = Hits, fill = neg_log10_p), shape = 21,
             colour = "#252525", stroke = 0.65, show.legend = FALSE) +
  scale_fill_gradientn(colours = c(BLUE, PURPLE, PINK),
                       limits = c(0, max_score), name = color_title) +
  scale_size_area(max_size = 9, name = "Matched metabolites") +
  scale_x_discrete(position = "top", drop = FALSE) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 48), drop = FALSE) +
  labs(x = NULL, y = NULL, title = "Pathway enrichment across metabolic modules",
       subtitle = paste0("SMPDB | Union of top ", TOP_N, " pathways per module"),
       caption = paste0("Dark outline: ", significance_text, " < ", SIGNIFICANCE_CUTOFF,
                        ". Blank cells: no plotted hit/result.\n",
                        "Colours indicate enrichment significance, not pathway activation or inhibition.")) +
  theme_minimal(base_size = 11, base_family = "sans") +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(size = 12, face = "bold", colour = "#222222"),
        axis.text.y = element_text(size = 10, colour = "#222222"),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10, colour = "#555555", margin = margin(b = 12)),
        plot.caption = element_text(hjust = 0, size = 8, colour = "#555555", margin = margin(t = 12)),
        legend.title = element_text(size = 10), legend.position = "right",
        plot.margin = margin(12, 16, 12, 12)) +
  guides(fill = guide_colourbar(order = 1), size = guide_legend(order = 2, override.aes = list(fill = "#9360AE", colour = "#555555", shape = 21)))

# ---------- 5. 保存图和核对表 ----------
# PDF为矢量图；PNG为300dpi；CSV带BOM，Excel打开中文不乱码。
stem <- if (SIGNIFICANCE_COLUMN == "Raw p") "module_pathway_dot_heatmap_rawP" else "module_pathway_dot_heatmap_FDR"
plot_height <- max(6, length(path_order) * 0.40 + 2)
ggsave(file.path(OUTPUT_DIR, paste0(stem, ".pdf")), p,
       width = 6, height = plot_height, device = grDevices::cairo_pdf, bg = "white")


file.copy(file.path(OUTPUT_DIR, paste0(stem, ".pdf")), "figures/SuppFigure6/SuppFigure6B.pdf", overwrite = TRUE)
