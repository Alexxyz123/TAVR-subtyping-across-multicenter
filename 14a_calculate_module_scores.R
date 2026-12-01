# 从原始纵向丰度计算模块分数；输入仅为代谢物模块注释和患者亚型标签。
library(readxl)
library(dplyr)
library(tidyr)
abundance <- read_excel("data/longitudinal/metabolomics.xlsx", sheet = "Metabolites_Samples")
samples <- read_excel("data/longitudinal/metabolomics.xlsx", sheet = "Sample_Metadata_Followup")
modules <- read.csv("data/longitudinal/module_membership.csv")
labels <- read.csv("data/longitudinal/patient_clusters.csv")
time_key <- data.frame(standardized_timepoint = c("基线", "术后0.5小时", "术后1天", "术后3天",
  "术后7天"), time_index = 0:4)
samples <- samples |>
  filter(blood_source == "peripheral vein") |>
  inner_join(time_key, by = "standardized_timepoint")
samples$patient_id <- as.character(samples$patient_id)
labels$patient_id <- as.character(labels$patient_id)
sample_columns <- intersect(samples$sample_id, names(abundance))
long <- abundance |>
  select(metabolite_id, all_of(sample_columns)) |>
  inner_join(modules, by = "metabolite_id") |>
  pivot_longer(all_of(sample_columns), names_to = "sample_id", values_to = "abundance") |>
  left_join(samples |>
    select(sample_id, patient_id, time_index), by = "sample_id")
long$abundance <- as.numeric(long$abundance)
# 先按代谢物加半最小正值并取log2，再平均同患者同时间点的技术重复。
long <- long |>
  group_by(metabolite_id) |>
  mutate(pseudocount = if (any(abundance > 0, na.rm = TRUE)) min(abundance[abundance > 0], na.rm = TRUE)/2 else 0.5,
    log2 = log2(ifelse(abundance >= 0, abundance, NA) + pseudocount)) |>
  ungroup()
module_long <- long |>
  group_by(metabolite_id, module, patient_id, time_index) |>
  summarise(log2 = mean(log2, na.rm = TRUE), .groups = "drop") |>
  group_by(metabolite_id) |>
  mutate(z = (log2 - mean(log2, na.rm = TRUE))/sd(log2, na.rm = TRUE)) |>
  ungroup() |>
  left_join(labels, by = "patient_id") |>
  filter(!is.na(patient_cluster))
# 每位患者、每个时间点等权平均模块内已观测的代谢物Z值。
module_scores <- module_long |>
  group_by(patient_id, time_index, module, patient_cluster) |>
  summarise(score = mean(z, na.rm = TRUE), n_metabolites = sum(is.finite(z)), .groups = "drop")
