library(dplyr)
library(stringr)

# 承接模块3输出的栖息地结果表 df_habitat_full
Group_levels <- c("Tuna","Billfish","Sharks","Mesopredators","Planktivores")

# 物种功能分组函数
get_group <- function(x){
  dplyr::case_when(
    x %in% c("SKJ","YFT","BET") ~ "Tuna",
    x %in% c("BLM","BUM") ~ "Billfish",
    x %in% c("FAL","OCS") ~ "Sharks",
    x %in% c("RRU","WAH","DOL","GBA") ~ "Mesopredators",
    x %in% c("TRI","MSD","RMB") ~ "Planktivores",
    TRUE ~ NA_character_
  )
}

# 1. 年份跨度计算
df <- df_habitat_full %>%
  mutate(
    Year_start = as.numeric(str_extract(Year, "^[0-9]{4}")),
    Year_end   = as.numeric(str_extract(Year, "[0-9]{4}$")),
    Year_span  = Year_end - Year_start + 1
  )

# ================== 第一部分：CPUE年变化率 ==================
# 基准期ssp126_2015-2019作为对照
baseline_cpue <- df %>%
  filter(SSP == "ssp126", Year == "2015-2019") %>%
  group_by(Species, Habitat_Type) %>%
  summarise(base_CPUE = sum(Total_CPUE, na.rm = TRUE), .groups = "drop")

df_cpue_change <- df %>%
  left_join(baseline_cpue, by = c("Species","Habitat_Type")) %>%
  mutate(change_pct_year = (Total_CPUE - base_CPUE) / base_CPUE * 100 / Year_span)

# 筛选目标栖息地类型+添加功能群
data_cpue <- df_cpue_change %>%
  mutate(Group = get_group(Species)) %>%
  filter(Habitat_Type == "pa_基准中位数_良好栖息地", !is.na(Group)) %>%
  mutate(
    SSP = factor(SSP, levels = c("ssp126","ssp245","ssp370","ssp585")),
    Group = factor(Group, levels = Group_levels)
  )

# 类群均值±标准误汇总表
summary_cpue <- data_cpue %>%
  group_by(Group, SSP) %>%
  summarise(
    mean_annual_change = mean(change_pct_year, na.rm = TRUE),
    se_annual_change   = sd(change_pct_year, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

# 物种水平热图长表数据
heat_cpue_df <- data_cpue %>%
  group_by(Group, Species, SSP) %>%
  summarise(mean_change = mean(change_pct_year, na.rm = TRUE), .groups = "drop")

# ================== 第二部分：栖息地面积Area年变化率 ==================
baseline_area <- df %>%
  filter(SSP == "ssp126", Year == "2015-2019") %>%
  group_by(Species, Habitat_Type) %>%
  summarise(base_Area = sum(Area, na.rm = TRUE), .groups = "drop")

df_area_change <- df %>%
  left_join(baseline_area, by = c("Species","Habitat_Type")) %>%
  mutate(change_pct_year = (Area - base_Area) / base_Area * 100 / Year_span)

data_area <- df_area_change %>%
  mutate(Group = get_group(Species)) %>%
  filter(Habitat_Type == "pa_基准中位数_良好栖息地", !is.na(Group)) %>%
  mutate(
    SSP = factor(SSP, levels = c("ssp126","ssp245","ssp370","ssp585")),
    Group = factor(Group, levels = Group_levels)
  )

summary_area <- data_area %>%
  group_by(Group, SSP) %>%
  summarise(
    mean_annual_change = mean(change_pct_year, na.rm = TRUE),
    se_annual_change   = sd(change_pct_year, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

heat_area_df <- data_area %>%
  group_by(Group, Species, SSP) %>%
  summarise(mean_change = mean(change_pct_year, na.rm = TRUE), .groups = "drop")

# 全部统计结果导出
out_final <- "/Users/liuliwen/Desktop/论文结果输出/结果/结果三质心/functional_group_change_summary.xlsx"
writexl::write_xlsx(list(
  CPUE_group_summary = summary_cpue,
  CPUE_species_heatdata = heat_cpue_df,
  Area_group_summary = summary_area,
  Area_species_heatdata = heat_area_df
), path = out_final)