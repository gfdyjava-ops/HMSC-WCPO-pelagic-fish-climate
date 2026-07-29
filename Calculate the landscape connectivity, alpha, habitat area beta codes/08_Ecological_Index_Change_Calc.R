
library(vegan)
library(dplyr)
library(tidyr)
library(sf)
library(rnaturalearth)
library(viridis)

# 路径设置
input_path  <- "/Users/liuliwen/Desktop/论文结果输出/采样点预测生物量数据/"
output_path <- "/Users/liuliwen/Desktop/论文结果输出/结果/结果一生态指标的变化/"
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

scenarios    <- c("ssp126", "ssp245", "ssp370", "ssp585")
world        <- ne_countries(scale = "medium", returnclass = "sf")
species_cols <- c("SKJ","YFT","BET","RRU","TRI","BLM","BUM","DOL","MSD","FAL","RMB","WAH","OCS","GBA")

# 函数：物种矩阵NA置0并转为矩阵
get_clean_sp <- function(data) {
  sp_data <- data[, species_cols]; sp_data[is.na(sp_data)] <- 0
  return(as.matrix(sp_data))
}

# 函数：计算6类Alpha多样性指数
calc_all_indices <- function(data) {
  com <- get_clean_sp(data)
  richness  <- rowSums(com)
  shannon   <- diversity(com, index = "shannon")
  simpson   <- diversity(com, index = "simpson")
  pielou    <- shannon / log(richness + 1e-6); pielou[richness <= 0.1] <- 0
  margalef  <- (richness - 1) / log(richness + 1e-6)
  row_max   <- apply(com, 1, max)
  dominance <- ifelse(richness == 0, 0, (row_max / richness) * 100)
  
  return(list(richness=richness, shannon=shannon, simpson=simpson, 
              pielou=pielou, margalef=margalef, dominance=dominance))
}

# 1. 基准现状2015-2019指数计算
present_raw <- readRDS(paste0(input_path, "ssp126_2015-2019.rds"))
present_pa  <- present_raw$pred_pa_mean
present_lon <- present_pa[,2]
present_lat <- present_pa[,3]
present_indices <- calc_all_indices(present_pa)

# 现状指数宽表保存
present_df <- data.frame(lon = present_lon, lat = present_lat, do.call(cbind, present_indices))
saveRDS(present_df, file.path(output_path, "present_day_ecological_indices.rds"))

# 2. 循环计算2100年各SSP相对变化率
all_future_results <- list()
for(ssp in scenarios) {
  future_data <- readRDS(paste0(input_path, ssp, "_2100.rds"))
  future_indices <- calc_all_indices(future_data$pred_pa_mean)
  for(idx_name in names(present_indices)) {
    change <- ((future_indices[[idx_name]] - present_indices[[idx_name]]) / (present_indices[[idx_name]] + 1e-6)) * 100
    all_future_results[[paste0(ssp, "_", idx_name)]] <- data.frame(
      lon = present_lon, lat = present_lat, change = change, 
      SSP = toupper(ssp), Index = idx_name
    )
  }
}
final_future_df <- bind_rows(all_future_results)

# 保存全量变化率长表
saveRDS(final_future_df, file.path(output_path, "future_ssp_index_percent_change_longtable.rds"))

# 按指标拆分单独文件
unique_index <- unique(final_future_df$Index)
for(idx in unique_index){
  sub <- filter(final_future_df, Index == idx)
  saveRDS(sub, file.path(output_path, paste0("change_", idx, "_all_ssp.rds")))
}