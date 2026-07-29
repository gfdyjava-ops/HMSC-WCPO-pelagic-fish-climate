
library(dplyr)
library(writexl)

# 路径
input_path  <- "/Users/liuliwen/Desktop/论文结果输出/采样点预测生物量数据/02_p70最优栖息地/"
out_path <- "/Users/liuliwen/Desktop/论文结果输出/结果/结果三质心/"
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

file_list <- list.files(input_path, pattern = "\\.rds$")
result_list <- list()

# Step1：用ssp126_2100计算全局物种中位数阈值
cat("计算基准物种中位数阈值\n")
baseline_file <- "ssp126_2100.rds"
hab_baseline <- readRDS(file.path(input_path, baseline_file))

baseline_median <- data.frame(
  Species = colnames(hab_baseline$ab),
  ab_median = apply(hab_baseline$ab, 2, median, probs = 3/5, na.rm = TRUE),
  pa_median = apply(hab_baseline$pa, 2, median, probs = 3/5, na.rm = TRUE)
)

# Step2：批量遍历所有情景文件
for (i in seq_along(file_list)) {
  single_file <- file_list[i]
  cat("处理文件：", single_file, "\n")
  
  hab <- readRDS(file.path(input_path, single_file))
  coo <- as.matrix(hab$coords[, c("lon_center", "lat_center")])
  colnames(coo) <- c("Lon", "Lat")
  
  ab_mat <- hab$ab
  pa_mat <- hab$pa
  best_mat <- hab$cpue_p70
  
  # 根据基准中位数筛选良好栖息地，低于阈值置0
  ab_filtered <- ab_mat * 0
  pa_filtered <- pa_mat * 0
  species <- colnames(ab_mat)
  
  for (j in 1:length(species)) {
    sp <- species[j]
    ab_m <- baseline_median$ab_median[baseline_median$Species == sp]
    pa_m <- baseline_median$pa_median[baseline_median$Species == sp]
    ab_filtered[, j] <- ifelse(ab_mat[, j] > ab_m, ab_mat[, j], 0)
    pa_filtered[, j] <- ifelse(pa_mat[, j] > pa_m, pa_mat[, j], 0)
  }
  
  # 拆分情景与年份
  file_clean <- gsub("\\.rds$", "", single_file)
  ssp <- strsplit(file_clean, "_")[[1]][1]
  year <- strsplit(file_clean, "_")[[1]][2]
  
  # 质心、总CPUE、有效面积计算函数
  calc_hab <- function(mat, hab_type) {
    nsp <- ncol(mat)
    res <- data.frame(matrix(nrow = nsp, ncol = 8))
    colnames(res) <- c("Lon","Lat","Total_CPUE","Area","Habitat_Type","Species","SSP","Year")
    
    for (j in 1:nsp) {
      w <- mat[, j]
      good <- !is.na(w) & w > 0
      
      if (sum(good, na.rm=TRUE) == 0) {
        res[j,1:2] <- NA
      } else {
        res[j,1] <- weighted.mean(coo[good,1], w[good], na.rm=TRUE)
        res[j,2] <- weighted.mean(coo[good,2], w[good], na.rm=TRUE)
      }
      res[j,3] <- sum(w, na.rm=TRUE)
      res[j,4] <- sum(good, na.rm=TRUE)
      res[j,5] <- hab_type
      res[j,6] <- colnames(mat)[j]
      res[j,7] <- ssp
      res[j,8] <- year
    }
    return(res)
  }
  
  # 三类栖息地分别计算
  res_ab   <- calc_hab(ab_filtered, "ab_基准中位数_良好栖息地")
  res_pa   <- calc_hab(pa_filtered, "pa_基准中位数_良好栖息地")
  res_best <- calc_hab(best_mat, "best_最佳栖息地")
  
  all_res <- bind_rows(res_ab, res_pa, res_best)
  result_list[[i]] <- all_res
}

# 合并全量结果并导出Excel
final_result <- bind_rows(result_list)
write_xlsx(final_result, file.path(out_path, "结果三_统一基准中位数_栖息地质心面积生物量.xlsx"))

# 赋值给全局变量供后续变化率计算使用
df_habitat_full <- final_result