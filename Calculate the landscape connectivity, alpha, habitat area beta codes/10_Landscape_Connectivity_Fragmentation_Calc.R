library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)
# =========================================================
# FINAL SCRIPT（Connectivity / Fragmentation ONLY）
# =========================================================

library(raster)
library(landscapemetrics)
library(dplyr)
library(data.table)
library(tidyr)
library(writexl)

# ===================== Path Configuration =====================
rds_dir <- "/Users/liuliwen/Desktop/Paper_Output/Predicted_Biomass_Sampling_Points/02_P70_Optimal_Habitat/"
out_connect  <- "/Users/liuliwen/Desktop/Paper_Output/Result2_Landscape_Connectivity/connectivity.xlsx"

lon_col <- "lon_center"
lat_col <- "lat_center"

# =========================================================
# Step 1: Create unified raster template
# =========================================================
sample_file <- list.files(rds_dir, pattern="\\.rds$", full.names=TRUE)[1]
sample_data <- readRDS(sample_file)

coords <- sample_data$coords
lon <- coords[[lon_col]]
lat <- coords[[lat_col]]

res_x <- min(diff(sort(unique(lon))))
res_y <- min(diff(sort(unique(lat))))

cat("Grid resolution:", res_x, res_y, "\n")

r_template <- raster(
  xmn = min(lon), xmx = max(lon),
  ymn = min(lat), ymx = max(lat),
  res = c(res_x, res_y),
  crs = "+proj=longlat +datum=WGS84"
)

r_template[] <- NA

cells <- cellFromXY(r_template, coords[,c(lon_col, lat_col)])

# =========================================================
# Step 2: Calculate baseline threshold (SSP126_2015-2019)
# =========================================================
base_file <- file.path(rds_dir, "SSP126_2015-2019.rds")
base_data <- readRDS(base_file)

# ---------- AB P50 Threshold ----------
ab_base <- base_data$ab
p50_ab <- sapply(ab_base, function(v){
  v <- v[!is.na(v) & v > 0]
  if(length(v) == 0) return(NA)
  quantile(v, 0.5, na.rm=TRUE)
})
names(p50_ab) <- names(ab_base)

# ---------- PA P50 Threshold ----------
pa_base <- base_data$pa
p50_pa <- sapply(pa_base, function(v){
  v <- v[!is.na(v)]
  if(length(v) == 0) return(NA)
  quantile(v, 0.5, na.rm=TRUE)
})
names(p50_pa) <- names(ab_base)

# =========================================================
# Step 3: Core function for connectivity metrics calculation
# =========================================================
calc_connect <- function(hab_data, sp_cols, estimate_type){
  
  res_list <- list()
  
  for(sp in sp_cols){
    
    r <- r_template
    val <- hab_data[[sp]]
    
    # ================= Threshold classification =================
    if(estimate_type == "pa"){
      
      thr <- p50_pa[sp]
      val_bin <- ifelse(val >= thr, 1, NA)
      thr_type <- "P50_PA"
      
    } else if(estimate_type == "cpuehab"){
      
      thr <- p50_ab[sp]
      val_bin <- ifelse(val >= thr, 1, NA)
      thr_type <- "P50_AB"
      
    } else if(estimate_type == "bestcpue"){
      
      # Already filtered by P70 threshold
      val_bin <- ifelse(!is.na(val) & val > 0, 1, NA)
      thr_type <- "P70"
    }
    
    # ================= Rasterization =================
    r[cells] <- val_bin
    r <- as.factor(r)
    
    # ================= Landscape metrics calculation =================
    if(all(is.na(values(r)))){
      
      df <- data.frame(npol=0, dist=NA, areap=NA, Species=sp)
      
    } else {
      
      enn <- tryCatch(lsm_p_enn(r)$value, error=function(e) NA)
      area <- tryCatch(
        calculate_lsm(r, level="patch", metric="area")$value,
        error=function(e) NA
      )
      
      dist_val <- if(length(enn) <= 1) NA else mean(enn, na.rm=TRUE)
      
      df <- data.frame(
        npol  = length(area),                 # Number of habitat patches
        dist  = dist_val,                     # Mean Euclidean nearest-neighbor distance
        areap = mean(area, na.rm=TRUE),       # Mean patch area
        Species = sp
      )
    }
    
    df$Threshold <- thr_type
    res_list[[sp]] <- df
  }
  
  out <- bind_rows(res_list)
  out$Estimate <- estimate_type
  
  return(out)
}

# =========================================================
# Step 4: Batch processing for all scenario files
# =========================================================
rds_files <- list.files(rds_dir, pattern="\\.rds$", full.names=TRUE)

all_conn <- list()

for(file in rds_files){
  
  data <- readRDS(file)
  time_name <- gsub("\\.rds$", "", basename(file))
  
  cat("Processing file:", time_name, "\n")
  
  pa  <- data$pa
  ab  <- data$ab
  p70 <- data$cpue_p70
  
  sp_cols <- colnames(p70)
  
  # ===== Three estimation types =====
  conn_pa  <- calc_connect(pa,  sp_cols, "pa")
  conn_ab  <- calc_connect(ab,  sp_cols, "cpuehab")
  conn_p70 <- calc_connect(p70, sp_cols, "bestcpue")
  
  conn_all <- bind_rows(conn_pa, conn_ab, conn_p70)
  
  conn_all$CompareGroup <- dplyr::case_when(
    conn_all$Estimate == "pa" ~ "PA_P50",
    conn_all$Estimate == "cpuehab" ~ "AB_P50",
    conn_all$Estimate == "bestcpue" ~ "P70"
  )
  
  conn_all$Time <- time_name
  
  all_conn[[file]] <- conn_all
}

# =========================================================
# Step 5: Export final connectivity dataset
# =========================================================
conn_final <- bind_rows(all_conn)

connect_final <- conn_final %>%
  tidyr::separate(Time, into = c("Scenario", "Period"), sep = "_")
rm(list = ls())