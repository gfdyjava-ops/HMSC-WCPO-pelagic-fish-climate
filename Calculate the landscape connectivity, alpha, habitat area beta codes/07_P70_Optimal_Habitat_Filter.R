

library(dplyr)
library(readxl)

# Mac path configuration
input_path <- "/Users/liuliwen/Desktop/Paper_Output/Predicted_Biomass_Sampling_Points/"
out_path <- "/Users/liuliwen/Desktop/Paper_Output/Predicted_Biomass_Sampling_Points/02_P70_Optimal_Habitat/"
train_path <- "/Users/liuliwen/Desktop/Paper_Output/df.xlsx"

if(!dir.exists(out_path)) dir.create(out_path, recursive = TRUE)
rds_files <- list.files(input_path, pattern = "\\.rds$", full.names = FALSE)

# 1. Read training dataset, extract species columns and maximum observed values in training set
df <- read_xlsx(train_path)
species <- names(df[, 9:22])
train_max <- apply(df[, species], 2, function(x) max(x, na.rm=TRUE))

# 2. Calculate P70 threshold based on baseline period ssp126_2015-2019
dat_base <- readRDS(file.path(input_path, "ssp126_2015-2019.rds"))
ab_base <- dat_base$pred_ab_mean[,-c(1:3)]
p70_list <- apply(ab_base, 2, function(v){
  vv <- v[v>0 & !is.na(v)]
  ifelse(length(vv)==0, 0, quantile(vv, 0.7, na.rm=T))
})

# 3. Batch loop to process all scenario files
for(file in rds_files){
  cat("Processing file:", file, "\n")
  dat <- readRDS(file.path(input_path, file))
  
  # Remove redundant final abundance fields
  dat[["final_abundance"]] <- NULL
  dat[["final_abundance_sd"]] <- NULL
  
  # Abundance upper limit truncation: cap excess values with random 1~1.25 multiplier
  ab_mean <- dat[["pred_ab_mean"]]
  for(sp in species){
    if(sp %in% colnames(ab_mean)){
      ab_mean[[sp]] <- ifelse(ab_mean[[sp]] > train_max[sp], train_max[sp]*runif(1,1,1.25), ab_mean[[sp]])
    }
  }
  dat[["pred_ab_mean"]] <- ab_mean
  
  # Split coordinate, presence-absence probability and abundance matrix
  coords <- dat$pred_pa_mean[,1:3]
  pa     <- dat$pred_pa_mean[,-c(1:3)]
  ab     <- dat$pred_ab_mean[,-c(1:3)]
  
  # Filter by P70 threshold, assign NA to values below threshold
  cpue_p70 <- ab
  for(sp in colnames(cpue_p70)){
    cpue_p70[[sp]] <- ifelse(cpue_p70[[sp]] >= p70_list[sp], cpue_p70[[sp]], NA)
  }
  
  # Assemble output result list
  result <- list(
    coords = coords,
    ab = ab,
    pa = pa,
    cpue_p70 = cpue_p70
  )
  
  saveRDS(result, file.path(out_path, file))
}