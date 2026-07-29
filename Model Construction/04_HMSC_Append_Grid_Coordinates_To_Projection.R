# ===================== Batch version: match longitude/latitude and export to new directory =====================
library(readxl)

# 1. Define file directories (all English path, forward slash cross-platform compatible)
rds_input_dir  <- "E:/dfad_bio/third_analysis/ssp_projection_sd_cropped"
output_dir     <- "E:/dfad_bio/third_analysis/ssp_projection_with_coordinates/"
excel_coord_dir<- "E:/dfad_bio/third_analysis/regional_grid_data"

# Create output folder if it does not exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# 2. List all RDS files in input folder
rds_files <- list.files(rds_input_dir, pattern = "\\.rds$", full.names = FALSE)

# 3. Main loop for each projection result file
for (file in rds_files) {
  
  # Remove file suffix to get scenario-period prefix
  file_prefix <- gsub("\\.rds$", "", file)
  excel_name  <- paste0(file_prefix, ".xlsx")
  
  # Full absolute paths
  rds_full_path <- file.path(rds_input_dir, file)
  excel_full_path <- file.path(excel_coord_dir, excel_name)
  save_full_path <- file.path(output_dir, file)
  
  # Skip if corresponding coordinate Excel file missing
  if (!file.exists(excel_full_path)) {
    cat("Coordinate Excel missing, skip file:", file, "\n")
    next
  }
  
  # Read grid coordinate table and drop NA rows
  coord_data <- read_xlsx(excel_full_path)
  coord_data <- na.omit(coord_data)
  
  # Load predicted abundance/occurrence results
  proj_result <- readRDS(rds_full_path)
  
  # Extract required coordinate columns
  grid_coords <- coord_data[, c("grid_id", "lon_center", "lat_center")]
  
  # Append grid ID, longitude, latitude to each prediction matrix
  proj_result$pred_pa_mean     <- cbind(grid_coords, proj_result$pred_pa_mean)
  proj_result$pred_ab_mean     <- cbind(grid_coords, proj_result$pred_ab_mean)
  proj_result$final_abundance  <- cbind(grid_coords, proj_result$final_abundance)
  
  # Save updated RDS object to new folder (original files untouched)
  saveRDS(proj_result, file = save_full_path)
  
  cat("Successfully exported with coordinates:", file, "\n")
}

cat("\nAll coordinate matching tasks completed.\n")