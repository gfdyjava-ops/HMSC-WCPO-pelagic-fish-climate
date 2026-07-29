
library(readxl)
library(tidyr)
library(dplyr)
library(stringr)

# Clear all objects from global environment
rm(list = ls())

# =========================================================================
# Step 1: Path Configuration (Cross-platform compatible, all English)
# =========================================================================
# Input file path: Raw thetao data with 5-year monthly period columns
input_file_path <- "E:/dfad_bio/second_analysis/regional_data/thetao_multiple_depths.xlsx"
# Output directory and file path
output_dir <- "E:/dfad_bio/second_analysis/regional_data/processed_data/"
output_file_path <- file.path(output_dir, "thetao_multiple_depths_10year_aggregated.xlsx")

# Create output directory recursively if it does not exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# =========================================================================
# Step 2: Load Raw Data & Extract Metadata
# =========================================================================
# Load raw dataset
df <- read_xlsx(input_file_path)

# Basic spatial information columns (grid coordinates and unique ID)
info_columns <- c("lon_center", "lat_center", "grid_id")

# Get all column names from the dataset
all_columns <- names(df)
# Isolate data columns (exclude spatial information columns)
data_columns <- setdiff(all_columns, info_columns)

# Extract all unique SSP scenarios from column names
ssp_list <- unique(str_extract(data_columns, "ssp\\d{3}"))
# Extract all unique depth levels (in meters) from column names
depth_levels <- unique(as.numeric(str_extract(data_columns, "(?<=_)\\d+(?=m)")))

# Define target 10-year climate periods for final output
target_periods <- c(
  "2015-2019", "2020-2029", "2030-2039", "2040-2049",
  "2050-2059", "2060-2069", "2070-2079", "2080-2089",
  "2090-2099", "2100"
)

# Initialize result dataframe with only spatial information columns
result_df <- df %>% select(all_of(info_columns))

# =========================================================================
# Step 3: Main Processing Loop (SSP Scenarios × Depth Levels)
# =========================================================================
for (ssp in ssp_list) {
  for (depth in depth_levels) {
    # Base pattern for column names: [SSP]_thetao_ (CRITICAL BUG FIX: corrected from _chl_ to _thetao_)
    base_pattern <- paste0(ssp, "_thetao_")
    # Suffix for depth level: [depth]m_mean
    depth_suffix <- paste0(depth, "m_mean")
    
    # ---------------------------------------------------------------------
    # 1. 2015-2019: Directly extract and rename original column
    # ---------------------------------------------------------------------
    col_2015_orig <- paste0(base_pattern, "201501-201912_", depth_suffix)
    if (col_2015_orig %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2015-2019_", depth_suffix)
      result_df[[new_col_name]] <- df[[col_2015_orig]]
    }
    
    # ---------------------------------------------------------------------
    # 2. 2020-2029: Row-wise mean of two 5-year periods (2020-2024 & 2025-2029)
    # ---------------------------------------------------------------------
    col_2020_2024 <- paste0(base_pattern, "202001-202412_", depth_suffix)
    col_2025_2029 <- paste0(base_pattern, "202501-202912_", depth_suffix)
    if (col_2020_2024 %in% all_columns && col_2025_2029 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2020-2029_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2020_2024, col_2025_2029)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 3. 2030-2039: Row-wise mean of 2030-2034 & 2035-2039
    # ---------------------------------------------------------------------
    col_2030_2034 <- paste0(base_pattern, "203001-203412_", depth_suffix)
    col_2035_2039 <- paste0(base_pattern, "203501-203912_", depth_suffix)
    if (col_2030_2034 %in% all_columns && col_2035_2039 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2030-2039_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2030_2034, col_2035_2039)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 4. 2040-2049: Row-wise mean of 2040-2044 & 2045-2049
    # ---------------------------------------------------------------------
    col_2040_2044 <- paste0(base_pattern, "204001-204412_", depth_suffix)
    col_2045_2049 <- paste0(base_pattern, "204501-204912_", depth_suffix)
    if (col_2040_2044 %in% all_columns && col_2045_2049 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2040-2049_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2040_2044, col_2045_2049)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 5. 2050-2059: Row-wise mean of 2050-2054 & 2055-2059
    # ---------------------------------------------------------------------
    col_2050_2054 <- paste0(base_pattern, "205001-205412_", depth_suffix)
    col_2055_2059 <- paste0(base_pattern, "205501-205912_", depth_suffix)
    if (col_2050_2054 %in% all_columns && col_2055_2059 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2050-2059_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2050_2054, col_2055_2059)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 6. 2060-2069: Row-wise mean of 2060-2064 & 2065-2069
    # ---------------------------------------------------------------------
    col_2060_2064 <- paste0(base_pattern, "206001-206412_", depth_suffix)
    col_2065_2069 <- paste0(base_pattern, "206501-206912_", depth_suffix)
    if (col_2060_2064 %in% all_columns && col_2065_2069 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2060-2069_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2060_2064, col_2065_2069)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 7. 2070-2079: Row-wise mean of 2070-2074 & 2075-2079
    # ---------------------------------------------------------------------
    col_2070_2074 <- paste0(base_pattern, "207001-207412_", depth_suffix)
    col_2075_2079 <- paste0(base_pattern, "207501-207912_", depth_suffix)
    if (col_2070_2074 %in% all_columns && col_2075_2079 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2070-2079_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2070_2074, col_2075_2079)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 8. 2080-2089: Row-wise mean of 2080-2084 & 2085-2089
    # ---------------------------------------------------------------------
    col_2080_2084 <- paste0(base_pattern, "208001-208412_", depth_suffix)
    col_2085_2089 <- paste0(base_pattern, "208501-208912_", depth_suffix)
    if (col_2080_2084 %in% all_columns && col_2085_2089 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2080-2089_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2080_2084, col_2085_2089)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 9. 2090-2099: Row-wise mean of 2090-2094 & 2095-2099
    # ---------------------------------------------------------------------
    col_2090_2094 <- paste0(base_pattern, "209001-209412_", depth_suffix)
    col_2095_2099 <- paste0(base_pattern, "209501-209912_", depth_suffix)
    if (col_2090_2094 %in% all_columns && col_2095_2099 %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2090-2099_", depth_suffix)
      result_df[[new_col_name]] <- rowMeans(df[, c(col_2090_2094, col_2095_2099)], na.rm = TRUE)
    }
    
    # ---------------------------------------------------------------------
    # 10. 2100: Directly extract and rename original column
    # ---------------------------------------------------------------------
    col_2100_orig <- paste0(base_pattern, "210001-210012_", depth_suffix)
    if (col_2100_orig %in% all_columns) {
      new_col_name <- paste0(base_pattern, "2100_", depth_suffix)
      result_df[[new_col_name]] <- df[[col_2100_orig]]
    }
  }
}

# =========================================================================
# Step 4: Export Final Aggregated Dataset
# =========================================================================
writexl::write_xlsx(result_df, output_file_path)
cat("Processing completed! Aggregated dataset saved to:", output_file_path, "\n")