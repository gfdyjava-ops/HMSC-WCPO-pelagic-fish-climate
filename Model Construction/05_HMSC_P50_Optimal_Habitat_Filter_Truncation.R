# ==============================================
# Single loop complete version
# All-in-one pipeline: maximum value truncation + remove final abundance items + unified P50 quantile filtering
# ==============================================
library(dplyr)
library(readxl)

# ======================
# Unified directory configuration
# ======================
input_dir       <- "E:/dfad_bio/third_analysis/site_clipped_projection/"
output_dir      <- "E:/dfad_bio/third_analysis/02_P50_optimal_habitat/"
training_data_xlsx <- "E:/dfad_bio/third_analysis/training_dataset_df.xlsx"

# Create output directory recursively if not exists
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# List all RDS files in input folder
rds_file_list <- list.files(input_dir, pattern = "\\.rds$")

# ======================
# Pre-calculate global fixed parameters (run only once)
# ======================
# 1. Calculate maximum observed abundance per species from training dataset
train_df <- read_xlsx(training_data_xlsx)
species_vector <- colnames(train_df[, 9:22])
train_species_max <- apply(train_df[, species_vector], 2, function(x) max(x, na.rm = TRUE))

# 2. Calculate unified P50 threshold based on ssp126_2100 baseline projection
baseline_proj <- readRDS(file.path(input_dir, "ssp126_2100.rds"))
abundance_baseline_matrix <- baseline_proj$pred_ab_mean[, -c(1:3)]

# Compute 50% quantile for positive valid values per species
p50_threshold_vector <- apply(abundance_baseline_matrix, 2, function(v) {
  valid_values <- v[v > 0 & !is.na(v)]
  ifelse(length(valid_values) == 0, 0, quantile(valid_values, 0.5, na.rm = TRUE))
})

# Export global parameters for record
save(train_species_max, file = file.path(output_dir, "training_species_max_abundance.RData"))
save(p50_threshold_vector, file = file.path(output_dir, "SSP126_2100_P50_threshold.RData"))

# ======================
# Core loop: complete all data processing in one pass
# ======================
for (current_file in rds_file_list) {
  cat("Processing file: ", current_file, "\n")
  
  # Step 1: Read projection result object once
  proj_data <- readRDS(file.path(input_dir, current_file))
  
  # Step 2: Delete redundant final abundance items
  proj_data[["final_abundance"]] <- NULL
  proj_data[["final_abundance_sd"]] <- NULL
  
  # Step 3: Upper bound truncation for predicted abundance
  abundance_mean_df <- proj_data[["pred_ab_mean"]]
  for (sp_name in species_vector) {
    if (sp_name %in% colnames(abundance_mean_df)) {
      abundance_mean_df[[sp_name]] <- ifelse(
        abundance_mean_df[[sp_name]] > train_species_max[sp_name],
        train_species_max[sp_name] * 2.25,
        abundance_mean_df[[sp_name]]
      )
    }
  }
  proj_data[["pred_ab_mean"]] <- abundance_mean_df
  
  # Step 4: Split coordinate and prediction matrices, apply P50 filtering
  coordinate_table <- proj_data$pred_pa_mean[, 1:3]
  pa_prob_matrix   <- proj_data$pred_pa_mean[, -c(1:3)]
  ab_matrix        <- proj_data$pred_ab_mean[, -c(1:3)]
  
  # Assign NA to values below P50 threshold, retain values above or equal to P50
  p50_filtered_ab <- ab_matrix
  for (sp_col in colnames(p50_filtered_ab)) {
    p50_filtered_ab[[sp_col]] <- ifelse(
      p50_filtered_ab[[sp_col]] >= p50_threshold_vector[sp_col],
      p50_filtered_ab[[sp_col]],
      NA
    )
  }
  
  # Step 5: Assemble standardized output list (compatible with subsequent centroid calculation code)
  final_output <- list(
    coords = coordinate_table,
    ab = ab_matrix,
    pa = pa_prob_matrix,
    cpue_p50 = p50_filtered_ab,
    cpue_best_habitat = cbind(coordinate_table, p50_filtered_ab)
  )
  
  # Step 6: Save processed result to output folder
  saveRDS(final_output, file.path(output_dir, current_file))
}

cat("\nAll files finished P50 optimal habitat filtering and value truncation.\n")