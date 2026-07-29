library(vegan)
library(dplyr)
library(tidyr)
library(sf)
library(rnaturalearth)
library(viridis)

# ===================== 1. Basic path & parameter configuration =====================
input_path  <- "/Users/liuliwen/Desktop/paper_output/sampling_biomass_prediction/"
output_path <- "/Users/liuliwen/Desktop/paper_output/results/01_ecological_index_change_data/"
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

# Four climate SSP scenarios
scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")

# World coastline base map object (reserved for potential later plotting)
world <- ne_countries(scale = "medium", returnclass = "sf")

# Full target species list
species_cols <- c("SKJ","YFT","BET","RRU","TRI","BLM","BUM","DOL","MSD","FAL","RMB","WAH","OCS","GBA")

# ===================== 2. Core function: clean species matrix & calculate all alpha diversity indices =====================
# Replace NA with 0 and convert to numeric matrix
get_clean_sp <- function(data) {
  sp_data <- data[, species_cols]
  sp_data[is.na(sp_data)] <- 0
  return(as.matrix(sp_data))
}

# Calculate 6 community ecological indices
calc_all_indices <- function(data) {
  com_matrix <- get_clean_sp(data)
  
  # 1. Species richness
  richness  <- rowSums(com_matrix)
  # 2. Shannon-Wiener diversity index
  shannon   <- diversity(com_matrix, index = "shannon")
  # 3. Simpson diversity index
  simpson   <- diversity(com_matrix, index = "simpson")
  # 4. Pielou evenness index
  pielou    <- shannon / log(richness + 1e-6)
  pielou[richness <= 0.1] <- 0
  # 5. Margalef richness index
  margalef  <- (richness - 1) / log(richness + 1e-6)
  # 6. Dominance percentage of the most abundant species
  row_max_abund <- apply(com_matrix, 1, max)
  dominance <- ifelse(richness == 0, 0, (row_max_abund / richness) * 100)
  
  return(list(
    richness = richness,
    shannon = shannon,
    simpson = simpson,
    pielou = pielou,
    margalef = margalef,
    dominance = dominance
  ))
}

# ===================== 3. Baseline present-day (2015-2019) index calculation =====================
# Load baseline period data (ssp126_2015-2019 as current status)
present_raw <- readRDS(file.path(input_path, "ssp126_2015-2019.rds"))
present_pa  <- present_raw$pred_pa_mean

# Extract geographic coordinates
present_lon <- present_pa[, 2]
present_lat <- present_pa[, 3]

# Compute baseline ecological indicators list
present_indices <- calc_all_indices(present_pa)

# Convert baseline indices to tidy long-format dataframe for storage
present_index_df <- data.frame(
  lon = present_lon,
  lat = present_lat,
  do.call(cbind, present_indices)
)

# Save baseline absolute value dataset
saveRDS(present_index_df, file.path(output_path, "present_day_absolute_indices.rds"))

# ===================== 4. Future 2100 SSP scenarios percentage change calculation =====================
all_future_result_list <- list()

# Loop over each SSP scenario
for (ssp in scenarios) {
  # Load 2100 projection result
  future_file_name <- paste0(ssp, "_2100.rds")
  future_data <- readRDS(file.path(input_path, future_file_name))
  future_indices <- calc_all_indices(future_data$pred_pa_mean)
  
  # Calculate relative percentage change for each index
  for (index_name in names(present_indices)) {
    # Formula: (Future - Present) / Present * 100, add tiny offset to avoid division by zero
    percent_change <- ((future_indices[[index_name]] - present_indices[[index_name]]) / (present_indices[[index_name]] + 1e-6)) * 100
    
    # Assemble long-format dataframe
    temp_df <- data.frame(
      lon = present_lon,
      lat = present_lat,
      change_pct = percent_change,
      SSP_scenario = toupper(ssp),
      index_type = index_name
    )
    
    list_key <- paste0(ssp, "_", index_name)
    all_future_result_list[[list_key]] <- temp_df
  }
}

# Merge all scenarios & all indices into one complete long table
final_future_change_df <- bind_rows(all_future_result_list)

# Save full future percentage change dataset
saveRDS(final_future_change_df, file.path(output_path, "future_ssp_2100_index_percent_change.rds"))

# Optional: Split and save each index separately for easy subsequent plotting
unique_index_names <- unique(final_future_change_df$index_type)
for (idx in unique_index_names) {
  single_index_df <- filter(final_future_change_df, index_type == idx)
  saveRDS(single_index_df, file.path(output_path, paste0("change_", idx, "_all_ssp.rds")))
}

cat("Data calculation completed. All index tables saved to output folder.\n")