library(ncdf4)
library(dplyr)
library(writexl)

# Clear all objects from global environment
rm(list = ls())

# =========================================================================
# Step 1: Create 0.25° regular grid center points
# =========================================================================
# Grid resolution (degrees)
reso <- 0.25

# Grid boundary edges (left/bottom edges of each grid cell)
lon_break <- seq(130, 229, by = reso)  # Longitude range: 130°E to 229°E
lat_break <- seq(-20, 19, by = reso)   # Latitude range: 20°S to 19°N

# Create grid points from boundary edges
grid_points <- expand.grid(
  lon_edge = lon_break,
  lat_edge = lat_break
)

# Calculate grid cell center coordinates (edge + half resolution)
grid_points$lon_center <- grid_points$lon_edge + reso / 2
grid_points$lat_center <- grid_points$lat_edge + reso / 2

# Generate unique grid ID for each cell
grid_points$grid_id <- paste("Lon", round(grid_points$lon_center, 1), 
                             "Lat", round(grid_points$lat_center, 1), sep = "_")

# Keep only required columns
grid_points <- grid_points[, c("lon_center", "lat_center", "grid_id")]
alldata <- grid_points

# =========================================================================
# Step 2: Define global parameters for file processing
# =========================================================================
# Time period list (matches CMIP6 file naming convention)
periods <- c(
  "201501-201912", "202001-202412", "202501-202912",
  "203001-203412", "203501-203912", "204001-204412",
  "204501-204912", "205001-205412", "205501-205912",
  "206001-206412", "206501-206912", "207001-207412",
  "207501-207912", "208001-208412", "208501-208912",
  "209001-209412", "209501-209912", "210001-210012"
)

# Depth levels (meters)
depths <- c(0, 50, 100, 150, 200, 250, 300)
depth_names <- c("0m", "50m", "100m", "150m", "200m", "250m", "300m")

# Climate scenarios
scenarioList <- c("ssp126", "ssp245", "ssp370", "ssp585")

# CMIP6 model name
model <- "MPI-ESM1-2-HR"

# Root directory for NetCDF files
data_path <- "E:/dfad_bio/second_analysis/cmip_50km/o2"

# =========================================================================
# Step 3: Main processing loop across climate scenarios
# =========================================================================
for (scenario in scenarioList) {
  cat("Processing scenario:", scenario, "\n")
  
  # Create empty result columns for each time period and depth level
  for (period in periods) {
    for (depth_name in depth_names) {
      col_name <- paste(scenario, "o2", period, depth_name, "mean", sep = "_")
      alldata[[col_name]] <- NA
    }
  }
  
  # Precompute spatial indices using the first valid file (assumes identical grid across all files)
  spatial_indices <- NULL
  first_file_found <- FALSE
  
  # Find the first accessible file to build spatial index
  for (period in periods) {
    file_name <- paste0(data_path, "/o2_Omon_", model, "_", 
                        scenario, "_r1i1p1f1_gn_", period, ".nc")
    
    if (file.exists(file_name)) {
      cat("Using file to build spatial index:", file_name, "\n")
      
      # Open NetCDF file with error handling
      tryCatch({
        ncfile <- nc_open(file_name)
        
        # Extract 2D curvilinear grid coordinates
        lon2d <- ncvar_get(ncfile, "longitude")
        lat2d <- ncvar_get(ncfile, "latitude")
        
        # Flatten 2D grid to 1D vector
        lon_vec <- as.vector(lon2d)
        lat_vec <- as.vector(lat2d)
        
        # Precompute nearest neighbor grid indices for all target points
        spatial_indices <- matrix(NA, nrow = nrow(alldata), ncol = 2)
        nlon <- dim(lon2d)[1]
        
        cat("Calculating nearest neighbor grid indices...\n")
        for (i in 1:nrow(alldata)) {
          current_lon <- alldata$lon_center[i]
          current_lat <- alldata$lat_center[i]
          
          # Euclidean distance calculation
          distances <- sqrt((lon_vec - current_lon)^2 + (lat_vec - current_lat)^2)
          min_index <- which.min(distances)
          
          # Convert 1D index to 2D matrix indices
          spatial_indices[i, 1] <- ((min_index - 1) %% nlon) + 1  # i dimension
          spatial_indices[i, 2] <- floor((min_index - 1) / nlon) + 1  # j dimension
          
          # Print progress
          if (i %% 1000 == 0) {
            cat("Completed", i, "/", nrow(alldata), "points for spatial index\n")
          }
        }
        
        nc_close(ncfile)
        first_file_found <- TRUE
        cat("Spatial index built successfully\n")
        break  # Exit loop after first valid file
      }, error = function(e) {
        cat("Failed to open file", file_name, ":", conditionMessage(e), "\n")
        cat("Trying next file...\n")
      })
    }
  }
  
  if (!first_file_found) {
    warning(paste("No accessible files found for scenario:", scenario))
    next
  }
  
  # Process each time period using precomputed spatial index
  for (period in periods) {
    cat("Processing time period:", period, "\n")
    
    # Define NetCDF file path
    file_name <- paste0(data_path, "/o2_Omon_", model, "_", 
                        scenario, "_r1i1p1f1_gn_", period, ".nc")
    
    # Skip if file does not exist
    if (!file.exists(file_name)) {
      warning(paste("File does not exist:", file_name))
      next
    }
    
    # Open NetCDF file with error handling
    tryCatch({
      ncfile <- nc_open(file_name)
    }, error = function(e) {
      warning(paste("Failed to open file:", file_name, ":", conditionMessage(e)))
      cat("Skipping this file, proceeding to next time period\n")
      return(NULL)  # Return to main loop to process next period
    })
    
    # Skip if file opening failed
    if (!exists("ncfile") || is.null(ncfile)) {
      next
    }
    
    # Extract dissolved oxygen (o2) data with error handling
    o2_data <- tryCatch({
      ncvar_get(ncfile, "o2")
    }, error = function(e) {
      cat("Failed to extract o2 data:", conditionMessage(e), "\n")
      cat("Setting all depth columns for current period to NA...\n")
      
      # Set all depth columns for current period to NA
      for (depth_idx in 1:length(depths)) {
        depth_name <- depth_names[depth_idx]
        col_name <- paste(scenario, "o2", period, depth_name, "mean", sep = "_")
        alldata[[col_name]] <- NA
      }
      
      # Close file
      nc_close(ncfile)
      return(NULL)  # Return NULL to indicate failure
    })
    
    # Skip current period if data extraction failed
    if (is.null(o2_data)) {
      cat("Skipped time period:", period, "\n")
      next
    }
    
    # Get data dimension information
    dims <- dim(o2_data)
    cat("o2 data dimensions:", paste(dims, collapse = " x "), "\n")
    
    # Check if depth dimension exists
    has_depth <- length(dims) == 4
    if (!has_depth) {
      cat("Warning: o2 data has no depth dimension, only surface data will be processed\n")
    }
    
    # Extract depth values if available
    depth_values <- NULL
    if (has_depth) {
      # Search for depth dimension in file
      depth_dim_names <- c()
      for (dim_name in names(ncfile$dim)) {
        if (grepl("lev|depth|olevel", dim_name, ignore.case = TRUE)) {
          depth_dim_names <- c(depth_dim_names, dim_name)
        }
      }
      
      if (length(depth_dim_names) > 0) {
        depth_dim_name <- depth_dim_names[1]
        depth_values <- ncvar_get(ncfile, depth_dim_name)
        cat("Found depth dimension:", depth_dim_name, "\n")
        cat("Depth values:", head(depth_values), "...\n")
      } else {
        cat("Warning: No depth dimension found in file\n")
        has_depth <- FALSE
      }
    }
    
    # Process each depth level using precomputed spatial index
    for (depth_idx in 1:length(depths)) {
      target_depth <- depths[depth_idx]
      depth_name <- depth_names[depth_idx]
      
      cat("Processing depth:", target_depth, "meters\n")
      
      # Result column name
      col_name <- paste(scenario, "o2", period, depth_name, "mean", sep = "_")
      
      # Calculate temporal mean for each grid point
      for (i in 1:nrow(alldata)) {
        i_index <- spatial_indices[i, 1]
        j_index <- spatial_indices[i, 2]
        
        # Extract data based on depth dimension availability
        if (has_depth && !is.null(depth_values)) {
          # Find closest depth level in file
          depth_idx_in_file <- which.min(abs(depth_values - target_depth))
          # Extract all time steps for target depth
          o2_values <- o2_data[i_index, j_index, depth_idx_in_file, ]
        } else if (has_depth) {
          # Use first depth level if no depth values found
          o2_values <- o2_data[i_index, j_index, 1, ]
        } else {
          # No depth dimension, extract directly
          o2_values <- o2_data[i_index, j_index, ]
        }
        
        # Compute mean value (exclude NA)
        alldata[i, col_name] <- mean(o2_values, na.rm = TRUE)
        
        # Print progress
        if (i %% 1000 == 0) {
          cat("Depth", target_depth, "m - Completed", i, "/", nrow(alldata), "points\n")
        }
      }
    }
    
    # Close NetCDF file
    nc_close(ncfile)
    cat("Time period", period, "processing completed\n")
  }
  
  cat("All time periods for scenario", scenario, "completed!\n")
}

# =========================================================================
# Step 4: Export final result to Excel
# =========================================================================
output_path <- "E:/dfad_bio/second_analysis/regional_data/o2_multiple_depths.xlsx"
write_xlsx(alldata, output_path)

cat("All processing completed! Results saved to:", output_path, "\n")