# ===================== Load core required packages =====================
library(Hmsc)
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(data.table)

# ===================== Step 1: Load fitted models and preprocess =====================
# Set root working directory (modify this path according to your disk)
setwd("E:/dfad_bio/")

# Load cross-validated 4-chain fitted HMSC models
models.fitted.cv <- readRDS("third_analysis/pa_abundance_models.rds")

# Combine four parallel MCMC chains for PA and abundance models respectively
modelpa <- c(models.fitted.cv[[1]]$pa_model,
             models.fitted.cv[[2]]$pa_model,
             models.fitted.cv[[3]]$pa_model,
             models.fitted.cv[[4]]$pa_model)

modelab <- c(models.fitted.cv[[1]]$abundance_model,
             models.fitted.cv[[2]]$abundance_model,
             models.fitted.cv[[3]]$abundance_model,
             models.fitted.cv[[4]]$abundance_model)

# Function to strip redundant random effect structures to save memory during projection
strip_random_effects <- function(m) {
  m$studyDesign <- NULL
  m$ranLevels <- NULL
  m$rL <- NULL
  m$rLNames <- NULL
  m$ranLevelsUsed <- NULL
  m$rLPar <- NULL
  m$nr <- 0
  return(m)
}

# Assemble processed model list: [[1]] PA probit model; [[2]] abundance lognormal model
models <- list(strip_random_effects(modelpa), strip_random_effects(modelab))

# ===================== Step 2: Define global fixed parameters =====================
# Four climate SSP scenarios
ssps <- c("126", "245", "370", "585")

# Future projection time periods
periods <- c("2015-2019", "2020-2029", "2030-2039", "2040-2049",
             "2050-2059", "2060-2069", "2070-2079", "2080-2089",
             "2090-2099", "2100")

# Environmental driver data directory (no Chinese path)
env_dir <- "second_analysis/regional_data/processed_timeseries_xlsx/"

# Extract predictor variable column names consistent with model training data
model_x_cols <- colnames(models[[1]]$XData)

# Batch size for block prediction to avoid out-of-memory error
batch_size <- 1000

# List for optional storage of all scenario results
matrix_results <- list()

# ===================== Step 3: Nested loop over SSP scenarios & time periods =====================
for (ssp in ssps) {
  for (target_period in periods) {
    
    # Construct full file name and full path
    file_name <- paste0("ssp", ssp, "_", target_period, ".xlsx")
    file_path <- file.path(env_dir, file_name)
    
    # Skip if target environmental file does not exist
    if (!file.exists(file_path)) {
      cat("File missing, skip: ", file_name, "\n")
      next
    }
    cat("Currently processing file: ", file_name, "\n")
    
    # Read Excel file and remove rows with NA in key environmental variables
    env <- tryCatch({
      read_xlsx(file_path) %>% drop_na(starts_with(c("chl","o2","thetao")))
    }, error = function(e) {
      cat("File reading failed, skip. Error message: ", e$message, "\n")
      return(NULL)
    })
    if (is.null(env)) next
    
    # Subset consistent predictors and unit conversion for environmental variables
    env_data <- env %>%
      select(all_of(model_x_cols)) %>%
      as.data.frame() %>%
      mutate(
        across(matches("^chl_"), ~ .x * 1e6),
        across(matches("^o2_"), ~ .x * 1000),
        across(matches("^thetao_"), ~ .x)
      )
    
    # Skip empty dataset after filtering
    if (nrow(env_data) == 0) {
      cat("No valid environmental records, skip: ", file_name, "\n")
      next
    }
    
    # Split dataset into multiple batches
    n_rows <- nrow(env_data)
    n_batches <- ceiling(n_rows / batch_size)
    batch_pa_list <- list()
    batch_ab_list <- list()
    batch_final_list <- list()
    
    # Iterate each batch for block prediction
    for (batch in 1:n_batches) {
      cat("  Processing batch ", batch, "/", n_batches, "\n")
      start_row <- (batch - 1) * batch_size + 1
      end_row <- min(batch * batch_size, n_rows)
      env_batch <- env_data[start_row:end_row, , drop = FALSE]
      
      # PA (presence-absence) probability prediction
      sp.grad <- prepareGradient(hM = models[[1]], XDataNew = env_batch)
      pred_pa <- predict(models[[1]], Gradient = sp.grad, type = "response", expected = TRUE, predictEtaMean = TRUE)
      pred_pa_mean <- Reduce("+", pred_pa) / length(pred_pa)
      
      # Conditional abundance prediction
      sp.grad2 <- prepareGradient(hM = models[[2]], XDataNew = env_batch)
      pred_ab <- predict(models[[2]], Gradient = sp.grad2, type = "response", expected = TRUE, predictEtaMean = TRUE)
      pred_ab_mean <- Reduce("+", pred_ab) / length(pred_ab)
      
      # Final predicted abundance = occurrence probability × conditional abundance
      final_abundance <- pred_pa_mean * pred_ab_mean
      
      # Store single batch output
      batch_pa_list[[batch]] <- pred_pa_mean
      batch_ab_list[[batch]] <- pred_ab_mean
      batch_final_list[[batch]] <- final_abundance
      
      # Force remove temporary objects and garbage collection for memory release
      rm(sp.grad, sp.grad2, pred_pa, pred_ab, pred_pa_mean, pred_ab_mean, final_abundance, env_batch)
      gc(full = TRUE, verbose = FALSE)
    }
    
    # Row-bind all batches back to full matrix
    pred_pa_mean_full <- do.call(rbind, batch_pa_list)
    pred_ab_mean_full <- do.call(rbind, batch_ab_list)
    final_abundance_full <- do.call(rbind, batch_final_list)
    
    # Name result list by scenario-period tag
    matrix_key <- paste0("ssp", ssp, "_", target_period)
    current_matrix <- list(
      pred_pa_mean = pred_pa_mean_full,
      pred_ab_mean = pred_ab_mean_full,
      final_abundance = final_abundance_full
    )
    
    # Optional: aggregate all results into one big list
    # matrix_results[[matrix_key]] <- current_matrix
    
    # Save single scenario-period result to independent RDS file
    saveRDS(current_matrix, paste0("third_analysis/projection_output/", matrix_key, ".rds"))
    
    # Clean up all large intermediate variables
    rm(env, env_data, batch_pa_list, batch_ab_list, batch_final_list,
       pred_pa_mean_full, pred_ab_mean_full, final_abundance_full, current_matrix)
    gc(full = TRUE, verbose = FALSE)
    cat("Finished processing and memory released: ", file_name, "\n\n")
  }
}

# Optional: Save full aggregated projection results
saveRDS(matrix_results, "third_analysis/projection_output/all_scenario_projection_results.rds")