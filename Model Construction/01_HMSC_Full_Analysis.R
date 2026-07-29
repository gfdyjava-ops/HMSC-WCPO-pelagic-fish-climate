#=========================================================================
# Step 1: Load & Automatically Install Required R Packages
#=========================================================================
# Clear global environment and garbage collection
rm(list = ls())
gc()

# Set your working directory (MODIFY THIS PATH BEFORE RUNNING)
setwd("E:/nnnc/")

# List all dependent packages
required_packages <- c(
  "Hmsc", "dplyr", "tibble", "ggplot2", "corrplot", "igraph",
  "RColorBrewer", "vegan", "tidyr", "reshape2", "readxl", "coda"
)

# Install missing packages
new_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(new_packages) > 0) {
  install.packages(new_packages, dependencies = TRUE)
}

# Load all packages invisibly
invisible(lapply(required_packages, library, character.only = TRUE))

#=========================================================================
# Step 2: Data Import, Cleaning and Matrix Construction
#=========================================================================
# Read matched observational dataset
df <- read_xlsx("matched_data_unique_cols.xlsx")

# Define all target pelagic fish species abbreviations
species_cols <- c(
  "SKJ", "YFTS", "YFTL", "BETS", "BETL", "RRU", "TRI", "BLM", "BUM",
  "DOL", "MSD", "FAL", "RMB", "CNT", "WAH", "RMV", "OCS", "GBA", "MAN"
)

# Data preprocessing: NA imputation to 0, convert abundance to binary presence-absence (0/1)
df <- df %>%
  mutate(across(all_of(species_cols), ~ replace(., is.na(.), 0))) %>%
  mutate(across(all_of(species_cols), ~ if_else(. > 0, 1, 0)))

# Response matrix Y: species presence-absence matrix (sites × species)
Y <- as.matrix(df %>% select(all_of(species_cols)))

# Explanatory environmental variables: potential temperature, chlorophyll-a, dissolved oxygen
XData <- df %>% select(thetao_0, chl_0, o2_0)

# Design matrix for hierarchical random effects
studyDesign <- df %>%
  transmute(
    grid_cell = factor(paste0(round(LATITUDE * 2) / 2, "_", round(LONGITUDE * 2) / 2)),
    year_month = factor(paste(YY, MM, sep = "_")),
    vessel = factor(VesselName)
  ) %>%
  as.data.frame()

# Define three random effect levels
rL_space  <- HmscRandomLevel(units = levels(studyDesign$grid_cell))   # Spatial grid cell
rL_time   <- HmscRandomLevel(units = levels(studyDesign$year_month))  # Temporal month-year
rL_vessel <- HmscRandomLevel(units = levels(studyDesign$vessel))     # Sampling vessel bias

#=========================================================================
# Step 3: Build and Fit Hierarchical Bayesian HMSC Probit Model
#=========================================================================
# Model initialization: probit distribution for binary occupancy data
model <- Hmsc(
  Y = Y,
  XData = XData,
  XFormula = ~ .,
  studyDesign = studyDesign,
  ranLevels = list(grid_cell = rL_space, year_month = rL_time, vessel = rL_vessel),
  distr = "probit"
)

# MCMC sampling parameters for Bayesian inference
thin <- 100
samples <- 1000
transient <- 2000
nChains <- 8

# Run parallel MCMC sampling
model_sampled <- sampleMcmc(
  model,
  thin = thin,
  samples = samples,
  transient = transient,
  nChains = nChains,
  verbose = TRUE,
  nParallel = nChains
)

# Save fitted full model object for review and re-analysis
saveRDS(model_sampled, file = "hmsc/model_sampled.rds")

#=========================================================================
# Step 4: Model Convergence Diagnostics & Goodness-of-Fit Evaluation
#=========================================================================
# Convert posterior samples to coda object for convergence test
mpost <- convertToCodaObject(model_sampled)

# Gelman-Rubin potential scale reduction factor (PSRF < 1.05 indicates convergence)
gelman_beta <- gelman.diag(mpost$Beta, multivariate = FALSE)$psrf

# Effective sample size of environmental coefficients
ess_beta <- effectiveSize(mpost$Beta)

# Predict fitted values and calculate model fit metrics
preds <- computePredictedValues(model_sampled)
MF <- evaluateModelFit(hM = model_sampled, predY = preds)

# Average AUC and Tjur's R² across all species
AUC_values    <- sapply(MF$AUC, mean)
TjurR2_values <- sapply(MF$TjurR2, mean)

#=========================================================================
# Step 5: Variance Partitioning Among Fixed and Random Components
#=========================================================================
VP <- computeVariancePartitioning(model_sampled)

# Plot variance partitioning barplot
cols <- RColorBrewer::brewer.pal(9, "Dark2")
plotVariancePartitioning(
  hM = model_sampled,
  VP = VP,
  cols = cols,
  main = "Variance Partitioning of Species Occupancy",
  cex.names = 0.8,
  las = 1,
  args.legend = list(x = "right", inset = c(-0.5, 0), cex = 0.6, bty = "n", xpd = TRUE)
)

# Re-run variance partitioning for random effect components separately
ranefVar <- computeVariancePartitioning(model_sampled)
var_df <- as.data.frame(t(ranefVar$vals)) %>%
  mutate(Species = colnames(Y)) %>%
  pivot_longer(cols = -Species, names_to = "Component", values_to = "Variance")

# Boxplot for random effect variance contribution (English labels)
ggplot(var_df, aes(x = Component, y = Variance, fill = Component)) +
  geom_boxplot(show.legend = FALSE) +
  labs(
    title = "Variance Explained by Hierarchical Random Effects",
    x = "Variance Component",
    y = "Proportion of Explained Variance"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#=========================================================================
# Step 6: Species Residual Co-occurrence Association Network
#=========================================================================
# Compute residual species correlation matrix from latent factors
OmegaCor <- computeAssociations(model_sampled)
supportLevel <- 0.95

# Lower-triangle correlation heatmap
corrplot(
  OmegaCor[[1]]$mean,
  method = "color",
  type = "lower",
  diag = FALSE,
  tl.cex = 0.6,
  tl.col = "black",
  title = "Residual Species Pairwise Associations",
  mar = c(0, 0, 1, 0)
)

# Filter non-significant associations (95% credible interval)
assoc_signif <- OmegaCor[[1]]$mean
assoc_signif[OmegaCor[[1]]$support < supportLevel] <- 0

# Construct undirected weighted association network
net <- graph.adjacency(
  assoc_signif,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

# Set edge attributes: green = positive association, red = negative association
E(net)$color  <- ifelse(E(net)$weight > 0, "#2E7D32", "#C62828")
E(net)$width  <- abs(E(net)$weight) * 3
V(net)$size   <- 8
V(net)$label.cex <- 0.7

# Circular layout network plot
plot(
  net,
  layout = layout_in_circle,
  vertex.label.color = "black",
  main = "Significant Species Association Network (p > 0.95 support)"
)

#=========================================================================
# Step 7: Environmental Variable Posterior Effect Estimates
#=========================================================================
# Extract posterior distribution of fixed environmental coefficients
postBeta <- getPostEstimate(model_sampled, parName = "Beta")

# Built-in HMSC significance plot
plotBeta(
  model_sampled,
  post = postBeta,
  param = "Sign",
  supportLevel = supportLevel,
  plotTree = FALSE,
  spNamesNumbers = c(TRUE, FALSE)
)

# Organize posterior mean and support probability into tidy dataframe
beta_table <- data.frame(
  Variable = rep(colnames(XData), each = ncol(Y)),
  Species  = rep(colnames(Y), times = ncol(XData)),
  Mean     = as.vector(postBeta$mean),
  Support  = as.vector(postBeta$support)
)

# Bar plot of environmental effect magnitude (SCI standard)
ggplot(beta_table, aes(x = Variable, y = Mean, fill = Support)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_gradient2(low = "#31688E", mid = "white", high = "#C93312", midpoint = 0.5) +
  facet_wrap(~Species, scales = "free_y", ncol = 5) +
  coord_flip() +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
  labs(
    title = "Posterior Mean Effects of Ocean Environmental Variables on Species Occupancy",
    x = "Environmental Predictor",
    y = "Posterior Mean Coefficient",
    fill = "Posterior Support Probability"
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))

#=========================================================================
# Step 8: Single Species Niche Response Gradient Curve
#=========================================================================
# Focus variable: potential temperature thetao_0
focal_var <- "thetao_0"

# Create continuous environmental gradient for prediction
gradient <- constructGradient(model_sampled, focalVariable = focal_var)

# Predict expected occupancy along gradient
predY <- predict(
  model_sampled,
  XData = gradient$XDataNew,
  studyDesign = gradient$studyDesignNew,
  ranLevels = gradient$rLNew,
  expected = TRUE
)

# Plot niche response curve for RRU as example
plotGradient(
  model_sampled,
  gradient,
  predY,
  measure = "Y",
  index = which(colnames(Y) == "RRU"),
  showData = TRUE,
  main = paste0("Occupancy Response Curve of RRU to ", focal_var)
)

#=========================================================================
# Step 9: Spatial Latent Random Factor Interpretation
#=========================================================================
# Extract spatial random loadings (Lambda parameter)
space_effects <- getPostEstimate(model_sampled, parName = "Lambda")

# Print posterior mean matrix for reference
print(space_effects$mean)

# Screen significant positive/negative latent factor loadings
positive_effects <- which(space_effects$support > 0.95, arr.ind = TRUE)
negative_effects <- which(space_effects$support < 0.05, arr.ind = TRUE)

# Species loading on the first spatial latent factor
latent_factor1 <- space_effects$mean[1, ]

# Scatter plot
plot(
  latent_factor1,
  main = "Species Loading on First Spatial Latent Factor",
  xlab = "Species ID",
  ylab = "Posterior Loading Value",
  pch = 16,
  col = "#2166AC"
)
abline(h = 0, lty = 2, col = "black")

#=========================================================================
# Step 10: Species Clustering Based on Environmental Response Similarity
#=========================================================================
# Cluster species by correlation of environmental response coefficients
beta_cor <- cor(postBeta$mean)
species_dist <- as.dist(1 - beta_cor)
species_clust <- hclust(species_dist, method = "ward.D2")

# Dendrogram plot with 3 functional groups highlighted
plot(
  species_clust,
  hang = -1,
  main = "Hierarchical Clustering of Species by Environmental Response Profile",
  xlab = "",
  sub = "",
  cex = 0.6
)
rect.hclust(species_clust, k = 3, border = 2:5)

#=========================================================================
# Step 11: Model Selection via WAIC Criterion
#=========================================================================
waic_value <- computeWAIC(model_sampled)
cat("Model WAIC value for HMSC probit model: ", waic_value, "\n")

#=========================================================================
# Step 12: Export All Results for Supplementary Materials
#=========================================================================
# Compile all key outputs into a single list object
full_results <- list(
  fitted_model        = model_sampled,
  variance_partition  = VP,
  species_association = OmegaCor,
  env_posterior_beta  = postBeta,
  model_fit_metrics   = MF,
  spatial_latent_load = space_effects,
  convergence_psrf    = gelman_beta,
  effective_sample    = ess_beta,
  waic_score          = waic_value
)

# Save complete analysis results
saveRDS(full_results, file = "hmsc/full_analysis_results.rds")

# Export species-level fit metrics as CSV table for supplement
summary_fit_table <- data.frame(
  Species = colnames(Y),
  Mean_AUC = AUC_values,
  Mean_TjurR2 = TjurR2_values
)
write.csv(summary_fit_table, file = "hmsc/species_fit_summary.csv", row.names = FALSE)

#=========================================================================
# End of HMSC Full Analysis Pipeline
# Session information for reproducibility (run manually in review)
# sessionInfo()