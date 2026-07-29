#=========================================================================
# Step 0: Clear environment, install and load required packages
#=========================================================================
rm(list = ls())
gc()

# Set root working directory (modify this path before running on other computers)
setwd("E:/dfad_bio/")

required_packages <- c("Hmsc", "corrplot", "coda")
new_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(new_packages) > 0) {
  install.packages(new_packages, dependencies = TRUE)
}
invisible(lapply(required_packages, library, character.only = TRUE))

# Global fixed parameter
supportLevel <- 0.95

#=========================================================================
# Step 1: Load fitted models and pool MCMC chains
#=========================================================================
# Load cross-validated 4 parallel chains model list
models.fitted.cv <- readRDS("third_analysis/model/pa_abundance_models.Rds")

# Extract PA (presence-absence) and abundance models from four chains
models.pa_list <- lapply(models.fitted.cv, function(x) x$pa_model)
models.ab_list <- lapply(models.fitted.cv, function(x) x$abundance_model)

# Pool chains for posterior inference (convergence test uses original separate chains)
pa_combined <- poolMcmcChains(models.pa_list)
ab_combined <- poolMcmcChains(models.ab_list)

# Unified list for easy calling
pooled_models <- list(
  PA_model = pa_combined,
  Abundance_model = ab_combined
)

#=========================================================================
# Step 2: Residual pairwise species association heatmap
#=========================================================================
## 2.1 PA model significant species association matrix
OmegaCor_PA <- computeAssociations(pa_combined)
sig_corr_PA <- ((OmegaCor_PA[[1]]$support > supportLevel) + 
                  (OmegaCor_PA[[1]]$support < (1 - supportLevel)) > 0) * OmegaCor_PA[[1]]$mean

# Save R object
saveRDS(sig_corr_PA, "output/result1_species_association/pa_sig_association_matrix.rds")

# Export PDF heatmap
pdf("output/result1_species_association/pa_species_association_heatmap.pdf", width = 10, height = 8)
corrplot(
  sig_corr_PA,
  method = "color",
  col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200),
  tl.cex = 0.8,
  tl.col = "black",
  title = "Residual Species Associations (PA Model)",
  mar = c(0, 0, 1, 0)
)
dev.off()

## 2.2 Combined PA & abundance biotic co-occurrence heatmap
OmegaCor_AB <- computeAssociations(ab_combined)
sig_corr_AB <- ((OmegaCor_AB[[1]]$support > supportLevel) + 
                  (OmegaCor_AB[[1]]$support < (1 - supportLevel)) > 0) * OmegaCor_AB[[1]]$mean

pdf("output/species_biotic_association_pa_ab.pdf", width = 12, height = 6)
par(mfrow = c(1, 2))
# Left: PA model
corrplot(
  sig_corr_PA,
  method = "color",
  col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200),
  tl.cex = 0.6,
  tl.col = "black",
  title = "Spatial Residual Co-occurrence (PA Model)",
  mar = c(0, 0, 1, 0)
)
# Right: Abundance model
corrplot(
  sig_corr_AB,
  method = "color",
  col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200),
  tl.cex = 0.6,
  tl.col = "black",
  title = "Spatial Residual Co-occurrence (Abundance Model)",
  mar = c(0, 0, 1, 0)
)
dev.off()

#=========================================================================
# Step 3: MCMC Convergence Diagnostics
# Metrics: Effective Sample Size (ESS), Gelman-Rubin PSRF
# Acceptance rule: ESS > 200, PSRF < 1.05
#=========================================================================
## 3.1 PA model convergence calculation
beta_mcmc_PA <- coda::mcmc.list(lapply(models.pa_list, function(m) as.mcmc(convertToCodaObject(m)$Beta)))
gamma_mcmc_PA <- coda::mcmc.list(lapply(models.pa_list, function(m) as.mcmc(convertToCodaObject(m)$Gamma)))

ess_beta_PA  <- effectiveSize(beta_mcmc_PA)
ess_gamma_PA <- effectiveSize(gamma_mcmc_PA)

psrf_beta_PA  <- gelman.diag(beta_mcmc_PA, multivariate = FALSE)$psrf
psrf_gamma_PA <- gelman.diag(gamma_mcmc_PA, multivariate = FALSE)$psrf

## 3.2 Abundance model convergence calculation
beta_mcmc_AB  <- coda::mcmc.list(lapply(models.ab_list, function(m) as.mcmc(convertToCodaObject(m)$Beta)))
gamma_mcmc_AB <- coda::mcmc.list(lapply(models.ab_list, function(m) as.mcmc(convertToCodaObject(m)$Gamma)))

ess_beta_AB  <- effectiveSize(beta_mcmc_AB)
ess_gamma_AB <- effectiveSize(gamma_mcmc_AB)

psrf_beta_AB  <- gelman.diag(beta_mcmc_AB, multivariate = FALSE)$psrf
psrf_gamma_AB <- gelman.diag(gamma_mcmc_AB, multivariate = FALSE)$psrf

## 3.3 Plot ESS & PSRF distribution histograms
pdf("third_analysis/diagnosis/convergence_ess_psrf_hist.pdf", width = 10, height = 8)
par(mfrow = c(2, 2))
hist(ess_beta_PA, breaks = 30, col = "#90CAF9", main = "PA Model Beta ESS Distribution", xlab = "Effective Sample Size")
hist(psrf_beta_PA[,1], breaks = 30, col = "#90CAF9", main = "PA Model Beta PSRF Distribution", xlab = "Potential Scale Reduction Factor")
hist(ess_beta_AB, breaks = 30, col = "#FFCC80", main = "Abundance Model Beta ESS Distribution", xlab = "Effective Sample Size")
hist(psrf_beta_AB[,1], breaks = 30, col = "#FFCC80", main = "Abundance Model Beta PSRF Distribution", xlab = "Potential Scale Reduction Factor")
dev.off()

## 3.4 Save convergence results
convergence_output <- list(
  ESS_matrix = cbind(ess_beta_PA, ess_beta_AB, ess_gamma_PA, ess_gamma_AB),
  PSRF_Beta  = cbind(psrf_beta_PA, psrf_beta_AB),
  PSRF_Gamma = cbind(psrf_gamma_PA, psrf_gamma_AB)
)
saveRDS(convergence_output, "third_analysis/diagnosis/convergence_diagnosis_results.rds")

## 3.5 Print summary statistics for manuscript text
cat("===== PA Model Convergence Summary =====\n")
summary(psrf_beta_PA[,1])
summary(psrf_gamma_PA[,1])

cat("===== Abundance Model Convergence Summary =====\n")
summary(psrf_beta_AB[,1])
summary(psrf_gamma_AB[,1])

#=========================================================================
# Step 4: Model predictive performance evaluation
# Index: AUC for PA model, SR² for abundance model
#=========================================================================
pred_PA <- computePredictedValues(models.pa_list[[3]])
pred_AB <- computePredictedValues(models.ab_list[[2]])

fit_result_PA <- evaluateModelFit(hM = pa_combined, predY = pred_PA)
fit_result_AB <- evaluateModelFit(hM = ab_combined, predY = pred_AB)

cat("\n===== PA Model Species-level AUC Summary =====\n")
summary(fit_result_PA$AUC)
cat("===== Abundance Model Species-level SR² Summary =====\n")
summary(fit_result_AB$SR2)

# Export fitting metric histogram
pdf("third_analysis/diagnosis/model_fit_metrics_hist.pdf", width = 10, height = 5)
par(mfrow = c(1, 2))
hist(fit_result_PA$AUC, col = "#81D4FA", main = "PA Model Species AUC", xlab = "AUC Value")
hist(fit_result_AB$SR2, col = "#FFAB91", main = "Abundance Model Species SR²", xlab = "SR² Value")
dev.off()

#=========================================================================
# Step 5: Variance partitioning analysis
# Decompose total explained variance into environmental fixed effects and random terms
#=========================================================================
VP_PA <- computeVariancePartitioning(pa_combined)
VP_AB <- computeVariancePartitioning(ab_combined)

pdf("output/result3_variance_partition/variance_partition_pa_ab.pdf", width = 10, height = 8)
plotVariancePartitioning(hM = pa_combined, VP = VP_PA, main = "Variance Partitioning: PA Model")
plotVariancePartitioning(hM = ab_combined, VP = VP_AB, main = "Variance Partitioning: Abundance Model")
dev.off()

saveRDS(VP_PA, "output/result3_variance_partition/var_partition_pa.rds")
saveRDS(VP_AB, "output/result3_variance_partition/var_partition_abundance.rds")

#=========================================================================
# Step 6: Posterior environmental fixed effects visualization
#=========================================================================
postBeta_PA <- getPostEstimate(pa_combined, parName = "Beta")
postBeta_AB <- getPostEstimate(ab_combined, parName = "Beta")

saveRDS(postBeta_PA, "output/result4_env_effect/env_beta_pa_posterior.rds")
saveRDS(postBeta_AB, "output/result4_env_effect/env_beta_ab_posterior.rds")

pdf("output/result4_env_effect/env_effect_support_plot.pdf", width = 6, height = 8)
plotBeta(
  hM = pa_combined,
  post = postBeta_PA,
  param = "Support",
  supportLevel = supportLevel,
  plotTree = TRUE,
  smallplot = c(0.99, 1, 0, 1),
  main = "Environmental Effect Posterior Support (PA Model)"
)
plotBeta(
  hM = ab_combined,
  post = postBeta_AB,
  param = "Support",
  supportLevel = supportLevel,
  plotTree = TRUE,
  smallplot = c(0.99, 1, 0, 1),
  main = "Environmental Effect Posterior Support (Abundance Model)"
)
dev.off()

#=========================================================================
# Step 7: Posterior summary of spatial random factor Rho
#=========================================================================
coda_obj_PA <- convertToCodaObject(pa_combined)
coda_obj_AB <- convertToCodaObject(ab_combined)

cat("\n===== PA Model Spatial Random Rho Posterior Summary =====\n")
summary(coda_obj_PA$Rho)
cat("===== Abundance Model Spatial Random Rho Posterior Summary =====\n")
summary(coda_obj_AB$Rho)

#=========================================================================
# Step 8: MCMC trace plots for Beta coefficients
#=========================================================================
saveRDS(coda_obj_PA, "output/mcmc_coda_pa_model.rds")
saveRDS(coda_obj_AB, "output/mcmc_coda_abundance_model.rds")

pdf("output/result2_model_performance/mcmc_beta_trace_plot.pdf", width = 10, height = 8)
plot(coda_obj_PA$Beta[, 1:266], main = "MCMC Trace of Beta Coefficients (PA Model)")
plot(coda_obj_AB$Beta[, 1:266], main = "MCMC Trace of Beta Coefficients (Abundance Model)")
dev.off()

#=========================================================================
# End of full analytical pipeline
# Run sessionInfo() for code availability statement in supplementary materials
# sessionInfo()