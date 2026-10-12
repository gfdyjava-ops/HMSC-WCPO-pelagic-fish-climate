# ===================== Dual Model Training Code with Fixed XData Matrix Type Error (Official Scale Version) =====================
library(Hmsc)
library(doParallel)
library(foreach)
library(ape)
library(rotl)
library(phytools)
library(dplyr)
library(readxl)
library(RhpcBLASctl)

# -------------------------- 1. Basic Configuration -------------------------
data_path <- "E:\\df.xlsx"
output_model_path <- "E:\\pa_abundance_models.Rds"
species_cols <- c("SKJ","YFT","BET","RRU","TRI","BLM","BUM","DOL","MSD","FAL","RMB","WAH","OCS","GBA")
env_cols <- grep("^(thetao|chl|o2)_", names(read_xlsx(data_path)), value = TRUE)

# -------------------------- 2. Data Preprocessing (Manual scale removed, rest unchanged) -------------------------
df <- read_xlsx(data_path) %>%
  # Process latitude and longitude
  mutate(
    LATITUDE = as.numeric(LATITUDE),
    LONGITUDE = as.numeric(LONGITUDE)
  ) %>%
  filter(
    !is.na(LATITUDE), !is.na(LONGITUDE),
    LATITUDE > -90 & LATITUDE < 90,
    LONGITUDE > -180 & LONGITUDE < 180
  ) %>%
  # Process species columns
  mutate(across(all_of(species_cols), ~ as.numeric(replace(., is.na(.) | . < 0, 0)))) %>%
  # Process environmental variables (Core: keep numeric conversion only, remove manual scale)
  mutate(across(all_of(env_cols), as.numeric)) %>%
  filter(complete.cases(across(all_of(env_cols)))) %>%
  # [Removed] Manual scale line: mutate(across(all_of(env_cols), ~ as.vector(scale(.)))) %>%
  # Spatial / temporal random effects (Unchanged)
  mutate(
    grid_cell = factor(paste0(round(LATITUDE*4)/4, "_", round(LONGITUDE*4)/4)),
    year_month = factor(paste(YY, MM, sep = "_"))
  )

# Construct response matrix (Unchanged)
Y_abundance <- as.matrix(df %>% select(all_of(species_cols)))
Y_pa <- ifelse(Y_abundance > 0, 1, 0)

# Construct XData (Core: pass raw environmental variables only, ensure it's a standard data.frame)
XData <- df %>% 
  select(all_of(env_cols)) %>%
  as.data.frame()  # Ensure it is a data.frame, not tibble/matrix

# Validate XData type (Optional, for troubleshooting)
str(XData)  # All columns should be numeric type, not matrix

# -------------------------- 3. Phylogenetic Tree Construction (Completely unchanged) -------------------------
sciname_map <- c(
  SKJ = "Katsuwonus pelamis", YFT = "Thunnus albacares", BET = "Thunnus obesus",
  RRU = "Elagatis bipinnulata", TRI = "Canthidermis maculata", BLM = "Istiompax indica",
  BUM = "Makaira nigricans", DOL = "Coryphaena hippurus", MSD = "Decapterus macarellus",
  FAL = "Carcharhinus falciformis", RMB = "Mobula birostris", WAH = "Acanthocybium solandri",
  OCS = "Carcharhinus longimanus", GBA = "Sphyraena barracuda"
)
species_scinames <- unname(sciname_map[species_cols])

taxa_match <- tnrs_match_names(species_scinames)
phylo_tree <- tol_induced_subtree(ott_ids = taxa_match$ott_id, label = "name")
clean_tree_labels <- gsub("_", " ", phylo_tree$tip.label)
inv_map <- setNames(names(sciname_map), sciname_map)
phylo_tree$tip.label <- inv_map[clean_tree_labels]
if(!is.binary(phylo_tree)) phylo_tree <- multi2di(phylo_tree)
phylo_tree <- compute.brlen(phylo_tree, method = "Grafen", power = 0.5)
phylo_cor <- vcv(phylo_tree, corr = TRUE)[species_cols, species_cols]

# -------------------------- 4. Define Dual Model Structure (Only added XScale=TRUE) -------------------------
studyDesign <- df %>% select(grid_cell, year_month) %>% as.data.frame()  # Ensure it is a data.frame
rL_space <- HmscRandomLevel(units = levels(studyDesign$grid_cell))
rL_time  <- HmscRandomLevel(units = levels(studyDesign$year_month))
rL_phylo <- HmscRandomLevel(sData = phylo_cor)

# 4.1 PA Model (Added XScale=TRUE, rest unchanged)
m_pa <- Hmsc(
  Y = Y_pa,
  XData = XData,
  XFormula = ~ .,
  XScale = TRUE,  # [Added] Enable official default automatic scaling
  studyDesign = studyDesign,
  ranLevels = list(grid_cell = rL_space, year_month = rL_time),
  phyloTree = phylo_tree,
  distr = "probit"
)

# 4.2 Abundance Model (Added XScale=TRUE, rest unchanged)
m_abundance <- Hmsc(
  Y = Y_abundance,
  XData = XData,
  XFormula = ~ .,
  XScale = TRUE,  # [Added] Enable official default automatic scaling
  studyDesign = studyDesign,
  ranLevels = list(grid_cell = rL_space, year_month = rL_time),
  phyloTree = phylo_tree,
  distr = "lognormal poisson"
)

# [Added] Extract officially auto-generated scale parameters (shared between PA and abundance models)
scale_params <- list(
  means = m_pa$XScaling$center,  # Training mean of environmental variables
  sds = m_pa$XScaling$scale      # Training standard deviation of environmental variables
)
# Save scale parameters (for subsequent predictions)
saveRDS(scale_params, "E:\\scale_params_official.rds")

# Combine model list (Unchanged)
models <- list(pa_model = m_pa, abundance_model = m_abundance)

# -------------------------- 5. Parallel Training (All parameters completely unchanged) -------------------------
set.seed(1)
nChains <- 4
cl.c <- makeCluster(nChains)
registerDoParallel(cl.c)

time1 <- Sys.time()
models.fitted.cv <- foreach(chain.num = c(1:nChains)) %dopar% {
  library(Hmsc)
  library(doParallel)
  cl.t <- makeCluster(length(models))
  registerDoParallel(cl.t)
  
  mod <- foreach(k = c(1:length(models))) %dopar% {
    library(Hmsc)
    RhpcBLASctl::blas_set_num_threads(1)
    options(mc.cores = 8)
    
    thin <- 10        
    samples <- 4000     
    transient <- ceiling(0.5 * samples * thin)  
    adaptNf <- rep(ceiling(0.4 * samples * thin), models[[k]]$nr)  
    
    m <- models[[k]]
    m <- sampleMcmc(
      m,
      samples = samples,
      thin = thin,
      adaptNf = adaptNf,
      transient = transient,
      nChains = 1, nParallel = 0
    )
  }
  names(mod) <- names(models)
  stopCluster(cl.t)
  return(mod)
}
stopCluster(cl.c)

# -------------------------- 6. Save Model (Unchanged) -------------------------
save(models.fitted.cv, file = output_model_path)
time2 <- Sys.time()
cat("Dual model training elapsed time:", difftime(time2, time1, units = "hours"), "hours\n")