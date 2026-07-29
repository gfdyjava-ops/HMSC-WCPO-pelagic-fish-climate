

library(readxl)
library(dplyr)
library(FactoMineR)
library(ggplot2)
library(ggrepel)

# Import raw dataset
data <- read_xlsx("/Users/liuliwen/Desktop/Analysis_V5/Raw_Data/df.xlsx")

# Define target species list
species_cols <- c("SKJ","YFT","BET","RRU","TRI","BLM","BUM","DOL","MSD","FAL","RMB","WAH","OCS","GBA")

species <- as.data.frame(lapply(data[,species_cols],as.numeric))

# Convert abundance to presence-absence binary matrix
species_pa <- as.data.frame(ifelse(species>0,1,0))

# Filter valid sampling sites with at least one species occurrence
valid <- rowSums(species_pa)>0

species_pa <- species_pa[valid,]
data_mca <- data[valid,]

cat("MCA valid sampling records:",nrow(species_pa),"\n")

# Factorize presence/absence for MCA input
species_mca <- as.data.frame(lapply(species_pa,function(x)
  factor(x,levels=c(0,1),labels=c("Absent","Present"))
))

# Run MCA without default plot
mca <- MCA(species_mca,graph=FALSE)

print(mca)
eig <- mca$eig
print(eig)

cat("MCA Dimension 1 explained variance:",round(eig[1,2],2),"%\n")
cat("MCA Dimension 2 explained variance:",round(eig[2,2],2),"%\n")

# Extract sample ordination scores
sample_scores <- as.data.frame(mca$ind$coord)
colnames(sample_scores)[1:2] <- c("MCA1","MCA2")
sample_scores$Year <- data_mca$YY
sample_scores$Longitude <- data_mca$LONGITUDE
sample_scores$Latitude <- data_mca$LATITUDE

# Extract variable (species) scores
var_scores <- as.data.frame(mca$var$coord)
colnames(var_scores)[1:2] <- c("MCA1","MCA2")
var_scores$Category <- rownames(var_scores)

# Only retain "Present" status points for plotting
present_scores <- var_scores %>% filter(grepl("Present",Category))
print(present_scores)

# Functional group color scheme
group_color <- c(
  "SKJ_Present"="#2F80D3",
  "YFT_Present"="#2F80D3",
  "BET_Present"="#2F80D3",
  "RRU_Present"="#2CB1C9",
  "TRI_Present"="#7D589E",
  "MSD_Present"="#7D589E",
  "DOL_Present"="#2CB1C9",
  "GBA_Present"="#2CB1C9",
  "BLM_Present"="#CDA134",
  "BUM_Present"="#CDA134",
  "FAL_Present"="#B56A9B",
  "OCS_Present"="#B56A9B",
  "RMB_Present"="#7D589E",
  "WAH_Present"="#2CB1C9"
)

# MCA ordination plot
p <- ggplot()+
  geom_point(
    data=sample_scores,
    aes(MCA1,MCA2),
    size=2.5,
    alpha=0.35,
    color="grey88"
  )+
  geom_point(
    data=present_scores,
    aes(MCA1,MCA2),
    size=5,
    shape=21,
    fill="white",
    color="black"
  )+
  geom_label_repel(
    data=present_scores,
    aes(MCA1,MCA2,label=gsub("_Present","",Category),fill=Category),
    size=5,
    fontface="bold",
    color="black",
    alpha=0.9,
    box.padding=0.4,
    max.overlaps=Inf,
    show.legend=FALSE
  )+
  scale_fill_manual(values=group_color)+
  geom_hline(yintercept=0,linetype="dashed",color="grey70")+
  geom_vline(xintercept=0,linetype="dashed",color="grey70")+
  theme_classic(base_size=16)+
  labs(
    x=paste0("MCA1 (",round(eig[1,2],1),"%)"),
    y=paste0("MCA2 (",round(eig[2,2],1),"%)")
  )

# Export MCA figure
pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Residual_Network/mca_ordination.pdf", width = 10, height = 6)
print(p)
dev.off()