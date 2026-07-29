
#=========================================================================
# Global Package Installation & Loading (SCI reproducible standard)
#=========================================================================
rm(list = ls())

# Install packages automatically if missing
required_pkgs <- c("ggplot2", "ggtern", "dplyr", "readxl", "showtext", "betapart", "reshape2")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

# Load libraries
library(ggplot2)
library(ggtern)
library(dplyr)
library(readxl)
library(showtext)
library(betapart)
library(reshape2)

#=========================================================================
# Global Fixed Parameters (Unified for three plotting modules)
#=========================================================================
# Custom SSP color palette (consistent with your Nature-style scheme)
ssp_color_palette <- c(
  ssp126 = "#A7D5F1",
  ssp245 = "#CC922F",
  ssp370 = "#B84A44",
  ssp585 = "#721E61"
)

# File path (Windows absolute path, modify only the top folder if needed)
input_file_path <- "E:/刘力文/围网生态群落分析/dfad生物/第四次数据分析/脚本/beta_summary.xlsx"
output_root_dir  <- "E:/刘力文/围网生态群落分析/"

# Set Arial font for journal requirement
# Windows path: "C:/Windows/Fonts/arial.ttf"
# Mac path: "/Library/Fonts/Arial.ttf"
font_add(family = "Arial", regular = "C:/Windows/Fonts/arial.ttf")
showtext_auto(enable = TRUE)

# Read raw beta diversity dataset once for all modules
raw_data <- read_xlsx(input_file_path)

#=========================================================================
# Module 1: Batch generate individual ternary scatter plots for each SSP scenario
# One PDF per scenario with all grid point observations
#=========================================================================
cat("===== Starting Module 1: Individual SSP scatter ternary plots =====\n")

ssp_list <- names(ssp_color_palette)

for (current_ssp in ssp_list) {
  
  # Filter target scenario and clean data
  sub_data <- raw_data %>%
    filter(Scenario == current_ssp) %>%
    select(Total_beta_mean, Turnover_mean, Nestedness_mean) %>%
    rename(
      beta_total = Total_beta_mean,
      turnover   = Turnover_mean,
      nestedness = Nestedness_mean
    ) %>%
    na.omit()
  
  # Calculate centroid of all points (optional overall mean coordinate)
  point_centroid <- as.data.frame(t(colMeans(sub_data)))
  
  # Build ternary plot
  tern_scatter_plot <- ggtern(data = sub_data, aes(x = 1 - beta_total, y = turnover, z = nestedness)) +
    geom_point(size = 2, color = ssp_color_palette[current_ssp], alpha = 0.7) +
    # Ternary axis labels (β diversity decomposition terminology)
    labs(
      x = expression(Similarity~(1-beta[jac])),
      y = expression(Turnover~(beta[jtu])),
      z = expression(Nestedness~(beta[jne]))
    ) +
    theme_rgbw() +
    theme(
      legend.position = "bottom",
      text = element_text(size = 19, family = "Arial"),
      tern.axis.title = element_text(size = 16, family = "Arial"),
      tern.axis.text = element_text(size = 13, family = "Arial")
    ) +
    guides(alpha = "none")
  
  # Export high-resolution PDF
  out_pdf <- paste0(output_root_dir, current_ssp, "_scatter_ternary.pdf")
  pdf(file = out_pdf, width = 6.64, height = 4.31, family = "Arial")
  print(tern_scatter_plot)
  dev.off()
  
  cat("Finished & saved:", out_pdf, "\n")
}

#=========================================================================
# Module 2: Aggregated mean value ternary plot (4 SSP average points in one panel)
# For manuscript main figure: inter-scenario comparison of beta components
#=========================================================================
cat("\n===== Starting Module 2: SSP-averaged mean ternary diagram =====\n")

mean_summary_data <- raw_data %>%
  select(Scenario, Total_beta_mean, Turnover_mean, Nestedness_mean) %>%
  rename(
    beta_total = Total_beta_mean,
    turnover   = Turnover_mean,
    nestedness = Nestedness_mean
  ) %>%
  na.omit() %>%
  group_by(Scenario) %>%
  summarise(
    beta_total = mean(beta_total),
    turnover   = mean(turnover),
    nestedness = mean(nestedness),
    .groups = "drop"
  )

mean_tern_plot <- ggtern(data = mean_summary_data, aes(x = 1 - beta_total, y = turnover, z = nestedness)) +
  geom_point(aes(color = Scenario), size = 3, stroke = 0.1) +
  scale_color_manual(
    values = ssp_color_palette,
    name = "SSP Climate Scenario"
  ) +
  labs(
    x = expression(Similarity~(1-beta[jac])),
    y = expression(Turnover~(beta[jtu])),
    z = expression(Nestedness~(beta[jne]))
  ) +
  theme_bw() +
  theme(
    text = element_text(family = "Arial"),
    tern.axis.title = element_text(size = 14),
    tern.axis.text = element_text(size = 11),
    legend.position = "bottom"
  )

# Export aggregated mean plot
mean_pdf_path <- paste0(output_root_dir, "Beta_Diversity_Mean_Ternary_SSPs.pdf")
pdf(file = mean_pdf_path, width = 6.64, height = 4.31, family = "Arial")
print(mean_tern_plot)
dev.off()
cat("Mean aggregated plot saved:", mean_pdf_path, "\n")

#=========================================================================
# Module 3: Batch ternary kernel density contour plots for each SSP
# Small square panels for supplementary figures / faceted composite figure
#=========================================================================
cat("\n===== Starting Module 3: SSP density contour ternary plots =====\n")

for (current_ssp in ssp_list) {
  
  density_sub_data <- raw_data %>%
    filter(Scenario == current_ssp) %>%
    select(Total_beta_mean, Turnover_mean, Nestedness_mean) %>%
    rename(
      beta_total = Total_beta_mean,
      turnover   = Turnover_mean,
      nestedness = Nestedness_mean
    ) %>%
    na.omit()
  
  density_color <- ssp_color_palette[current_ssp]
  
  density_tern_plot <- ggtern(data = density_sub_data, aes(x = 1 - beta_total, y = turnover, z = nestedness)) +
    stat_density_tern(
      geom = "polygon",
      aes(fill = ..level.., alpha = ..level..)
    ) +
    scale_fill_gradient(low = density_color, high = density_color) +
    labs(x = NULL, y = NULL, z = NULL) +
    guides(alpha = "none", fill = "none") +
    theme_bw() +
    theme(
      tern.axis.ticks = element_blank(),
      tern.axis.text  = element_blank(),
      tern.axis.title = element_blank(),
      plot.margin = margin(0, 0, 0, 0)
    )
  
  density_pdf <- paste0(output_root_dir, current_ssp, "_density_ternary_small.pdf")
  pdf(file = density_pdf, width = 2.8, height = 2.88, family = "Arial")
  print(density_tern_plot)
  dev.off()
  
  cat("Density contour plot saved:", density_pdf, "\n")
}

cat("\n################ ALL THREE MODULES COMPLETED ################\n")