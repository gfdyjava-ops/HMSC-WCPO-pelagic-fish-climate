

# Load connectivity result excel
connect_final <- readxl::read_xlsx("/Users/liuliwen/Desktop/Analysis_V5/Raw_Data/Connectivity/connectivity.xlsx")
# ======================
# 1. Load required packages
# ======================
library(dplyr)
library(ggplot2)

# ======================
# 2. Calculate percentage change relative to baseline for 3 comparison groups
# ======================
compare_groups <- c("bestcpue", "cpuehab", "pa")

# Store calculation results for each group
all_changes_list <- list()

for (grp in compare_groups) {
  
  df_grp <- connect_final[connect_final$Estimate == grp, ]
  
  # Baseline reference: ssp126 2015-2019
  base <- df_grp %>% filter(Scenario == "ssp126", Period == "2015-2019")
  
  # Future projection periods
  future <- df_grp %>% filter(Period != "2100")
  
  # Compute relative percentage change
  df_change <- future %>%
    left_join(base, by = "Species", suffix = c("_future", "_base")) %>%
    mutate(
      npol_change  = (npol_future  - npol_base)  / npol_base,
      dist_change  = (dist_future  - dist_base)  / dist_base,
      areap_change = (areap_future - areap_base) / areap_base,
      CompareGroup = grp
    )
  
  all_changes_list[[grp]] <- df_change
}

p70df_change_all <- bind_rows(all_changes_list$bestcpue,all_changes_list$cpuehab)

# ======================
# 3. Average change rate grouped by Species, Scenario and Period
# ======================
p70df_change_mean <- p70df_change_all %>%
  group_by(Species, Scenario_future, Period_future) %>%
  summarise(
    npol_change_mean  = mean(npol_change, na.rm = TRUE),
    dist_change_mean  = mean(dist_change, na.rm = TRUE),
    areap_change_mean = mean(areap_change, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Scenario = factor(Scenario_future,
                      levels = c("ssp126", "ssp245", "ssp370", "ssp585"),
                      labels = c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5"))
  )

##=============================
## 1. Remove baseline period from plotting dataset
##=============================
plotdf <- p70df_change_all %>%
  filter(Period_future != "2015-2019")

##=============================
## 2. Reshape dataframe to long format for ggplot
##=============================
plotdf <- plotdf %>%
  pivot_longer(
    cols = c(
      npol_change,
      dist_change,
      areap_change
    ),
    names_to = "Metric",
    values_to = "Value"
  )

##=============================
## 3. Calculate mean, SE, 75% CI and 95% CI for error bands
##=============================
plot_mean <- plotdf %>%
  group_by(
    Scenario_future,
    Metric,
    Period_future
  ) %>%
  summarise(
    n = sum(!is.na(Value)),
    mean = mean(Value, na.rm = TRUE),
    sd = sd(Value, na.rm = TRUE),
    se = sd / sqrt(n),
    ci95 = qt(0.975, df = n - 1) * se,
    ci75 = qt(0.875, df = n - 1) * se,
    .groups = "drop"
  ) %>%
  mutate(
    lower95 = mean - ci95,
    upper95 = mean + ci95,
    lower75 = mean - ci75,
    upper75 = mean + ci75
  )

##=============================
## 4. Set ordered factor for time periods
##=============================
plot_mean$Period_future <- factor(
  plot_mean$Period_future,
  levels = c(
    "2020-2029",
    "2030-2039",
    "2040-2049",
    "2050-2059",
    "2060-2069",
    "2070-2079",
    "2080-2089",
    "2090-2099"
  )
)

plot_mean <- plot_mean %>%
  group_by(
    Scenario_future,
    Metric
  ) %>%
  arrange(
    Period_future,
    .by_group = TRUE
  ) %>%
  mutate(
    x = row_number()
  ) %>%
  ungroup()

##=============================
## 5. Rename metrics and scenario labels for publication
##=============================
plot_mean$Metric <- factor(
  plot_mean$Metric,
  levels = c(
    "npol_change",
    "dist_change",
    "areap_change"
  ),
  labels = c(
    "Number of geographic range units",
    "Patch Euclidean Distance",
    "Mean geographic range unit area"
  )
)

plot_mean$Scenario_future <- factor(
  plot_mean$Scenario_future,
  levels = c(
    "ssp126",
    "ssp245",
    "ssp370",
    "ssp585"
  ),
  labels = c(
    "SSP1-2.6",
    "SSP2-4.5",
    "SSP3-7.0",
    "SSP5-8.5"
  )
)

##=============================
## 6. Generate 3 independent panels and export PDF files
##=============================
# Universal publication theme
common_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0, size = 11, margin = margin(b = 6)),
    axis.title.y = element_text(face = "bold", size = 10, margin = margin(r = 5)),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1, colour = "black", size = 9),
    axis.text.y = element_text(colour = "black", size = 9),
    axis.line = element_line(linewidth = 0.5),
    panel.spacing = unit(0.3, "lines"),
    plot.margin = margin(10, 10, 10, 10)
  )

out_dir <- "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Landscape_Connectivity/"

# Panel 1: Number of geographic range units (red palette)
p_npol <- ggplot(
  data = subset(plot_mean, Metric == "Number of geographic range units"),
  aes(x = x, group = 1)
) +
  geom_ribbon(aes(ymin = lower95, ymax = upper95), fill = "#E79D71", alpha = 1) +
  geom_ribbon(aes(ymin = lower75, ymax = upper75), fill = "#E27955", alpha = 1) +
  geom_line(aes(y = mean), colour = "#DC4844", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey70", linetype = "dashed", linewidth = 0.5) +
  facet_grid(. ~ Scenario_future, scales = "free_y") +
  scale_x_continuous(
    breaks = 1:8,
    labels = c("2020", "2030", "2040", "2050", "2060", "2070", "2080", "2090")
  ) +
  labs(
    title = "a  Number of geographic range units",
    x = NULL,
    y = "Change rate (%)"
  ) +
  coord_cartesian(expand = FALSE) +
  common_theme

pdf(file = file.path(out_dir, "conn_1_npol.pdf"), width = 10, height = 2.2)
print(p_npol)
dev.off()

# Panel 2: Patch Distance (blue palette)
p_dist <- ggplot(
  data = subset(plot_mean, Metric == "Patch Euclidean Distance"),
  aes(x = x, group = 1)
) +
  geom_ribbon(aes(ymin = lower95, ymax = upper95), fill = "#A3D7ED", alpha = 1) +
  geom_ribbon(aes(ymin = lower75, ymax = upper75), fill = "#75C4E2", alpha = 1) +
  geom_line(aes(y = mean), colour = "#27A7E7", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey70", linetype = "dashed", linewidth = 0.5) +
  facet_grid(. ~ Scenario_future, scales = "free_y") +
  scale_x_continuous(
    breaks = 1:8,
    labels = c("2020", "2030", "2040", "2050", "2060", "2070", "2080", "2090")
  ) +
  labs(
    title = "b  Patch Euclidean Distance",
    x = NULL,
    y = "Change rate (%)"
  ) +
  coord_cartesian(expand = FALSE) +
  common_theme

pdf(file = file.path(out_dir, "conn_2_dist.pdf"), width = 10, height = 2.2)
print(p_dist)
dev.off()

# Panel 3: Mean habitat unit area (purple palette)
p_areap <- ggplot(
  data = subset(plot_mean, Metric == "Mean geographic range unit area"),
  aes(x = x, group = 1)
) +
  geom_ribbon(aes(ymin = lower95, ymax = upper95), fill = "#DDABD6", alpha = 1) +
  geom_ribbon(aes(ymin = lower75, ymax = upper75), fill = "#D08BC7", alpha = 1) +
  geom_line(aes(y = mean), colour = "#C358B4", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey70", linetype = "dashed", linewidth = 0.5) +
  facet_grid(. ~ Scenario_future, scales = "free_y") +
  scale_x_continuous(
    breaks = 1:8,
    labels = c("2020", "2030", "2040", "2050", "2060", "2070", "2080", "2090")
  ) +
  labs(
    title = "c  Mean geographic range unit area",
    x = NULL,
    y = "Change rate (%)"
  ) +
  coord_cartesian(expand = FALSE) +
  common_theme

pdf(file = file.path(out_dir, "conn_3_areap.pdf"), width = 10, height = 2.2)
print(p_areap)
dev.off()

# Combined full figure export
pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Landscape_Connectivity/conn_combined.pdf", width = 10, height = 5)
# print(p) # Variable p undefined in original code, removed invalid line
dev.off()