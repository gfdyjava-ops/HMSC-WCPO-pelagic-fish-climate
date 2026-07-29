# Load core packages
library(dplyr)
library(stringr)
library(ggplot2)
library(patchwork)
library(tidyr)

# =========================
# 1. Functional trophic group definition
# =========================
Group_levels <- c("Tuna", "Billfish", "Sharks", "Mesopredators", "Planktivores")

get_group <- function(x){
  dplyr::case_when(
    x %in% c("SKJ", "YFT", "BET") ~ "Tuna",
    x %in% c("BLM", "BUM") ~ "Billfish",
    x %in% c("FAL", "OCS") ~ "Sharks",
    x %in% c("RRU", "WAH", "DOL", "GBA") ~ "Mesopredators",
    x %in% c("TRI", "MSD", "RMB") ~ "Planktivores",
    TRUE ~ NA_character_
  )
}

# Fixed group color palette
group_colors <- c(
  "Tuna"          = "#1d6eb7",
  "Billfish"      = "#2292c3",
  "Sharks"        = "#219a52",
  "Mesopredators" = "#e8782a",
  "Planktivores"  = "#8c44ad"
)

# ========================================================
# 2. Nature journal standard plotting function
# ========================================================
plot_nature_style <- function(data_input, val_type = "CPUE", pdf_path = NULL) {
  
  ssp_map <- c("ssp126" = "SSP1-2.6", "ssp245" = "SSP2-4.5", "ssp370" = "SSP3-7.0", "ssp585" = "SSP5-8.5")
  
  # Count species number per trophic group
  sp_count <- data_input %>%
    group_by(Group) %>%
    summarise(n_sp = n_distinct(Species), .groups = "drop")
  
  # Panel A: Community-level annual percentage change
  df_a <- data_input %>%
    group_by(Group, SSP) %>%
    summarise(
      mean = mean(change, na.rm = TRUE),
      se   = sd(change, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    ) %>%
    left_join(sp_count, by = "Group") %>%
    mutate(
      lower = mean - 1.96 * se,
      upper = mean + 1.96 * se,
      label = sprintf("%+.1f", mean),
      SSP_label = factor(ssp_map[as.character(SSP)], levels = c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5")),
      group_show = factor(
        paste0(Group, "\n(n = ", n_sp, ")"),
        levels = rev(sapply(Group_levels, function(g) {
          n_val <- sp_count$n_sp[sp_count$Group == g]
          paste0(g, "\n(n = ", ifelse(length(n_val)>0, n_val, 0), ")")
        }))
      )
    )
  
  x_max <- max(abs(c(df_a$lower, df_a$upper, df_a$mean)), na.rm = TRUE) * 1.6
  x_max <- max(x_max, 15)
  pd <- position_dodge(width = 0.85)
  
  p_a <- ggplot(df_a, aes(y = group_show, x = mean, group = SSP_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
    geom_hline(yintercept = seq(1.5, length(Group_levels) - 0.5, 1), linetype = "dotted", color = "gray85") +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.4, size = 0.7, position = pd, color = "black") +
    geom_point(size = 2.4, position = pd, color = "black") +
    geom_text(aes(x = x_max * 0.72, label = label), position = pd, hjust = 0, size = 2.8, fontface = "bold", color = "black", show.legend = FALSE) +
    scale_x_continuous(limits = c(-x_max, x_max), position = "top") +
    labs(title = "(A)", subtitle = "Community-level annual change (%)", x = NULL, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(face = "bold", size = 11, hjust = 0.5),
      axis.line.x.top = element_line(color = "black", linewidth = 0.5),
      axis.ticks.x.top = element_line(color = "black", linewidth = 0.5),
      axis.ticks.length = unit(0.15, "cm"),
      axis.text.x.top = element_text(size = 9.5, color = "black"),
      axis.text.y = element_text(size = 10, face = "bold"),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.margin = margin(t = 20, r = 25, b = 50, l = 10)
    ) +
    annotate("segment", x = -1, xend = -x_max * 0.65, y = 0.2, yend = 0.2, arrow = arrow(length = unit(0.2, "cm")), color = "#2c5c8f", linewidth = 0.8) +
    annotate("segment", x = 1, xend = x_max * 0.65, y = 0.2, yend = 0.2, arrow = arrow(length = unit(0.2, "cm")), color = "#b2182b", linewidth = 0.8) +
    annotate("text", x = -x_max * 0.35, y = -0.2, label = "Decrease", color = "#2c5c8f", fontface = "bold", size = 3.5) +
    annotate("text", x = x_max * 0.35, y = -0.2, label = "Increase", color = "#b2182b", fontface = "bold", size = 3.5)
  
  # Panel B: Species-level heatmap
  df_b <- data_input %>%
    group_by(Group, Species, SSP) %>%
    summarise(mean_change = mean(change, na.rm = TRUE), .groups = "drop")
  
  sp_order <- df_b %>%
    arrange(factor(Group, levels = Group_levels), Species) %>%
    pull(Species) %>% unique()
  
  df_b$Species <- factor(df_b$Species, levels = rev(sp_order))
  df_b$SSP_label <- factor(ssp_map[as.character(df_b$SSP)], levels = c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5"))
  
  lim_val <- quantile(abs(df_b$mean_change), 0.95, na.rm = TRUE)
  if(is.na(lim_val) || lim_val == 0) lim_val <- 10
  
  p_b <- ggplot(df_b, aes(x = SSP_label, y = Species, fill = mean_change)) +
    geom_tile(color = "white", linewidth = 0.8) +
    facet_grid(Group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_gradient2(
      low = "#386cb0", mid = "#ffffff", high = "#e44a32",
      midpoint = 0, limits = c(-lim_val, lim_val),
      oob = scales::squish,
      name = paste0(val_type, " Annual Change (%)")
    ) +
    scale_x_discrete(position = "top") +
    labs(title = "(B)", subtitle = "Species-level annual response (%)", x = NULL, y = NULL) +
    guides(fill = guide_colorbar(title.position = "bottom", title.hjust = 0.5, barwidth = 12, barheight = 0.8, frame.colour = "black")) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(face = "bold", size = 11, hjust = 0.5),
      axis.text.x.top = element_text(size = 9.5),
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 9),
      strip.background = element_blank(),
      legend.position = "bottom",
      panel.grid = element_blank(),
      panel.spacing.y = unit(0.6, "lines")
    )
  
  # Combine two panels
  p_final <- p_a + p_b + plot_layout(widths = c(1.2, 1))
  
  # Export PDF if path specified
  if (!is.null(pdf_path)) {
    dir_name <- dirname(pdf_path)
    if (!dir.exists(dir_name)) dir.create(dir_name, recursive = TRUE)
    pdf(file = pdf_path, width = 11, height = 9.5)
    print(p_final)
    dev.off()
    cat("Figure exported successfully to:", pdf_path, "\n")
  }
  
  return(p_final)
}

# ========================================================
# 3. Process dataset and generate two figures (CPUE & Habitat Area)
# ========================================================
df_base <- final_result %>%
  mutate(
    Year_start = as.numeric(str_extract(Year, "^[0-9]{4}")),
    Year_end   = as.numeric(str_extract(Year, "[0-9]{4}$")),
    Year_span  = Year_end - Year_start + 1
  )

# CPUE annual change plot
baseline_cpue <- df_base %>%
  filter(SSP == "ssp126", Year == "2015-2019") %>%
  group_by(Species, Habitat_Type) %>%
  summarise(base_CPUE = sum(Total_CPUE, na.rm = TRUE), .groups = "drop")

data_cpue <- df_base %>%
  left_join(baseline_cpue, by = c("Species", "Habitat_Type")) %>%
  mutate(change = (Total_CPUE - base_CPUE) / base_CPUE * 100 / Year_span) %>%
  mutate(Group = get_group(Species)) %>%
  filter(Habitat_Type == "pa_基准中位数_良好栖息地", !is.na(Group)) %>%
  mutate(SSP = factor(SSP, levels = c("ssp126", "ssp245", "ssp370", "ssp585")), Group = factor(Group, levels = Group_levels))

p_cpue <- plot_nature_style(
  data_input = data_cpue,
  val_type   = "CPUE",
  pdf_path   = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Species_Habitat_Change_Rate/cpue_annual_change.pdf"
)

# Habitat Area annual change plot
baseline_area <- df_base %>%
  filter(SSP == "ssp126", Year == "2015-2019") %>%
  group_by(Species, Habitat_Type) %>%
  summarise(base_Area = sum(Area, na.rm = TRUE), .groups = "drop")

data_area <- df_base %>%
  left_join(baseline_area, by = c("Species", "Habitat_Type")) %>%
  mutate(change = (Area - base_Area) / base_Area * 100 / Year_span) %>%
  mutate(Group = get_group(Species)) %>%
  filter(Habitat_Type == "pa_基准中位数_良好栖息地", !is.na(Group)) %>%
  mutate(SSP = factor(SSP, levels = c("ssp126", "ssp245", "ssp370", "ssp585")), Group = factor(Group, levels = Group_levels))

p_area <- plot_nature_style(
  data_input = data_area,
  val_type   = "Habitat Area",
  pdf_path   = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Species_Habitat_Change_Rate/habitat_area_annual_change.pdf"
)