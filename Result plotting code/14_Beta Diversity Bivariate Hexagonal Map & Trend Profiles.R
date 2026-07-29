library(readxl)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(tidyverse)
rm(list = ls())

sf_use_s2(FALSE)

# =========================================================================
# 1. Load global coastline spatial data
# =========================================================================
world <- ne_countries(
  scale="medium",
  returnclass="sf"
)

# Fix antimeridian crossing issue for Pacific map
world <- st_break_antimeridian(world, 180)
world <- st_shift_longitude(world)

# Crop to Western Pacific study domain
world <- st_crop(
  world,
  c(
    ymin=-20,
    ymax=20,
    xmin=120,
    xmax=220
  )
)

# =========================================================================
# 2. Import beta diversity dataset
# =========================================================================
df <- read_xlsx(
  "/Users/liuliwen/Desktop/Analysis_V5/Raw_Data/Beta_Diversity/com_shit.xlsx"
)

# =========================================================================
# 3. Subset data for year 2100, SSP1-2.6 & SSP5-8.5
# =========================================================================
df_2100 <- df %>%
  filter(
    time_clean==2100,
    scenario %in% c("ssp126", "ssp585")
  ) %>%
  mutate(
    lon = as.numeric(str_extract(grid_id, "(?<=Lon_)[0-9.-]+")),
    lat = as.numeric(str_extract(grid_id, "(?<=Lat_)[0-9.-]+"))
  ) %>%
  filter(!is.na(lon), !is.na(lat), !is.na(shift))

# =========================================================================
# 4. Reshape to wide format for bivariate mapping
# =========================================================================
df_wide <- df_2100 %>%
  select(lon, lat, scenario, shift) %>%
  pivot_wider(
    names_from=scenario,
    values_from=shift
  ) %>%
  filter(!is.na(ssp126), !is.na(ssp585))

# Custom 5×5 bivariate color palette
c_ll <- "#E7E7E7"  # Low SSP126, Low SSP585
c_hx <- "#E192C2"  # High SSP126, Low SSP585
c_hy <- "#64CBC8"  # Low SSP126, High SSP585
c_hh <- "#FFCC0D"  # High SSP126, High SSP585

# Generate gradient matrix
left_side  <- colorRampPalette(c(c_ll, c_hy))(5)
right_side <- colorRampPalette(c(c_hx, c_hh))(5)
final_pal <- c()
for (i in 1:5) {
  row_colors <- colorRampPalette(c(left_side[i], right_side[i]))(5)
  final_pal <- c(final_pal, row_colors)
}

# Name each bin for factor mapping
custom_pal <- c(
  "1-1" = final_pal[1], "2-1" = final_pal[2], "3-1" = final_pal[3], "4-1" = final_pal[4], "5-1" = final_pal[5],
  "1-2" = final_pal[6], "2-2" = final_pal[7], "3-2" = final_pal[8], "4-2" = final_pal[9], "5-2" = final_pal[10],
  "1-3" = final_pal[11], "2-3" = final_pal[12], "3-3" = final_pal[13], "4-3" = final_pal[14], "5-3" = final_pal[15],
  "1-4" = final_pal[16], "2-4" = final_pal[17], "3-4" = final_pal[18], "4-4" = final_pal[19], "5-4" = final_pal[20],
  "1-5" = final_pal[21], "2-5" = final_pal[22], "3-5" = final_pal[23], "4-5" = final_pal[24], "5-5" = final_pal[25]
)

# =========================================================================
# 5. Create hexagonal grid for spatial aggregation
# =========================================================================
hex_grid <- st_make_grid(
  world,
  cellsize=1,
  square=FALSE
) %>%
  st_sf() %>%
  mutate(hex_id=row_number())

points_sf <- st_as_sf(df_wide, coords=c("lon", "lat"), crs=4326)
st_crs(hex_grid) <- 4326

# Spatial join and average values per hexagon
hex_with_data <- st_join(hex_grid, points_sf, join=st_intersects) %>%
  group_by(hex_id) %>%
  summarise(
    val1=mean(ssp126, na.rm=TRUE),
    val2=mean(ssp585, na.rm=TRUE),
    .groups="drop"
  ) %>%
  filter(!is.na(val1), !is.na(val2))

# Assign quantile bins and corresponding colors
hex_with_data <- hex_with_data %>%
  mutate(
    lvl_1=ntile(val1, 5),
    lvl_2=ntile(val2, 5),
    color_class=paste0(lvl_1, "-", lvl_2),
    final_color=custom_pal[color_class]
  )

# Plot bivariate hexagon map
p <- ggplot()+
  geom_sf(
    data=hex_with_data,
    aes(fill=final_color),
    color="grey30",
    linewidth=0.1
  )+
  scale_fill_identity()+
  geom_sf(
    data=world,
    fill="grey88",
    color="black",
    linewidth=0.1
  )+
  coord_sf(xlim=c(140,220), ylim=c(-20,20), expand=FALSE)+
  theme_bw()+
  theme(
    plot.margin=margin(t=5,r=5,b=5,l=5),
    panel.grid=element_blank(),
    panel.background=element_rect(fill="aliceblue", color=NA),
    panel.border=element_rect(fill=NA, color="black", linewidth=0.5),
    axis.text=element_text(color="black", size=10),
    legend.position="none"
  )

# Build standalone bivariate legend
library(patchwork)
legend_df <- expand.grid(x = 1:5, y = 1:5) %>%
  mutate(color_class = paste0(x, "-", y), final_color = custom_pal[color_class])

p_legend <- ggplot(legend_df, aes(x = x, y = y, fill = final_color)) +
  geom_tile() +
  scale_fill_identity() +
  labs(x = "SSP1-2.6 →", y = "SSP5-8.5 →") +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 8, face = "bold"),
    axis.text = element_blank(),
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "white", color = "black", linewidth = 0.5),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5)
  ) +
  coord_fixed()

# Export map and legend PDF
pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Beta_Diversity/bivariate_legend.pdf", width = 3.81, height = 3.69)
print(p_legend)
dev.off()

pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Beta_Diversity/bivariate_hex_map.pdf", width = 7, height = 3.6)
print(p)
dev.off()