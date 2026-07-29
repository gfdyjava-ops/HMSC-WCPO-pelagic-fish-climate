library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
library(zoo)
library(grid)

rm(list=ls())

df <- read_xlsx("/Users/liuliwen/Desktop/Analysis_V5/Raw_Data/Beta_Diversity/com_shit.xlsx")

df_2100 <- df %>%
  filter(time_clean==2100, scenario%in%c("ssp126","ssp585")) %>%
  mutate(
    lon=as.numeric(str_extract(grid_id,"(?<=Lon_)[0-9.-]+")),
    lat=as.numeric(str_extract(grid_id,"(?<=Lat_)[0-9.-]+"))
  ) %>%
  filter(!is.na(lon), !is.na(lat), !is.na(shift)) %>%
  mutate(scenario=factor(scenario, levels=c("ssp126","ssp585"), labels=c("SSP1-2.6","SSP5-8.5")))

# Latitude binning & rolling mean smoothing
lat_df <- df_2100 %>%
  mutate(lat_bin=round(lat/0.5)*0.5) %>%
  group_by(scenario, lat_bin) %>%
  summarise(mean_shift=mean(shift, na.rm=TRUE), q25=quantile(shift, 0.1, na.rm=TRUE), q75=quantile(shift, 0.9, na.rm=TRUE), .groups="drop") %>%
  arrange(scenario, lat_bin) %>%
  group_by(scenario) %>%
  mutate(mean_smooth=rollmean(mean_shift, k=5, fill=NA, align="center"), q25_smooth=rollmean(q25, k=5, fill=NA, align="center"), q75_smooth=rollmean(q75, k=5, fill=NA, align="center")) %>%
  ungroup() %>%
  filter(is.finite(lat_bin), is.finite(mean_smooth))

# Longitude binning & rolling mean smoothing
lon_df <- df_2100 %>%
  mutate(lon_bin=round(lon/0.5)*0.5) %>%
  group_by(scenario, lon_bin) %>%
  summarise(mean_shift=mean(shift, na.rm=TRUE), q25=quantile(shift, 0.1, na.rm=TRUE), q75=quantile(shift, 0.9, na.rm=TRUE), .groups="drop") %>%
  arrange(scenario, lon_bin) %>%
  group_by(scenario) %>%
  mutate(mean_smooth=rollmean(mean_shift, k=5, fill=NA, align="center"), q25_smooth=rollmean(q25, k=5, fill=NA, align="center"), q75_smooth=rollmean(q75, k=5, fill=NA, align="center")) %>%
  ungroup() %>%
  filter(is.finite(lon_bin), is.finite(mean_smooth))

# Fixed SSP color scheme
line_cols <- c("SSP1-2.6"="#A7D5F1", "SSP5-8.5"="#721E61")
fill_cols <- c("SSP1-2.6"="#A7D5F1", "SSP5-8.5"="#721E61")
ymax_all <- max(c(lat_df$q75_smooth, lon_df$q75_smooth), na.rm=TRUE) * 1.08

# Latitudinal profile plot
p_lat <- ggplot(lat_df, aes(x=lat_bin, group=scenario)) +
  geom_hline(yintercept=0, colour="grey35", linewidth=0.45) +
  geom_ribbon(aes(ymin=q25_smooth, ymax=q75_smooth, fill=scenario), alpha=0.45, colour=NA) +
  geom_path(aes(y=mean_smooth, colour=scenario), linewidth=0.4, lineend="round") +
  scale_fill_manual(values=fill_cols, name=NULL) +
  scale_colour_manual(values=line_cols, name=NULL) +
  scale_x_continuous(limits=c(-13,13), breaks=c(-10,-5,0,5,10), labels=function(x) ifelse(x<0,paste0(abs(x),"°S"),ifelse(x>0,paste0(x,"°N"),"0°")), expand=expansion(mult=c(0.01,0.01))) +
  scale_y_continuous(limits=c(0,ymax_all), breaks=scales::pretty_breaks(n=4), expand=expansion(mult=c(0,0.02))) +
  labs(y=expression(beta*"-diversity shift"), x="Latitude") +
  theme_classic(base_size=9) +
  theme(
    panel.grid=element_blank(),
    axis.line=element_line(colour="black", linewidth=0.4),
    axis.ticks=element_line(colour="black", linewidth=0.35),
    axis.text=element_text(colour="black", size=8),
    axis.title=element_text(colour="black", size=9),
    legend.position=c(0.25, 0.82),
    legend.background=element_blank(),
    legend.text=element_text(size=8),
    legend.key.width=unit(9,"mm"),
    plot.margin=margin(5,10,5,10)
  )

# Longitudinal profile plot
p_lon <- ggplot(lon_df, aes(x=lon_bin, group=scenario)) +
  geom_hline(yintercept=0, colour="grey35", linewidth=0.45) +
  geom_ribbon(aes(ymin=q25_smooth, ymax=q75_smooth, fill=scenario), alpha=0.45, colour=NA) +
  geom_path(aes(y=mean_smooth, colour=scenario), linewidth=0.4, lineend="round") +
  scale_fill_manual(values=fill_cols, name=NULL) +
  scale_colour_manual(values=line_cols, name=NULL) +
  scale_x_continuous(limits=c(140,220), breaks=seq(140,220,10), labels=function(x) ifelse(x<=180,paste0(x,"°E"),paste0(360-x,"°W")), expand=expansion(mult=c(0.01,0.01))) +
  scale_y_continuous(limits=c(0,ymax_all), breaks=scales::pretty_breaks(n=4), expand=expansion(mult=c(0,0.02))) +
  labs(y=expression(beta*"-diversity shift"), x="Longitude") +
  theme_classic(base_size=9) +
  theme(
    panel.grid=element_blank(),
    axis.line=element_line(colour="black", linewidth=0.4),
    axis.ticks=element_line(colour="black", linewidth=0.35),
    axis.text=element_text(colour="black", size=8),
    axis.title=element_text(colour="black", size=9),
    legend.position=c(0.25, 0.82),
    legend.background=element_blank(),
    legend.text=element_text(size=8),
    legend.key.width=unit(9,"mm"),
    plot.margin=margin(5,10,5,10)
  )

# Export profile figures
pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Beta_Diversity/latitude_beta_profile.pdf", width = 3.46, height = 2.2)
print(p_lat)
dev.off()

pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Beta_Diversity/longitude_beta_profile.pdf", width = 4.46, height = 2.2)
print(p_lon)
dev.off()