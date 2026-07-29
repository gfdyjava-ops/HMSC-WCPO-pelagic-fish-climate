
library(readxl)
library(dplyr)
library(ggplot2)
library(grid)

df <- read_xlsx(
  "/Users/liuliwen/Desktop/Analysis_V5/Raw_Data/Beta_Diversity/com_shit.xlsx"
)

# Define SSP order and labels
scenario_levels <- c("ssp126", "ssp245", "ssp370", "ssp585")
scenario_labels <- c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5")

df <- df %>%
  filter(!is.na(scenario), !is.na(time_clean), !is.na(shift)) %>%
  mutate(
    scenario=factor(scenario, levels=scenario_levels, labels=scenario_labels)
  )

# Calculate median and interquartile range per year & scenario
plot_df <- df %>%
  group_by(scenario, time_clean) %>%
  summarise(
    median=median(shift, na.rm=TRUE),
    q25=quantile(shift, 0.25, na.rm=TRUE),
    q75=quantile(shift, 0.75, na.rm=TRUE),
    .groups="drop"
  )

# Fixed Nature-style SSP color palette
cols <- c(
  "SSP1-2.6" = "#A7D5F1",
  "SSP2-4.5" = "#CC922F",
  "SSP3-7.0" = "#B84A44",
  "SSP5-8.5" = "#721E61"
)

line_widths <- rep(0.70, 4)
line_alphas <- rep(0.80, 4)

# Time series line plot with IQR shaded ribbon
p <- ggplot(
  plot_df,
  aes(x=time_clean, group=scenario)
)+
  geom_hline(yintercept=0, linewidth=0.35, colour="grey75")+
  geom_ribbon(aes(ymin=q25, ymax=q75, fill=scenario), alpha=0.10, colour=NA)+
  geom_line(aes(y=median, colour=scenario, linewidth=scenario, alpha=scenario), lineend="round")+
  geom_point(aes(y=median, colour=scenario), size=1.35, stroke=0)+
  scale_colour_manual(values=cols, name=NULL)+
  scale_fill_manual(values=cols, name=NULL)+
  scale_linewidth_manual(values=line_widths, guide="none")+
  scale_alpha_manual(values=line_alphas, guide="none")+
  scale_x_continuous(breaks=c(2025,2045,2065,2085,2100), limits=c(2025,2100), expand=expansion(mult=c(0,0.01)))+
  scale_y_continuous(expand=expansion(mult=c(0.04,0.10)))+
  labs(x="Year", y=expression(beta*"-diversity shift"))+
  guides(
    colour=guide_legend(ncol=1, byrow=TRUE, override.aes=list(linewidth=1.1, alpha=1, size=2)),
    fill="none"
  )+
  theme_classic(base_size=8)+
  theme(
    axis.title=element_text(size=8.5, colour="black"),
    axis.text=element_text(size=7.5, colour="black"),
    axis.line=element_line(linewidth=0.4, colour="black"),
    axis.ticks=element_line(linewidth=0.35, colour="black"),
    axis.ticks.length=unit(1.5, "mm"),
    legend.position=c(0.2,0.78),
    legend.background=element_rect(fill=scales::alpha("white",0.75), colour=NA),
    legend.text=element_text(size=7.5, colour="black"),
    legend.key.width=unit(10, "mm"),
    panel.grid=element_blank(),
    plot.margin=margin(5,5,5,5)
  )

pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Beta_Diversity/beta_trend_line.pdf", width = 4, height = 3)
print(p)
dev.off()

# Horizontal error bar plot with scenario background bands
rm(list=ls())
df <- read_xlsx("/Users/liuliwen/Desktop/Analysis_V5/Raw_Data/Beta_Diversity/com_shit.xlsx")

df <- df %>%
  filter(!is.na(scenario), !is.na(time_clean), !is.na(shift)) %>%
  mutate(
    scenario = factor(scenario, levels = c("ssp126", "ssp245", "ssp370", "ssp585"),
                      labels = c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5"))
  )

plot_df <- df %>%
  group_by(scenario, time_clean) %>%
  summarise(
    Estimate = median(shift, na.rm = TRUE),
    q25      = quantile(shift, 0.25, na.rm = TRUE),
    q75      = quantile(shift, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

plot_df <- plot_df %>%
  arrange(factor(scenario, levels = c("SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5")), time_clean) %>%
  mutate(y_pos = row_number(), y_label = time_clean)

band_df <- plot_df %>%
  group_by(scenario) %>%
  summarise(ymin = min(y_pos)-0.5, ymax = max(y_pos)+0.5, .groups = "drop")

cols <- c("SSP1-2.6"="#A7D5F1","SSP2-4.5"="#CC922F","SSP3-7.0"="#B84A44","SSP5-8.5"="#721E61")
cols_bg <- c("SSP1-2.6"="#D6E8F5","SSP2-4.5"="#EAF4FA","SSP3-7.0"="#FBE8D5","SSP5-8.5"="#F8D9D5")

p <- ggplot() +
  geom_rect(data=band_df, aes(xmin=-Inf,xmax=Inf,ymin=ymin,ymax=ymax,fill=scenario), alpha=0.3, inherit.aes=FALSE, show.legend=FALSE) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey50", linewidth=0.35) +
  geom_errorbarh(data=plot_df, aes(xmin=q25,xmax=q75,y=y_pos), height=0.22, linewidth=0.4, colour="grey20") +
  geom_point(data=plot_df, aes(x=Estimate,y=y_pos,fill=scenario), shape=21, size=2.8, colour="black", stroke=0.35) +
  scale_fill_manual(name="Climate Scenario", values=cols, guide=guide_legend(override.aes=list(alpha=1,shape=21,size=3))) +
  scale_y_continuous(breaks=plot_df$y_pos, labels=plot_df$y_label, expand=expansion(add=c(0.3,0.3))) +
  labs(x=expression(beta*"-diversity shift"), y=NULL) +
  theme_classic(base_size=9, base_family="Helvetica") +
  theme(
    axis.text.y=element_text(size=7.5, colour="black"),
    axis.text.x=element_text(size=8, colour="black"),
    axis.title.x=element_text(size=9, margin=margin(t=6)),
    axis.line=element_line(linewidth=0.35),
    axis.ticks=element_line(linewidth=0.3),
    legend.position="top", legend.direction="horizontal", legend.title=element_text(size=8,face="bold"),
    panel.grid=element_blank(), plot.margin=margin(4,8,4,4,"pt")
  )

pdf(file = "/Users/liuliwen/Desktop/Analysis_V5/Output_Figures/Beta_Diversity/beta_horizontal_errorbar.pdf", width = 4, height = 5)
print(p)
dev.off()