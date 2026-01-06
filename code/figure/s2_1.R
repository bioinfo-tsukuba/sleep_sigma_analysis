library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(plotly)
library(stringr)
library(png)
library(grid)
library(ggrepel)


setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source(paste0("code/figure/s0_fig_functions.R"))

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")


band_power_df <- read.csv(paste0("data/figure/", script_prefix, "_median_band_power.csv"))
band_power_df_stat <- readRDS(paste0("data/stat/", script_prefix, "_median_band_power_GLMM.rds"))
band_power_df_stat <- subset(band_power_df_stat[["GLMM_summary"]], p.value.adjusted < 0.05)

band_power_df$Band[band_power_df$Band == "Delta"] <- "Delta (1~4 Hz)"
band_power_df$Band[band_power_df$Band == "Theta"] <- "Theta (4~8 Hz)"
band_power_df$Band[band_power_df$Band == "Sigma"] <- "Sigma (10~15 Hz)"
band_power_df$Band[band_power_df$Band == "Beta"] <- "Beta (15~30 Hz)"
band_power_df$Band <- factor(band_power_df$Band, levels = c("Delta (1~4 Hz)", "Theta (4~8 Hz)", "Sigma (10~15 Hz)", "Beta (15~30 Hz)"))

band_power_df_stat$Band[band_power_df_stat$Band == "Delta"] <- "Delta (1~4 Hz)"
band_power_df_stat$Band[band_power_df_stat$Band == "Theta"] <- "Theta (4~8 Hz)"
band_power_df_stat$Band[band_power_df_stat$Band == "Sigma"] <- "Sigma (10~15 Hz)"
band_power_df_stat$Band[band_power_df_stat$Band == "Beta"] <- "Beta (15~30 Hz)"
band_power_df_stat$Band <- factor(band_power_df_stat$Band, levels = c("Delta (1~4 Hz)", "Theta (4~8 Hz)", "Sigma (10~15 Hz)", "Beta (15~30 Hz)"))

band_power_df_stat$Power <- c(1.9e+9, 1.1e+7)
band_power_df_stat$label <- c(paste0("Age effect\n", round(band_power_df_stat$Estimate, 3)[1], " s.d. / 10-year\n",
                                     "p = ", round(band_power_df_stat$p.value.adjusted, 5)[1]),
                              paste0("Age:Male effect\n ", round(band_power_df_stat$Estimate, 3)[2], " s.d. / 10-year\n",
                                     "p = ", round(band_power_df_stat$p.value.adjusted, 5)[2]))

plots <- lapply(unique(band_power_df$Stage), function(p) {
  g <- ggplot(subset(band_power_df, Stage == p), aes(Age, Power))
  if (p == "N3") {
    g <- g + 
      geom_label(aes(105, label = label), fill = "white", band_power_df_stat, size = 3, 
                 color = "white", hjust = 1, vjust = 1) +
      geom_text(aes(105, label = label), band_power_df_stat, size = 3, hjust = 1, vjust = 1)
  }
  g <- g + 
    geom_point(aes(color = Study, shape = Sex), size = 1) +
    geom_smooth(aes(color = Study, fill = Study), method = "lm", alpha = 0.2) +
    facet_grid(Band ~ Stage, scales = "free") +
    scale_color_manual(values = col8[1:7]) +
    scale_fill_manual(values = col8[1:7]) +
    scale_shape_manual(values = c(20, 21)) + 
    theme_minimal(base_size = 12) +
    scale_y_continuous(labels = scales::label_scientific()) +
    ylab(expression("Median spectral power (" * mu * V^2 / 0.1~Hz * "; 95% CI)")) +
    xlab("Age (year)")
  
  if (p != unique(band_power_df$Stage)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  } 
  if (p != unique(band_power_df$Stage)[4]) {
    g <- g + theme(legend.position = "", strip.text.y.right = element_blank(), strip.background.y = element_blank())
  }
  g
})

g1 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

ggsave(paste0("figure/", script_prefix, "_1_age_sex_median_spectrum.png"),
       width = 11, height = 6, plot = g1)




band_power_df <- read.csv(paste0("data/figure/", script_prefix, "_band_power.csv"))

band_power_df$Band[band_power_df$Band == "Delta"] <- "Delta (1~4 Hz)"
band_power_df$Band[band_power_df$Band == "Theta"] <- "Theta (4~8 Hz)"
band_power_df$Band[band_power_df$Band == "Sigma"] <- "Sigma (10~15 Hz)"
band_power_df$Band[band_power_df$Band == "Beta"] <- "Beta (15~30 Hz)"
band_power_df$Band <- factor(band_power_df$Band, levels = c("Delta (1~4 Hz)", "Theta (4~8 Hz)", "Sigma (10~15 Hz)", "Beta (15~30 Hz)"))

plots <- lapply(unique(band_power_df$Stage), function(p) {
  g <- ggplot(subset(band_power_df, Stage == p), aes(Age, Power))
  g <- g + 
    geom_point(aes(color = Study, shape = Sex), size = 1) +
    geom_smooth(aes(color = Study, fill = Study), method = "lm", alpha = 0.2) +
    facet_grid(Band ~ Stage, scales = "free") +
    scale_color_manual(values = col8[1:7]) +
    scale_fill_manual(values = col8[1:7]) +
    scale_shape_manual(values = c(20, 21)) + 
    theme_minimal(base_size = 12) +
    scale_y_continuous(labels = scales::label_scientific()) +
    ylab(expression("Mean spectral power (" * mu * V^2 / 0.1~Hz * "; 95% CI)")) +
    xlab("Age (year)")
  
  if (p != unique(band_power_df$Stage)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  } 
  if (p != unique(band_power_df$Stage)[4]) {
    g <- g + theme(legend.position = "", strip.text.y.right = element_blank(), strip.background.y = element_blank())
  }
  g
})

g2 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

ggsave(paste0("figure/", script_prefix, "_2_age_sex_mean_spectrum.png"),
       width = 11, height = 6, plot = g2)


