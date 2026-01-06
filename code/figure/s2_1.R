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
g1 <- g1 + 
  ggtitle("GLMM adjusted for Sex, and electrode channel as main effect and Study as random effect (Bonferroni factor: 16)") +
  theme(plot.title = element_text(size = 10, hjust = 0.4))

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



infraslow_summary_sub_study <- read.csv(paste0("data/figure/", script_prefix, "_study_individuals_infraslow_band_power.csv"))

infraslow_summary_sub_study$Band[infraslow_summary_sub_study$Band == "Delta"] <- "Delta\n(1~4 Hz)"
infraslow_summary_sub_study$Band[infraslow_summary_sub_study$Band == "Theta"] <- "Theta\n(4~8 Hz)"
infraslow_summary_sub_study$Band[infraslow_summary_sub_study$Band == "Sigma"] <- "Sigma\n(10~15 Hz)"
infraslow_summary_sub_study$Band[infraslow_summary_sub_study$Band == "Beta"] <- "Beta\n(15~30 Hz)"
infraslow_summary_sub_study$Band <- factor(infraslow_summary_sub_study$Band, 
                                           levels = c("Delta\n(1~4 Hz)", "Theta\n(4~8 Hz)", "Sigma\n(10~15 Hz)", "Beta\n(15~30 Hz)"))

plots <- lapply(unique(infraslow_summary_sub_study$Stage), function(p) {
  df <- subset(infraslow_summary_sub_study, Stage == p & Type == "Delta_obs_perm")
  g <- ggplot(df, aes(Hz_bin, Power, ymin = Power - sem, ymax = Power + sem)) +
    geom_hline(yintercept = 0, color = "gray30", linewidth = 0.5) +
    geom_ribbon(aes(fill = Study), alpha = 0.2) +
    geom_line(aes(color = Study), alpha = 0.8) +
    facet_grid(Band ~ Stage, scales = "free") +
    scale_x_continuous(breaks = seq(0, 0.1, 0.02), labels = seq(0, 100, 20), name = "mHz") +
    ylab(expression(Mean~power[Observed~"\u2212"~permuted]~"(mean"~"\u00B1"~"SEM; a.u.)")) +
    scale_color_manual(values = col8[1:7]) +
    scale_fill_manual(values = col8[1:7]) +
    theme_minimal(base_size = 12) +
    coord_cartesian(ylim = range(c((df$Power)[df$Hz_bin != min(df$Hz_bin)],
                                   (df$Power)[df$Hz_bin != min(df$Hz_bin)]) * 1.2, na.rm = T))
  
  if (p != unique(infraslow_summary_sub_study$Stage)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  } 
  if (p != unique(infraslow_summary_sub_study$Stage)[4]) {
    g <- g + theme(legend.position = "", strip.text.y.right = element_blank(), strip.background.y = element_blank())
  }
  g
})

g3 <- wrap_elements(full = wrap_plots(plots, nrow = 1))


infraslow_summary_sub_all <- read.csv(paste0("data/figure/", script_prefix, "_individuals_infraslow_band_power.csv"))
inf_stat <- readRDS(paste0("data/stat/", script_prefix, "_individuals_infraslow_band_power_GLM.rds"))
inf_stat <- subset(inf_stat[["GLM_summary"]], p.value.adjusted < 0.05)

infraslow_summary_sub_all$Band[infraslow_summary_sub_all$Band == "Delta"] <- "Delta (1~4 Hz)"
infraslow_summary_sub_all$Band[infraslow_summary_sub_all$Band == "Theta"] <- "Theta (4~8 Hz)"
infraslow_summary_sub_all$Band[infraslow_summary_sub_all$Band == "Sigma"] <- "Sigma (10~15 Hz)"
infraslow_summary_sub_all$Band[infraslow_summary_sub_all$Band == "Beta"] <- "Beta (15~30 Hz)"
infraslow_summary_sub_all$Band <- factor(infraslow_summary_sub_all$Band, levels = c("Delta (1~4 Hz)", "Theta (4~8 Hz)", "Sigma (10~15 Hz)", "Beta (15~30 Hz)"))

inf_stat$y <- ifelse(inf_stat$Stage == "N2", 1.4, 1.8)
inf_stat$y <- inf_stat$y * ifelse(inf_stat$Band != "Sigma", 1.35, 1)
inf_stat$y <- inf_stat$y * ifelse(inf_stat$Band == "Delta", 1.4, 1)
inf_stat$Band[inf_stat$Band == "Delta"] <- "Delta (1~4 Hz)"
inf_stat$Band[inf_stat$Band == "Theta"] <- "Theta (4~8 Hz)"
inf_stat$Band[inf_stat$Band == "Sigma"] <- "Sigma (10~15 Hz)"
inf_stat$Band[inf_stat$Band == "Beta"] <- "Beta (15~30 Hz)"
inf_stat$Band <- factor(inf_stat$Band, levels = c("Delta (1~4 Hz)", "Theta (4~8 Hz)", "Sigma (10~15 Hz)", "Beta (15~30 Hz)"))
inf_stat$Hz_bin <- as.numeric(gsub("Hz_bin", "", inf_stat$Parameter))


g4 <- ggplot(subset(infraslow_summary_sub_all, Type == "Delta_obs_perm"), 
       aes(Hz_bin, Power)) +
  geom_hline(yintercept = 0, color = "gray30") +
  geom_ribbon(aes(ymin = Power - sem, ymax = Power + sem, fill = Stage), alpha = 0.3) +
  geom_line(aes(color = Stage), linewidth = 1) +
  geom_text(aes(y = y, label = sig.lvl, color = Stage), inf_stat, 
            angle = 90, size = 5, show.legend = F, position = position_nudge(x = 0.0025)) +
  scale_x_continuous(breaks = seq(0, 0.1, 0.02), labels = seq(0, 100, 20), name = "mHz") +
  facet_wrap(~Band, scales = "free", nrow = 1) + theme_minimal(base_size = 12) + 
  ylab(expression(atop(Mean~power[Observed~"\u2212"~permuted],
                       "(mean"~"\u00B1"~"SEM; a.u.)"))) +
  ggtitle("GLM adjusted for Age, Sex, and electrode channel (*: Hz-bin mean > 0; Bonferroni factor: 320)") +
  theme(plot.title = element_text(size = 10)) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.1))) +
  scale_fill_manual(values = c("pink", "#0000ff", "#9999ff", "#ccccff")[4:1]) +
  scale_color_manual(values = c("pink", "#0000ff", "#9999ff", "#ccccff")[4:1])

g5 <- (((g4 + plot_spacer()) + plot_layout(widths = c(10, 1))) / g3) + 
  plot_layout(heights = c(1, 4)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_3_infraslow_spectrum.png"),
       width = 11, height = 8, plot = g5)

