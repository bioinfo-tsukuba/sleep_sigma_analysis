library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")



NR_sigma_ratio <- read.csv(paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))


col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

N2_sigma <- read.csv(paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))
N2_pred <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age.csv"))
N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
N2_pred$Phase <- factor(N2_pred$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))

ggplot() +
  geom_point(aes(Age, Ratio, color = n), N2_sigma, size = 0.5) + 
  scale_color_manual(values = col8[1:7], name = "Study") +
  geom_ribbon(aes(Age, ymin = conf.low, ymax = conf.high), N2_pred, alpha = 0.2, fill = "blue") +
  geom_line(aes(Age, predicted), N2_pred, alpha = 0.8, color = "blue") +
  facet_grid(Phase ~ paste0("Time bin ", Time_bin), scales = "free") + theme_minimal(base_size = 12) +
  scale_y_continuous(name = "Mean phase proportion") +
  theme(legend.position = "top") + xlab("Age (year)") + 
  guides(color = guide_legend(override.aes = list(size = 1.5), nrow = 1))


sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- gsub("Simulated", "RSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- gsub("RSS low", "LSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))


col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s2_4b_mean_phase_proportion_within_epoch.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],86,100)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.45, 1.75)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 1.95, 2.05), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.1, 2.3, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.3,2.1)) +
  ylab(expression(atop("Mean motif proportion", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))




N2_pred_dur <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age.csv"))
N2_pred_dur$Phase <- factor(N2_pred_dur$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

model_sum <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age_effect_size_summary.csv"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
model_sum$pct_int <- model_sum$Estimate / rep(model_sum$Estimate[seq(1,16,4)], each = 4)

plots <- lapply(unique(N2_pred_dur$Phase), function(p) {
  df <- subset(N2_pred_dur, Phase == p)
  g <- ggplot(df, aes(Time_bin, Age, fill = predicted)) + geom_tile() +
    scale_fill_viridis_c(name = paste0(p, " %      "),
                         labels = scales::label_percent(accuracy = 0.1),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = c(1,7), name = "N2 episode", expand = expansion(mult = c(0,0)), labels = c("On", "Off")) +
    scale_y_continuous(expand = expansion(mult = c(0,0))) +
    ylab("Age (year)") +
    theme(legend.position = "top") +
    guides(fill = guide_colorbar(barwidth = 2, barheight = 0.4, angle = 90,
                                 title.theme = element_text(size = 8),
                                 label.theme = element_text(size = 8)))
  model_sum_sub <- subset(model_sum, Phase == p)
  g2 <- ggplot(subset(model_sum_sub, !grepl("Intercept", Parameter)), 
         aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + 
    scale_x_discrete(labels = c("Age", "Time", "Intrxn.")) +
    theme(axis.title.x = element_blank(), plot.title = element_text(size = 10, hjust = 0.5)) +
    scale_y_continuous(breaks = seq(-0.01, 0.01, 0.005), limits = c(-0.015, 0.011), 
                       labels = scales::label_percent(accuracy = 0.1),
                       sec.axis = sec_axis(~ . / model_sum_sub$Estimate[1], name = "% intercept",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = seq(-0.01, 0.01, 0.005) / model_sum_sub$Estimate[1])) +
    ggtitle(paste0("Effect size on ", p, " %"))
  
  
  if (p != unique(N2_pred_dur$Phase)[1]) {
    g <- g + theme(axis.title = element_blank())
    g2 <- g2 + theme(axis.title.y.left = element_blank())
  }
  if (p != unique(N2_pred_dur$Phase)[4]) {
    g2 <- g2 + theme(axis.title.y.right = element_blank())
  }
  wrap_elements(full = wrap_plots(g / g2, ncol = 1))
})

wrap_elements(full = wrap_plots(plots, nrow = 1))









