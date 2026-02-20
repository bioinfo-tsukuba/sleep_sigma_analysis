library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]


col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
plot_list <- list()
for (SEED in c(11,37,48,50)) {
  sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase_seed_", SEED, ".csv"))
  sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration_seed_", SEED, ".csv"))
  phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode_seed_", SEED, ".csv"))
  phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode_seed_", SEED, ".csv"))
  phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  
  g3 <- ggplot(sigma_power_phase, aes(Phase, Sigma, ymin = Sigma - sd, ymax = Sigma + sd, fill = Type)) + 
    geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
    geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
    scale_fill_manual(values = col3) +
    theme_minimal(base_size = 12) + theme(legend.position = "") + 
    ggtitle(expression(atop("Mean z-score " * sigma * "  power", "(mean" %+-% "sd; a.u.)"))) +
    ylab(paste0("Seed: ", SEED)) +
    theme(plot.title = element_text(size = 10, hjust = 0.5), axis.title.x = element_blank())
  
  g4 <- ggplot(phase_duration, aes(Phase, Duration, ymin = Duration - sd, ymax = Duration + sd, fill = Type)) + 
    geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
    geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
    scale_fill_manual(values = col3) +
    theme_minimal(base_size = 12) + theme(legend.position = "", axis.title = element_blank()) +
    ggtitle(expression(atop("Mean bout duration", "(mean" %+-% "sd; sec)"))) +
    theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5))
  
  g5 <- ggplot(phase_ratio,  aes(Phase, Ratio, ymin = Ratio - sd, ymax = Ratio + sd, fill = Type)) + 
    geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
    geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
    scale_fill_manual(values = col3, 
                      labels = c(
                        expression(italic(sigma)[~~obs]),
                        expression(italic(sigma)[~~sim]),
                        expression(italic(sigma)[~~ref])
                      ), name = "Data of") +
    theme_minimal(base_size = 12) + 
    ggtitle(expression(atop("Mean phase proportion", "(mean" %+-% "sd)"))) +
    scale_y_continuous(breaks = seq(0,0.4,0.1), labels = scales::label_percent(accuracy = 1)) +
    theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), axis.title = element_blank())
  
  g6 <- ggplot(phase_count,  aes(Phase, Count, ymin = Count - sd, ymax = Count + sd, fill = Type)) + 
    geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
    geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
    scale_fill_manual(values = col3) +
    theme_minimal(base_size = 12) + 
    ggtitle(expression(atop("Mean phase # / min", "(mean" %+-% "sd)"))) +
    theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), 
          axis.title = element_blank(), legend.position = "")
  g7 <- wrap_elements(full = wrap_plots(list(g3,g4,g6,g5), nrow = 1))
  plot_list[[paste0("seed_", SEED)]] <- g7
}

p <- wrap_plots(plot_list, ncol = 1) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_phase_characteristics.png"), plot = p, width = 11, height = 10)



# plot for individual distribution
plot_list <- list()
for (SEED in c(11,37,48,50)) {
  sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase_all_seed_", SEED, ".csv"))
  sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration_all_seed_", SEED, ".csv"))
  phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode_all_seed_", SEED, ".csv"))
  phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode_all_seed_", SEED, ".csv"))
  phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  
  
  g3 <- ggplot(sigma_power_phase, aes(Phase, Sigma)) + 
    geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
    geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
    scale_color_manual(values = col3) +
    theme_minimal(base_size = 12) + theme(legend.position = "") + 
    ylab(expression(atop("1-sec z-score " * sigma * "  power (mean;", "central 95% of distribution; a.u.)"))) +
    ggtitle(paste0("    Seed: ", SEED, "\nObs.: 52,050 1-sec epochs on avg.\nSimu.: 52,813 1-sec epochs on avg.")) +
    theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
          axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
          axis.title.y = element_text(size = 10))
  
  g4 <- ggplot(phase_duration, aes(Phase, Duration)) + 
    geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
    geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
    scale_color_manual(values = col3) +
    theme_minimal(base_size = 12) + theme(legend.position = "") +
    ylab(expression(atop("Phase-bout duration (mean;", "central 95% of distribution; sec)"))) +
    ggtitle(paste0("    Seed: ", SEED, "\nObs.: 5,264 bouts on avg.\nSimu.: 4,914 bouts on avg.")) +
    theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
          axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
          axis.title.y = element_text(size = 10))
  
  g5 <- ggplot(phase_ratio, aes(Phase, Ratio)) + 
    geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
    geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
    scale_color_manual(values = col3, 
                      labels = c(
                        expression(italic(sigma)[~~obs]),
                        expression(italic(sigma)[~~sim]),
                        expression(italic(sigma)[~~ref])
                      ), name = "Data of") +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    theme_minimal(base_size = 12) +
    ylab(expression(atop("Phase proportion (mean;", "central 95% of distribution)"))) +
    ggtitle(paste0("    Seed: ", SEED, "\nObs.: 1,183 NREM sleep epi.\nSimu.: 1,200 simulated epi.")) +
    theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
          axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
          axis.title.y = element_text(size = 10))
  
  g6 <- ggplot(phase_count, aes(Phase, Count)) + 
    geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
    geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
    scale_color_manual(values = col3, 
                      labels = c(
                        expression(italic(sigma)[~~obs]),
                        expression(italic(sigma)[~~sim]),
                        expression(italic(sigma)[~~ref])
                      ), name = "Data of") +
    theme_minimal(base_size = 12) +
    ylab(expression(atop("Phase bout # / min (mean;", "central 95% of distribution)"))) +
    ggtitle(paste0("    Seed: ", SEED, "\nObs.: 1,183 NREM sleep epi.\nSimu.: 1,200 simulated epi.")) +
    theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
          axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
          legend.position = "", axis.title.y = element_text(size = 10))
  
  g7 <- wrap_elements(full = wrap_plots(list(g3,g4,g6,g5), nrow = 1))
  plot_list[[paste0("seed_", SEED)]] <- g7
  
}


p <- wrap_plots(plot_list, ncol = 1) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_phase_characteristics_distribution.png"), plot = p, width = 11, height = 10)

