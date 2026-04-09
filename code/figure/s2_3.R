library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]


example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase.csv"))
sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration.csv"))
phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode.csv"))
phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode.csv"))
phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

transition_df <- read.csv(paste0("data/figure/", script_prefix, "_transition_per_episode.csv"))
transition_df$Pattern <- rep(c("Forward", "Loop", "Skip", "Backward"), each = 4)[
  match(transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                   "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))]
transition_df$Direction <- gsub("1", "Rise", transition_df$Direction)
transition_df$Direction <- gsub("2", "Peak", transition_df$Direction)
transition_df$Direction <- gsub("3", "Fall", transition_df$Direction)
transition_df$Direction <- gsub("4", "Trough", transition_df$Direction)
transition_df$Direction <- factor(transition_df$Direction, levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                                      "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                                      "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                                      "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))




g1 <- (
  example_df %>% dplyr::filter(data.ID == "10_Larraz_Healthy_15") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    ylab(expression(mu * V)) +
    theme_classic(base_size = 12) + theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
                                          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "10_Larraz_Healthy_15") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) + 
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
    theme_classic(base_size = 12) + ylab(expression(italic(sigma)[~~obs])) + theme(legend.position = "")
) + plot_layout(heights = c(1, 1.25))
g2 <- (
  example_df %>% dplyr::filter(data.ID == "3_Terzano_Healthy_4") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    ylab(expression(mu * V)) +
    theme_classic(base_size = 12) + theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
                                          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "3_Terzano_Healthy_4") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) +
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
    theme_classic(base_size = 12) + ylab(expression(italic(sigma)[~~obs])) + theme(legend.position = "")
) + plot_layout(heights = c(1, 1.25))
g3 <- (
  example_df %>% dplyr::filter(data.ID == "4_Rezaei_Healthy_1") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    theme_classic(base_size = 12) + ylab("") +
    theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "4_Rezaei_Healthy_1") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) +
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    theme_classic(base_size = 12) + theme(axis.title.y = element_blank())
) + plot_layout(heights = c(1, 1.25))
g4 <- (
  example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    theme_classic(base_size = 12) + ylab("") +
    theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) +
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 400, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    theme_classic(base_size = 12) + theme(legend.position = "", axis.title.y = element_blank())
) + plot_layout(heights = c(1, 1.25))

p1 <- ((wrap_elements(full = g1) | wrap_elements(full = g4)) + plot_layout(widths = c(1,4))) / 
  ((wrap_elements(full = g2) | wrap_elements(full = g3)) + plot_layout(widths = c(1,2)))



col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")

g3 <- ggplot(sigma_power_phase, aes(Phase, Sigma, ymin = Sigma - sd, ymax = Sigma + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "") + 
  ggtitle(expression(atop("Mean z-score " * sigma * "  power", "(mean" %+-% "sd; a.u.)"))) +
  theme(plot.title = element_text(size = 10, hjust = 0.5), axis.title = element_blank())

g4 <- ggplot(phase_duration, aes(Phase, Duration, ymin = Duration - sd, ymax = Duration + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "", axis.title = element_blank()) +
  ggtitle(expression(atop("Mean motif-bout duration", "(mean" %+-% "sd; sec)"))) +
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
  ggtitle(expression(atop("Mean motif proportion", "(mean" %+-% "sd)"))) +
  scale_y_continuous(breaks = seq(0,2,0.1), labels = scales::label_percent(accuracy = 1)) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), axis.title = element_blank())

g6 <- ggplot(phase_count,  aes(Phase, Count, ymin = Count - sd, ymax = Count + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = col3) +
  theme_minimal(base_size = 12) + 
  ggtitle(expression(atop("Mean motif # / min", "(mean" %+-% "sd)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), 
        axis.title = element_blank(), legend.position = "")



ylim_list <- list(Loop = c(0, 1), Forward = c(0, 1), Backward = c(0, 0.075), Skip = c(0, 0.02))
plots <- lapply(unique(transition_df$Pattern), function(p) {
  g <- ggplot(subset(transition_df, Pattern == p),
              aes(Direction, Ratio,
                  ymin = Ratio - sd, ymax = Ratio + sd,
                  fill = Type)) +
    geom_bar(stat = "identity", position = position_dodge(0.9), alpha = 0.75) +
    geom_errorbar(width = 0.05, position = position_dodge(0.9)) +
    scale_fill_manual(values = col3, 
                      labels = c(
                        expression(italic(sigma)[~~obs]),
                        expression(italic(sigma)[~~sim]),
                        expression(italic(sigma)[~~ref])
                      ), name = "Data of") +
    scale_y_continuous(labels = scales::label_percent()) +
    coord_cartesian(ylim = ylim_list[[p]]) +
    ggtitle(p) +
    ylab(expression(atop("Mean transition rate   ", "(mean" %+-% "sd)"))) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          legend.position = ifelse(p == unique(transition_df$Pattern)[4], "right", ""),
          axis.text.x = element_text(angle = 45, hjust = 1), 
          axis.title.x = element_blank(),
          panel.grid.minor.y = element_blank())
  if (p != unique(transition_df$Pattern)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g7 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

p2 <- ((p1 / (g3 | g4 | g6 | g5) / g7)) + 
  plot_layout(heights = c(1.2,1.2,0.9,1.5)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_phase_characteristics.png"), plot = p2, width = 11, height = 10)



# plot for individual distribution

sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase_all.csv"))
sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration_all.csv"))
phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode_all.csv"))
phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode_all.csv"))
phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

transition_df <- read.csv(paste0("data/figure/", script_prefix, "_transition_per_episode_all.csv"))
transition_df$Pattern <- rep(c("Forward", "Loop", "Skip", "Backward"), each = 4)[
  match(transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                   "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))]
transition_df$Direction <- gsub("1", "Rise", transition_df$Direction)
transition_df$Direction <- gsub("2", "Peak", transition_df$Direction)
transition_df$Direction <- gsub("3", "Fall", transition_df$Direction)
transition_df$Direction <- gsub("4", "Trough", transition_df$Direction)
transition_df$Direction <- factor(transition_df$Direction, levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                                      "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                                      "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                                      "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))


g3 <- ggplot(sigma_power_phase, aes(Phase, Sigma)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "") + 
  ylab(expression(atop("1-sec z-score " * sigma * "  power (mean;", "central 95% of distribution; a.u.)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10))

g4 <- ggplot(phase_duration, aes(Phase, Duration)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "") +
  ylab(expression(atop("Motif-bout duration (mean;", "central 95% of distribution; sec)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10))

g5 <- ggplot(phase_ratio, aes(Phase, Ratio)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3, name = "Data of", 
                     labels = c(
                       expression(italic(sigma)[~~obs]),
                       expression(italic(sigma)[~~sim]),
                       expression(italic(sigma)[~~ref])
                     )) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  theme_minimal(base_size = 12) +
  ylab(expression(atop("Motif proportion (mean;", "central 95% of distribution)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10))


g6 <- ggplot(phase_count, aes(Phase, Count)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3, labels = c("Observed", "Simulated", "Simulated latent")) +
  theme_minimal(base_size = 12) +
  ylab(expression(atop("Motif bout # / min (mean;", "central 95% of distribution)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        legend.position = "", axis.title.y = element_text(size = 10))


plots <- lapply(unique(transition_df$Pattern), function(p) {
  g <- ggplot(subset(transition_df, Pattern == p),
              aes(Direction, Ratio, color = Type, ymin = ymin, ymax = ymax)) +
    geom_point(position = position_dodge(width = 0.75), size = 2) +
    geom_errorbar(width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
    scale_color_manual(values = col3, name = "Data of",
                       labels = c(
                         expression(italic(sigma)[~~plain(obs)]),
                         expression(italic(sigma)[~~plain(sim)]),
                         expression(italic(sigma)[~~plain(ref)])
                       )) +
    scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0.05, 0.05))) +
    ggtitle(p) +
    ylab(expression(atop("Transition rate (mean;", "central 95% of distribution)"))) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          legend.position = ifelse(p == unique(transition_df$Pattern)[4], "right", ""),
          axis.text.x = element_text(angle = 45, hjust = 1), 
          axis.title.x = element_blank(), axis.title.y = element_text(size = 10),
          panel.grid.minor.y = element_blank())
  
  
  if (p != unique(transition_df$Pattern)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g7 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

p3 <- ((g3 | g4 | g6 | g5) / g7) + plot_layout(heights = c(1, 1.5)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_phase_characteristics_distribution.png"), plot = p3, width = 11, height = 6)







example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase.csv"))
sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration.csv"))
phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode.csv"))
phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode.csv"))
phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

transition_df <- read.csv(paste0("data/figure/", script_prefix, "_transition_per_episode.csv"))
transition_df$Pattern <- rep(c("Forward", "Loop", "Skip", "Backward"), each = 4)[
  match(transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                   "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))]
transition_df$Direction <- gsub("1", "Rise", transition_df$Direction)
transition_df$Direction <- gsub("2", "Peak", transition_df$Direction)
transition_df$Direction <- gsub("3", "Fall", transition_df$Direction)
transition_df$Direction <- gsub("4", "Trough", transition_df$Direction)
transition_df$Direction <- factor(transition_df$Direction, levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                                      "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                                      "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                                      "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))




g1 <- (
  example_df %>% dplyr::filter(data.ID == "10_Larraz_Healthy_15") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    ylab(expression(mu * V)) +
    theme_classic(base_size = 12) + theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
                                          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "10_Larraz_Healthy_15") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) + 
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
    theme_classic(base_size = 12) + ylab(expression(italic(sigma)[~~emp])) + theme(legend.position = "")
) + plot_layout(heights = c(1, 1.25))
g2 <- (
  example_df %>% dplyr::filter(data.ID == "3_Terzano_Healthy_4") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    ylab(expression(mu * V)) +
    theme_classic(base_size = 12) + theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
                                          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "3_Terzano_Healthy_4") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) +
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
    theme_classic(base_size = 12) + ylab(expression(italic(sigma)[~~emp])) + theme(legend.position = "")
) + plot_layout(heights = c(1, 1.25))
g3 <- (
  example_df %>% dplyr::filter(data.ID == "4_Rezaei_Healthy_1") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    theme_classic(base_size = 12) + ylab("") +
    theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "4_Rezaei_Healthy_1") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) +
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
    theme_classic(base_size = 12) + theme(axis.title.y = element_blank())
) + plot_layout(heights = c(1, 1.25))
g4 <- (
  example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
    ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
    theme_classic(base_size = 12) + ylab("") +
    theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
          axis.ticks.x = element_blank(), axis.text.x = element_blank())
) / (
  example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48") %>%
    ggplot(aes(Time - 0.5, Sigma)) +
    geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
    geom_line(linewidth = 0.25) +
    geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
    scale_x_continuous(breaks = seq(0, 400, 50), name = "Time (sec)") +
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    theme_classic(base_size = 12) + theme(legend.position = "", axis.title.y = element_blank())
) + plot_layout(heights = c(1, 1.25))

p1 <- ((wrap_elements(full = g1) | wrap_elements(full = g4)) + plot_layout(widths = c(1,4))) / 
  ((wrap_elements(full = g2) | wrap_elements(full = g3)) + plot_layout(widths = c(1,2)))



col3 <- c("#1B1F3B", "#00C2D1")
g3 <- ggplot(subset(sigma_power_phase, Type != "Simulated_true"), aes(Phase, Sigma, ymin = Sigma - sd, ymax = Sigma + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "") + 
  ggtitle(expression(atop("Mean z-score " * sigma * "  power", "(mean" %+-% "sd; a.u.)"))) +
  theme(plot.title = element_text(size = 10, hjust = 0.5), axis.title = element_blank())

g4 <- ggplot(subset(phase_duration, Type != "Simulated_true"), aes(Phase, Duration, ymin = Duration - sd, ymax = Duration + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "", axis.title = element_blank()) +
  ggtitle(expression(atop("Mean motif-bout duration", "(mean" %+-% "sd; sec)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5))

g5 <- ggplot(subset(phase_ratio, Type != "Simulated_true"), aes(Phase, Ratio, ymin = Ratio - sd, ymax = Ratio + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = col3, 
                    labels = c(
                      expression(italic(sigma)[~~emp]),
                      expression(italic(sigma)[~~sim])
                    ), name = "SPF type") +
  theme_minimal(base_size = 12) + 
  ggtitle(expression(atop("Mean motif proportion", "(mean" %+-% "sd)"))) +
  scale_y_continuous(breaks = seq(0,0.4,0.1), labels = scales::label_percent(accuracy = 1)) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), axis.title = element_blank())

g6 <- ggplot(subset(phase_count, Type != "Simulated_true"),  aes(Phase, Count, ymin = Count - sd, ymax = Count + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), alpha = 0.75) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = col3) +
  theme_minimal(base_size = 12) + 
  ggtitle(expression(atop("Mean motif # / min", "(mean" %+-% "sd)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), 
        axis.title = element_blank(), legend.position = "")


ylim_list <- list(Loop = c(0, 1), Forward = c(0, 1), Backward = c(0, 0.075), Skip = c(0, 0.02))
plots <- lapply(unique(transition_df$Pattern), function(p) {
  g <- ggplot(subset(transition_df, (Pattern == p) & (Type != "Simulated_true")),
              aes(Direction, Ratio,
                  ymin = Ratio - sd, ymax = Ratio + sd,
                  fill = Type)) +
    geom_bar(stat = "identity", position = position_dodge(0.9), alpha = 0.75) +
    geom_errorbar(width = 0.05, position = position_dodge(0.9)) +
    scale_fill_manual(values = col3, 
                      labels = c(
                        expression(italic(sigma)[~~emp]),
                        expression(italic(sigma)[~~sim])
                      ), name = "SPF type") +
    scale_y_continuous(labels = scales::label_percent()) +
    coord_cartesian(ylim = ylim_list[[p]]) +
    ggtitle(p) +
    ylab(expression(atop("Mean transition rate   ", "(mean" %+-% "sd)"))) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          legend.position = ifelse(p == unique(transition_df$Pattern)[4], "right", ""),
          axis.text.x = element_text(angle = 45, hjust = 1), 
          axis.title.x = element_blank(),
          panel.grid.minor.y = element_blank())
  if (p != unique(transition_df$Pattern)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g7 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

p2 <- ((p1 / (g3 | g4 | g6 | g5) / g7)) + 
  plot_layout(heights = c(1.2,1.2,0.9,1.5)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_3_phase_characteristics_no_ref.png"), plot = p2, width = 11, height = 10)



# plot for individual distribution

sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase_all.csv"))
sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration_all.csv"))
phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode_all.csv"))
phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode_all.csv"))
phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

transition_df <- read.csv(paste0("data/figure/", script_prefix, "_transition_per_episode_all.csv"))
transition_df$Pattern <- rep(c("Forward", "Loop", "Skip", "Backward"), each = 4)[
  match(transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                   "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))]
transition_df$Direction <- gsub("1", "Rise", transition_df$Direction)
transition_df$Direction <- gsub("2", "Peak", transition_df$Direction)
transition_df$Direction <- gsub("3", "Fall", transition_df$Direction)
transition_df$Direction <- gsub("4", "Trough", transition_df$Direction)
transition_df$Direction <- factor(transition_df$Direction, levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                                      "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                                      "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                                      "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))


g3 <- ggplot(subset(sigma_power_phase, Type != "Simulated_true"), aes(Phase, Sigma)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "") + 
  ylab(expression(atop("1-sec z-score " * sigma * "  power (mean;", "central 95% of distribution; a.u.)"))) +
  ggtitle("Emp.: 744,448 1-sec epochs on avg.\nSim.: 190,490 1-sec epochs on avg.") +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10))


g4 <- ggplot(subset(phase_duration, Type != "Simulated_true"), aes(Phase, Duration)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3) +
  theme_minimal(base_size = 12) + theme(legend.position = "") +
  ylab(expression(atop("Motif-bout duration (mean;", "central 95% of distribution; sec)"))) +
  ggtitle("Emp.: 183,692 bouts on avg.\nSim.: 37,936 bouts on avg.") +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10))

g5 <- ggplot(subset(phase_ratio, Type != "Simulated_true"), aes(Phase, Ratio)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3, name = "SPF type", 
                     labels = c(
                       expression(italic(sigma)[~~emp]),
                       expression(italic(sigma)[~~sim])
                     )) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  theme_minimal(base_size = 12) +
  ylab(expression(atop("Motif proportion (mean;", "central 95% of distribution)"))) +
  ggtitle("Emp.: 4,496 N2 sleep SPFs\nSim.: 1,200 simulated SPFs") +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        axis.title.y = element_text(size = 10))

g6 <- ggplot(subset(phase_count, Type != "Simulated_true"), aes(Phase, Count)) + 
  geom_point(aes(color = Type), position = position_dodge(width = 0.75), size = 2) +
  geom_errorbar(aes(color = Type, ymin = ymin, ymax = ymax), width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
  scale_color_manual(values = col3, labels = c("Observed", "Simulated", "Simulated latent")) +
  theme_minimal(base_size = 12) +
  ylab(expression(atop("Motif bout # / min (mean;", "central 95% of distribution)"))) +
  ggtitle("Emp.: 4,496 N2 sleep SPFs\nSim.: 1,200 simulated SPFs") +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 7), 
        axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank(),
        legend.position = "", axis.title.y = element_text(size = 10))


plots <- lapply(unique(transition_df$Pattern), function(p) {
  g <- ggplot(subset(transition_df, (Pattern == p) & (Type != "Simulated_true")),
              aes(Direction, Ratio, color = Type, ymin = ymin, ymax = ymax)) +
    geom_point(position = position_dodge(width = 0.75), size = 2) +
    geom_errorbar(width = 0, position = position_dodge(width = 0.75), linewidth = 1) +
    scale_color_manual(values = col3, name = "SPF type",
                       labels = c(
                         expression(italic(sigma)[~~plain(emp)] * " (4,496 SPFs)"),
                         expression(italic(sigma)[~~plain(sim)] * " (1,200 SPFs)")
                       )) +
    scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0.05, 0.05))) +
    ggtitle(p) +
    ylab(expression(atop("Transition rate (mean;", "central 95% of distribution)"))) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          legend.position = ifelse(p == unique(transition_df$Pattern)[4], "right", ""),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title.x = element_blank(), axis.title.y = element_text(size = 10),
          panel.grid.minor.y = element_blank())
  if (p != unique(transition_df$Pattern)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g7 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

p3 <- ((g3 | g4 | g6 | g5) / g7) + plot_layout(heights = c(1, 1.5)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_4_phase_characteristics_distribution_no_ref.png"), plot = p3, width = 11, height = 6)



