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
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    theme_classic(base_size = 12) + ylab(expression(sigma * "  power (a.u.)")) + theme(legend.position = "")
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
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    theme_classic(base_size = 12) + ylab(expression(sigma * "  power (a.u.)")) + theme(legend.position = "")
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




g3 <- ggplot(sigma_power_phase, aes(Phase, Sigma, ymin = Sigma - sd, ymax = Sigma + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = c("orange", "lightblue")) +
  theme_minimal(base_size = 12) + theme(legend.position = "") + 
  ylab(expression(atop("Mean z-score " * sigma * "  power", "(mean" %+-% "sd; a.u.)"))) +
  theme(plot.title = element_text(size = 10), axis.title.x = element_blank()) +
  scale_x_discrete(labels = c("Rise", "Peak", "Fall", "Trough"))

g4 <- ggplot(phase_duration, aes(Phase, Duration, ymin = Duration - sd, ymax = Duration + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = c("orange", "lightblue")) + ylim(0, 7.5) +
  theme_minimal(base_size = 12) + theme(legend.position = "", axis.title.x = element_blank()) +
  ylab(expression(atop("Mean bout duration", "(mean" %+-% "sd; sec)"))) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10)) +
  scale_x_discrete(labels = c("Rise\nn.s.", "Peak\nn.s.", "Fall\n***", "Trough\n***"))

g5 <- ggplot(phase_ratio,  aes(Phase, Ratio, ymin = Ratio - sd, ymax = Ratio + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(width = 0.05, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = c("orange", "lightblue")) +
  theme_minimal(base_size = 12) + 
  ylab(expression(atop("Mean phase proportion", "(mean" %+-% "sd)"))) +
  scale_y_continuous(breaks = seq(0,0.4,0.1), labels = scales::label_percent(accuracy = 1)) +
  theme(panel.grid.minor.y = element_blank(), plot.title = element_text(size = 10), axis.title.x = element_blank()) +
  scale_x_discrete(labels = c("Rise\n***", "Peak\n***", "Fall\n***", "Trough\nn.s."))


ylim_list <- list(Loop = c(0.85, 0.95), Forward = c(0.05, 0.125), Backward = c(0, 0.01), Skip = c(-0.000025, 0.0025))
x_lab_list <- list("Rise->Rise" = "Rise->Rise\nn.s.", "Peak->Peak" = "Peak->Peak\nn.s.",
                   "Fall->Fall" = "Fall->Fall\n***", "Trough->Trough" = "Trough->Trough\n***",
                   "Rise->Peak" = "Rise->Peak\nn.s.","Peak->Fall" = "Peak->Fall\nn.s.",
                   "Fall->Trough" = "Fall->Trough\n***","Trough->Rise" = "Trough->Rise\n***",
                   "Rise->Trough" = "Rise->Trough\n***","Peak->Rise" = "Peak->Rise\nn.s.",
                   "Fall->Peak" = "Fall->Peak\nn.s.","Trough->Fall" = "Trough->Fall\n***",
                   "Rise->Fall" = "Rise->Fall\nn.s.","Peak->Trough" = "Peak->Trough\nn.s.",
                   "Fall->Rise" = "Fall->Rise\nn.s.","Trough->Peak" = "Trough->Peak\nn.s.")
plots <- lapply(unique(transition_df$Pattern), function(p) {
  g <- ggplot(subset(transition_df, Pattern == p),
              aes(Direction, Ratio,
                  ymin = Ratio - sd, ymax = Ratio + sd,
                  fill = Type)) +
    geom_bar(stat = "identity", position = position_dodge(0.9)) +
    geom_errorbar(width = 0.05, position = position_dodge(0.9)) +
    scale_fill_manual(values = c("orange", "lightblue")) +
    scale_y_continuous(labels = scales::label_percent()) +
    coord_cartesian(ylim = ylim_list[[p]]) +
    ggtitle(p) +
    scale_x_discrete(labels = unlist(x_lab_list[unique(subset(transition_df, Pattern == p)$Direction)])) +
    ylab(expression(atop("Mean transition rate   ", "(mean" %+-% "sd; a.u.)"))) +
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

g6 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

((p1 / (g3 | g4 | g5) / g6)) + 
  plot_layout(heights = c(1.2,1.2,1,1.5)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

