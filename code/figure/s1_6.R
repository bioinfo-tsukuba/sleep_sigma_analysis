library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_and_next_state.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

phase_to_phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_to_phase_duration.csv"))
phase_to_phase_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(phase_to_phase_ratio$Phase, 1:4)]
phase_to_phase_ratio$Phase <- factor(phase_to_phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
phase_to_phase <- read.csv(paste0("data/figure/", script_prefix, "_phase_to_phase_duration_and_next_state.csv"))
phase_to_phase$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(phase_to_phase$Phase, 1:4)]
phase_to_phase$Phase <- factor(phase_to_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


g1 <- ggplot(sigma_duration_ratio, aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=c(3,3),y=c(0.65,0.95),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_label(aes(3, ifelse(Type == "Observed", 0.7, 0.6), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(5,6,6,6,1) - 0.5, 
                       y = 1.2, Type = "Observed",
                       label = c("***", "**", "***", "***", "***"),
                       Phase = factor(c("Rise", "Rise", "Peak", "Fall", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  scale_x_continuous(breaks = seq(0,6,1), labels = c("Onset", rep("", 2), "Middle", rep("", 2), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 6)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean phase duration", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c("orange", "lightblue"), name = "",
                     labels = c("Observed (n = 9)", "Simulated (10 random seed groups); Test: GLMM + EMM; Bonferroni factor: 24")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))


g2 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Duration, color = Next)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_errorbar(aes(ymin = Duration - sd, ymax = Duration + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(2,6,5) - 0.5, 
                       y = c(14,14,16), Type = "Observed",
                       label = c("***", "*", "*"),
                       Phase = factor(c("Rise", "Rise", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  scale_x_continuous(breaks = seq(0,6,1), labels = c("Onset", rep("", 2), "Middle", rep("", 2), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 6)) +
  ylab(expression(atop("Mean bout duration", "(mean" %+-% "sd; sec)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Followed by",
                     labels = c("REM (n = 9)", "Wake (n = 9); Test: GLMM + EMM; Bonferroni factor: 24")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))




g3 <- ggplot(phase_to_phase_ratio, aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=c(3,3),y=c(0.65,0.95),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_label(aes(3, ifelse(Type == "Observed", 0.65, 0.575), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(phase_to_phase_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(5,6,6) - 0.5, 
                       y = 1.2, Type = "Observed",
                       label = c("***", "***", "***"),
                       Phase = factor(c("Fall", "Fall", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  scale_x_continuous(breaks = seq(0,6,1), labels = c("Onset", rep("", 2), "Middle", rep("", 2), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 6)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean phase-to-phase duration", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c("orange", "lightblue"), name = "",
                     labels = c("Observed\n(n = 9)", "Simulated\n(10 random\nseed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        legend.key.height = unit(3, "lines"))


g4 <- ggplot(phase_to_phase, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Duration, color = Next)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_errorbar(aes(ymin = Duration - sd, ymax = Duration + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = 3 - 0.5, 
                       y = 50, Type = "Observed",
                       label = "*",
                       Phase = factor("Trough", levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  scale_x_continuous(breaks = seq(0,6,1), labels = c("Onset", rep("", 2), "Middle", rep("", 2), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 6)) +
  ylab(expression(atop("Mean phase-to-phase", "duration (mean" %+-% "sd; sec)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Followed by",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))



((g1 + theme(legend.position = "top")) / (g3 + theme(legend.position = "none"))) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_phase_duration_per_epoch.png"), width = 11, height = 6.5)


((g2 + theme(legend.position = "top")) / (g4 + theme(legend.position = "none"))) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_phase_duration_per_epoch_following_stage.png"), width = 11, height = 6)
