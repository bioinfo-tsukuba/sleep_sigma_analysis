library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]


out_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_vs_butter_vs_baseline_summary.csv"))
smooth_simu_df <- read.csv(paste0("data/figure/s1_4_smooth_fit_loess_vs_butter.csv"))
out_df$Type[out_df$Type == "Butter"] <- "Butterworth"
df <- data.frame(y = c(smooth_simu_df$y_obs[seq(1,400,2)], smooth_simu_df$y_true_scaled[seq(1,400,2)],
                       smooth_simu_df$Smooth[seq(1,400,2)], smooth_simu_df$Smooth[seq(2,400,2)]),
                 Type = rep(c("y_sim", "y_true", "Loess", "Butter"), each = 200),
                 Time = rep(1:200, 4))
df$Type <- factor(df$Type, levels = c("y_sim", "y_true", "Loess", "Butter"))
g1 <- ggplot(df, aes(Time / 60, y, color = Type, linewidth = Type)) + 
  geom_line() + theme_minimal(base_size = 12) + labs(x = "Time (min)", y = "Value", color = "") +
  scale_color_manual(values = c("gray70", "gray30", "pink", "skyblue"),
                     labels = c(
                       expression(italic(y)[sim]),
                       expression(italic(y)[true]),
                       "Loess",
                       "Butterworth")) +
  coord_cartesian(ylim = c(-1, 4.5)) +
  scale_linewidth_manual(values = c(0.25, 0.5, 1, 1)) + guides(linewidth = "none") +
  theme(panel.grid.minor.y = element_blank(), legend.text = element_text(hjust = 0))

g2 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 29),
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ factor(Metric, levels = c("F1", "Accuracy", "Precision", "Recall"))) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  theme(legend.position = "", axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink"))

df <- subset(out_df, Metric == "Delta phi" & seed == 29)
df$Metric_lab <- "Delta*phi"

g3 <- ggplot(df,
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ Metric_lab, labeller = label_parsed) + 
  theme_minimal(base_size = 12) +
  scale_y_continuous(breaks = seq(0, 1, 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink"), name = "Smoothing method",
                    labels = c("No smoothing", "Butterworth", "Loess"))


p1 <- (g1 | g2 | g3) + plot_layout(widths = c(5,4,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_1_loess_vs_butter.png"),
       plot = p1, width = 11, height = 3)


unique(out_df$seed)

SEED <- 11
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == SEED),
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ factor(Metric, levels = c("F1", "Accuracy", "Precision", "Recall"))) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  theme(legend.position = "", axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink")) + ggtitle(paste0("Seed: ", SEED))
df <- subset(out_df, Metric == "Delta phi" & seed == SEED)
df$Metric_lab <- "Delta*phi"
g5 <- ggplot(df,
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ Metric_lab, labeller = label_parsed) + 
  theme_minimal(base_size = 12) +
  scale_y_continuous(breaks = seq(0, 1, 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title = element_blank(), legend.position = "") +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink"), name = "Smoothing method",
                    labels = c("No smoothing", "Butterworth", "Loess"))
p2 <- wrap_elements(full = ((g4 | g5) + plot_layout(widths = c(4,1))))



SEED <- 37
g6 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == SEED),
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ factor(Metric, levels = c("F1", "Accuracy", "Precision", "Recall"))) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  theme(legend.position = "", axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink")) + ggtitle(paste0("Seed: ", SEED))
df <- subset(out_df, Metric == "Delta phi" & seed == SEED)
df$Metric_lab <- "Delta*phi"
g7 <- ggplot(df,
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ Metric_lab, labeller = label_parsed) + 
  theme_minimal(base_size = 12) +
  scale_y_continuous(breaks = seq(0, 1, 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink"), name = "Smoothing method",
                    labels = c("No smoothing", "Butterworth", "Loess"))
p3 <- wrap_elements(full = ((g6 | g7) + plot_layout(widths = c(4,1))))



SEED <- 48
g8 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == SEED),
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ factor(Metric, levels = c("F1", "Accuracy", "Precision", "Recall"))) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  theme(legend.position = "", axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink")) + ggtitle(paste0("Seed: ", SEED))
df <- subset(out_df, Metric == "Delta phi" & seed == SEED)
df$Metric_lab <- "Delta*phi"
g9 <- ggplot(df,
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ Metric_lab, labeller = label_parsed) + 
  theme_minimal(base_size = 12) +
  scale_y_continuous(breaks = seq(0, 1, 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title = element_blank(), legend.position = "") +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink"), name = "Smoothing method",
                    labels = c("No smoothing", "Butterworth", "Loess"))
p4 <- wrap_elements(full = ((g8 | g9) + plot_layout(widths = c(4,1))))



SEED <- 50
g10 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == SEED),
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ factor(Metric, levels = c("F1", "Accuracy", "Precision", "Recall"))) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  theme(legend.position = "", axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink")) + ggtitle(paste0("Seed: ", SEED))
df <- subset(out_df, Metric == "Delta phi" & seed == SEED)
df$Metric_lab <- "Delta*phi"
g11 <- ggplot(df,
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ Metric_lab, labeller = label_parsed) + 
  theme_minimal(base_size = 12) +
  scale_y_continuous(breaks = seq(0, 1, 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray70", "skyblue", "pink"), name = "Smoothing method",
                    labels = c("No smoothing", "Butterworth", "Loess"))
p5 <- wrap_elements(full = ((g10 | g11) + plot_layout(widths = c(4,1))))


p6 <- (((p2 | p3) + plot_layout(widths = c(1,1.35))) / 
         ((p4 | p5) + plot_layout(widths = c(1,1.35)))) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_2_loess_vs_butter_other_seed.png"),
       plot = p6, width = 11, height = 4)

