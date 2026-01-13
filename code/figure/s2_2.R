library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

simu_dist <- read.csv(paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter_v2.csv"))

best_sub <- read.csv(paste0("data/figure/", script_prefix, "_N2_N2_v2_sigma_best_parameter.csv"))
best_sub_mouse <- read.csv(paste0("data/figure/s1_3_NR_W_sigma_best_parameter.csv"))


g1 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), 1 + Power, fill = Type)) + 
  geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
  theme_minimal(base_size = 12) + ylab(paste0("1 + Power (a.u.; log scale)")) +
  scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
  scale_y_continuous(trans = "log10") + theme(legend.position = "top") +
  scale_fill_manual(values = c("orange", "lightblue"), name = "",
                    labels = c("Observed\n(n = 247; 4,496 bouts)", "Simulated\n(1,200 bouts)"))


best_sub_prob <- best_sub %>% 
  group_by(Stage, Seed) %>%
  dplyr::filter(Value == max(Value)) %>% 
  group_by(Stage) %>%
  mutate(Rank = rank(-Value)) %>%
  ungroup() %>%
  pivot_longer(c(5,6,10,11), names_to = "Parameter", values_to = "val") %>%
  dplyr::filter(Rank < 6, Stage == "N2_v2") %>% mutate(Stage = "Human\nN2")
best_sub_prob_mouse <- best_sub_mouse %>% 
  group_by(Stage, Seed) %>%
  dplyr::filter(Value == max(Value)) %>% 
  group_by(Stage) %>%
  mutate(Rank = rank(-Value)) %>%
  ungroup() %>%
  pivot_longer(c(5,6,10,11), names_to = "Parameter", values_to = "val") %>%
  dplyr::filter(Rank < 6, Stage == "NREM") %>% mutate(Stage = "Mouse\nNREM")
best_sub_prob <- rbind(best_sub_prob, best_sub_prob_mouse)

best_sub_prob$Parameter <- factor(best_sub_prob$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))
best_sub_prob <- rbind(subset(best_sub_prob, Rank != 1), subset(best_sub_prob, Rank == 1))
param_labeller <- as_labeller(c(
  prob_peak   = "italic(p)[plain(peak)]",
  prob_mid    = "italic(p)[plain(mid)]",
  prob_trough = "italic(p)[plain(trough)]",
  slope      = "italic(s)"
), default = label_parsed)
g2 <- ggplot(best_sub_prob, aes(Stage, val, color = Rank != 1)) +
  facet_wrap(~Parameter, scales = "free", nrow = 1, labeller = param_labeller) +
  scale_color_manual(values = c("red", "gray30"), name = "",
                     labels = c("wsKL Rank 1 (minimum)", "wsKL Rank 2–5")) +
  theme_minimal(base_size = 12) +
  geom_text_repel(aes(label = round(val, 3)), subset(best_sub_prob, Rank == 1), 
                  color = "black", size = 3, 
                  nudge_x = ifelse(subset(best_sub_prob, Rank == 1)$Stage == "Human\nN2", 0.75, -0.75),
                  nudge_y = ifelse(subset(best_sub_prob, Rank == 1)$Parameter == "prob_trough", -0.01, -0.05),
                  segment.curvature = -0.1,
                  segment.ncp = 1,
                  segment.angle = 20) +
  geom_point() + ylab("Value") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank(),
        axis.title.x = element_blank(), legend.position = "top",
        legend.margin = margin(b = -5), legend.box.margin = margin(b = -5))


out_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))
smooth_simu_df <- read.csv(paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))
out_df$Type[out_df$Type == "Butter"] <- "Butterworth"
df <- data.frame(y = c(smooth_simu_df$y_obs[seq(1,400,2)], smooth_simu_df$y_true_scaled[seq(1,400,2)],
                       smooth_simu_df$Smooth[seq(1,400,2)], smooth_simu_df$Smooth[seq(2,400,2)]),
                 Type = rep(c("y_sim", "y_true", "Loess", "Butter"), each = 200),
                 Time = rep(1:200, 4))
df$Type <- factor(df$Type, levels = c("y_sim", "y_true", "Loess", "Butter"))
g3 <- ggplot(df, aes(Time / 60, y, color = Type, linewidth = Type)) + 
  geom_line() + theme_minimal(base_size = 12) + labs(x = "Time (min)", y = "Value", color = "") +
  scale_color_manual(values = c("gray80", "gray30", "pink", "skyblue"),
                     labels = c(
                       expression(italic(y)[sim]),
                       expression(italic(y)[true]),
                       "Loess",
                       "Butterworth")) +
  coord_cartesian(ylim = c(-1, 4.5)) +
  scale_linewidth_manual(values = c(0.25, 0.5, 1, 1)) + guides(linewidth = "none") +
  theme(panel.grid.minor.y = element_blank(), legend.text = element_text(hjust = 0))

g4 <- ggplot(subset(out_df, Metric != "Delta phi"), aes(Type, Value)) + geom_bar(stat = "summary") + geom_errorbar(stat = "summary", width = 0.1) + 
  facet_grid(~ factor(Metric, levels = c("F1", "Accuracy", "Precision", "Recall"))) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  xlab("Smoothing method") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab(expression("Mean" %+-% "sem"))

g5 <- ggplot(subset(out_df, Metric == "Delta phi"), aes(Type, Value)) + geom_bar(stat = "summary") + geom_errorbar(stat = "summary", width = 0.1) + 
  facet_grid(~ factor(Metric, levels = "Delta phi")) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  xlab("") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ylab(expression("Mean" %+-% "sem"))


p <- (((wrap_elements(full = g1) | wrap_elements(full = g2)) + plot_layout(widths = c(1,1.75))) /
        ((g3 | g4 | g5) + plot_layout(widths = c(5,4,1)))) +
  plot_layout(heights = c(1.5,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_BO_process.png"), plot = p,
       width = 11, height = 6)






duration_df <- rbind(read.csv(paste0("data/figure/", script_prefix, "_NREM_duration_distribution.csv")),
                     read.csv(paste0("data/figure/", script_prefix, "_Wake_duration_distribution.csv")))
weight_df <- rbind(read.csv(paste0("data/figure/", script_prefix, "_NREM_KL_weight.csv")),
                   read.csv(paste0("data/figure/", script_prefix, "_Wake_KL_weight.csv")))
weight_df$Stage <- rep(c("NREM", "Wake"), each = 20)
simu_dist <- read.csv(paste0("data/figure/", script_prefix, "_W_sigma_simulated_at_best_parameter.csv"))

g13 <- ggplot(duration_df, aes(Duration / 60)) +
  geom_histogram(aes(fill = Type), position = position_dodge()) +
  geom_density(aes(y = after_stat(density) * rep(c(750, 3000), each = 1024), color = Type), linewidth = 1) +
  facet_wrap( ~ Stage, scales = "free") +
  scale_fill_manual(values = c("orange", "lightblue"), name = "") +
  scale_color_manual(values = c("orange", "lightblue"), name = "") +
  theme_minimal(base_size = 12) + labs(x = "Duration (min)", y = "Count") +
  theme(legend.position = c(1,1), legend.justification = c(1,0.7))

scales::hue_pal()(3) # "#F8766D" "#00BA38" "#619CFF"

g14 <- ggplot(weight_df, aes(mHz, Weight, color = Stage)) + geom_line(linewidth = 1.5) +
  scale_color_manual(values = c("#F8766D", "#619CFF")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = c(1,1), legend.justification = c(1,1)) +
  ggtitle("")

g16 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), Power, fill = Type)) + 
  geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
  theme_minimal(base_size = 12) + ylab(paste0("\nPower (a.u.)")) +
  scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
  coord_cartesian(ylim = c(0, 40)) +
  theme(legend.position = c(1,1), legend.justification = c(1,0.7)) +
  scale_fill_manual(values = c("orange", "lightblue"), name = "",
                    labels = c("Observed\n(n=9; 252 bouts)", "Simulated\n(250 bouts)")) +
  theme(plot.title = element_text(size = 10, hjust = 0.5)) +
  ggtitle("")

(wrap_elements(full = g13) | wrap_elements(full = g14) | wrap_elements(full = g16)) + 
  plot_layout(widths = c(1.5,0.75,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_BO_process_Wake.png"), width = 11, height = 2.3)
