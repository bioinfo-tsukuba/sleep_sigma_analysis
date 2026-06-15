library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

cm_df <- read.csv(paste0("data/figure/", script_prefix, "_simulated_sigma_confusion_matrix_summary.csv"))
d_summary <- read.csv(paste0("data/figure/", script_prefix, "_simulated_sigma_metrics_summary.csv"))

levels <- d_summary %>% dplyr::filter(Metric == "F1")
levels <- levels$Method[order(-levels$mean)]
levels <- c(levels[-which(levels == "Baseline")], "Baseline")

g1 <- ggplot(d_summary, aes(factor(Method, levels), mean)) + 
  geom_bar(stat = "identity") + geom_errorbar(aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  facet_grid(~Metric) +
  scale_y_continuous(breaks = seq(0, 0.75, 0.25), name = expression("Mean" %+-% "s.d."),
                     expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 12) +
  xlab("SPF-state identification method") + theme(axis.text.x = element_text(angle = 45, hjust = 1))

cm_df <- cm_df %>% group_by(Event_true, Method) %>% mutate(Rate = p / sum(p))
g2 <- ggplot(cm_df, aes(factor(Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")), 
                  factor(Event_true, levels = c("Rise", "Peak", "Fall", "Trough")[4:1]), 
                  fill = Rate)) + 
  geom_tile() + 
  scale_color_gradient(low = "gray95", high = "gray5") +
  scale_fill_viridis_c(option = "F", label = scales::label_percent(accuracy = 1), 
                       name = "Within-reference\nproportion", limits = c(0,1)) +
  geom_text(aes(label = round(100 * p, 2), color = Rate), size = 3) + 
  theme_minimal(base_size = 12) +
  facet_wrap(~factor(Method, levels[-9]), nrow = 2) +
  labs(x = "Recovered SPF states",
       y = "Reference SPF states") + guides(color = "none")


d <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary.rds"))


g3 <- ggplot(subset(d[[levels[1]]], Metric == "F1"), aes(Span, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[1]) + theme_minimal(base_size = 12)
g4 <- ggplot(subset(d[[levels[2]]], Metric == "F1"), aes(MW, sd_scale, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[2]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g5 <- ggplot(subset(d[[levels[3]]], Metric == "F1"), aes(p, n, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[3]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g6 <- ggplot(subset(d[[levels[4]]], Metric == "F1"), aes(obs_sd, process_sd, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[4]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g7 <- ggplot(subset(d[[levels[5]]], Metric == "F1"), aes(MW, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[5]) + theme_minimal(base_size = 12)
g8 <- ggplot(subset(d[[levels[6]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[6]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.1,0.05))
g9 <- ggplot(subset(d[[levels[7]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[7]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.1,0.05))

p <- (g1 / g2 / (g4 | g5 | g6) / (g3 | g7 | g8 | g9)) +
  plot_layout(heights = c(1, 3, 1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_1_NR_metric_score_and_confusion.png"),
       plot = p, width = 11, height = 10)





cm_df <- read.csv(paste0("data/figure/", script_prefix, "_Wake_simulated_sigma_confusion_matrix.csv"))
cm_df <- cm_df[!is.na(cm_df$Event_pred), ]
d_summary <- read.csv(paste0("data/figure/", script_prefix, "_Wake_simulated_sigma_metrics_summary.csv"))

g1 <- ggplot(d_summary, aes(factor(Method, levels), Value)) + 
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  scale_y_continuous(breaks = seq(0, 0.75, 0.25), name = "Value",
                     expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 12) +
  xlab("Method") + theme(axis.text.x = element_text(angle = 45, hjust = 1))

g2 <- ggplot(cm_df, aes(factor(Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")), 
                        factor(Event_true, levels = c("Rise", "Peak", "Fall", "Trough")[4:1]), 
                        fill = p)) + 
  geom_tile() + 
  scale_fill_viridis_c(label = scales::label_percent(accuracy = 1), name = "Density") +
  geom_text(aes(label = round(100 * p, 2), color = p), size = 3,
            color = ifelse(cm_df$Event_true == "Trough" & 
                             cm_df$Event_pred == "Trough",
                           "gray10", "gray95")) + 
  theme_minimal(base_size = 12) +
  facet_wrap(~factor(Method, levels[-9]), nrow = 2) +
  labs(x = "Hilbert transform (HT) from estimated curve", y = "HT from true curve") + guides(color = "none")


d <- readRDS(paste0("data/processed/", script_prefix, "_Wake_simulated_sigma_metrics.rds"))


g3 <- ggplot(subset(d[[levels[1]]], Metric == "F1"), aes(Span, Value, fill = Value ==max(Value))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[1]) + theme_minimal(base_size = 12)
g4 <- ggplot(subset(d[[levels[2]]], Metric == "F1"), aes(mw, sd_scale, fill = Value, color = Value == max(Value))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[2]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g5 <- ggplot(subset(d[[levels[3]]], Metric == "F1"), aes(p, n, fill = Value, color = Value == max(Value))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[3]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g6 <- ggplot(subset(d[[levels[5]]], Metric == "F1"), aes(obs_sd, process_sd, fill = Value, color = Value == max(Value))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[5]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g7 <- ggplot(subset(d[[levels[4]]], Metric == "F1"), aes(MW, Value, fill = Value ==max(Value))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[4]) + theme_minimal(base_size = 12)
g8 <- ggplot(subset(d[[levels[6]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = Value, color = Value == max(Value))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[6]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High")
g9 <- ggplot(subset(d[[levels[7]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = Value, color = Value == max(Value))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[7]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High")

(g1 / g2 / (g4 | g5 | g6) / (g3 | g7 | g8 | g9)) +
  plot_layout(heights = c(1, 3, 1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_2_Wake_metric_score_and_confusion.png"),
       width = 11, height = 10)


out_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))
smooth_simu_df <- read.csv(paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))
out_df$Type[out_df$Type == "Butter"] <- "Butterworth"
df <- data.frame(y = c(smooth_simu_df$y_obs[seq(1,400,2)], smooth_simu_df$y_true_scaled[seq(1,400,2)],
                       smooth_simu_df$Smooth[seq(1,400,2)], smooth_simu_df$Smooth[seq(2,400,2)]),
                 Type = rep(c("y_sim", "y_true", "Loess", "Butter"), each = 200),
                 Time = rep(1:200, 4))
df$Type <- factor(df$Type, levels = c("y_sim", "y_true", "Loess", "Butter"))
g1 <- ggplot(df, aes(Time / 60, y, color = Type, linewidth = Type)) + 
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

g2 <- ggplot(subset(out_df, Metric != "Delta phi"), aes(Type, Value)) + geom_bar(stat = "summary") + geom_errorbar(stat = "summary", width = 0.1) + 
  facet_grid(~ factor(Metric, levels = c("F1", "Accuracy", "Precision", "Recall"))) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  xlab("Smoothing method") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab(expression("Mean" %+-% "sem"))

g3 <- ggplot(subset(out_df, Metric == "Delta phi"), aes(Type, Value)) + geom_bar(stat = "summary") + geom_errorbar(stat = "summary", width = 0.1) + 
  facet_grid(~ factor(Metric, levels = "Delta phi")) + 
  theme_minimal(base_size = 12) + scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0, 0.05))) +
  xlab("") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ylab(expression("Mean" %+-% "sem"))

(g1 | g2 | g3) + plot_layout(widths = c(5,4,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_3_loess_vs_butter.png"),
       width = 11, height = 3)










cm_df <- read.csv(paste0("data/figure/", script_prefix, "_simulated_sigma_confusion_matrix_summary.csv"))
d_summary <- read.csv(paste0("data/figure/", script_prefix, "_simulated_sigma_metrics_summary.csv"))

levels <- d_summary %>% dplyr::filter(Metric == "F1")
levels <- levels$Method[order(-levels$mean)]
levels <- c(levels[-which(levels == "Baseline")], "Baseline")

g1 <- ggplot(subset(d_summary, Method != "HMM"), aes(factor(Method, levels), mean)) + 
  geom_bar(stat = "identity") + geom_errorbar(aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  facet_grid(~Metric) +
  scale_y_continuous(breaks = seq(0, 0.75, 0.25), name = expression("Mean" %+-% "s.d."),
                     expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 12) +
  xlab("SPF-state identification method") + theme(axis.text.x = element_text(angle = 45, hjust = 1))

cm_df <- cm_df %>% group_by(Event_true, Method) %>% mutate(Rate = p / sum(p))
g2 <- ggplot(subset(cm_df, Method != "HMM"), 
             aes(factor(Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")), 
                        factor(Event_true, levels = c("Rise", "Peak", "Fall", "Trough")[4:1]), 
                        fill = Rate)) + 
  geom_tile() + 
  scale_color_gradient(low = "gray95", high = "gray5") +
  scale_fill_viridis_c(option = "F", label = scales::label_percent(accuracy = 1), 
                       name = "Within-reference\nproportion", limits = c(0,1)) +
  geom_text(aes(label = round(100 * p, 2), color = Rate), size = 3) + 
  theme_minimal(base_size = 12) +
  facet_wrap(~factor(Method, levels[-9]), nrow = 2) +
  labs(x = "Recovered SPF states",
       y = "Reference SPF states") + guides(color = "none")


d <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary.rds"))


g3 <- ggplot(subset(d[[levels[1]]], Metric == "F1"), aes(Span, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[1]) + theme_minimal(base_size = 12)
g4 <- ggplot(subset(d[[levels[2]]], Metric == "F1"), aes(MW, sd_scale, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[2]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g5 <- ggplot(subset(d[[levels[3]]], Metric == "F1"), aes(p, n, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[3]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g6 <- ggplot(subset(d[[levels[4]]], Metric == "F1"), aes(obs_sd, process_sd, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[4]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g7 <- ggplot(subset(d[[levels[5]]], Metric == "F1"), aes(MW, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[5]) + theme_minimal(base_size = 12)
g8 <- ggplot(subset(d[[levels[6]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[6]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.1,0.05))
g9 <- ggplot(subset(d[[levels[7]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[7]) + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.1,0.05))

p <- (g1 / g2 / (g4 | g5 | g6) / (g3 | g7 | g8 | g9)) +
  plot_layout(heights = c(1, 3, 1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_4_NR_metric_score_and_confusion.png"),
       plot = p, width = 11, height = 10)




cm_df <- read.csv(paste0("data/figure/", script_prefix, "_simulated_sigma_confusion_matrix_summary.csv"))
d_summary <- read.csv(paste0("data/figure/", script_prefix, "_simulated_sigma_metrics_summary.csv"))

levels <- d_summary %>% dplyr::filter(Metric == "F1")
levels <- levels$Method[order(-levels$mean)]
levels <- c(levels[-which(levels == "Baseline")], "Baseline")

g1 <- ggplot(subset(d_summary, Method != "HMM"), aes(factor(Method, levels), mean)) + 
  geom_bar(stat = "identity") + geom_errorbar(aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  facet_grid(~Metric) +
  scale_y_continuous(breaks = seq(0, 0.75, 0.25), name = expression("Mean" %+-% "s.d."),
                     expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 16) +
  xlab("SPF-state identification pipeline via") + theme(axis.text.x = element_text(angle = 45, hjust = 1))


d <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary.rds"))


g3 <- ggplot(subset(d[[levels[1]]], Metric == "F1"), aes(Span, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[1]) + theme_minimal(base_size = 16)
g4 <- ggplot(subset(d[[levels[2]]], Metric == "F1"), aes(MW, sd_scale, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[2]) + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g5 <- ggplot(subset(d[[levels[3]]], Metric == "F1"), aes(p, n, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[3]) + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g6 <- ggplot(subset(d[[levels[4]]], Metric == "F1"), aes(obs_sd, process_sd, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[4]) + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g7 <- ggplot(subset(d[[levels[5]]], Metric == "F1"), aes(MW, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle(levels[5]) + theme_minimal(base_size = 16)
g8 <- ggplot(subset(d[[levels[6]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[6]) + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.1,0.05))
g9 <- ggplot(subset(d[[levels[7]]], Metric == "F1"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle(levels[7]) + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.1,0.05))

p <- (g1 / (g4 | g5 | g6) / (g3 | g7 | g8 | g9)) +
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_5_NR_metric_score_and_confusion.png"),
       plot = p, width = 11, height = 7.5)
