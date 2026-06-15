library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

cm_df <- read.csv(paste0("data/figure/", script_prefix, "_confusion_matrix_seed_6.csv"))
d_summary <- read.csv(paste0("data/figure/", script_prefix, "_metric_summary.csv"))

d_summary$Method <- factor(d_summary$Method, levels = c("SG", "Gauss", "Kalman", "iFFT", "Butter", "MA", "Loess", "HMM", "Baseline"))

g1 <- ggplot(mapping = aes(Method, mean, fill = Type)) + 
  geom_bar(data = d_summary %>% dplyr::filter(Type == "Fixed"), stat = "identity") + 
  geom_errorbar(data = d_summary %>% dplyr::filter(Type == "Fixed"), aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  geom_bar(data = d_summary %>% dplyr::filter(Type != "Fixed"), stat = "identity") + 
  geom_errorbar(data = d_summary %>% dplyr::filter(Type != "Fixed"), aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  facet_grid(~Metric) +
  scale_y_continuous(breaks = seq(0, 0.75, 0.25), name = expression("Mean" %+-% "s.d."),
                     expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 12) +
  xlab("SPF-state identification method") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("gray80", "gray50"), labels = c("w/ trough-filling", "w/o trough-filling"))

cm_df$Type <- ifelse(cm_df$Type == "Fixed", "w/ trough-filling", "w/o trough-filling")
cm_df <- cm_df %>% group_by(Type, Event_true, Method) %>% mutate(Rate = Ratio / sum(Ratio))
g2 <- ggplot(cm_df, aes(factor(Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")), 
                  factor(Event_true, levels = c("Rise", "Peak", "Fall", "Trough")[4:1]), 
                  fill = Rate)) + 
  geom_tile() + 
  scale_fill_viridis_c(option = "F", label = scales::label_percent(accuracy = 1),
                       name = "Within-reference proportion     ", limits = c(0,1),
                       guide = guide_colorbar(
                         barheight = unit(0.5, "lines")
                       )) +
  scale_color_gradient(low = "gray100", high = "gray5") +
  geom_text(aes(label = round(100 * Ratio, 1), color = Rate), size = 2.5) + 
  theme_minimal(base_size = 12) +
  facet_grid(Type~factor(Method, c("SG", "Gauss", "Kalman", "iFFT", "Butter", "MA", "Loess", "HMM"))) +
  labs(x = "Recovered SPF states",
       y = "Reference SPF states") + guides(color = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
        legend.margin = margin(0, 0, -4, 0),
        legend.box.margin = margin(0, 0, -6, 0),
        legend.spacing.y = unit(0.2, "lines"))
g2 <- wrap_elements(full = g2)

d <- readRDS(paste0("data/figure/s2_2c_simulated_sigma_metrics_seed_6.rds"))

g3 <- ggplot(subset(d[["Loess"]], Metric == "F1" & Type == "Fixed"), aes(Span, mean, fill = mean == max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("Loess") + theme_minimal(base_size = 12)
g4 <- ggplot(subset(d[["Gauss"]], Metric == "F1" & Type == "Fixed"), aes(MW, sd_scale, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Gauss") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g5 <- ggplot(subset(d[["SG"]], Metric == "F1" & Type == "Fixed"), aes(p, n, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("SG") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) +
  scale_fill_gradient(breaks = seq(0.2,0.6,0.1))
g6 <- ggplot(subset(d[["Kalman"]], Metric == "F1" & Type == "Fixed"), 
             aes(obs_sd, process_sd, fill = mean, color = mean == max(mean) & obs_sd == 0.75)) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Kalman") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g7 <- ggplot(subset(d[["MA"]], Metric == "F1" & Type == "Fixed"), aes(MW, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("MA") + theme_minimal(base_size = 12)
g8 <- ggplot(subset(d[["Butter"]], Metric == "F1" & Type == "Fixed"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Butter") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.01,0.005))
g9 <- ggplot(subset(d[["iFFT"]], Metric == "F1" & Type == "Fixed"), aes(round(low, 3), round(high, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("iFFT") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.01,0.005))

p <- (g1 / g2 / (g4 | g5 | g6) / (g3 | g7 | g8 | g9)) +
  plot_layout(heights = c(1, 3, 0.9, 0.9)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_1_N2_metric_score_and_confusion.png"),
       plot = p, width = 11, height = 10)







cm_df <- read.csv(paste0("data/figure/", script_prefix, "_confusion_matrix_seed_6.csv"))
d_summary <- read.csv(paste0("data/figure/", script_prefix, "_metric_summary.csv"))

cm_df <- subset(cm_df, Method != "HMM")
d_summary <- subset(d_summary, Method != "HMM")

d_summary$Method <- factor(d_summary$Method, levels = c("SG", "Gauss", "Kalman", "iFFT", "Butter", "MA", "Loess", "Baseline"))

g1 <- ggplot(mapping = aes(Method, mean, fill = Type)) + 
  geom_bar(data = d_summary %>% dplyr::filter(Type == "Fixed"), stat = "identity") + 
  geom_errorbar(data = d_summary %>% dplyr::filter(Type == "Fixed"), aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  geom_bar(data = d_summary %>% dplyr::filter(Type != "Fixed"), stat = "identity") + 
  geom_errorbar(data = d_summary %>% dplyr::filter(Type != "Fixed"), aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  facet_grid(~Metric) +
  scale_y_continuous(breaks = seq(0, 0.75, 0.25), name = expression("Mean" %+-% "s.d."),
                     expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 12) +
  xlab("SPF-state identification method") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("gray80", "gray50"), labels = c("w/ trough-filling", "w/o trough-filling"))

cm_df$Type <- ifelse(cm_df$Type == "Fixed", "w/ trough-filling", "w/o trough-filling")
cm_df <- cm_df %>% group_by(Type, Event_true, Method) %>% mutate(Rate = Ratio / sum(Ratio))
g2 <- ggplot(cm_df, aes(factor(Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")), 
                        factor(Event_true, levels = c("Rise", "Peak", "Fall", "Trough")[4:1]), 
                        fill = Rate)) + 
  geom_tile() + 
  scale_fill_viridis_c(option = "F", label = scales::label_percent(accuracy = 1),
                       name = "Within-reference proportion     ", limits = c(0,1),
                       guide = guide_colorbar(
                         barheight = unit(0.5, "lines")
                       )) +
  scale_color_gradient(low = "gray100", high = "gray5") +
  geom_text(aes(label = round(100 * Ratio, 1), color = Rate), size = 2.5) + 
  theme_minimal(base_size = 12) +
  facet_grid(Type~factor(Method, c("SG", "Gauss", "Kalman", "iFFT", "Butter", "MA", "Loess"))) +
  labs(x = "Recovered SPF states",
       y = "Reference SPF states") + guides(color = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
        legend.margin = margin(0, 0, -4, 0),
        legend.box.margin = margin(0, 0, -6, 0),
        legend.spacing.y = unit(0.2, "lines"))
g2 <- wrap_elements(full = g2)

d <- readRDS(paste0("data/figure/s2_2c_simulated_sigma_metrics_seed_6.rds"))

g3 <- ggplot(subset(d[["Loess"]], Metric == "F1" & Type == "Fixed"), aes(Span, mean, fill = mean == max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("Loess") + theme_minimal(base_size = 12)
g4 <- ggplot(subset(d[["Gauss"]], Metric == "F1" & Type == "Fixed"), aes(MW, sd_scale, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Gauss") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g5 <- ggplot(subset(d[["SG"]], Metric == "F1" & Type == "Fixed"), aes(p, n, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("SG") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) +
  scale_fill_gradient(breaks = seq(0.2,0.6,0.1))
g6 <- ggplot(subset(d[["Kalman"]], Metric == "F1" & Type == "Fixed"), 
             aes(obs_sd, process_sd, fill = mean, color = mean == max(mean) & obs_sd == 0.75)) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Kalman") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g7 <- ggplot(subset(d[["MA"]], Metric == "F1" & Type == "Fixed"), aes(MW, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("MA") + theme_minimal(base_size = 12)
g8 <- ggplot(subset(d[["Butter"]], Metric == "F1" & Type == "Fixed"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Butter") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.01,0.005))
g9 <- ggplot(subset(d[["iFFT"]], Metric == "F1" & Type == "Fixed"), aes(round(low, 3), round(high, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("iFFT") + theme_minimal(base_size = 12) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.01,0.005))

p <- (g1 / g2 / (g4 | g5 | g6) / (g3 | g7 | g8 | g9)) +
  plot_layout(heights = c(1, 3, 0.9, 0.9)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_2_N2_metric_score_and_confusion.png"),
       plot = p, width = 11, height = 10)




cm_df <- read.csv(paste0("data/figure/", script_prefix, "_confusion_matrix_seed_6.csv"))
d_summary <- read.csv(paste0("data/figure/", script_prefix, "_metric_summary.csv"))

cm_df <- subset(cm_df, Method != "HMM")
d_summary <- subset(d_summary, Method != "HMM")

d_summary$Method <- factor(d_summary$Method, levels = c("SG", "Gauss", "Kalman", "iFFT", "Butter", "MA", "Loess", "Baseline"))

g1 <- ggplot(mapping = aes(Method, mean, fill = Type)) + 
  geom_bar(data = d_summary %>% dplyr::filter(Type == "Fixed"), stat = "identity") + 
  geom_errorbar(data = d_summary %>% dplyr::filter(Type == "Fixed"), aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  geom_bar(data = d_summary %>% dplyr::filter(Type != "Fixed"), stat = "identity") + 
  geom_errorbar(data = d_summary %>% dplyr::filter(Type != "Fixed"), aes(ymax = mean + sd, ymin = mean - sd), width = 0) + 
  facet_grid(~Metric) +
  scale_y_continuous(breaks = seq(0, 0.75, 0.25), name = expression("Mean" %+-% "s.d."),
                     expand = expansion(mult = c(0, 0.1))) +
  theme_minimal(base_size = 16) +
  xlab("SPF-state identification pipeline via") + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("gray80", "gray50"), labels = c("w/ trough-filling", "w/o trough-filling"))


d <- readRDS(paste0("data/figure/s2_2c_simulated_sigma_metrics_seed_6.rds"))

g3 <- ggplot(subset(d[["Loess"]], Metric == "F1" & Type == "Fixed"), aes(Span, mean, fill = mean == max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("Loess") + theme_minimal(base_size = 16)
g4 <- ggplot(subset(d[["Gauss"]], Metric == "F1" & Type == "Fixed"), aes(MW, sd_scale, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Gauss") + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g5 <- ggplot(subset(d[["SG"]], Metric == "F1" & Type == "Fixed"), aes(p, n, fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("SG") + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) +
  scale_fill_gradient(breaks = seq(0.2,0.6,0.1))
g6 <- ggplot(subset(d[["Kalman"]], Metric == "F1" & Type == "Fixed"), 
             aes(obs_sd, process_sd, fill = mean, color = mean == max(mean) & obs_sd == 0.75)) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Kalman") + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red"))
g7 <- ggplot(subset(d[["MA"]], Metric == "F1" & Type == "Fixed"), aes(MW, mean, fill = mean ==max(mean))) + 
  geom_bar(stat = "identity") + scale_fill_manual(values = c("gray10", "red")) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("MA") + theme_minimal(base_size = 16)
g8 <- ggplot(subset(d[["Butter"]], Metric == "F1" & Type == "Fixed"), aes(round(Low, 3), round(High, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("Butter") + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.01,0.005))
g9 <- ggplot(subset(d[["iFFT"]], Metric == "F1" & Type == "Fixed"), aes(round(low, 3), round(high, 3), fill = mean, color = mean == max(mean))) +
  geom_tile(linewidth = 1) + labs(fill = "F1 score") + ggtitle("iFFT") + theme_minimal(base_size = 16) +
  guides(color = "none") + scale_color_manual(values = c("transparent", "red")) + labs(x = "Low", y = "High") +
  scale_x_continuous(breaks = seq(0,0.01,0.005))

p <- (wrap_elements(full = g1) / (g4 | g5 | g6) / (g3 | g7 | g8 | g9)) +
  plot_layout(heights = c(1.75, 1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_3_N2_metric_score_and_confusion.png"),
       plot = p, width = 11, height = 8)


