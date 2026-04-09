library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

simu_dist <- read.csv(paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter_v2_seed_6.csv"))


g1 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), 1 + Power, fill = Type)) + 
  geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
  theme_minimal(base_size = 12) + ylab(paste0("1 + Power (a.u.; log scale)")) +
  scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
  scale_y_continuous(trans = "log10") + 
  scale_fill_manual(values = c("orange", "lightblue"), name = "", guide = guide_legend(nrow = 1),
                    labels = c("Observed\n(n = 247; 4,496 epi.)", "Simulated\n(1,200 epi.)")) +
  theme(legend.position = c(0.5, 1), legend.justification = c(0.5,0.5))



pareto <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))
pareto_sum <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto_summary.csv"))
pareto_param <- read.csv(paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))
pareto_param$Parameter <- factor(pareto_param$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))

g9 <- ggplot(mapping = aes(KL, km)) +
  geom_point(data = dplyr::filter(pareto, !pareto), alpha = 0.35) +
  geom_point(aes(color = seed), dplyr::filter(pareto, pareto), size = 2.5) +
  geom_step(
    data = dplyr::filter(pareto, pareto) %>% arrange(KL, km),
    aes(KL, km),
    inherit.aes = FALSE
  ) + theme_minimal(base_size = 12) + theme(legend.position = "") +
  scale_color_manual(
    values = col8[c(1,2,4,5,8)],
    name = "Seed",
    breaks = c("seed_6", "seed_8", "seed_33", "seed_42", "seed_44"),
    labels = c(6, 8, 33, 42, 44)
  ) +
  labs(
    x = "Mean wsKL",
    y = "Mean TSD"
  )

g10 <- ggplot(mapping = aes(KL, km, color = seed)) + 
  geom_text_repel(aes(label = "Bootstrap null by\nobserved data\n(50 generations)"), 
                  subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", size = 3, nudge_x = 0.003, nudge_y = 0.03) +
  geom_point(data = subset(pareto_sum, seed %in% pareto$seed[pareto$pareto])) +
  geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), width = 0) +
  geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), height = 0) + 
  scale_color_manual(
    values = col8[c(1,2,4,5,8)],
    name = "Seed",
    breaks = c("seed_6", "seed_8", "seed_33", "seed_42", "seed_44"),
    labels = c(6, 8, 33, 42, 44)
  ) +
  geom_point(data = subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10") +
  geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", width = 0) +
  geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", height = 0) +
  theme_minimal(base_size = 12) +
  labs(y = expression("Mean" %+-% "s.d."), x = expression("Mean" %+-% "s.d."))

param_labeller <- as_labeller(c(
  prob_peak   = "italic(p)[plain(high)]",
  prob_mid    = "italic(p)[plain(mid)]",
  prob_trough = "italic(p)[plain(low)]",
  slope      = "italic(s)"
), default = label_parsed)
g11 <- ggplot(pareto_param, aes(1, Value, color = factor(Seed))) + geom_point() +
  facet_wrap(~Parameter, scales = "free", nrow = 1, labeller = param_labeller) + theme_minimal(base_size = 12) +
  scale_color_manual(
    values = col8[c(1,2,4,5,8)],
    name = "Seed",
    breaks = c("6", "8", "33", "42", "44"),
    labels = c(6, 8, 33, 42, 44)
  ) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank(),
        axis.text.x = element_blank(), axis.title.x = element_blank()) +
  scale_y_continuous(expand = expansion(mult = c(0.15,0.2)))


out_df <- read.csv("data/figure/s2_2a_loess_vs_baseline_pareto_seed.csv")
out_df$linetype <- ifelse(grepl("rule", out_df$Type), "solid", "none")
out_df$Method <- gsub(" \\+ rule", "", out_df$Type)
g2 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
       aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("Baseline", "Baseline\n+ correction", "Loess", "Loess\n+ correction")) +
  theme_minimal(base_size = 12) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank()) +
  ylab(expression("Mean" %+-% "s.d."))



df <- subset(out_df, Metric == "Delta phi" & seed == 6)
df$Metric_lab <- "Delta*phi"

g3 <- ggplot(df,
             aes(1, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) + 
  geom_bar(stat = "identity", position = position_dodge()) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  facet_grid(~ Metric_lab, labeller = label_parsed) + 
  theme_minimal(base_size = 12) +
  scale_y_continuous(breaks = seq(0, 1, 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "",
        panel.grid.minor = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray90", "#FFE0E5"), name = "Smoothing method",
                    labels = c("Baseline", "Loess"))


p2 <- g9 | g10

p <- ((g1 | wrap_elements(full = p2)) + plot_layout(widths = c(1,1.75))) / 
    ((g11 | g3 | g2) + plot_layout(widths = c(4,0.5,4)))

p <- p + plot_annotation(tag_levels = "a") + plot_layout(heights = c(1,0.75)) &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_1_BO_and_loess_vs_baseline_summary.png"),
       plot = p, width = 11, height = 5)







unique(out_df$seed)

SEED <- 8
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("Baseline", "Baseline\n+ correction", "Loess", "Loess\n+ correction")) +
  theme_minimal(base_size = 12) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "") +
  ylab(expression("Mean" %+-% "s.d.")) + ggtitle(paste0("Seed: ", SEED))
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
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "",
        panel.grid.minor = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray90", "#FFE0E5"), name = "Smoothing method",
                    labels = c("Baseline", "Loess"))
p2 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))



SEED <- 33
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("Baseline", "Baseline\n+ correction", "Loess", "Loess\n+ correction")) +
  theme_minimal(base_size = 12) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) + ggtitle(paste0("Seed: ", SEED))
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
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "",
        panel.grid.minor = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray90", "#FFE0E5"), name = "Smoothing method",
                    labels = c("Baseline", "Loess"))
p3 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))


SEED <- 42
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("Baseline", "Baseline\n+ correction", "Loess", "Loess\n+ correction")) +
  theme_minimal(base_size = 12) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "") +
  ylab(expression("Mean" %+-% "s.d.")) + ggtitle(paste0("Seed: ", SEED))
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
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "",
        panel.grid.minor = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray90", "#FFE0E5"), name = "Smoothing method",
                    labels = c("Baseline", "Loess"))
p4 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))


SEED <- 44
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("Baseline", "Baseline\n+ correction", "Loess", "Loess\n+ correction")) +
  theme_minimal(base_size = 12) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) + ggtitle(paste0("Seed: ", SEED))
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
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "",
        panel.grid.minor = element_blank()) +
  ylab(expression("Mean" %+-% "s.d.")) +
  scale_fill_manual(values = c("gray90", "#FFE0E5"), name = "Smoothing method",
                    labels = c("Baseline", "Loess"))
p5 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))

p6 <- (((p2 | p3) + plot_layout(widths = c(1,1.35))) / 
         ((p4 | p5) + plot_layout(widths = c(1,1.35)))) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_2_loess_vs_butter_other_seed.png"),
       plot = p6, width = 11, height = 4)




human_duration <- read.csv("data/figure/s2_2_N2_duration_distribution_v2.csv")
mouse_duration <- read.csv("data/figure/s1_3_NREM_duration_distribution.csv")
weight_df <- rbind(read.csv("data/figure/s1_3_NREM_KL_weight.csv"),
                   read.csv("data/figure/s2_2_N2_KL_weight_v2.csv")[,-2])
weight_df$Stage <- rep(c("Mouse NREM", "Human N2"), each = 20)

g12 <- ggplot(human_duration, aes(Duration / 60)) +
  geom_histogram(aes(fill = Type), position = position_dodge()) +
  geom_density(aes(y = after_stat(density) * 25000, color = Type), linewidth = 1) +
  scale_fill_manual(values = c("orange", "lightblue"), name = "Human N2 sleep epi.", labels = c("Observed (4,496 epi.)", "Simulated (1,200 epi.)")) +
  scale_color_manual(values = c("orange", "lightblue"), name = "Human N2 sleep epi.", labels = c("Observed (4,496 epi.)", "Simulated (1,200 epi.)")) +
  theme_minimal(base_size = 12) + labs(x = "Duration (min)", y = "Count") +
  theme(legend.position = c(1,1), legend.justification = c(1,1))

g13 <- ggplot(mouse_duration, aes(Duration / 60)) +
  geom_histogram(aes(fill = Type), position = position_dodge()) +
  geom_density(aes(y = after_stat(density) * 750, color = Type), linewidth = 1) +
  scale_fill_manual(values = c("orange", "lightblue"), name = "Mouse NREM sleep epi.", labels = c("Observed (1,183 epi.)", "Simulated (1,200 epi.)")) +
  scale_color_manual(values = c("orange", "lightblue"), name = "Mouse NREM sleep epi.", labels = c("Observed (1,183 epi.)", "Simulated (1,200 epi.)")) +
  theme_minimal(base_size = 12) + labs(x = "Duration (min)", y = "Count") +
  theme(legend.position = c(1,1), legend.justification = c(1,1))

g14 <- ggplot(weight_df, aes(mHz, Weight, color = Stage)) + geom_line(linewidth = 1.5) +
  scale_color_manual(values = c("#F8766D", "#619CFF")) +
  theme_minimal(base_size = 12) + ylab("Weight for sKL divergence") +
  theme(legend.position = c(1,1), legend.justification = c(1,1))


p7 <- (g13 | g12 | g14) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_3_bout_distribution_KL_weight.png"),
       plot = p7, width = 11, height = 2.5)




d <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary_seed_6.rds"))
cm_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_confusion_matrix_seed_6.csv"))
cm_df$Type <- ifelse(cm_df$Type == "Original", "Loess", "Loess + correction")
cm_df$Type <- factor(cm_df$Type, levels = c("Loess", "Loess + correction"))
d1 <- subset(d[["Loess"]], Type == "Fixed")
d2 <- subset(d[["Loess"]], Type == "Original")

g17 <- ggplot(cm_df, aes(factor(Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")), 
                  factor(Event_true, levels = c("Rise", "Peak", "Fall", "Trough")[4:1]), 
                  fill = mean)) + 
  geom_tile() + 
  scale_fill_viridis_c(option = "E", label = scales::label_percent(accuracy = 1), name = "Mean density") +
  geom_text(aes(label = round(100 * mean, 2), color = mean), size = 3,
            color = ifelse(cm_df$Event_true == "Trough" & 
                             cm_df$Event_pred == "Trough",
                           "gray10", "gray95")) + 
  theme_minimal(base_size = 12) +
  facet_wrap(~Type, nrow = 1) +
  labs(x = expression(italic(M)[sim]),
      y = expression(italic(M)[ref])) + guides(color = "none")

g15 <- ggplot(subset(d1, Metric == "F1"), aes(Span, mean, fill = mean == max(mean))) + 
  geom_bar(stat = "identity") + 
  scale_fill_manual(values = c("gray10", "red")) + 
  scale_y_continuous(breaks = seq(0,0.6,0.1),limits = c(0,0.6)) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("Loess + correction") + 
  theme_minimal(base_size = 12) + theme(plot.title = element_text(size = 10))

g16 <- ggplot(subset(d2, Metric == "F1"), aes(Span, mean, fill = mean == max(mean))) + 
  geom_bar(stat = "identity") + 
  scale_fill_manual(values = c("gray10", "red")) + 
  scale_y_continuous(breaks = seq(0,0.6,0.1),limits = c(0,0.6)) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("Loess") + theme_minimal(base_size = 12) +
  theme(plot.title = element_text(size = 10))


p8 <- (g17 | wrap_elements(full = (g15 | g16))) +
  plot_layout(widths = c(1,1.5)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_4_confusion_matrix.png"),
       plot = p8, width = 11, height = 2.5)




g17 <- ggplot(cm_df, aes(factor(Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")), 
                         factor(Event_true, levels = c("Rise", "Peak", "Fall", "Trough")[4:1]), 
                         fill = mean)) + 
  geom_tile() + 
  scale_fill_viridis_c(option = "E", label = scales::label_percent(accuracy = 1), name = "Mean density    ",
                       breaks = c(0,0.25,0.5), limits = c(0,0.5)) +
  geom_text(aes(label = round(100 * mean, 2), color = mean), size = 3,
            color = ifelse(cm_df$Event_true == "Trough" & 
                             cm_df$Event_pred == "Trough",
                           "gray10", "gray95")) + 
  theme_minimal(base_size = 12) +
  facet_wrap(~Type, nrow = 1) +
  labs(x = expression(italic(M)[sim]),
       y = expression(italic(M)[ref])) + guides(color = "none") +
  theme(legend.position = "top", legend.box.margin = margin(b = -20)) +
  guides(fill = guide_colorbar(direction = "horizontal", barheight = unit(0.5, "lines"), barwidth = unit(4, "lines")))

out_df <- read.csv("data/figure/s2_2a_loess_vs_baseline_pareto_seed.csv")
out_df$linetype <- ifelse(grepl("rule", out_df$Type), "solid", "none")
out_df$Method <- gsub(" \\+ rule", "", out_df$Type)
g2 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "",
                    labels = c("Baseline", "Baseline\n+ correction   ", "MIO via Loess", "MIO via\nLoess + correction")) +
  theme_minimal(base_size = 12) + xlab(" ") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_blank(), legend.position = "top") +
  ylab(expression("Mean" %+-% "s.d.")) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(
    legend.spacing.x = unit(0.15, "lines"),
    legend.text = element_text(lineheight = 0.8),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  )

g15 <- ggplot(subset(d1, Metric == "F1"), aes(Span, mean, fill = mean == max(mean))) + 
  geom_bar(stat = "identity") + 
  scale_fill_manual(values = c("gray10", "red")) + 
  scale_y_continuous(breaks = seq(0,0.6,0.1),limits = c(0,0.6)) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("\n\nLoess + correction") + 
  theme_minimal(base_size = 12) + theme(plot.title = element_text(size = 10), axis.title.y = element_blank(), axis.text.y = element_blank())

g16 <- ggplot(subset(d2, Metric == "F1"), aes(Span, mean, fill = mean == max(mean))) + 
  geom_bar(stat = "identity") + 
  scale_fill_manual(values = c("gray10", "red")) + 
  scale_y_continuous(breaks = seq(0,0.6,0.1),limits = c(0,0.6)) +
  guides(fill = "none") + labs(y = "F1 score") + ggtitle("\n\nLoess") + theme_minimal(base_size = 12) +
  theme(plot.title = element_text(size = 10))

p9 <- (wrap_elements(full = g2) | wrap_elements(full = g17) | wrap_elements(full = g16 | g15)) +
  plot_layout(widths = c(1,1.2,1.2)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))


ggsave(paste0("figure/", script_prefix, "_5_metric_and_confusion_matrix.png"),
       plot = p9, width = 11, height = 2.5)

