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
                    labels = c("Observed\n(n = 247; 4,496 bouts)", "Simulated\n(1,200 bouts)")) +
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
    y = expression(paste("Mean of |log"[2], "(", frac(N[obs], N[sim]), ")| avg."))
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
  prob_peak   = "italic(p)[plain(peak)]",
  prob_mid    = "italic(p)[plain(mid)]",
  prob_trough = "italic(p)[plain(trough)]",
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
                    labels = c("No smoothing", "No smoothing\n+ fill with trough", "Loess", "Loess\n+ fill with trough")) +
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
                    labels = c("No smoothing", "Loess"))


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
                    labels = c("No smoothing", "No smoothing\n+ fill with trough", "Loess", "Loess\n+ fill with trough")) +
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
                    labels = c("No smoothing", "Loess"))
p2 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))



SEED <- 33
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("No smoothing", "No smoothing\n+ fill with trough", "Loess", "Loess\n+ fill with trough")) +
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
                    labels = c("No smoothing", "Loess"))
p3 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))


SEED <- 42
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("No smoothing", "No smoothing\n+ fill with trough", "Loess", "Loess\n+ fill with trough")) +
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
                    labels = c("No smoothing", "Loess"))
p4 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))


SEED <- 44
g4 <- ggplot(subset(out_df, Metric != "Delta phi" & seed == 6), 
             aes(Type, mean, ymin = mean - sd, ymax = mean + sd, fill = Type)) +
  geom_bar(stat = "identity") + facet_grid(~Metric) +
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.9)) + 
  scale_fill_manual(values = c("gray90", "gray70", "#FFE0E5", "#CC9AA2"), name = "Smoothing method",
                    labels = c("No smoothing", "No smoothing\n+ fill with trough", "Loess", "Loess\n+ fill with trough")) +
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
                    labels = c("No smoothing", "Loess"))
p5 <- wrap_elements(full = ((g5 | g4) + plot_layout(widths = c(0.5,4))))

p6 <- (((p2 | p3) + plot_layout(widths = c(1,1.35))) / 
         ((p4 | p5) + plot_layout(widths = c(1,1.35)))) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_2_loess_vs_butter_other_seed.png"),
       plot = p6, width = 11, height = 4)

