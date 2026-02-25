library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

N2_sigma <- read.csv(paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))
N2_pred <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_duration_with_age.csv"))
models <- readRDS(paste0("data/stat/", script_prefix, "_N2_mean_phase_proportion_with_metadata_duration_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y}))
model_sum$Phase <- rep(names(models), each = unique(table(model_sum$Parameter)))
model_sum$p.value.adjusted <- model_sum$`Pr(>|z|)` * unique(table(model_sum$Parameter))
model_sum$sig.lvl <- ifelse(model_sum$p.value.adjusted < 0.05, ifelse(model_sum$p.value.adjusted < 0.01, ifelse(model_sum$p.value.adjusted < 0.001, "***", "**"), "*"), "")
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`

N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
N2_pred$Phase <- factor(N2_pred$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))

g1 <- ggplot() +
  geom_point(aes(Age, Duration, color = n), N2_sigma, size = 0.5) + 
  scale_color_manual(values = col8[1:7], name = "Study") +
  geom_ribbon(aes(Age, ymin = conf.low, ymax = conf.high), N2_pred, alpha = 0.2, fill = "blue") +
  geom_line(aes(Age, predicted), N2_pred, alpha = 0.8, color = "blue") +
  facet_grid(Phase ~ paste0("Time bin ", Time_bin), scales = "free") + theme_minimal(base_size = 12) +
  scale_y_continuous(trans = "log10", name = "Mean phase bout duration (sec; log scale)") +
  theme(legend.position = "top") + xlab("Age (year)") + 
  guides(color = guide_legend(override.aes = list(size = 1.5), nrow = 1))

g2 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter)), 
             aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
  geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.1)) +
  geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
  geom_point() + geom_errorbar(width = 0.05) + facet_grid(~Phase) +
  coord_flip() + theme_minimal() + ylab("Estimated effect size") +
  scale_x_discrete(labels = c("Age (10 year)", "Time bin (1)", "Age : Time bin"))



N2_sigma <- read.csv(paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))
N2_pred <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_count_with_age.csv"))
models <- readRDS(paste0("data/stat/", script_prefix, "_N2_mean_phase_proportion_with_metadata_count_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y}))
model_sum$p.value.adjusted <- model_sum$`Pr(>|z|)` * unique(table(model_sum$Parameter))
model_sum$sig.lvl <- ifelse(model_sum$p.value.adjusted < 0.05, ifelse(model_sum$p.value.adjusted < 0.01, ifelse(model_sum$p.value.adjusted < 0.001, "***", "**"), "*"), "")
model_sum$Phase <- rep(names(models), each = unique(table(model_sum$Parameter)))
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`

N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
N2_pred$Phase <- factor(N2_pred$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))

g3 <- ggplot() +
  geom_point(aes(Age, Count, color = n), N2_sigma, size = 0.5) + 
  scale_color_manual(values = col8[1:7], name = "Study") +
  geom_ribbon(aes(Age, ymin = conf.low, ymax = conf.high), N2_pred, alpha = 0.2, fill = "blue") +
  geom_line(aes(Age, predicted), N2_pred, alpha = 0.8, color = "blue") +
  facet_grid(Phase ~ paste0("Time bin ", Time_bin), scales = "free") + theme_minimal(base_size = 12) +
  scale_y_continuous(name = "Mean phase # / min") +
  theme(legend.position = "top") + xlab("Age (year)") + 
  guides(color = guide_legend(override.aes = list(size = 1.5), nrow = 1))

g4 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter)), 
             aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
  geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.1)) +
  geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
  geom_point() + geom_errorbar(width = 0.05) + facet_grid(~Phase) +
  coord_flip() + theme_minimal() + ylab("Estimated effect size") +
  scale_x_discrete(labels = c("Age (10 year)", "Time bin (1)", "Age : Time bin"))


p1 <- (wrap_elements(g2) / wrap_elements(g1)) + plot_layout(heights = c(1.5, 4)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_1_raw_duration_points.png"), plot = p1, width = 9, height = 10)

p2 <- (wrap_elements(g4) / wrap_elements(g3)) + plot_layout(heights = c(1.5, 4)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_2_raw_count_points.png"), plot = p2, width = 9, height = 10)



sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_duration_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_count_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_count_within_epoch.csv"))
sigma_count_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_count_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")

g5 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=3.5,y=c(1.4,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.4, 1.55), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(7,7,1,7,1,2) - 0.5, 
                       y = 1.8, Type = "Observed",
                       label = c("*", "**", "***", "***", "***", "**"),
                       Phase = factor(c("Rise", "Peak", "Fall", "Fall", "Trough", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_duration_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_duration_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("On", rep("", 6), "Off"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif-bout duration", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 247)", "Simulated\n(240 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())

g6 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=3.5,y=c(1.3,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.3, 1.45), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd))), 
             subset(sigma_count_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = rep(c(1,7),4) - 0.5, 
                       y = 1.55, Type = "Observed",
                       label = c(rep("***",5), "*", "***", "***"),
                       Phase = factor(rep(c("Rise", "Peak", "Fall", "Trough"), each = 2), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_count_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_count_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("On", rep("", 6), "Off"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif # / min", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 247)", "Simulated\n(240 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))



N2_pred_dur <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_duration_with_age.csv"))
N2_pred_dur$Phase <- factor(N2_pred_dur$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
N2_pred_cnt <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_count_with_age.csv"))
N2_pred_cnt$Phase <- factor(N2_pred_cnt$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

plots <- lapply(unique(N2_pred_dur$Phase), function(p) {
  df <- subset(N2_pred_dur, Phase == p)
  g <- ggplot(df, aes(Time_bin, Age, fill = predicted)) + geom_tile() +
    scale_fill_viridis_c(name = paste0(p, " dur.    "),
                         labels = round(range(df$predicted), 2),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = 1:7, name = "Time bin", expand = expansion(mult = c(0,0))) +
    scale_y_continuous(expand = expansion(mult = c(0,0))) +
    ylab("Age (year)") +
    theme(legend.position = "top") +
    guides(fill = guide_colorbar(barwidth = 2, barheight = 0.4, angle = 90))
  if (p != unique(N2_pred_dur$Phase)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g7 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

plots <- lapply(unique(N2_pred_cnt$Phase), function(p) {
  df <- subset(N2_pred_cnt, Phase == p)
  g <- ggplot(df, aes(Time_bin, Age, fill = predicted)) + geom_tile() +
    scale_fill_viridis_c(name = paste0(p, " #    "),
                         labels = round(range(df$predicted), 2),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = 1:7, name = "Time bin", expand = expansion(mult = c(0,0))) +
    scale_y_continuous(expand = expansion(mult = c(0,0))) +
    ylab("Age (year)") +
    theme(legend.position = "top") +
    guides(fill = guide_colorbar(barwidth = 2, barheight = 0.4, angle = 90))
  if (p != unique(N2_pred_cnt$Phase)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g8 <- wrap_elements(full = wrap_plots(plots, nrow = 1))


ma_dur <- read.csv(paste0("data/figure/", script_prefix, "_N2_peak_trough_duration_mediation_study_fix.csv"), row.names = 1)
ma_cnt <- read.csv(paste0("data/figure/", script_prefix, "_N2_peak_trough_count_mediation_study_fix.csv"), row.names = 1)

g9 <- plot_double_time_bin_ma(ma_dur, "duration", c(1,7), 2)
g10 <- plot_double_time_bin_ma(ma_cnt, "count", c(1,7), 2.5)
p3 <- (wrap_elements(g5) / 
         wrap_elements(g6) / 
         ((g7 | wrap_elements(g9)) + plot_layout(widths = c(2, 1))) / 
         ((g8 | wrap_elements(g10)) + plot_layout(widths = c(2, 1)))) +
  plot_layout(heights = c(1.2,1.2,1,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_3_age_effect_on_count_and_duration.png"), p3, width = 11, height = 10)





simu_sigma <- read.csv(paste0("data/figure/", script_prefix, "_simu_mean_phase_proportion_with_metadata.csv"))
simu_pred <- read.csv(paste0("data/figure/", script_prefix, "_simu_predicted_mean_phase_proportion_with_age.csv"))

simu_sigma$Phase <- factor(simu_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
simu_pred$Phase <- factor(simu_pred$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g2 <- ggplot() +
  geom_point(aes(Duration / 60, Ratio), simu_sigma, size = 0.5) + 
  geom_ribbon(aes(Duration / 60, ymin = conf.low, ymax = conf.high), simu_pred, alpha = 0.2, fill = "blue") +
  geom_line(aes(Duration / 60, predicted), simu_pred, alpha = 0.8, color = "blue") +
  facet_grid(Phase ~ paste0("Time bin ", Time_bin), scales = "free") + theme_minimal(base_size = 12) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  xlab("Mean simulated bout duration (min; 5 seed samples per group, i.e., 240 samples)")

g3 <- ggplot(simu_pred, aes(Time_bin, predicted, group = Duration, color = Duration / 60)) + geom_line() +
  scale_color_viridis_c(option = "H", name = "Bout\nduration\n(min)") + facet_grid(~Phase) + theme_minimal(base_size = 12) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0.018, 0.07)) +
  scale_x_continuous(breaks = 1:6) + labs(x = "Time bin", y = "Ratio")

(g4 / g1) + plot_layout(heights = c(1, 4)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_1_raw_ratio_points.png"), width = 9, height = 8)

(g3 / g2) + plot_layout(heights = c(1, 4)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_2_analytic_artifact_on_duration.png"), width = 9, height = 8)




sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


g5 <- ggplot(sigma_duration_ratio, aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=c(3,3),y=c(0.65,0.95),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3, ifelse(Type == "Observed", 0.525, 0.375), 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(1,1,2,6,1,2,6) - 0.5, 
                       y = 1.5, Type = "Observed",
                       label = c("***","***","**","**","***","**","*"),
                       Phase = factor(c("Rise","Peak","Fall","Fall","Trough","Trough","Trough"), 
                                      levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,6,1), labels = c("Onset", rep("", 2), "Middle", rep("", 2), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 6)) +
  scale_y_continuous(breaks = seq(0.1, 2, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.3,1.6)) +
  ylab(expression(atop("Mean phase proportion", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c("orange", "lightblue"), name = "",
                     labels = c("Observed (n = 247)", "Simulated\n(240 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())


plots <- lapply(unique(N2_pred$Phase), function(p) {
  df <- subset(N2_pred, Phase == p)
  g <- ggplot(df, aes(Time_bin, Age, fill = predicted)) + geom_tile() +
    scale_fill_viridis_c(labels = scales::label_percent(accuracy = 0.1),
                         name = paste0(p, " ratio    "),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = 1:6, name = "Time bin") + ylab("Age (year)") +
    theme(legend.position = "top") +
    guides(fill = guide_colorbar(barwidth = 2, barheight = 0.4, angle = 90))
  if (p != unique(N2_pred$Phase)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g6 <- wrap_elements(full = wrap_plots(plots, nrow = 1))


(g5 / ((g6 + plot_spacer()) + plot_layout(widths = c(4, 1))))
ggsave(paste0("figure/", script_prefix, "_3_age_effect_on_proportion.png"), width = 11, height = 6)





sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_species.csv"))
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


ggplot(sigma_duration_ratio, aes(Time_bin - 0.5 + ifelse(Species == "Human", 0.1, -0.1), Ratio, color = Species)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=c(3,3),y=c(0.65,0.95),Species = "Human"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3, ifelse(Species == "Human", 0.525, 0.375), 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1)
