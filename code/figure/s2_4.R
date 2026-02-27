library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# install.packages("glmmTMB")
library(glmmTMB)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

N2_sigma <- read.csv(paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))
N2_pred <- read.csv(paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_duration_with_age.csv"))
models <- readRDS(paste0("data/stat/", script_prefix, "_N2_mean_phase_proportion_with_metadata_duration_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond)
  y$Parameter <- rownames(y)
  y
}))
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

g2 <- ((ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase != "Trough"), 
             aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
  geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
  geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
  geom_point() + geom_errorbar(width = 0.05) + facet_grid(~Phase~.) +
  theme_minimal() + ylab("Estimated effect size for duration (sec)                       ") +
  scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank())) /
  (ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Trough"), 
          aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
     geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.2)) +
     geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
     geom_point() + geom_errorbar(width = 0.05) + facet_grid(Phase~.) +
     theme_minimal() +
     scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
     theme(axis.title = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)))) + 
  plot_layout(heights = c(3,1))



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
  theme(legend.position = "none") + xlab("Age (year)") + 
  guides(color = guide_legend(override.aes = list(size = 1.5), nrow = 1))

g4 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter)), 
             aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
  geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
  geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
  geom_point() + geom_errorbar(width = 0.05) + facet_grid(~Phase~.) +
  theme_minimal() + ylab("Estimated effect size for count (#/min)") +
  scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))


p1 <- (wrap_elements(g1) / wrap_elements(g3)) + plot_layout(heights = c(1,0.9)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_1_raw_duration_count_points.png"), plot = p1, width = 9, height = 10)



sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_duration_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_count_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_count_within_epoch.csv"))
sigma_count_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_count_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")

g5 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=3.5,y=c(1.7,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.65, 1.85), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(7,7,1,7,1,2,7) - 0.5, 
                       y = 2.05, Type = "Observed",
                       label = c("***", "***", "***", "***", "***", "**", "**"),
                       Phase = factor(c("Rise", "Peak", "Fall", "Fall", "Trough", "Trough", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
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
  geom_path(aes(x,y), data.frame(x=3.5,y=c(1.4,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.4, 1.55), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd))), 
             subset(sigma_count_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = rep(c(1,7),4) - 0.5, 
                       y = 1.65, Type = "Observed",
                       label = rep("***",8),
                       Phase = factor(rep(c("Rise", "Peak", "Fall", "Trough"), each = 2), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_count_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_count_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("On", rep("", 6), "Off"), 
                     name = "N2 sleep bout", limits = c(0, 7)) +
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
    scale_fill_viridis_c(name = paste0(p, " dur.  "),
                         labels = round(range(df$predicted), 2),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = 1:7, name = "Time bin", expand = expansion(mult = c(0,0))) +
    scale_y_continuous(expand = expansion(mult = c(0,0))) +
    ylab("Age (year)") +
    theme(legend.position = "top") +
    guides(fill = guide_colorbar(barwidth = 1.5, barheight = 0.4, angle = 90,
                                 title.theme = element_text(size = 8),
                                 label.theme = element_text(size = 8)))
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
    guides(fill = guide_colorbar(barwidth = 1.5, barheight = 0.4, angle = 90,
                                 title.theme = element_text(size = 8),
                                 label.theme = element_text(size = 8)))
  if (p != unique(N2_pred_cnt$Phase)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

g8 <- wrap_elements(full = wrap_plots(plots, nrow = 1))

p2 <- g7 / g8
p3 <- (p2 | (wrap_elements(full = g2) | (wrap_elements(full = g4)))) +
         plot_layout(width = c(2,1.5))

p4 <- (wrap_elements(g5) / wrap_elements(g6) / p3) +
  plot_layout(heights = c(1,1,1.75)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_age_effect_on_count_and_duration.png"), p4, width = 11, height = 10)

