library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)


setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


out_df_trough <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_trough.csv"))
out_df_trough$Peak_age <- out_df_trough$Peak_age / 4
out_df_trough$Trough_age <- out_df_trough$Trough_age / 4
out_df_trough$Peak_mix <- out_df_trough$Peak_mix / 4
out_df_trough$Trough_mix <- out_df_trough$Trough_mix / 4
out_df_peak <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.csv"))
out_df_peak$Peak_age <- out_df_peak$Peak_age / 4
out_df_peak$Trough_age <- out_df_peak$Trough_age / 4
out_df_peak$Peak_mix <- out_df_peak$Peak_mix / 4
out_df_peak$Trough_mix <- out_df_peak$Trough_mix / 4
out_df_peak$Phase <- "Peak"
out_df_trough$Phase <- "Trough"
out_df <- rbind(out_df_peak, out_df_trough)

models <- readRDS(paste0("data/stat/s2_4a_N2_mean_phase_proportion_with_metadata_duration_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y}))
model_sum$Phase <- rep(names(models), each = unique(table(model_sum$Parameter)))
model_sum <- subset(model_sum, Phase %in% c("Peak", "Trough"))
model_sum$Parameter[model_sum$Parameter == "Time_bin"] <- "Time"
model_sum$Parameter[model_sum$Parameter == "Time_bin:Age"] <- "Mix"
model_sum$Parameter[model_sum$Parameter == "(Intercept)"] <- "Intercept"
model_sum$Name <- paste0(model_sum$Phase, "_", tolower(model_sum$Parameter))
model_1row <- model_sum %>%
  dplyr::select(Name, Estimate) %>%
  tidyr::pivot_wider(names_from = Name, values_from = Estimate)


param_labeller <- as_labeller(c(
  Peak   = "Perturbation~on~italic(p)[plain(high)]",
  Trough = "Perturbation~on~italic(p)[plain(low)]"
), default = label_parsed)

g1 <- ggplot(out_df, aes(Peak_intercept, Trough_intercept)) + 
  geom_point(aes(color = Original_intercept), size = 0.5) + 
  scale_color_viridis_c(option = "H", name = "Imposed\nintercept", 
                        limits = round(c(min(out_df$Original_intercept), max(out_df$Original_intercept)), 3),
                        breaks = round(c(min(out_df$Original_intercept), max(out_df$Original_intercept)),3)) +
  geom_point(data = model_1row, alpha = 0.5,
             size = 5, shape = 21,
             fill = "white", color = "black", stroke = 1) +
  geom_text_repel(aes(2.51,6,label = label),
                  data.frame(label = "GLMM-estimated\neffect value\nusing real data",Phase = "Peak"),
                  size = 3, nudge_x = 0.5, nudge_y = -1) +
  facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                                title.theme = element_text(size = 8),
                                label.theme = element_text(size = 8))) +
  labs(x = "Peak dur. intercept", y = "Trough dur. intercept") +
  xlim(2.15,3.3) + ylim(4.5,8.5) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank())


g2 <- ggplot(out_df, aes(Peak_age, Trough_age)) + 
  geom_point(aes(color = Original_age), size = 0.5) + 
  scale_color_viridis_c(option = "H", name = "Imposed\nage effect",
                        limits = round(c(min(out_df$Original_age), max(out_df$Original_age)), 3),
                        breaks = round(c(min(out_df$Original_age), 0, max(out_df$Original_age)),3)) +
  geom_point(data = model_1row, alpha = 0.5,
             size = 5, shape = 21,
             fill = "white", color = "black", stroke = 1) + 
  facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                                title.theme = element_text(size = 8),
                                label.theme = element_text(size = 8))) +
  labs(x = "Age effect on Peak dur.", y = "Age effect on Trough dur.") +
  xlim(-0.05,0.13) + ylim(-1.1,0.49) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank())


g3 <- ggplot(out_df, aes(Peak_time, Trough_time)) + 
  geom_point(aes(color = Original_time), size = 0.5) + 
  scale_color_viridis_c(option = "H", name = "Imposed\ntime effect",
                        limits = round(c(min(out_df$Original_time), max(out_df$Original_time)), 3),
                        breaks = round(c(min(out_df$Original_time), 0, max(out_df$Original_time)),3)) +
  geom_point(data = model_1row, alpha = 0.5,
             size = 5, shape = 21,
             fill = "white", color = "black", stroke = 1) +
  facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                                title.theme = element_text(size = 8),
                                label.theme = element_text(size = 8))) +
  labs(x = "Time effect on Peak dur.", y = "Time effect on Trough dur.") +
  xlim(-0.005,0.13) + ylim(-0.65,0.2) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank())


g4 <- ggplot(out_df, aes(Peak_mix, Trough_mix)) + 
  geom_point(aes(color = Original_mix), size = 0.5) + 
  scale_color_viridis_c(option = "H", name = "Imposed\nmix effect",
                        limits = round(c(min(out_df$Original_mix), max(out_df$Original_mix)), 3),
                        breaks = round(c(min(out_df$Original_mix), 0, max(out_df$Original_mix)),3)) +
  geom_point(data = model_1row, alpha = 0.5,
             size = 5, shape = 21,
             fill = "white", color = "black", stroke = 1) +
  facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,1), legend.justification = c(1,1)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                                title.theme = element_text(size = 8),
                                label.theme = element_text(size = 8))) +
  labs(x = "Age x Time effect on Peak dur.", y = "Age x Time effect on Trough dur.") +
  xlim(-0.026,0.015) + ylim(-0.035,0.2) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank())


out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough.csv"))
out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

g5 <- plot_peak_trough_blend(out_df, model_1row, "intercept") + xlim(2.15,3.3) + ylim(4.5,8.5) +
  labs(x = "Peak dur. intercept", y = "Trough dur. intercept    ")
g6 <- plot_peak_trough_blend(out_df, model_1row, "age") + xlim(-0.05,0.13) + ylim(-1.1,0.49) +
  labs(x = "Age effect on Peak dur.", y = "Age effect on Trough dur.")
g7 <- plot_peak_trough_blend(out_df, model_1row, "time") + xlim(-0.005,0.13) + ylim(-0.65,0.2) +
  labs(x = "Peak time effect on Peak dur.", y = "Trough time effect on Trough dur.")
g8 <- plot_peak_trough_blend(out_df, model_1row, "mix") + xlim(-0.026,0.015) + ylim(-0.035,0.2) +
  labs(x = "Age x Time effect on Peak dur.", y = "Age x Time effect on Trough dur.")


colmap_df <- expand.grid(
  b = seq(0, 1, length.out = 200),
  o = seq(0, 1, length.out = 200)
)
colmap_df$col <- rgb(
  red   = colmap_df$o,
  green = colmap_df$o * 0.5,
  blue  = colmap_df$b
)
g_legend <- ggplot() + geom_raster(aes(b, o), colmap_df, fill = colmap_df$col) + 
  theme_classic() + theme(plot.title = element_text(size = 8, hjust = 0.5)) +
  theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_text(size = 6)) +
  labs(x = "Peak's param.", y = "Trough's param.") + ggtitle("Imposed amp. on")
g5 <- g5 +
  inset_element(
    g_legend,
    left = 0.5, bottom = 0.25, right = 0.99, top = 0.99
  )



p1 <- g1 | g2 | g3 | g4
p2 <- g5 | g6 | g7 | g8

p3 <- (wrap_elements(full = p1) / wrap_elements(full = p2)) + plot_layout(heights = c(1.75,1)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_artifact_analysis.png"), plot = p3, width = 10, height = 6)
