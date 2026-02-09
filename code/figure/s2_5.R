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
  Peak   = "Modification~on~italic(p)[plain(peak)]",
  Trough = "Modification~on~italic(p)[plain(trough)]"
), default = label_parsed)

ggplot(out_df, aes(Peak_intercept, Trough_intercept)) + 
  geom_point(aes(color = Original_intercept)) + scale_color_viridis_c(option = "H", name = "Original\nintercept") +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                               title.theme = element_text(size = 8),
                               label.theme = element_text(size = 8))) +
  labs(x = "Peak intercept", y = "Trough intercept")


ggplot(out_df, aes(Peak_age, Trough_age)) + 
  geom_point(aes(color = Original_age)) + scale_color_viridis_c(option = "H", name = "Original\nage effect") +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                                title.theme = element_text(size = 8),
                                label.theme = element_text(size = 8))) +
  labs(x = "Peak age", y = "Trough age")


ggplot(out_df, aes(Peak_time, Trough_time)) + 
  geom_point(aes(color = Original_time)) + scale_color_viridis_c(option = "H", name = "Original\ntime effect") +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                                title.theme = element_text(size = 8),
                                label.theme = element_text(size = 8))) +
  labs(x = "Peak time effect", y = "Trough time effect")


ggplot(out_df, aes(Peak_mix, Trough_mix)) + 
  geom_point(aes(color = Original_mix)) + scale_color_viridis_c(option = "H", name = "Original\nmix effect") +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase ~ ., ncol = 1, labeller = param_labeller) + 
  theme_minimal(base_size = 12) + theme(legend.position = c(1,1), legend.justification = c(1,1)) +
  guides(color = guide_colorbar(barwidth = 0.5, barheight = 2,
                                title.theme = element_text(size = 8),
                                label.theme = element_text(size = 8))) +
  labs(x = "Peak mix effect", y = "Trough mix effect")




out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough.csv"))
out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

