library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(data.table)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))

BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
duration_df <- read.csv(paste0("data/figure/s2_2_N2_duration_distribution_v2.csv"))

out_df <- data.frame()

for (SEED in c(6, 8, 33, 42, 44)) {
  print(SEED)
  param <- BO_N2_v2[[paste0("seed_", SEED)]][["Best_Par"]]
  
  for (k in 1: 10) {
    simu_list <- list()
    comb <- data.frame(
      Tim = duration_df$Duration[duration_df$Type == "Simulated"],
      seed = (1:1200) + (k-1) * 1200
    )
    prob_trough <- inv_logit(param[["prob_trough"]])
    prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
    prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
    slope <- param[["slope"]]
    for (i in 1 : nrow(comb)) {
      Tim <- comb$Tim[i]
      seed <- comb$seed[i]
      set.seed(seed)
      res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                           prob_mid = prob_mid,
                                           prob_trough = prob_trough,
                                           slope = slope,
                                           offset = 0.2,
                                           Tim = Tim)
      res_df$Group <- i
      simu_list[[i]] <- res_df
    }
    
    simu_df <- do.call(rbind, simu_list)
    simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true), Phase_true = hilbert_phase_custom(y_true, return.phi = T))
    
    for (span in 10) {
      smooth_simu_df <- simu_df %>% group_by(Group) %>% 
        mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth), Phase_pred = hilbert_phase_custom(Smooth, T))
      smooth_simu_df$Group <- NULL
      metric <- get_metrics(smooth_simu_df)
      smooth_simu_df <- smooth_simu_df %>%
        mutate(
          dphi = atan2(
            sin(Phase_pred - Phase_true),
            cos(Phase_pred - Phase_true)
          ),
          abs_dphi = abs(dphi)
        )
      out_df <- rbind(out_df, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                         Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"),
                                         Type = "Loess", seed = SEED))
    }
    for (span in 8) {
      smooth_simu_df <- simu_df %>% group_by(Group) %>% 
        mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth))
      smooth_simu_df <- fill_with_trough(smooth_simu_df)
      smooth_simu_df$Group <- NULL
      metric <- get_metrics(smooth_simu_df)
      out_df <- rbind(out_df, data.frame(Group = k, Value = metric, 
                                         Metric = c("Precision", "Recall", "F1", "Accuracy"),
                                         Type = "Loess + rule", seed = SEED))
    }
    
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_pred = hilbert_phase_custom(y_obs), Phase_pred = hilbert_phase_custom(y_obs, T))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    smooth_simu_df <- smooth_simu_df %>%
      mutate(
        dphi = atan2(
          sin(Phase_pred - Phase_true),
          cos(Phase_pred - Phase_true)
        ),
        abs_dphi = abs(dphi)
      )
    out_df <- rbind(out_df, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                       Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"),
                                       Type = "Baseline", seed = SEED))
    
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_pred = hilbert_phase_custom(y_obs))
    smooth_simu_df <- fill_with_trough(smooth_simu_df)
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df <- rbind(out_df, data.frame(Group = k, Value = metric, 
                                       Metric = c("Precision", "Recall", "F1", "Accuracy"),
                                       Type = "Baseline + rule", seed = SEED))
  }
}

write.csv(out_df, paste0("data/processed/", script_prefix, "_loess_vs_baseline_pareto_seed.csv"), row.names = F)

out_df_sum <- out_df %>% dplyr::select(Value, Metric, Type, seed) %>% group_by(Type, seed, Metric) %>%
  summarise(mean = mean(Value), sd = sd(Value))
write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_loess_vs_baseline_pareto_seed.csv"), row.names = F)


param <- BO_N2_v2[["seed_33"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/", script_prefix, "_N2_duration_distribution_v2.csv"))
comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:1200
)
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                       prob_mid = prob_mid,
                                       prob_trough = prob_trough,
                                       slope = slope,
                                       offset = 0.2,
                                       Tim = Tim)
  # FFT
  f <- FFT(res_df$y_obs) / nrow(res_df)
  Hz <- seq(0.5, length(f), 1) / diff(range(res_df$Time))
  keep <- Hz < 0.1
  
  simu_list[[i]] <- data.frame(Tim = Tim, seed = seed, Hz = Hz[keep], Power = f[keep])
}
simu_df <- do.call(rbind, simu_list)
simu_df$Hz_bin <- seq(2.5, 100, 5)[cut(simu_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)]
simu_df <- simu_df[, c("Hz_bin", "Power")] %>% mutate(Type = "Simulated best")

target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_N2_sigma_frequency.csv"))
target_range_oscillation$Hz_bin <- seq(2.5, 100, 5)[cut(target_range_oscillation$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = F)]
original_df <- target_range_oscillation[, c("Hz_bin", "Power")] %>% mutate(Type = "Actual")
out_df <- rbind(original_df, simu_df)
write.csv(out_df, paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter_v2_seed_33.csv"), row.names = F)


comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:12000
)
simu_list <- list()
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                       prob_mid = prob_mid,
                                       prob_trough = prob_trough,
                                       slope = slope,
                                       offset = 0.2,
                                       Tim = Tim)
  res_df$Group <- i
  simu_list[[i]] <- res_df
}
simu_df <- do.call(rbind, simu_list)
simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true), Phase_true = hilbert_phase_custom(y_true, return.phi = T))
simu_df$Seed_group <- ceiling(simu_df$Group / 1200)


# using loess smoothing
out_df_loess <- data.frame()
for (span in seq(5, 30, 1)) {
  print(span)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% 
    mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
  smooth_simu_df$Group <- NULL
  metric <- lapply(split(smooth_simu_df, smooth_simu_df$Seed_group), get_metrics)
  out_df_loess <- rbind(out_df_loess, data.frame(Span = span, 
                                                 Value = unlist(metric), 
                                                 Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                 Seed_group = rep(1:10, 4), Type = "Original"))
  smooth_simu_df_fixed$Group <- NULL
  metric <- lapply(split(smooth_simu_df_fixed, smooth_simu_df_fixed$Seed_group), get_metrics)
  out_df_loess <- rbind(out_df_loess, data.frame(Span = span, 
                                                 Value = unlist(metric), 
                                                 Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                 Seed_group = rep(1:10, 4), Type = "Fixed"))
}
out_df_loess_summary <- out_df_loess %>% group_by(Type, Span, Metric) %>% summarise(mean = mean(Value), sd = sd(Value))


out_df_butter <- data.frame()
for (l in seq(0.001, 0.01, 0.001)) {
  print(l)
  for (h in seq(0.1, 0.3, 0.01)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
    smooth_simu_df$Group <- NULL
    metric <- lapply(split(smooth_simu_df, smooth_simu_df$Seed_group), get_metrics)
    out_df_butter <- rbind(out_df_butter, data.frame(Low = l, High = h, 
                                                     Value = unlist(metric), 
                                                     Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                     Seed_group = rep(1:10, 4), Type = "Original"))
    smooth_simu_df_fixed$Group <- NULL
    metric <- lapply(split(smooth_simu_df_fixed, smooth_simu_df_fixed$Seed_group), get_metrics)
    out_df_butter <- rbind(out_df_butter, data.frame(Low = l, High = h, 
                                                   Value = unlist(metric), 
                                                   Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                   Seed_group = rep(1:10, 4), Type = "Fixed"))
  }
}
out_df_butter_summary <- out_df_butter %>% group_by(Type, Low, High, Metric) %>% summarise(mean = mean(Value), sd = sd(Value))


smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_pred = hilbert_phase_custom(y_obs))
smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
smooth_simu_df$Group <- NULL
metric <- lapply(split(smooth_simu_df, smooth_simu_df$Seed_group), get_metrics)
smooth_simu_df_fixed$Group <- NULL
metric_fixed <- lapply(split(smooth_simu_df_fixed, smooth_simu_df_fixed$Seed_group), get_metrics)
out_df_baseline <- rbind(data.frame(Value = unlist(metric), 
                                    Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                    Seed_group = rep(1:10, 4), Type = "Original"),
                         data.frame(Value = unlist(metric_fixed), 
                                    Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                    Seed_group = rep(1:10, 4), Type = "Fixed"))
out_df_baseline_summary <- out_df_baseline %>% group_by(Type, Metric) %>% summarise(mean = mean(Value), sd = sd(Value))


saveRDS(list(Loess = out_df_loess, Butter = out_df_butter, Baseline = out_df_baseline), 
        paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_seed_33.rds"))
saveRDS(list(Loess = out_df_loess_summary, Butter = out_df_butter_summary, Baseline = out_df_baseline_summary), 
        paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary_seed_33.rds"))




param <- BO_N2_v2[["seed_6"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/", script_prefix, "_N2_duration_distribution_v2.csv"))
comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:1200
)
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                       prob_mid = prob_mid,
                                       prob_trough = prob_trough,
                                       slope = slope,
                                       offset = 0.2,
                                       Tim = Tim)
  # FFT
  f <- FFT(res_df$y_obs) / nrow(res_df)
  Hz <- seq(0.5, length(f), 1) / diff(range(res_df$Time))
  keep <- Hz < 0.1
  
  simu_list[[i]] <- data.frame(Tim = Tim, seed = seed, Hz = Hz[keep], Power = f[keep])
}
simu_df <- do.call(rbind, simu_list)
simu_df$Hz_bin <- seq(2.5, 100, 5)[cut(simu_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)]
simu_df <- simu_df[, c("Hz_bin", "Power")] %>% mutate(Type = "Simulated best")

target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_N2_sigma_frequency.csv"))
target_range_oscillation$Hz_bin <- seq(2.5, 100, 5)[cut(target_range_oscillation$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = F)]
original_df <- target_range_oscillation[, c("Hz_bin", "Power")] %>% mutate(Type = "Actual")
out_df <- rbind(original_df, simu_df)
write.csv(out_df, paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter_v2_seed_6.csv"), row.names = F)


comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:12000
)
simu_list <- list()
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                       prob_mid = prob_mid,
                                       prob_trough = prob_trough,
                                       slope = slope,
                                       offset = 0.2,
                                       Tim = Tim)
  res_df$Group <- i
  simu_list[[i]] <- res_df
}
simu_df <- do.call(rbind, simu_list)
simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true), Phase_true = hilbert_phase_custom(y_true, return.phi = T))
simu_df$Seed_group <- ceiling(simu_df$Group / 1200)



# using loess smoothing
out_df_loess <- data.frame()
for (span in seq(5, 30, 1)) {
  print(span)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% 
    mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
  smooth_simu_df$Group <- NULL
  metric <- lapply(split(smooth_simu_df, smooth_simu_df$Seed_group), get_metrics)
  out_df_loess <- rbind(out_df_loess, data.frame(Span = span, 
                                                 Value = unlist(metric), 
                                                 Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                 Seed_group = rep(1:10, 4), Type = "Original"))
  smooth_simu_df_fixed$Group <- NULL
  metric <- lapply(split(smooth_simu_df_fixed, smooth_simu_df_fixed$Seed_group), get_metrics)
  out_df_loess <- rbind(out_df_loess, data.frame(Span = span, 
                                                 Value = unlist(metric), 
                                                 Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                 Seed_group = rep(1:10, 4), Type = "Fixed"))
}
out_df_loess_summary <- out_df_loess %>% group_by(Type, Span, Metric) %>% summarise(mean = mean(Value), sd = sd(Value))


out_df_butter <- data.frame()
for (l in seq(0.001, 0.01, 0.001)) {
  print(l)
  for (h in seq(0.1, 0.3, 0.01)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
    smooth_simu_df$Group <- NULL
    metric <- lapply(split(smooth_simu_df, smooth_simu_df$Seed_group), get_metrics)
    out_df_butter <- rbind(out_df_butter, data.frame(Low = l, High = h, 
                                                     Value = unlist(metric), 
                                                     Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                     Seed_group = rep(1:10, 4), Type = "Original"))
    smooth_simu_df_fixed$Group <- NULL
    metric <- lapply(split(smooth_simu_df_fixed, smooth_simu_df_fixed$Seed_group), get_metrics)
    out_df_butter <- rbind(out_df_butter, data.frame(Low = l, High = h, 
                                                   Value = unlist(metric), 
                                                   Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                                   Seed_group = rep(1:10, 4), Type = "Fixed"))
  }
}
out_df_butter_summary <- out_df_butter %>% group_by(Type, Low, High, Metric) %>% summarise(mean = mean(Value), sd = sd(Value))


smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_pred = hilbert_phase_custom(y_obs))
smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
smooth_simu_df$Group <- NULL
metric <- lapply(split(smooth_simu_df, smooth_simu_df$Seed_group), get_metrics)
smooth_simu_df_fixed$Group <- NULL
metric_fixed <- lapply(split(smooth_simu_df_fixed, smooth_simu_df_fixed$Seed_group), get_metrics)
out_df_baseline <- rbind(data.frame(Value = unlist(metric), 
                                    Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                    Seed_group = rep(1:10, 4), Type = "Original"),
                         data.frame(Value = unlist(metric_fixed), 
                                    Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
                                    Seed_group = rep(1:10, 4), Type = "Fixed"))
out_df_baseline_summary <- out_df_baseline %>% group_by(Type, Metric) %>% summarise(mean = mean(Value), sd = sd(Value))


saveRDS(list(Loess = out_df_loess, Butter = out_df_butter, Baseline = out_df_baseline), 
        paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_seed_6.rds"))
saveRDS(list(Loess = out_df_loess_summary, Butter = out_df_butter_summary, Baseline = out_df_baseline_summary), 
        paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary_seed_6.rds"))



l1 <- readRDS(paste0("data/processed/s2_2_simulated_sigma_metrics_summary_seed_6.rds"))
l2 <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary_seed_33.rds"))


d1 <- rbind(subset(l1$Loess, Span == 10 & Type == "Original")[,-2], 
            subset(l1$Baseline, Type == "Original"), 
            subset(l1$Butter, Low == 0.001 & High == 0.14 & Type == "Original")[, -2:-3],
            subset(l2$Loess, Span == 12)[,-2], l2$Baseline, subset(l2$Butter, Low == 0.001 & High == 0.14)[, -2:-3])
d1$Method <- rep(rep(c("Loess", "Baseline", "Butter"), each = 8), 2)
d1$Seed <- rep(c("6", "33"), each = 24)



out_df_loess <- data.frame()
out_df_butter <- data.frame()
for (k in 1: 10) {
  print(k)
  simu_list <- list()
  comb <- data.frame(
    Tim = duration_df$Duration[duration_df$Type == "Simulated"],
    seed = (1:1200) + (k-1) * 1200
  )
  prob_trough <- inv_logit(param[["prob_trough"]])
  prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
  prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
  slope <- param[["slope"]]
  for (i in 1 : nrow(comb)) {
    Tim <- comb$Tim[i]
    seed <- comb$seed[i]
    set.seed(seed)
    res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                         prob_mid = prob_mid,
                                         prob_trough = prob_trough,
                                         slope = slope,
                                         offset = 0.2,
                                         Tim = Tim)
    res_df$Group <- i
    simu_list[[i]] <- res_df
  }
  
  simu_df <- do.call(rbind, simu_list)
  simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true), Phase_true = hilbert_phase_custom(y_true, return.phi = T))
  
  for (span in 12) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% 
      mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth), Phase_pred = hilbert_phase_custom(Smooth, T))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    smooth_simu_df <- smooth_simu_df %>%
      mutate(
        dphi = atan2(
          sin(Phase_pred - Phase_true),
          cos(Phase_pred - Phase_true)
        ),
        abs_dphi = abs(dphi)
      )
    out_df_loess <- rbind(out_df_loess, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                                   Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"),
                                                   Type = "Loess"))
  }
  for (l in 0.001) {
    for (h in 0.14) {
      smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), 
                                                               Event_pred = hilbert_phase_custom(Smooth),
                                                               Phase_pred = hilbert_phase_custom(Smooth, T))
      smooth_simu_df$Group <- NULL
      metric <- get_metrics(smooth_simu_df)
      smooth_simu_df <- smooth_simu_df %>%
        mutate(
          dphi = atan2(
            sin(Phase_pred - Phase_true),
            cos(Phase_pred - Phase_true)
          ),
          abs_dphi = abs(dphi)
        )
      out_df_butter <- rbind(out_df_butter, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                                       Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"), Type = "Butter"))
    }
  }
}


out_df <- rbind(out_df_loess, out_df_butter)
write.csv(out_df, paste0("data/figure/", script_prefix, "_loess_vs_butter_seed_6.csv"))





smooth_simu_df <- simu_df %>% dplyr::filter(Group == 5) %>% group_by(Group) %>% 
  mutate(Loess = my_loess(y_obs, span_sec = span), Butter = my_butter(y_obs, low = l, high = h)) %>%
  pivot_longer(c(Loess, Butter), names_to = "Method", values_to = "Smooth")

write.csv(smooth_simu_df, paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))




out_df_loess <- data.frame()
out_df_butter <- data.frame()
for (k in 1: 10) {
  print(k)
  simu_list <- list()
  comb <- data.frame(
    Tim = duration_df$Duration[duration_df$Type == "Simulated"],
    seed = (1:1200) + k * 1200
  )
  prob_trough <- inv_logit(param[["prob_trough"]])
  prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
  prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
  slope <- param[["slope"]]
  for (i in 1 : nrow(comb)) {
    Tim <- comb$Tim[i]
    seed <- comb$seed[i]
    set.seed(seed)
    res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                         prob_mid = prob_mid,
                                         prob_trough = prob_trough,
                                         slope = slope,
                                         offset = 0.2,
                                         Tim = Tim)
    res_df$Group <- i
    simu_list[[i]] <- res_df
  }
  
  simu_df <- do.call(rbind, simu_list)
  simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true), Phase_true = hilbert_phase_custom(y_true, return.phi = T))
  
  for (span in 30) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% 
      mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth), Phase_pred = hilbert_phase_custom(Smooth, T))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    smooth_simu_df <- smooth_simu_df %>%
      mutate(
        dphi = atan2(
          sin(Phase_pred - Phase_true),
          cos(Phase_pred - Phase_true)
        ),
        abs_dphi = abs(dphi)
      )
    out_df_loess <- rbind(out_df_loess, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                                   Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"),
                                                   Type = "Loess"))
  }
  for (l in 0.01) {
    for (h in 0.055) {
      smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), 
                                                               Event_pred = hilbert_phase_custom(Smooth),
                                                               Phase_pred = hilbert_phase_custom(Smooth, T))
      smooth_simu_df$Group <- NULL
      metric <- get_metrics(smooth_simu_df)
      smooth_simu_df <- smooth_simu_df %>%
        mutate(
          dphi = atan2(
            sin(Phase_pred - Phase_true),
            cos(Phase_pred - Phase_true)
          ),
          abs_dphi = abs(dphi)
        )
      out_df_butter <- rbind(out_df_butter, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                                       Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"), Type = "Butter"))
    }
  }
}


out_df <- rbind(out_df_loess, out_df_butter)
write.csv(out_df, paste0("data/figure/", script_prefix, "_loess_vs_butter_mouse_parameter.csv"))


smooth_simu_df <- simu_df %>% dplyr::filter(Group == 5) %>% group_by(Group) %>% 
  mutate(Loess = my_loess(y_obs, span_sec = span), Butter = my_butter(y_obs, low = l, high = h)) %>%
  pivot_longer(c(Loess, Butter), names_to = "Method", values_to = "Smooth")

write.csv(smooth_simu_df, paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter_mouse_parameter.csv"))





out_df_loess <- data.frame()
out_df_butter <- data.frame()
for (k in 1: 10) {
  print(k)
  simu_list <- list()
  comb <- data.frame(
    Tim = duration_df$Duration[duration_df$Type == "Simulated"],
    seed = (1:1200) + (k-1) * 1200
  )
  prob_trough <- inv_logit(param[["prob_trough"]])
  prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
  prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
  slope <- param[["slope"]]
  for (i in 1 : nrow(comb)) {
    Tim <- comb$Tim[i]
    seed <- comb$seed[i]
    set.seed(seed)
    res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                         prob_mid = prob_mid,
                                         prob_trough = prob_trough,
                                         slope = slope,
                                         offset = 0.2,
                                         Tim = Tim)
    res_df$Group <- i
    simu_list[[i]] <- res_df
  }
  
  simu_df <- do.call(rbind, simu_list)
  simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true), Phase_true = hilbert_phase_custom(y_true, return.phi = T))
  
  for (span in 12) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% 
      mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth), Phase_pred = hilbert_phase_custom(Smooth, T))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    smooth_simu_df <- smooth_simu_df %>%
      mutate(
        dphi = atan2(
          sin(Phase_pred - Phase_true),
          cos(Phase_pred - Phase_true)
        ),
        abs_dphi = abs(dphi)
      )
    out_df_loess <- rbind(out_df_loess, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                                   Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"),
                                                   Type = "Loess"))
  }
  for (l in 0.001) {
    for (h in 0.14) {
      smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), 
                                                               Event_pred = hilbert_phase_custom(Smooth),
                                                               Phase_pred = hilbert_phase_custom(Smooth, T))
      smooth_simu_df$Group <- NULL
      metric <- get_metrics(smooth_simu_df)
      smooth_simu_df <- smooth_simu_df %>%
        mutate(
          dphi = atan2(
            sin(Phase_pred - Phase_true),
            cos(Phase_pred - Phase_true)
          ),
          abs_dphi = abs(dphi)
        )
      out_df_butter <- rbind(out_df_butter, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                                       Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"), Type = "Butter"))
    }
  }
}


out_df <- rbind(out_df_loess, out_df_butter)
write.csv(out_df, paste0("data/figure/", script_prefix, "_loess_vs_butter_seed_33.csv"))





BO_res_list <- BO_oscillation_spectra(Stage = "R", total_n = 1200, max_dur = 300,
                                      prob_peak_delta = c(0.001, 0.799),
                                      prob_mid_delta = c(0.001, 0.799),
                                      prob_trough = c(0.8, 0.999),
                                      slope = c(0.001, 2))

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_R_sigma_simulated_bayesian_optimization.rds"))


BO_res_list <- BO_oscillation_spectra_v2(Stage = "R", total_n = 1200, max_dur = 300,
                                         prob_peak_delta = c(0.001, 0.799),
                                         prob_mid_delta = c(0.001, 0.799),
                                         prob_trough = c(0.8, 0.999),
                                         slope = c(0.001, 2))

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_R_sigma_simulated_bayesian_optimization_v2.rds"))

