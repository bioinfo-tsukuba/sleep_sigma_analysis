library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)

# install.packages("rBayesianOptimization") # ver 1.2.1
library(rBayesianOptimization)

script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


infraslow_df <- read.csv(paste0("data/processed/s2_1_infraslow_band_power.csv"))

infraslow_df$Hz_bin <- (seq(0.005, 0.1, 0.005) - 0.0025)[cut(infraslow_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = T, labels = F)]
infraslow_df_sub <- infraslow_df %>% group_by(Stage, data.ID) %>% mutate(n_bout = length(unique(Episode))) %>% dplyr::filter(n_bout >= 5)

N2_sigma <- subset(infraslow_df_sub, Stage == "N2")[, c("Stage", "data.ID", "Episode", "Hz", "Hz_bin", "Sigma")]
R_sigma <- subset(infraslow_df_sub, Stage == "R")[, c("Stage", "data.ID", "Episode", "Hz", "Hz_bin", "Sigma")]
colnames(N2_sigma) <- c("Stage", "data.ID", "episode", "Hz", "Hz_bin", "Power")
colnames(R_sigma) <- c("Stage", "data.ID", "episode", "Hz", "Hz_bin", "Power")

write.csv(N2_sigma, paste0("data/processed/", script_prefix, "_N2_sigma_frequency.csv"), row.names = F)
write.csv(R_sigma, paste0("data/processed/", script_prefix, "_R_sigma_frequency.csv"), row.names = F)


BO_res_list <- BO_oscillation_spectra(Stage = "N2", total_n = 1200, max_dur = 300,
                                      prob_peak_delta = c(0.001, 0.799),
                                      prob_mid_delta = c(0.001, 0.799),
                                      prob_trough = c(0.8, 0.999),
                                      slope = c(0.001, 2))

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_N2_sigma_simulated_bayesian_optimization.rds"))


BO_res_list <- BO_oscillation_spectra_v2(Stage = "N2", total_n = 1200, max_dur = 300,
                                         prob_peak_delta = c(0.001, 0.799),
                                         prob_mid_delta = c(0.001, 0.799),
                                         prob_trough = c(0.8, 0.999),
                                         slope = c(0.001, 2))

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_N2_sigma_simulated_bayesian_optimization_v2.rds"))




BO_N2 <- readRDS(paste0("data/processed/", script_prefix, "_N2_sigma_simulated_bayesian_optimization.rds"))
BO_N2_v2 <- readRDS(paste0("data/processed/", script_prefix, "_N2_sigma_simulated_bayesian_optimization_v2.rds"))
best_N2 <- do.call(rbind, lapply(BO_N2, function(x) cbind(x$History, t(x$Pred[1,]))))
colnames(best_N2)[7] <- "KL"
best_N2$Seed <- rep(1:50, each = 50)
best_N2$prob_trough <- inv_logit(best_N2$prob_trough)
best_N2$prob_mid <- best_N2$prob_trough - inv_logit(best_N2$prob_mid_delta)
best_N2$prob_peak <- best_N2$prob_trough - inv_logit(best_N2$prob_peak_delta)
best_N2$Stage <- "N2"
best_N2_sub <- best_N2 %>% group_by(Seed) %>% dplyr::filter(rank(-Value) < 6)

best_N2_v2 <- do.call(rbind, lapply(BO_N2_v2, function(x) cbind(x$History, t(x$Pred[1,]))))
colnames(best_N2_v2)[7] <- "KL"
best_N2_v2$Seed <- rep(1:50, each = 50)
best_N2_v2$prob_trough <- inv_logit(best_N2_v2$prob_trough)
best_N2_v2$prob_mid <- best_N2_v2$prob_trough - inv_logit(best_N2_v2$prob_mid_delta)
best_N2_v2$prob_peak <- best_N2_v2$prob_trough - inv_logit(best_N2_v2$prob_peak_delta)
best_N2_v2$Stage <- "N2_v2"
best_N2_v2_sub <- best_N2_v2 %>% group_by(Seed) %>% dplyr::filter(rank(-Value) < 6)
best_sub <- rbind(best_N2_v2_sub, best_N2_sub)

write.csv(best_sub, paste0("data/figure/", script_prefix, "_N2_N2_v2_sigma_best_parameter.csv"))




param <- BO_N2[["seed_20"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/", script_prefix, "_N2_duration_distribution.csv"))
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
write.csv(out_df, paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter.csv"), row.names = F)



param <- BO_N2_v2[["seed_44"]][["Best_Par"]]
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
write.csv(out_df, paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter_v2.csv"), row.names = F)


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

# using loess smoothing
out_df_loess <- data.frame()
for (span in seq(5, 30, 1)) {
  print(span)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% 
    mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df$Group <- NULL
  metric <- get_metrics(smooth_simu_df)
  out_df_loess <- rbind(out_df_loess, data.frame(Span = span, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
}

out_df_butter <- data.frame()
for (l in seq(0.001, 0.01, 0.001)) {
  print(l)
  for (h in seq(0.1, 0.3, 0.01)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_butter <- rbind(out_df_butter, data.frame(Low = l, High = h, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

saveRDS(list(Loess = out_df_loess, Butter = out_df_butter), paste0("data/processed/", script_prefix, "_simulated_sigma_metrics.rds"))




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
    out_df_loess <- rbind(out_df_loess, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                                   Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"),
                                                   Type = "Loess"))
  }
  for (l in 0.001) {
    for (h in 0.15) {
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
write.csv(out_df, paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))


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




