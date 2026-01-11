library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)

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




