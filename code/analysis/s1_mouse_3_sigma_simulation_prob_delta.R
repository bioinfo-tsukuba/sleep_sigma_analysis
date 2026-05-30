library(dplyr)
library(purrr)
library(tibble)

# install.packages("rBayesianOptimization") # ver 1.2.1
library(rBayesianOptimization)
# install.packages("umap") # ver 0.2.10.0
library(umap)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")
# frequency range, e.g., 10 ~ 11 Hz, 11 ~ 12 Hz, ..., 14 ~ 15 Hz → 11:15

target_range_list <- list(Delta = 2:4)

target_state <- "NR"
band <- "Delta"
out_list <- list()

target_range <- target_range_list[[band]]
target_range_power_df <- get_time_series_spectra(mice, target_range, target_state)
write.csv(target_range_power_df, paste0("data/processed/", script_prefix, "_NR_delta.csv"), row.names = F)


target_range_list <- list(Sigma = 11:15)

target_state <- "NR"
band <- "Sigma"
out_list <- list()

target_range <- target_range_list[[band]]
target_range_power_df <- get_time_series_spectra(mice, target_range, target_state)
write.csv(target_range_power_df, paste0("data/processed/", script_prefix, "_NR_sigma.csv"), row.names = F)

target_range_oscillation <- 
  do.call(rbind, 
          lapply(split(target_range_power_df, 
                       paste0(target_range_power_df$data.ID, "_", target_range_power_df$episode)),
                 function(x) {
                   signal <- as.numeric(matrix(t(x[, 1:10]), ncol = 1))
                   signal <- scale(signal)[, 1]
                   f <- FFT(signal) / length(signal)
                   out_df <- data.frame(Hz = seq(0.5, length(f), 1) / length(signal), Power = f)
                   out_df$data.ID <- unique(x$data.ID); out_df$episode <- unique(x$episode); out_df$Band <- band; out_df$Stage <- target_state
                   out_df
                 }))
target_range_oscillation <- subset(target_range_oscillation, Hz < 0.1)
target_range_oscillation$Hz_bin <- seq(0.0025, 0.1, 0.005)[cut(target_range_oscillation$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = F)]
write.csv(target_range_oscillation, paste0("data/processed/", script_prefix, "_NR_sigma_frequency.csv"), row.names = F)



# for Wake
mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")
# frequency range, e.g., 10 ~ 11 Hz, 11 ~ 12 Hz, ..., 14 ~ 15 Hz → 11:15
target_range_list <- list(Sigma = 11:15)

target_state <- "W"
band <- "Sigma"
out_list <- list()

target_range <- target_range_list[[band]]
target_range_power_df <- get_time_series_spectra(mice, target_range, target_state)
write.csv(target_range_power_df, paste0("data/processed/", script_prefix, "_W_sigma.csv"), row.names = F)

target_range_oscillation <- 
  do.call(rbind, 
          lapply(split(target_range_power_df, 
                       paste0(target_range_power_df$data.ID, "_", target_range_power_df$episode)),
                 function(x) {
                   signal <- as.numeric(matrix(t(x[, 1:10]), ncol = 1))
                   signal <- scale(signal)[, 1]
                   f <- FFT(signal) / length(signal)
                   out_df <- data.frame(Hz = seq(0.5, length(f), 1) / length(signal), Power = f)
                   out_df$data.ID <- unique(x$data.ID); out_df$episode <- unique(x$episode); out_df$Band <- band; out_df$Stage <- target_state
                   out_df
                 }))
target_range_oscillation <- subset(target_range_oscillation, Hz < 0.1)
target_range_oscillation$Hz_bin <- seq(0.0025, 0.1, 0.005)[cut(target_range_oscillation$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = F)]
write.csv(target_range_oscillation, paste0("data/processed/", script_prefix, "_W_sigma_frequency.csv"), row.names = F)



# for NREM sleep
# exploration of good parameters to replicate original

BO_res_list <- BO_oscillation_spectra(Stage = "NR", total_n = 1200, 
                                      prob_peak_delta = c(0.001, 0.799),
                                      prob_mid_delta = c(0.001, 0.799),
                                      prob_trough = c(0.8, 0.999),
                                      slope = c(0.001, 2), n_seed = 50, verbose = 0)
saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_NR_sigma_simulated_bayesian_optimization.rds"))


# for Wake
# exploration of good parameters to replicate original
BO_res_list <- BO_oscillation_spectra(Stage = "W", total_n = 250, max_dur = 600,
                                      prob_peak_delta = c(0.001, 0.799),
                                      prob_mid_delta = c(0.001, 0.799),
                                      prob_trough = c(0.8, 0.999),
                                      slope = c(0.001, 2), n_seed = 50, verbose = 0)

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_W_sigma_simulated_bayesian_optimization.rds"))


BO_NR <- readRDS(paste0("data/processed/", script_prefix, "_NR_sigma_simulated_bayesian_optimization.rds"))
BO_W <- readRDS(paste0("data/processed/", script_prefix, "_W_sigma_simulated_bayesian_optimization.rds"))
best_NR <- do.call(rbind, lapply(BO_NR, function(x) cbind(x$History, t(x$Pred[1,]))))
colnames(best_NR)[7] <- "KL"
best_NR$Seed <- rep(1:50, each = 50)
best_NR$prob_trough <- inv_logit(best_NR$prob_trough)
best_NR$prob_mid <- best_NR$prob_trough - inv_logit(best_NR$prob_mid_delta)
best_NR$prob_peak <- best_NR$prob_trough - inv_logit(best_NR$prob_peak_delta)
best_NR$Stage <- "NREM"
best_NR_sub <- best_NR %>% group_by(Seed) %>% dplyr::filter(rank(-Value) < 6)

best_W <- do.call(rbind, lapply(BO_W, function(x) cbind(x$History, t(x$Pred[1,]))))
colnames(best_W)[7] <- "KL"
best_W$Seed <- rep(1:50, each = 50)
best_W$prob_trough <- inv_logit(best_W$prob_trough)
best_W$prob_mid <- best_W$prob_trough - inv_logit(best_W$prob_mid_delta)
best_W$prob_peak <- best_W$prob_trough - inv_logit(best_W$prob_peak_delta)
best_W$Stage <- "Wake"
best_W_sub <- best_W %>% group_by(Seed) %>% dplyr::filter(rank(-Value) < 6)
best_sub <- rbind(best_W_sub, best_NR_sub)

write.csv(best_sub, paste0("data/figure/", script_prefix, "_NR_W_sigma_best_parameter.csv"))


param <- BO_NR[["seed_46"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/", script_prefix, "_NREM_duration_distribution.csv"))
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

target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_NR_sigma_frequency.csv"))
target_range_oscillation$Hz_bin <- seq(2.5, 100, 5)[cut(target_range_oscillation$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = F)]
original_df <- target_range_oscillation[, c("Hz_bin", "Power")] %>% mutate(Type = "Actual")
out_df <- rbind(original_df, simu_df)
write.csv(out_df, paste0("data/figure/", script_prefix, "_NR_sigma_simulated_at_best_parameter.csv"), row.names = F)



param <- BO_W[["seed_50"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/", script_prefix, "_Wake_duration_distribution.csv"))
comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:250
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

target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_W_sigma_frequency.csv"))
target_range_oscillation$Hz_bin <- seq(2.5, 100, 5)[cut(target_range_oscillation$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = F)]
original_df <- target_range_oscillation[, c("Hz_bin", "Power")] %>% mutate(Type = "Actual")
out_df <- rbind(original_df, simu_df)
write.csv(out_df, paste0("data/figure/", script_prefix, "_W_sigma_simulated_at_best_parameter.csv"), row.names = F)




param <- BO_NR[["seed_46"]][["Best_Par"]]
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
set.seed(42)
example_simulated_signal <- simulate_power_fluctuation(prob_peak = prob_peak,
                                                       prob_mid = prob_mid,
                                                       prob_trough = prob_trough,
                                                       slope = slope,
                                                       offset = 0.2,
                                                       Tim = 150)
target_range_power_df <- read.csv(paste0("data/processed/", script_prefix, "_NR_sigma.csv"))
ref <- subset(target_range_power_df, duration == 15)
ref_osci <- do.call(rbind, lapply(split(ref, paste0(ref$data.ID, "_", ref$episode)), function(x) scale(matrix(t(x[, 1:10]), ncol = 1))[, 1]))
min_delta_simu_ref <- which.min(apply((t(ref_osci) - as.numeric(example_simulated_signal$y_obs)) ^ 2, 2, sum))
example_simulated_signal$obs_closest <- as.numeric(ref_osci[min_delta_simu_ref, ])
# 
plot(example_simulated_signal$y_obs, type = "l")
lines(example_simulated_signal$y_true_scaled, col = "red")
lines(example_simulated_signal$obs_closest, col = "blue")
plot(example_simulated_signal$obs_closest, type = "l")
write.csv(example_simulated_signal, paste0("data/figure/", script_prefix, "_NR_sigma_simulated_example.csv"))



u_nr <- umap::umap(best_NR[, c(4,5,9,10)])
u_nr <- data.frame(UMAP1 = u_nr$layout[,1], UMAP2 = u_nr$layout[,2], Score = best_NR$Value, Seed = best_NR$Seed, Stage = "NREM")

u_w <- umap::umap(best_W[, c(4,5,9,10)])
u_w <- data.frame(UMAP1 = u_w$layout[,1], UMAP2 = u_w$layout[,2], Score = best_W$Value, Seed = best_W$Seed, Stage = "Wake")

write.csv(rbind(u_nr, u_w), paste0("data/figure/", script_prefix, "_parameter_umap.csv"))

