library(dplyr)
library(purrr)
library(tibble)

# install.packages("rBayesianOptimization") # ver 1.2.1
library(rBayesianOptimization)

# not necessary for analysis
library(fields)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")
# frequency range, e.g., 10 ~ 11 Hz, 11 ~ 12 Hz, ..., 14 ~ 15 Hz → 11:15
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
target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_NR_sigma_frequency.csv"))
Time_seq <- as.numeric(table(paste0(target_range_oscillation$data.ID, "_", target_range_oscillation$episode)))
duration_df <- data.frame(Stage = "NREM", Type = "Observed", Duration = Time_seq * 10)
set.seed(42)
Time_seq <- c(Time_seq, sample(Time_seq, 1200 - length(Time_seq))) * 10
duration_df <- rbind(duration_df, data.frame(Stage = "NREM", Type = "Simulated", Duration = Time_seq))
write.csv(duration_df, paste0("data/figure/", script_prefix, "_NREM_duration_distribution.csv"))

reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = mean(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)

objective_fun <- function(prob, prob_trough, offset, slope) {
  res <- explore_parameter_field(
    reference_frequency,
    offset = offset, 
    prob = inv_logit(prob),
    prob_trough = inv_logit(prob_trough),
    slope = slope,
    Tim_seq = Time_seq
  )
  score <- sum(res$sKL * Weight)
  
  list(Score = -score, Pred = score)
}
B <- list(
  prob        = c(logit(0.5),  logit(0.999)),
  prob_trough = c(logit(0.8),  logit(0.999)),
  offset = c(0.01, 2),
  slope = c(0.01, 2) 
)
BO_res_list <- list()
for (seed in 1:50) {
  print(seed)
  set.seed(seed)
  init_grid <- data.frame(
    prob        = logit(runif(20, 0.5, 0.999)),
    prob_trough = logit(runif(20, 0.8, 0.999)),
    offset  = runif(20, 0.01, 2),
    slope  = runif(20, 0.01, 2)
  )
  set.seed(seed)
  BO_res <- BayesianOptimization(
    FUN = objective_fun,
    bounds = B,
    init_grid_dt = init_grid,
    n_iter = 30,
    acq = "ucb", kappa = 1.5
  )
  BO_res_list[[paste0("seed_", seed)]] <- BO_res
}

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_NR_sigma_simulated_bayesian_optimization.rds"))



# for Wake
# exploration of good parameters to replicate original
target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_W_sigma_frequency.csv"))
Time_seq <- as.numeric(table(paste0(target_range_oscillation$data.ID, "_", target_range_oscillation$episode)))
duration_df <- data.frame(Stage = "Wake", Type = "Observed", Duration = Time_seq * 10)
Time_seq <- Time_seq[Time_seq < 600]
set.seed(42)
Time_seq <- c(Time_seq, sample(Time_seq, 250 - length(Time_seq))) * 10
duration_df <- rbind(duration_df, data.frame(Stage = "Wake", Type = "Simulated", Duration = Time_seq))
write.csv(duration_df, paste0("data/figure/", script_prefix, "_Wake_duration_distribution.csv"))

reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = mean(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)

objective_fun <- function(prob, prob_trough, offset, slope) {
  res <- explore_parameter_field(
    reference_frequency,
    offset = offset, 
    prob = inv_logit(prob),
    prob_trough = inv_logit(prob_trough),
    slope = slope,
    Tim_seq = Time_seq
  )
  score <- sum(res$sKL * Weight)
  
  list(Score = -score, Pred = score)
}
B <- list(
  prob        = c(logit(0.5),  logit(0.999)),
  prob_trough = c(logit(0.8),  logit(0.999)),
  offset = c(0.01, 2),
  slope = c(0.01, 2) 
)
BO_res_list <- list()
for (seed in 1:50) {
  print(seed)
  set.seed(seed)
  init_grid <- data.frame(
    prob        = logit(runif(20, 0.5, 0.999)),
    prob_trough = logit(runif(20, 0.8, 0.999)),
    offset  = runif(20, 0.01, 2),
    slope  = runif(20, 0.01, 2)
  )
  set.seed(seed)
  BO_res <- BayesianOptimization(
    FUN = objective_fun,
    bounds = B,
    init_grid_dt = init_grid,
    n_iter = 30,
    acq = "ucb", kappa = 0.5
  )
  BO_res_list[[paste0("seed_", seed)]] <- BO_res
}

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_W_sigma_simulated_bayesian_optimization.rds"))


BO_NR <- readRDS(paste0("data/processed/", script_prefix, "_NR_sigma_simulated_bayesian_optimization.rds"))
BO_W <- readRDS(paste0("data/processed/", script_prefix, "_W_sigma_simulated_bayesian_optimization.rds"))
best_NR <- do.call(rbind, lapply(BO_NR, function(x) cbind(x$History, t(x$Pred[1,]))))
colnames(best_NR)[7] <- "KL_freq"
best_NR$Seed <- rep(1:50, each = 50)
best_NR_sub <- best_NR %>% group_by(Seed) %>% dplyr::filter(rank(-Value) < 6)
best_NR_sub$prob <- inv_logit(best_NR_sub$prob)
best_NR_sub$prob_trough <- inv_logit(best_NR_sub$prob_trough)
best_NR_sub$Stage <- "NREM"

best_W <- do.call(rbind, lapply(BO_W, function(x) cbind(x$History, t(x$Pred[1,]))))
colnames(best_W)[7] <- "KL_freq"
best_W$Seed <- rep(1:50, each = 50)
best_W_sub <- best_W %>% group_by(Seed) %>% dplyr::filter(rank(-Value) < 6)
best_W_sub$prob <- inv_logit(best_W_sub$prob)
best_W_sub$prob_trough <- inv_logit(best_W_sub$prob_trough)
best_W_sub$Stage <- "Wake"
best_sub <- rbind(best_W_sub, best_NR_sub)

write.csv(best_sub, paste0("data/figure/", script_prefix, "_NR_W_sigma_best_parameter.csv"))


param <- BO_NR[["seed_48"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/", script_prefix, "_NREM_duration_distribution.csv"))
comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:1200
)
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation(prob = inv_logit(param["prob"]),
                                       prob_trough = inv_logit(param["prob_trough"]),
                                       slope = param["slope"],
                                       offset = param["offset"],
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



param <- BO_W[["seed_48"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/", script_prefix, "_Wake_duration_distribution.csv"))
comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:250
)
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation(prob = inv_logit(param["prob"]),
                                       prob_trough = inv_logit(param["prob_trough"]),
                                       slope = param["slope"],
                                       offset = param["offset"],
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



param <- BO_NR[["seed_48"]][["Best_Par"]]
set.seed(1)
example_simulated_signal <- simulate_power_fluctuation(prob = inv_logit(param["prob"]),
                                                       prob_trough = inv_logit(param["prob_trough"]),
                                                       slope = param["slope"],
                                                       offset = param["offset"],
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



NR_hist <- do.call(rbind, lapply(BO_NR, function(x) x$History))
NR_hist <- as.data.frame(NR_hist)
NR_hist$prob <- inv_logit(NR_hist$prob)
NR_hist$prob_trough <- inv_logit(NR_hist$prob_trough)

tps_fit <- Tps(NR_hist[, c("prob","prob_trough")], NR_hist$Value, lambda = 0.001)
grid_x <- seq(0.5, 1, length=200)
grid_y <- seq(0.8, 1, length=200)
grid_prob <- expand.grid(x = grid_x, y = grid_y)
grid_prob$z <- predict(tps_fit, grid_prob)[, 1]
grid_prob$Type <- "Prob"

tps_fit <- Tps(NR_hist[, c("slope","offset")], NR_hist$Value, lambda = 0.001)
grid_x <- seq(0, 2, length=200)
grid_y <- seq(0, 2, length=200)
grid_sd <- expand.grid(x = grid_x, y = grid_y)
grid_sd$z <- predict(tps_fit, grid_sd)
grid_sd$Type <- "SD"
grid_df <- rbind(grid_prob, grid_sd)
grid_df$Stage <- "NREM"
example_history <- rbind(NR_hist[1218:1223, ], NR_hist[NR_hist$Value == max(NR_hist$Value), ])
example_history$Stage <- "NREM"

grid_df_NR <- grid_df
example_history_NR <- example_history


W_hist <- do.call(rbind, lapply(BO_W, function(x) x$History))
W_hist <- as.data.frame(W_hist)
W_hist$prob <- inv_logit(W_hist$prob)
W_hist$prob_trough <- inv_logit(W_hist$prob_trough)

tps_fit <- Tps(W_hist[, c("prob","prob_trough")], W_hist$Value, lambda = 0.001)
grid_x <- seq(0.5, 1, length=200)
grid_y <- seq(0.8, 1, length=200)
grid_prob <- expand.grid(x = grid_x, y = grid_y)
grid_prob$z <- predict(tps_fit, grid_prob)
grid_prob$Type <- "Prob"

tps_fit <- Tps(W_hist[, c("slope","offset")], W_hist$Value, lambda = 0.001)
grid_x <- seq(0, 2, length=200)
grid_y <- seq(0, 2, length=200)
grid_sd <- expand.grid(x = grid_x, y = grid_y)
grid_sd$z <- predict(tps_fit, grid_sd)
grid_sd$Type <- "SD"
grid_df <- rbind(grid_prob, grid_sd)
grid_df$Stage <- "Wake"
example_history <- rbind(W_hist[1218:1223, ], W_hist[W_hist$Value == max(W_hist$Value), ])
example_history$Stage <- "Wake"

grid_df_W <- grid_df
example_history_W <- example_history

grid_df <- rbind(grid_df_NR, grid_df_W)
example_history <- rbind(example_history_NR, example_history_W)

write.csv(grid_df, paste0("data/figure/", script_prefix, "_parameter_tps.csv"))
write.csv(example_history, paste0("data/figure/", script_prefix, "_BO_example_history.csv"))



