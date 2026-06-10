library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(data.table)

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

# weight is zero for DC component
BO_res_list <- BO_oscillation_spectra_v2(Stage = "N2", total_n = 1200, max_dur = 300,
                                         prob_peak_delta = c(0.001, 0.799),
                                         prob_mid_delta = c(0.001, 0.799),
                                         prob_trough = c(0.8, 0.999),
                                         slope = c(0.001, 2))

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_N2_sigma_simulated_bayesian_optimization_v2.rds"))


infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)

NR_sigma_100 <- do.call(rbind, lapply(split(infraslow_df, paste0(infraslow_df$data.ID, "_", infraslow_df$Episode)), function(x) {
  signal <- scale(matrix(t(x[, 1:10]), ncol = 1))[,1]
  signal_df <- as.data.frame(t(sapply(1 : (nrow(x) - 10 + 1), function(i) signal[((i-1)*10+1):(i*10 + 90)])))
  signal_df$data.ID <- unique(x$data.ID)
  signal_df$episode <- unique(x$Episode)
  signal_df
}))
NR_sigma_100$Type <- "Observed"

BO_N2_v2 <- readRDS(paste0("data/processed/", script_prefix, "_N2_sigma_simulated_bayesian_optimization_v2.rds"))

duration_df <- read.csv(paste0("data/figure/", script_prefix, "_N2_duration_distribution_v2.csv"))
target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_N2_sigma_frequency.csv"))
reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)
Weight[1] <- 1e-6
Weight <- Weight / sum(Weight)

out_df <- data.frame()

for (seed_n in names(BO_N2_v2)) {
  print(seed_n)
  for (iter in 1 : 10) {
    param <- BO_N2_v2[[seed_n]][["Best_Par"]]
    simu_list <- list()
    fft_list <- list()
    comb <- data.frame(
      Tim = duration_df$Duration[duration_df$Type == "Simulated"],
      seed = (1 : 1200) + 1200 * (iter - 1)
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
      f <- FFT(res_df$y_obs) / nrow(res_df)
      Hz <- seq(0.5, length(f), 1) / diff(range(res_df$Time))
      keep <- Hz < 0.1

      fft_list[[i]] <- data.frame(Tim = Tim, seed = seed, Hz = Hz[keep], Power = f[keep])
      res_df$Group <- i
      simu_list[[i]] <- res_df
    }

    # KL divergence for frequency_df
    frequency_df <- do.call(rbind, fft_list)
    frequency_df <- frequency_df[, c("Hz", "Power")]
    frequency_df$Hz_bin <- seq(2.5, 100, 5)[cut(frequency_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)]

    kl_pq <- compute_kl_by_bin(reference_frequency %>% dplyr::select("Hz", "Power", "Hz_bin"), frequency_df, n_bins = 30, pseudocount = 1e-6)
    kl_qp <- compute_kl_by_bin(frequency_df, reference_frequency %>% dplyr::select("Hz", "Power", "Hz_bin"), n_bins = 30, pseudocount = 1e-6)
    kl_pq$KL_QP <- kl_qp$KL_PQ
    kl_pq$sKL <- (kl_pq$KL_PQ + kl_pq$KL_QP) / 2
    KL_score <- sum(kl_pq$sKL * Weight)


    simu_df <- do.call(rbind, simu_list)
    simu_sigma_100 <- do.call(rbind, lapply(split(simu_df, simu_df$Group), function(x) {
      signal <- scale(x$y_obs)[,1]
      signal_df <- as.data.frame(t(sapply(1 : (nrow(x) / 10 - 10 + 1), function(i) signal[((i-1)*10+1):(i*10 + 90)])))
      signal_df$data.ID <- ceiling(unique(x$Group) / 120)
      signal_df$episode <- unique(x$Group)
      signal_df
    }))
    simu_sigma_100$Type <- "Simulated"

    df <- rbind(NR_sigma_100, simu_sigma_100)

    set.seed(42)
    k <- kmeans(df[,1:100], centers = 20, iter.max = 100)

    df$Cluster <- k$cluster

    ratio_theory <- (sum(df$Type == "Observed") + 1e-12) / (sum(df$Type == "Simulated") + 1e-12)
    df_ratio <- df %>%
      count(Cluster, Type) %>%
      tidyr::pivot_wider(
        names_from = Type,
        values_from = n,
        values_fill = 0
      ) %>%
      mutate(ratio = (Observed + 1e-12) / (Simulated + 1e-12))

    km_score <- mean(abs(log2(df_ratio$ratio) - log2(ratio_theory)))

    out_df <- rbind(out_df, data.frame(seed = seed_n, KL = KL_score, km = km_score, Iteration = iter, Type = "Obs vs Sim"))
  }
  
  # check null
  reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin", "data.ID", "episode")
  reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)]
  
  reference_frequency$key <- paste0(reference_frequency$data.ID, "_", reference_frequency$episode)
  idx_by_key <- split(seq_len(nrow(reference_frequency)), reference_frequency$key)
  keys <- names(idx_by_key)
  
  set.seed(as.numeric(strsplit(seed_n, "_")[[1]][2]))
  g1_keys <- keys
  g2_keys <- sample(keys, 1200, replace = TRUE)
  g1_idx <- unlist(idx_by_key[g1_keys], use.names = FALSE)
  g2_idx <- unlist(idx_by_key[g2_keys], use.names = FALSE)
  
  kl_pq <- compute_kl_by_bin(reference_frequency[g1_idx, 1:3], reference_frequency[g2_idx, 1:3], 
                             n_bins = 30, pseudocount = 1e-6)
  kl_qp <- compute_kl_by_bin(reference_frequency[g2_idx, 1:3], reference_frequency[g1_idx, 1:3], 
                             n_bins = 30, pseudocount = 1e-6)
  kl_pq$KL_QP <- kl_qp$KL_PQ
  kl_pq$sKL <- (kl_pq$KL_PQ + kl_pq$KL_QP) / 2
  KL_score <- sum(kl_pq$sKL * Weight)
  
  df <- NR_sigma_100
  df$key <- paste0(df$data.ID, "_", df$episode)
  idx_by_key <- split(seq_len(nrow(df)), df$key)
  g1_idx <- unlist(idx_by_key[g1_keys], use.names = FALSE)
  g2_idx <- unlist(idx_by_key[g2_keys], use.names = FALSE)
  df <- rbind(df[g1_idx, ], df[g2_idx, ])
  df$Type <- rep(c("Observed", "Simulated"), c(length(g1_idx), length(g2_idx)))
  set.seed(as.numeric(strsplit(seed_n, "_")[[1]][2]))
  k <- kmeans(df[,1:100], centers = 20, iter.max = 100)
  
  df$Cluster <- k$cluster
  
  ratio_theory <- (sum(df$Type == "Observed") + 1e-12) / (sum(df$Type == "Simulated") + 1e-12)
  df_ratio <- df %>%
    count(Cluster, Type) %>%
    tidyr::pivot_wider(
      names_from = Type,
      values_from = n,
      values_fill = 0
    ) %>%
    mutate(ratio = (Observed + 1e-12) / (Simulated + 1e-12))
  
  km_score <- mean(abs(log2(df_ratio$ratio) - log2(ratio_theory)))
  out_df <- rbind(out_df, data.frame(seed = seed_n, KL = KL_score, km = km_score, Iteration = iter, Type = "Obs vs Obs"))
}

write.csv(out_df, paste0("data/processed/", script_prefix, "_KL_km.csv"))
out_df <- read.csv(paste0("data/processed/", script_prefix, "_KL_km.csv"))

out_df_sum_obs <- out_df %>% dplyr::filter(Type == "Obs vs Obs") %>% summarise(Type = "Obs vs Obs", seed = "seed_1-50", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum_sim <- out_df %>% dplyr::filter(Type != "Obs vs Obs") %>% group_by(Type, seed) %>%summarise(sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum <- rbind(out_df_sum_obs, out_df_sum_sim)
out_sum_pf <- pareto_front_min(out_df_sum_sim, KL, km)

write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_KL_km_pareto_summary.csv"))
write.csv(out_sum_pf, paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))
out_sum_pf <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))


# ggplot(mapping = aes(KL, km)) +
#   geom_point(data = dplyr::filter(out_sum_pf, !pareto), alpha = 0.35) +
#   geom_point(aes(color = seed), dplyr::filter(out_sum_pf, pareto), size = 2.5) +
#   geom_step(
#     data = dplyr::filter(out_sum_pf, pareto) %>% arrange(KL, km),
#     aes(KL, km),
#     inherit.aes = FALSE
#   )
# 
# ggplot(subset(out_df_sum, seed %in% c("seed_1-50", out_sum_pf$seed[out_sum_pf$pareto])), 
#        aes(KL, km, color = seed)) + 
#   geom_point() +
#   geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km)) +
#   geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL))



BO_NR_sub <- as.data.frame(do.call(rbind, lapply(BO_N2_v2[c(6,8,33,42,44)], function(x) x[["Best_Par"]])))
BO_NR_sub$prob_trough <- inv_logit(BO_NR_sub$prob_trough)
BO_NR_sub$prob_peak <- BO_NR_sub$prob_trough - inv_logit(BO_NR_sub$prob_peak_delta)
BO_NR_sub$prob_mid <- BO_NR_sub$prob_trough - inv_logit(BO_NR_sub$prob_mid_delta)
BO_NR_sub$Seed <- c(6,8,33,42,44)

BO_NR_sub <- BO_NR_sub %>% pivot_longer(c(prob_trough, prob_mid, prob_peak, slope), names_to = "Parameter", values_to = "Value")

write.csv(BO_NR_sub, paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))







# prepare simulation dataset
# infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)

NR_sigma_100 <- do.call(rbind, lapply(split(infraslow_df, paste0(infraslow_df$data.ID, "_", infraslow_df$Episode)), function(x) {
  signal <- scale(matrix(t(x[, 1:10]), ncol = 1))[,1]
  signal_df <- as.data.frame(t(sapply(1 : (nrow(x) - 10 + 1), function(i) signal[((i-1)*10+1):(i*10 + 90)])))
  signal_df$data.ID <- unique(x$data.ID)
  signal_df$episode <- unique(x$Episode)
  signal_df
}))
NR_sigma_100$Type <- "Observed"

BO_N2_v2 <- readRDS(paste0("data/processed/", script_prefix, "_N2_sigma_simulated_bayesian_optimization_v2.rds"))

duration_df <- read.csv(paste0("data/figure/", script_prefix, "_N2_duration_distribution_v2.csv"))
target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_N2_sigma_frequency.csv"))
reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)
Weight[1] <- 1e-6
Weight <- Weight / sum(Weight)

out_df <- data.frame()

for (iter in 1 : 50) {
  print(iter)
  
  simu_list <- list()
  fft_list <- list()
  comb <- data.frame(
    Tim = duration_df$Duration[duration_df$Type == "Simulated"],
    seed = (1 : 1200) + 1200 * (iter - 1)
  )
  prob_peak_delta <- c(0.001, 0.799)
  prob_mid_delta <- c(0.001, 0.799)
  prob_trough <- c(0.8, 0.999)
  slope <- c(0.001, 2)
  
  set.seed(iter)
  
  prob_trough <- runif(1, prob_trough[1], prob_trough[2])
  prob_peak <- prob_trough - runif(1, prob_peak_delta[1], prob_peak_delta[2])
  prob_mid <- prob_trough - runif(1, prob_mid_delta[1], prob_mid_delta[2])
  slope <- runif(1, slope[1], slope[2])
  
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
    f <- FFT(res_df$y_obs) / nrow(res_df)
    Hz <- seq(0.5, length(f), 1) / diff(range(res_df$Time))
    keep <- Hz < 0.1
    
    fft_list[[i]] <- data.frame(Tim = Tim, seed = seed, Hz = Hz[keep], Power = f[keep])
    res_df$Group <- i
    simu_list[[i]] <- res_df
  }
  
  # KL divergence for frequency_df
  frequency_df <- do.call(rbind, fft_list)
  frequency_df <- frequency_df[, c("Hz", "Power")]
  frequency_df$Hz_bin <- seq(2.5, 100, 5)[cut(frequency_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)]
  
  kl_pq <- compute_kl_by_bin(reference_frequency %>% dplyr::select("Hz", "Power", "Hz_bin"), frequency_df, n_bins = 30, pseudocount = 1e-6)
  kl_qp <- compute_kl_by_bin(frequency_df, reference_frequency %>% dplyr::select("Hz", "Power", "Hz_bin"), n_bins = 30, pseudocount = 1e-6)
  kl_pq$KL_QP <- kl_qp$KL_PQ
  kl_pq$sKL <- (kl_pq$KL_PQ + kl_pq$KL_QP) / 2
  KL_score <- sum(kl_pq$sKL * Weight)
  
  
  simu_df <- do.call(rbind, simu_list)
  simu_sigma_100 <- do.call(rbind, lapply(split(simu_df, simu_df$Group), function(x) {
    signal <- scale(x$y_obs)[,1]
    signal_df <- as.data.frame(t(sapply(1 : (nrow(x) / 10 - 10 + 1), function(i) signal[((i-1)*10+1):(i*10 + 90)])))
    signal_df$data.ID <- ceiling(unique(x$Group) / 120)
    signal_df$episode <- unique(x$Group)
    signal_df
  }))
  simu_sigma_100$Type <- "Simulated"
  
  df <- rbind(NR_sigma_100, simu_sigma_100)
  
  set.seed(42)
  k <- kmeans(df[,1:100], centers = 20, iter.max = 100)
  
  df$Cluster <- k$cluster
  
  ratio_theory <- (sum(df$Type == "Observed") + 1e-12) / (sum(df$Type == "Simulated") + 1e-12)
  df_ratio <- df %>%
    count(Cluster, Type) %>%
    tidyr::pivot_wider(
      names_from = Type,
      values_from = n,
      values_fill = 0
    ) %>%
    mutate(ratio = (Observed + 1e-12) / (Simulated + 1e-12))
  
  km_score <- mean(abs(log2(df_ratio$ratio) - log2(ratio_theory)))
  
  out_df <- rbind(out_df, data.frame(seed = iter, KL = KL_score, km = km_score, Iteration = iter, Type = "Obs vs Sim null"))
}


out_df_ori <- read.csv(paste0("data/processed/", script_prefix, "_KL_km.csv"), row.names = 1)
out_df_new <- rbind(out_df_ori, out_df)
write.csv(out_df_new, paste0("data/processed/", script_prefix, "_KL_km_with_sim_null.csv"))

# out_df_sum_obs <- out_df_new %>% dplyr::filter(Type == "Obs vs Obs") %>% summarise(Type = "Obs vs Obs", seed = "seed_1-50", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
# out_df_sum_sim <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim") %>% group_by(Type, seed) %>%summarise(sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
# out_df_sum_sim_null <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim null") %>% summarise(Type = "Obs vs Sim null", seed = "seed_1-50", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
# out_df_sum <- rbind(out_df_sum_obs, out_df_sum_sim, out_df_sum_sim_null)
# 
# write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))



out_df_new <- read.csv(paste0("data/processed/", script_prefix, "_KL_km_with_sim_null.csv"))

out_df_sum_obs <- out_df_new %>% dplyr::filter(Type == "Obs vs Obs", seed %in% paste0("seed_", 1:10)) %>% 
  summarise(Type = "Obs vs Obs", seed = "seed_1-10", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum_sim <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim") %>% group_by(Type, seed) %>%summarise(sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum_sim_null <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim null", seed < 11) %>% 
  summarise(Type = "Obs vs Sim null", seed = "seed_1-10", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum <- rbind(out_df_sum_obs, out_df_sum_sim, out_df_sum_sim_null)

write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))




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



l1 <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary_seed_6.rds"))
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




param <- BO_N2_v2[["seed_6"]][["Best_Par"]]
out_df_loess <- data.frame()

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
  
  smooth_simu_df <- simu_df %>% group_by(Group) %>% 
    mutate(Smooth = my_loess(y_obs, span_sec = 10), Event_pred = hilbert_phase_custom(Smooth), Phase_pred = hilbert_phase_custom(Smooth, T))
  smooth_simu_df$Group <- NULL
  cm_df <- smooth_simu_df %>%
    count(Event_true, Event_pred) %>%
    pivot_wider(
      names_from  = Event_pred,
      values_from = n,
      values_fill = 0
    ) %>%
    arrange(Event_true) %>% pivot_longer(!Event_true, names_to = "Event_pred", values_to = "Count")
  cm_df$Ratio <- cm_df$Count / sum(cm_df$Count)
  cm_df$Type <- "Original"
  cm_df$Group <- k
  
  out_df_loess <- rbind(out_df_loess, cm_df)
  
  smooth_simu_df <- simu_df %>% group_by(Group) %>% 
    mutate(Smooth = my_loess(y_obs, span_sec = 8), Event_pred = hilbert_phase_custom(Smooth), Phase_pred = hilbert_phase_custom(Smooth, T))
  smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
  smooth_simu_df_fixed$Group <- NULL
  cm_df <- smooth_simu_df_fixed %>%
    count(Event_true, Event_pred) %>%
    pivot_wider(
      names_from  = Event_pred,
      values_from = n,
      values_fill = 0
    ) %>%
    arrange(Event_true) %>% pivot_longer(!Event_true, names_to = "Event_pred", values_to = "Count")
  cm_df$Ratio <- cm_df$Count / sum(cm_df$Count)
  cm_df$Type <- "Fixed"
  cm_df$Group <- k
  out_df_loess <- rbind(out_df_loess, cm_df)
}

write.csv(out_df_loess, paste0("data/processed/", script_prefix, "_loess_confusion_matrix_seed_6.csv"))

out_df_loess$Group <- NULL
out_df_loess_sum <- out_df_loess %>% group_by(Event_pred, Event_true, Type) %>% summarise(mean = mean(Ratio), sd = sd(Ratio))
write.csv(out_df_loess_sum, paste0("data/figure/", script_prefix, "_loess_confusion_matrix_seed_6.csv"))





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

