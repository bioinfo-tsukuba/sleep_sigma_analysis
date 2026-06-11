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


# prepare simulation dataset
infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)

NR_sigma_100 <- do.call(rbind, lapply(split(infraslow_df, paste0(infraslow_df$data.ID, "_", infraslow_df$Episode)), function(x) {
  signal <- scale(matrix(t(x[, 1:10]), ncol = 1))[,1]
  signal_df <- as.data.frame(t(sapply(1 : (nrow(x) - 10 + 1), function(i) signal[((i-1)*10+1):(i*10 + 90)])))
  signal_df$data.ID <- unique(x$data.ID)
  signal_df$episode <- unique(x$Episode)
  signal_df
}))
NR_sigma_100$Type <- "Observed"

BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))

duration_df <- read.csv(paste0("data/figure/s2_2_N2_duration_distribution_v2.csv"))
target_range_oscillation <- read.csv(paste0("data/processed/s2_2_N2_sigma_frequency.csv"))
reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)
Weight[1] <- 1e-6
Weight <- Weight / sum(Weight)

out_df <- data.frame()

for (iter in 1 : 10) {
  print(iter)
  
  simu_list <- list()
  fft_list <- list()
  comb <- data.frame(
    Tim = duration_df$Duration[duration_df$Type == "Simulated"],
    seed = (1 : 1200) + 1200 * (iter - 1)
  )
  
  prob_peak_delta_ <- c(0.001, 0.799)
  prob_mid_delta_ <- c(0.001, 0.799)
  prob_trough_ <- c(0.8, 0.999)
  slope_ <- c(0.001, 2)
  
  for (i in 1 : nrow(comb)) {
    
    prob_trough <- runif(1, prob_trough_[1], prob_trough_[2])
    prob_peak <- prob_trough - runif(1, prob_peak_delta_[1], prob_peak_delta_[2])
    prob_mid <- prob_trough - runif(1, prob_mid_delta_[1], prob_mid_delta_[2])
    slope <- runif(1, slope_[1], slope_[2])
    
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
  df <- df[sample(nrow(df), 10000), ]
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


out_df_ori <- read.csv(paste0("data/processed/s2_2_KL_km.csv"), row.names = 1)
out_df_new <- rbind(out_df_ori, out_df)
write.csv(out_df_new, paste0("data/processed/", script_prefix, "_KL_km_with_sim_null.csv"))

out_df_new <- read.csv(paste0("data/processed/", script_prefix, "_KL_km_with_sim_null.csv"))

out_df_sum_obs <- out_df_new %>% dplyr::filter(Type == "Obs vs Obs", seed %in% paste0("seed_", 1:10)) %>% 
  summarise(Type = "Obs vs Obs", seed = "seed_1-10", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum_sim <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim") %>% group_by(Type, seed) %>%summarise(sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum_sim_null <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim null", seed < 11) %>% 
  summarise(Type = "Obs vs Sim null", seed = "seed_1-10", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum <- rbind(out_df_sum_obs, out_df_sum_sim, out_df_sum_sim_null)

write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))



