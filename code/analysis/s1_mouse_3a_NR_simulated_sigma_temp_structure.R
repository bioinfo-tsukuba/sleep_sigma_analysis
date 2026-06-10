library(dplyr)
library(purrr)
library(tibble)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


# prepare simulation dataset
NR_sigma <- read.csv("data/processed/s1_3_NR_sigma.csv")

NR_sigma_100 <- do.call(rbind, lapply(split(NR_sigma, paste0(NR_sigma$data.ID, "_", NR_sigma$episode)), function(x) {
  signal <- scale(matrix(t(x[, 1:10]), ncol = 1))[,1]
  signal_df <- as.data.frame(t(sapply(1 : (nrow(x) - 10 + 1), function(i) signal[((i-1)*10+1):(i*10 + 90)])))
  signal_df$data.ID <- unique(x$data.ID)
  signal_df$episode <- unique(x$episode)
  signal_df
}))
NR_sigma_100$Type <- "Observed"


BO_NR <- readRDS(paste0("data/processed/s1_3_NR_sigma_simulated_bayesian_optimization.rds"))
duration_df <- read.csv(paste0("data/figure/s1_3_NREM_duration_distribution.csv"))

target_range_oscillation <- read.csv("data/processed/s1_3_NR_sigma_frequency.csv")
reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)

bests <- unlist(lapply(BO_NR, function(x) x[["Best_Value"]]))
best_seed <- rank(-bests)

out_df <- data.frame()

for (seed_n in names(best_seed)) {
  print(seed_n)
  for (iter in 1 : 10) {
    param <- BO_NR[[seed_n]][["Best_Par"]]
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


# ggplot(mapping = aes(KL, km)) +
#   geom_point(data = dplyr::filter(out_sum_pf, !pareto), alpha = 0.35) +
#   geom_point(aes(color = seed), dplyr::filter(out_sum_pf, pareto), size = 2.5) +
#   geom_step(
#     data = dplyr::filter(out_sum_pf, pareto) %>% arrange(KL, km),
#     aes(KL, km),
#     inherit.aes = FALSE
#   )
# 
# 
# ggplot(subset(out_df_sum, seed %in% c("seed_1-50", out_sum_pf$seed[out_sum_pf$pareto])), 
#        aes(KL, km, color = seed)) + 
#   geom_point() +
#   geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km)) +
#   geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL))




BO_NR_sub <- as.data.frame(do.call(rbind, lapply(BO_NR[c(11,29,37,48,50)], function(x) x[["Best_Par"]])))
BO_NR_sub$prob_trough <- inv_logit(BO_NR_sub$prob_trough)
BO_NR_sub$prob_peak <- BO_NR_sub$prob_trough - inv_logit(BO_NR_sub$prob_peak_delta)
BO_NR_sub$prob_mid <- BO_NR_sub$prob_trough - inv_logit(BO_NR_sub$prob_mid_delta)
BO_NR_sub$Seed <- c(11,29,37,48,50)

BO_NR_sub <- BO_NR_sub %>% pivot_longer(c(prob_trough, prob_mid, prob_peak, slope), names_to = "Parameter", values_to = "Value")

write.csv(BO_NR_sub, paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))




# prepare simulation dataset
# NR_sigma <- read.csv("data/processed/s1_3_NR_sigma.csv")

NR_sigma_100 <- do.call(rbind, lapply(split(NR_sigma, paste0(NR_sigma$data.ID, "_", NR_sigma$episode)), function(x) {
  signal <- scale(matrix(t(x[, 1:10]), ncol = 1))[,1]
  signal_df <- as.data.frame(t(sapply(1 : (nrow(x) - 10 + 1), function(i) signal[((i-1)*10+1):(i*10 + 90)])))
  signal_df$data.ID <- unique(x$data.ID)
  signal_df$episode <- unique(x$episode)
  signal_df
}))
NR_sigma_100$Type <- "Observed"


BO_NR <- readRDS(paste0("data/processed/s1_3_NR_sigma_simulated_bayesian_optimization.rds"))
duration_df <- read.csv(paste0("data/figure/s1_3_NREM_duration_distribution.csv"))

target_range_oscillation <- read.csv("data/processed/s1_3_NR_sigma_frequency.csv")
reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)

bests <- unlist(lapply(BO_NR, function(x) x[["Best_Value"]]))
best_seed <- rank(-bests)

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


out_df_new <- read.csv(paste0("data/processed/", script_prefix, "_KL_km_with_sim_null.csv"))

# out_df_sum_obs <- out_df_new %>% dplyr::filter(Type == "Obs vs Obs") %>% summarise(Type = "Obs vs Obs", seed = "seed_1-50", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
# out_df_sum_sim <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim") %>% group_by(Type, seed) %>%summarise(sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
# out_df_sum_sim_null <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim null") %>% summarise(Type = "Obs vs Sim null", seed = "seed_1-50", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
# out_df_sum <- rbind(out_df_sum_obs, out_df_sum_sim, out_df_sum_sim_null)
# 
# write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))
# 


out_df_sum_obs <- out_df_new %>% dplyr::filter(Type == "Obs vs Obs", seed %in% paste0("seed_", 1:10)) %>% 
  summarise(Type = "Obs vs Obs", seed = "seed_1-10", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum_sim <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim") %>% group_by(Type, seed) %>%summarise(sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum_sim_null <- out_df_new %>% dplyr::filter(Type == "Obs vs Sim null", seed < 11) %>% 
  summarise(Type = "Obs vs Sim null", seed = "seed_1-10", sd_KL = sd(KL), KL = mean(KL), sd_km = sd(km), km = mean(km))
out_df_sum <- rbind(out_df_sum_obs, out_df_sum_sim, out_df_sum_sim_null)

write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))
