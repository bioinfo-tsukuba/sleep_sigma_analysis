library(dplyr)
library(purrr)
library(tibble)

# install.packages("signal") # 1.8-1
library(signal)
# install.packages('depmixS4') # 1.5-1
library(depmixS4)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


# prepare simulation dataset
BO_NR <- readRDS(paste0("data/processed/s1_3_NR_sigma_simulated_bayesian_optimization.rds"))
duration_df <- read.csv(paste0("data/figure/s1_3_NREM_duration_distribution.csv"))

param <- BO_NR[["seed_46"]][["Best_Par"]]
simu_list <- list()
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
  res_df$Group <- i
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)
simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true), Phase_true = hilbert_phase_custom(y_true, return.phi = T))

simu_df %>% group_by(Group) %>% summarise(p = sum(Event == Event_true) / length(seed)) %>% summarise(mean = mean(p), sd = sd(p))


# using loess smoothing
out_df_loess <- data.frame()
for (span in seq(20, 50, 1)) {
  print(span)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% 
    mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df$Group <- NULL
  metric <- get_metrics(smooth_simu_df)
  out_df_loess <- rbind(out_df_loess, data.frame(Span = span, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
}

# using moving average
out_df_ma <- data.frame()
for (mw in seq(5, 25, 2)) {
  print(mw)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_ma(y_obs, mw = mw), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df$Group <- NULL
  metric <- get_metrics(smooth_simu_df)
  out_df_ma <- rbind(out_df_ma, data.frame(MW = mw, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
}

# using inverse gaussian smoothing
out_df_gauss <- data.frame()
for (mw in seq(5, 25, 2)) {
  print(mw)
  for (sd_scale in 1:6) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_gaussian(y_obs, mw = mw, sd_scale = sd_scale), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_gauss <- rbind(out_df_gauss, data.frame(mw = mw, sd_scale = sd_scale, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# using inverse FFT
out_df_ifft <- data.frame()
for (l in seq(0.01, 0.095, 0.005)) {
  print(l)
  for (h in seq(l + 0.005, 0.1, 0.005)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_iFFT(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_ifft <- rbind(out_df_ifft, data.frame(Low = l, High = h, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# using butter
out_df_butter <- data.frame()
for (l in seq(0.01, 0.095, 0.005)) {
  print(l)
  for (h in seq(l + 0.005, 0.1, 0.005)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_butter <- rbind(out_df_butter, data.frame(Low = l, High = h, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# using Savitzky–Golay filter
out_df_sg <- data.frame()
for (p in 2:5) {
  print(p)
  for (n in seq(11,35,2)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_sg(y_obs, n = n, p = p), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_sg <- rbind(out_df_sg, data.frame(p = p, n = n, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# kalman filter
out_df_kalman <- data.frame()
for (obs_sd in seq(0.1, 3, 0.1)) {
  print(obs_sd)
  for (process_sd in seq(0.1, 1, 0.05)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_kalman(y_obs, obs_sd = obs_sd, process_sd = process_sd), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_kalman <- rbind(out_df_kalman, data.frame(obs_sd = obs_sd, process_sd = process_sd, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

sink(tempfile())
hmm_df <- simu_df %>% group_by(Group) %>% mutate(Event_pred = my_hmm(y_obs))
sink()
hmm_df$Group <- NULL
out_df_hmm <- data.frame(Value = get_metrics(hmm_df), Metric = c("Precision", "Recall", "F1", "Accuracy"))


out_df_shuffle <- data.frame()
for (seed in 1 : 10) {
  set.seed(seed)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = sample(y_obs), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df$Group <- NULL
  metric <- get_metrics(smooth_simu_df)
  out_df_shuffle <- rbind(out_df_shuffle, data.frame(seed = seed, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
}

saveRDS(list(Gauss = out_df_gauss, Loess = out_df_loess, MA = out_df_ma, iFFT = out_df_ifft, Butter = out_df_butter, 
             SG = out_df_sg, Kalman = out_df_kalman, HMM = out_df_hmm, Shuffle = out_df_shuffle),
        paste0("data/processed/", script_prefix, "_simulated_sigma_metrics.rds"))

d <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics.rds"))

d_summary <- rbind(
  d$Loess %>% dplyr::filter(Span == 30) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Loess"),
  d$Gauss %>% dplyr::filter(mw == 17, sd_scale == 4) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Gauss"),
  d$MA %>% dplyr::filter(MW == 11) %>% dplyr::select(Metric, Value) %>% mutate(Method = "MA"),
  d$iFFT %>% dplyr::filter(Low == 0.01, High == 0.055) %>% dplyr::select(Metric, Value) %>% mutate(Method = "iFFT"),
  d$Butter %>% dplyr::filter(Low == 0.01, High == 0.055) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Butter"),
  d$SG %>% dplyr::filter(n == 25, p == 3) %>% dplyr::select(Metric, Value) %>% mutate(Method = "SG"),
  d$Kalman %>% dplyr::filter(round(obs_sd, 2) == 2.5, round(process_sd, 2) == 0.7) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Kalman"),
  d$HMM %>% dplyr::select(Metric, Value) %>% mutate(Method = "HMM"),
  d$Shuffle %>% group_by(Metric) %>% summarise(Value = mean(Value), Method = "Shuffle")
)
write.csv(d_summary, paste0("data/figure/", script_prefix, "_simulated_sigma_metrics_summary.csv"))


smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_loess(y_obs, span_sec = 30), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_loess <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Loess")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_gaussian(y_obs, mw = 17, sd_scale = 4), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_gauss <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Gauss")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_ma(y_obs, mw = 11), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_ma <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "MA")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_iFFT(y_obs, low = 0.01, high = 0.055), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_ifft <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "iFFT")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = 0.01, high = 0.055), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_butter <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Butter")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_sg(y_obs, n = 25, p = 3), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_sg <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "SG")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_kalman(y_obs, obs_sd = 2.5, process_sd = 0.7), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_kalman <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Kalman")
cm_hmm <- hmm_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "HMM")
cm_df <- rbind(cm_loess, cm_gauss, cm_ma, cm_ifft, cm_butter, cm_sg, cm_kalman, cm_hmm)

write.csv(cm_df, paste0("data/figure/", script_prefix, "_simulated_sigma_confusion_matrix.csv"))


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
write.csv(out_df, paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))

smooth_simu_df <- simu_df %>% dplyr::filter(Group == 1) %>% group_by(Group) %>% 
  mutate(Loess = my_loess(y_obs, span_sec = 30), Butter = my_butter(y_obs, low = 0.01, high = 0.055)) %>%
  pivot_longer(c(Loess, Butter), names_to = "Method", values_to = "Smooth")

write.csv(smooth_simu_df, paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))




# prepare simulation dataset
BO_W <- readRDS(paste0("data/processed/s1_3_W_sigma_simulated_bayesian_optimization.rds"))
duration_df <- read.csv(paste0("data/figure/s1_3_Wake_duration_distribution.csv"))

param <- BO_W[["seed_50"]][["Best_Par"]]
simu_list <- list()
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
  res_df$Group <- i
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)
simu_df <- simu_df %>% group_by(Group) %>% mutate(Event_true = hilbert_phase_custom(y_true))

simu_df %>% group_by(Group) %>% summarise(p = sum(Event == Event_true) / length(seed)) %>% summarise(mean = mean(p), sd = sd(p))


# using loess smoothing
out_df_loess <- data.frame()
for (span in seq(20, 50, 1)) {
  print(span)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_loess(y_obs, span_sec = span), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df$Group <- NULL
  metric <- get_metrics(smooth_simu_df)
  out_df_loess <- rbind(out_df_loess, data.frame(Span = span, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
}

# using moving average
out_df_ma <- data.frame()
for (mw in seq(5, 25, 2)) {
  print(mw)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_ma(y_obs, mw = mw), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df$Group <- NULL
  metric <- get_metrics(smooth_simu_df)
  out_df_ma <- rbind(out_df_ma, data.frame(MW = mw, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
}

# using inverse gaussian smoothing
out_df_gauss <- data.frame()
for (mw in seq(5, 25, 2)) {
  print(mw)
  for (sd_scale in 1:6) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_gaussian(y_obs, mw = mw, sd_scale = sd_scale), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_gauss <- rbind(out_df_gauss, data.frame(mw = mw, sd_scale = sd_scale, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# using inverse FFT
out_df_ifft <- data.frame()
for (l in seq(0.01, 0.095, 0.005)) {
  print(l)
  for (h in seq(l + 0.005, 0.1, 0.005)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_iFFT(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_ifft <- rbind(out_df_ifft, data.frame(Low = l, High = h, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# using butter
out_df_butter <- data.frame()
for (l in seq(0.01, 0.095, 0.005)) {
  print(l)
  for (h in seq(l + 0.005, 0.1, 0.005)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_butter <- rbind(out_df_butter, data.frame(Low = l, High = h, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# using Savitzky–Golay filter
out_df_sg <- data.frame()
for (p in 2:5) {
  print(p)
  for (n in seq(11,35,2)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_sg(y_obs, n = n, p = p), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_sg <- rbind(out_df_sg, data.frame(p = p, n = n, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

# kalman filter
out_df_kalman <- data.frame()
for (obs_sd in seq(0.1, 3, 0.1)) {
  print(obs_sd)
  for (process_sd in seq(0.1, 1, 0.05)) {
    smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_kalman(y_obs, obs_sd = obs_sd, process_sd = process_sd), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    metric <- get_metrics(smooth_simu_df)
    out_df_kalman <- rbind(out_df_kalman, data.frame(obs_sd = obs_sd, process_sd = process_sd, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
  }
}

sink(tempfile())
hmm_df <- simu_df %>% group_by(Group) %>% mutate(Event_pred = my_hmm(y_obs))
sink()
hmm_df$Group <- NULL
out_df_hmm <- data.frame(Value = get_metrics(hmm_df), Metric = c("Precision", "Recall", "F1", "Accuracy"))


out_df_shuffle <- data.frame()
for (seed in 1 : 10) {
  set.seed(seed)
  smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = sample(y_obs), Event_pred = hilbert_phase_custom(Smooth))
  smooth_simu_df$Group <- NULL
  metric <- get_metrics(smooth_simu_df)
  out_df_shuffle <- rbind(out_df_shuffle, data.frame(seed = seed, Value = metric, Metric = c("Precision", "Recall", "F1", "Accuracy")))
}

saveRDS(list(Gauss = out_df_gauss, Loess = out_df_loess, MA = out_df_ma, iFFT = out_df_ifft, Butter = out_df_butter, 
             SG = out_df_sg, Kalman = out_df_kalman, HMM = out_df_hmm, Shuffle = out_df_shuffle),
        paste0("data/processed/", script_prefix, "_Wake_simulated_sigma_metrics.rds"))

d <- readRDS(paste0("data/processed/", script_prefix, "_Wake_simulated_sigma_metrics.rds"))

d_summary <- rbind(
  d$Loess %>% dplyr::filter(Span == 21) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Loess"),
  d$Gauss %>% dplyr::filter(mw == 13, sd_scale == 5) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Gauss"),
  d$MA %>% dplyr::filter(MW == 7) %>% dplyr::select(Metric, Value) %>% mutate(Method = "MA"),
  d$iFFT %>% dplyr::filter(Low == 0.01, High == 0.07) %>% dplyr::select(Metric, Value) %>% mutate(Method = "iFFT"),
  d$Butter %>% dplyr::filter(Low == 0.01, High == 0.075) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Butter"),
  d$SG %>% dplyr::filter(n == 17, p == 3) %>% dplyr::select(Metric, Value) %>% mutate(Method = "SG"),
  d$Kalman %>% dplyr::filter(round(obs_sd, 2) == 1.9, round(process_sd, 2) == 0.8) %>% dplyr::select(Metric, Value) %>% mutate(Method = "Kalman"),
  d$HMM %>% dplyr::select(Metric, Value) %>% mutate(Method = "HMM"),
  d$Shuffle %>% group_by(Metric) %>% summarise(Value = mean(Value), Method = "Shuffle")
)
write.csv(d_summary, paste0("data/figure/", script_prefix, "_Wake_simulated_sigma_metrics_summary.csv"))


smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_loess(y_obs, span_sec = 21), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_loess <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Loess")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_gaussian(y_obs, mw = 13, sd_scale = 5), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_gauss <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Gauss")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_ma(y_obs, mw = 7), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_ma <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "MA")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_iFFT(y_obs, low = 0.01, high = 0.07), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_ifft <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "iFFT")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_butter(y_obs, low = 0.01, high = 0.075), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_butter <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Butter")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_sg(y_obs, n = 17, p = 3), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_sg <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "SG")
smooth_simu_df <- simu_df %>% group_by(Group) %>% mutate(Smooth = my_kalman(y_obs, obs_sd = 1.9, process_sd = 0.8), Event_pred = hilbert_phase_custom(Smooth))
smooth_simu_df$Group <- NULL
cm_kalman <- smooth_simu_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "Kalman")
cm_hmm <- hmm_df %>% count(Event_true, Event_pred) %>% mutate(p = n / sum(n), Method = "HMM")
cm_df <- rbind(cm_loess, cm_gauss, cm_ma, cm_ifft, cm_butter, cm_sg, cm_kalman, cm_hmm)

write.csv(cm_df, paste0("data/figure/", script_prefix, "_Wake_simulated_sigma_confusion_matrix.csv"))
