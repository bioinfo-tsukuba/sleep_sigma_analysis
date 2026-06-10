library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
# install.packages('depmixS4') # 1.5-1
library(depmixS4)
library(dplyr)
library(future.apply)

library(data.table)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))

BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
duration_df <- read.csv(paste0("data/figure/s2_2_N2_duration_distribution_v2.csv"))


param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2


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


calc_metrics_both <- function(smooth_simu_df, extra_cols = list()) {
  smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
  
  smooth_simu_df$Group <- NULL
  smooth_simu_df_fixed$Group <- NULL
  
  metric_original <- lapply(split(smooth_simu_df, smooth_simu_df$Seed_group), get_metrics)
  metric_fixed <- lapply(split(smooth_simu_df_fixed, smooth_simu_df_fixed$Seed_group), get_metrics)
  
  df_original <- data.frame(
    Value = unlist(metric_original),
    Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
    Seed_group = rep(1:10, 4),
    Type = "Original"
  )
  
  df_fixed <- data.frame(
    Value = unlist(metric_fixed),
    Metric = rep(c("Precision", "Recall", "F1", "Accuracy"), 10),
    Seed_group = rep(1:10, 4),
    Type = "Fixed"
  )
  
  out <- bind_rows(df_original, df_fixed)
  
  for (nm in names(extra_cols)) {
    out[[nm]] <- extra_cols[[nm]]
  }
  
  out
}


n_workers <- 10
plan(multisession, workers = n_workers)




ifft_params <- expand.grid(l = seq(0.001, 0.01, 0.001), h = seq(0.1, 0.3, 0.01))

out_df_ifft_list <- future_lapply(seq_len(nrow(ifft_params)), function(i) {
  l <- ifft_params$l[i]
  h <- ifft_params$h[i]
  
  message("iFFT low = ", l, ", iFFT high = ", h)
  
  smooth_simu_df <- simu_df %>%
    group_by(Group) %>%
    mutate(Smooth = my_iFFT(y_obs, low = l, high = h), Event_pred = hilbert_phase_custom(Smooth)) %>%
    ungroup()
  
  calc_metrics_both(smooth_simu_df, extra_cols = list(high = h, low = l))
}, future.seed = TRUE)

out_df_ifft <- bind_rows(out_df_ifft_list)

out_df_ifft_summary <- out_df_ifft %>% group_by(Type, high, low, Metric) %>% summarise(mean = mean(Value), sd = sd(Value), .groups = "drop")


hmm_df_list <- future_lapply(1:10, function(i) {
  sink(tempfile())
  on.exit(sink())
  simu_df %>%
    dplyr::filter(Seed_group == i) %>%
    group_by(Group) %>%
    mutate(Event_pred = my_hmm(y_obs)) %>%
    ungroup()
}, future.seed = TRUE)

hmm_df <- bind_rows(hmm_df_list)

out_df_hmm <- calc_metrics_both(hmm_df, extra_cols = list(Method = "HMM"))

out_df_hmm_summary <- out_df_hmm %>% group_by(Type, Method, Metric) %>% summarise(mean = mean(Value), sd = sd(Value), .groups = "drop")



list <- readRDS(paste0("data/processed/s2_2b_simulated_sigma_metrics_seed_6.rds"))
list[["iFFT"]] <- out_df_ifft
list[["HMM"]] <- out_df_hmm

saveRDS(list, paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_seed_6.rds"))

list <- readRDS(paste0("data/processed/s2_2b_simulated_sigma_metrics_summary_seed_6.rds"))
list[["iFFT"]] <- out_df_ifft_summary
list[["HMM"]] <- out_df_hmm_summary

saveRDS(list, paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary_seed_6.rds"))



l <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_summary_seed_6.rds"))
d <- subset(l$iFFT, Type != "Fixed")
d <- rbind(subset(l$Loess, Span == 8 & Type == "Fixed")[,-2], subset(l$Loess, Span == 10 & Type != "Fixed")[,-2], 
           subset(l$Baseline, Type == "Fixed"), subset(l$Baseline, Type != "Fixed"),
           subset(l$Butter, Low == 0.001 & High == 0.22 & Type == "Fixed")[, -2:-3],
           subset(l$Butter, Low == 0.001 & High == 0.14 & Type != "Fixed")[, -2:-3],
           subset(l$iFFT, low == 0.001 & high == 0.22 & Type == "Fixed")[, -2:-3],
           subset(l$iFFT, low == 0.001 & high < 0.151 & high > 0.149 & Type != "Fixed")[, -2:-3],
           subset(l$MA, MW == 3 & Type == "Fixed")[,-2], subset(l$MA, MW == 3 & Type != "Fixed")[,-2],
           subset(l$Gauss, MW == 3 & sd_scale == 5 & Type == "Fixed")[, -2:-3],
           subset(l$Gauss, MW == 7 & sd_scale == 6 & Type != "Fixed")[, -2:-3],
           subset(l$SG, p == 11 & n == 23 & Type == "Fixed")[, -2:-3],subset(l$SG, p == 11 & n == 27 & Type != "Fixed")[, -2:-3],
           subset(l$Kalman, obs_sd == 0.75 & process_sd == 1.2 & Type == "Fixed")[, -2:-3],
           subset(l$Kalman, obs_sd == 1.25 & process_sd == 1 & Type != "Fixed")[, -2:-3],
           subset(l$HMM, Type == "Fixed")[,-2],
           subset(l$HMM, Type != "Fixed")[,-2])
d$Method <- rep(c("Loess", "Baseline", "Butter", "iFFT", "MA", "Gauss", "SG", "Kalman", "HMM"), each = 8)

write.csv(d, paste0("data/figure/", script_prefix, "_metric_summary.csv"))






param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

out_df <- data.frame()

# iFFT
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
  
  # Butter
  {
    smooth_simu_df <- simu_df %>% group_by(Group) %>%
      mutate(Smooth = my_butter(y_obs, high = 0.15, low = 0.001), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df$Group <- NULL
    cm_df <- smooth_simu_df %>% count(Event_true, Event_pred) %>% pivot_wider(names_from = Event_pred, values_from = n, values_fill = 0) %>%
      arrange(Event_true) %>% pivot_longer(!Event_true, names_to = "Event_pred", values_to = "Count")
    cm_df$Ratio <- cm_df$Count / sum(cm_df$Count)
    cm_df$Type <- "Original"
    cm_df$Group <- k
    cm_df$Method <- "iFFT"
    out_df <- rbind(out_df, cm_df)
    
    smooth_simu_df <- simu_df %>% group_by(Group) %>%
      mutate(Smooth = my_butter(y_obs, high = 0.22, low = 0.001), Event_pred = hilbert_phase_custom(Smooth))
    smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
    smooth_simu_df_fixed$Group <- NULL
    cm_df <- smooth_simu_df_fixed %>% count(Event_true, Event_pred) %>% pivot_wider(names_from = Event_pred, values_from = n, values_fill = 0) %>%
      arrange(Event_true) %>% pivot_longer(!Event_true, names_to = "Event_pred", values_to = "Count")
    cm_df$Ratio <- cm_df$Count / sum(cm_df$Count)
    cm_df$Type <- "Fixed"
    cm_df$Group <- k
    cm_df$Method <- "iFFT"
    out_df <- rbind(out_df, cm_df)
  }
  
  
}

smooth_simu_df <- hmm_df
smooth_simu_df$Group <- NULL
cm_df <- smooth_simu_df %>% count(Seed_group, Event_true, Event_pred) %>% pivot_wider(names_from = Event_pred, values_from = n, values_fill = 0) %>%
  arrange(Event_true) %>% pivot_longer(c(Rise,Peak,Fall,Trough), names_to = "Event_pred", values_to = "Count") %>%
  group_by(Seed_group) %>% mutate(Ratio = Count / sum(Count))
cm_df$Type <- "Original"
cm_df$Group <- cm_df$Seed_group
cm_df$Method <- "HMM"
cm_df$Seed_group <- NULL
out_df <- rbind(out_df, cm_df)

smooth_simu_df <- hmm_df
smooth_simu_df_fixed <- fill_with_trough(smooth_simu_df)
smooth_simu_df_fixed$Group <- NULL
cm_df <- smooth_simu_df_fixed %>% count(Seed_group, Event_true, Event_pred) %>% pivot_wider(names_from = Event_pred, values_from = n, values_fill = 0) %>%
  arrange(Event_true) %>% pivot_longer(c(Rise,Peak,Fall,Trough), names_to = "Event_pred", values_to = "Count") %>%
  group_by(Seed_group) %>% mutate(Ratio = Count / sum(Count))
cm_df$Type <- "Fixed"
cm_df$Group <- cm_df$Seed_group
cm_df$Method <- "HMM"
cm_df$Seed_group <- NULL
out_df <- rbind(out_df, cm_df)

out_df_ori <- read.csv(paste0("data/processed/s2_2b_confusion_matrix_seed_6.csv"), row.names = 1)
out_df <- rbind(out_df, out_df_ori)
write.csv(out_df, paste0("data/processed/", script_prefix, "_confusion_matrix_seed_6.csv"))


out_df_sum <- out_df
out_df_sum$Group <- NULL
out_df_sum <- out_df %>% group_by(Method, Type, Event_true, Event_pred) %>%
  summarise(sd_Count = sd(Count), sd_Ratio = sd(Ratio), Count = mean(Count), Ratio = mean(Ratio))
write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_confusion_matrix_seed_6.csv"))




l <- readRDS(paste0("data/processed/", script_prefix, "_simulated_sigma_metrics_seed_6.rds"))
out_ls <- list()
for (n in c("Gauss", "Butter", "MA", "Loess")) {
  d <- l[[n]]
  d <- d %>% group_by(pick(1:(which(names(.) == "Value") - 1)), Metric, Type) %>%
    summarise(mean = mean(Value, na.rm = TRUE), sd = sd(Value, na.rm = TRUE), .groups = "drop")
  out_ls[[n]] <- d
}
for (n in c("SG", "Kalman", "iFFT")) {
  d <- l[[n]]
  d <- d %>% group_by(pick(5:6), Metric, Type) %>%
    summarise(mean = mean(Value, na.rm = TRUE), sd = sd(Value, na.rm = TRUE), .groups = "drop")
  out_ls[[n]] <- d
}

saveRDS(out_ls, paste0("data/figure/", script_prefix, "_simulated_sigma_metrics_seed_6.rds"))
