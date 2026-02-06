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

out_df <- data.frame()

for (SEED in c(11,29,37,48,50)) {
  print(SEED)
  
  param <- BO_NR[[paste0("seed_", SEED)]][["Best_Par"]]
  
  for (k in 1: 10) {
    simu_list <- list()
    comb <- data.frame(
      Tim = duration_df$Duration[duration_df$Type == "Simulated"],
      seed = (1:1200) + (k - 1) * 1200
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
    
    for (span in 34) {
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
    for (l in 0.01) {
      for (h in 0.05) {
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
        out_df <- rbind(out_df, data.frame(Group = k, Value = c(metric, mean(smooth_simu_df$abs_dphi)), 
                                           Metric = c("Precision", "Recall", "F1", "Accuracy", "Delta phi"), 
                                           Type = "Butter", seed = SEED))
      }
    }
    smooth_simu_df <- simu_df %>% group_by(Group) %>% 
      mutate(Event_pred = hilbert_phase_custom(y_obs), Phase_pred = hilbert_phase_custom(y_obs, T))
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
                                       Type = "Bseline", seed = SEED))
  }
}


write.csv(out_df, paste0("data/figure/", script_prefix, "_loess_vs_butter_vs_baseline.csv"))
out_df_sum <- out_df %>% group_by(seed, Metric, Type) %>% summarise(mean = mean(Value), sd = sd(Value))
write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_loess_vs_butter_vs_baseline_summary.csv"))

