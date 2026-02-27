library(dplyr)
library(purrr)
library(tibble)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


# test analytical method artifact using simulated data
# prepare simulation dataset
BO_NR <- readRDS(paste0("data/processed/s1_3_NR_sigma_simulated_bayesian_optimization.rds"))
duration_df <- read.csv(paste0("data/figure/s1_3_NREM_duration_distribution.csv"))

param <- BO_NR[["seed_29"]][["Best_Par"]]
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
  res_df <- simulate_power_fluctuation_v2(prob_peak = prob_peak,
                                          prob_mid = prob_mid,
                                          prob_trough = prob_trough,
                                          slope = slope,
                                          offset = 0.2,
                                          Tim = Tim)
  res_df$Group <- i
  res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
  res_df$Group <- i
  res_df$Smooth <- my_loess(res_df$y_obs, span_sec = 34)
  res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)
write.csv(simu_df, paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))

