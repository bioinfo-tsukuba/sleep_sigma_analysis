library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(lme4)
library(emmeans)
library(glmmTMB)
library(ggeffects)
library(mediation)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


pred_real <- read.csv(paste0("data/figure/s2_4_N2_predicted_mean_phase_duration_with_age.csv"))
BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_44"]][["Best_Par"]]

out_list <- list()
pb <- txtProgressBar(min = 1, max = 101, style = 3)
for (seed in 1:101) {
  setTxtProgressBar(pb, seed)
  set.seed(seed)
  comb <- data.frame(
    Tim = 650, # close to median duration across subjects; 647 sec
    seed = sample(100000,900),
    data.ID = rep(1:100, each = 9),
    Age = rep(seq(-1,1,length.out=9), each = 100)
  )
  prob_trough <- inv_logit(param[["prob_trough"]])
  prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
  prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
  slope <- param[["slope"]]
  offset <- 0.2
  
  set.seed(seed)
  intercept <- 0.4 + runif(1, -0.1, 0.1)
  time_e <- 0.2 + runif(1,-0.05,0.05)
  age_e <- 0.1 + runif(1,-0.025,0.025)
  mix_e <- -0.28 + runif(1,-0.07,0.07)
  
  res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
    simulate_time_age_power_fluctuation(prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                                        slope = slope, offset = offset, comb_row = comb_row, phase = "Peak",
                                        intercept = 0.4, time_e = 0.2, age_e = 0.1, mix_e = -0.27)
  }))
  res_sum <- res %>% group_by(Phase, data.ID, Time_bin, Age) %>% summarise(Duration = mean(Duration), .groups = "drop")
  
  pred_list <- list()
  for (ph in unique(pred_real$Phase)) {
    df <- res_sum %>% filter(Phase == ph)
    model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID), data = df, family = gaussian())
    pr <- ggpredict(model, terms = c("Time_bin [1:7]", paste0("Age [", paste(seq(-1,1, length.out=17), collapse = ","), "]")))
    pr$Phase <- ph
    pr$Time_bin <- pr$x
    pr$Age <- as.numeric(as.character(pr$group))
    pred_list[[paste0("Phase_", ph)]] <- pr
  }
  
  pred_all <- bind_rows(pred_list)
  pred_all <- as.data.frame(pred_all)
  pred_all$predicted_obs <- pred_real$predicted
  
  df_wide_dur <- res_sum %>%
    dplyr::filter(Phase %in% c("Peak", "Trough")) %>%
    dplyr::select(data.ID, Time_bin, Age, Phase, Duration) %>%
    pivot_wider(names_from = Phase, values_from = Duration)
  
  sink(tempfile())
  df_dur <- suppressMessages(
    mediation_analysis(df_wide_dur)
  )
  sink()
  
  df_dur_sum <- df_dur %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                         Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()
  
  out_list[[paste0("seed_", seed)]] <- list(Mean_duration = res_sum, Predicted = pred_all, Mediation = df_dur_sum)
}
close(pb)


