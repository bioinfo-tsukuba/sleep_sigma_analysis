library(dplyr)
library(data.table)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(lme4)
library(emmeans)
library(glmmTMB)
# install.packages("ggeffects")
library(ggeffects)
library(doParallel)
library(foreach)
library(mgcv)
library(rBayesianOptimization)
library(GPfit)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2


# create bootstrap empirical distribution of age, time, and interaction effect on peak and trough proportion


metadata <- read.csv("data/original/0_human_metadata_ver2.csv")

infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)
infraslow_df$Next[infraslow_df$Next %in% c("MT", "Unknown")] <- "W"
infraslow_df$Previous[infraslow_df$Previous %in% c("MT", "Unknown")] <- "W"

NR_sigma_ori <- infraslow_df[, -1:-10]
NR_sigma_ori <- NR_sigma_ori %>% group_by(data.ID, Episode) %>% summarise(Phase = paste(Phase, collapse = ""))
NR_sigma_ori <- NR_sigma_ori %>% group_by(data.ID) %>% mutate(n = length(data.ID)) %>% dplyr::filter(n >= 5)

NR_sigma_ratio_ori <- do.call(rbind, apply(NR_sigma_ori, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio_ori$Time_bin <- cut(NR_sigma_ratio_ori$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

NR_sigma_ratio_ori <- NR_sigma_ratio_ori %>% group_by(Phase, data.ID, Time_bin, episode) %>% 
  summarise(Ratio = sum(Ratio), .groups = "drop") %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup()


NR_sigma_ratio_ori <- NR_sigma_ratio_ori %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), .groups = "drop")
NR_sigma_ratio_ori <- NR_sigma_ratio_ori %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
NR_sigma_ratio_ori$Age <- metadata$Age[match(NR_sigma_ratio_ori$data.ID, metadata$Data_ID)]

# write.csv(NR_sigma_ratio_ori, paste0("data/processed/", script_prefix, "_empirical_raw_points.csv"))

tb <- 2:6
ori_points <- read.csv(paste0("data/processed/", script_prefix, "_empirical_raw_points.csv"), row.names = 1)
ori_points <- subset(ori_points, Time_bin %in% tb)
ori_points$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ori_points$Phase, 1:4)]
ori_points$Dim <- paste0(ori_points$Phase, "_", ori_points$Time_bin)
ori_points <- ori_points %>% pivot_wider(id_cols = c(data.ID, Age), names_from = Dim, values_from = Ratio)

ori_points_mean <- c(mean(as.matrix(ori_points[,grepl("Rise", colnames(ori_points))])), 
                     mean(as.matrix(ori_points[,grepl("Peak", colnames(ori_points))])), 
                     mean(as.matrix(ori_points[,grepl("Fall", colnames(ori_points))])), 
                     mean(as.matrix(ori_points[,grepl("Trough", colnames(ori_points))])))
ori_points_sd <- c(sd(as.matrix(ori_points[,grepl("Rise", colnames(ori_points))])), 
                   sd(as.matrix(ori_points[,grepl("Peak", colnames(ori_points))])), 
                   sd(as.matrix(ori_points[,grepl("Fall", colnames(ori_points))])), 
                   sd(as.matrix(ori_points[,grepl("Trough", colnames(ori_points))])))
ori_points_z <- ori_points
ori_points_z[,-1:-2] <- (ori_points[,-1:-2] - rep(ori_points_mean, each = length(tb) * nrow(ori_points))) / rep(ori_points_sd, each = length(tb) * nrow(ori_points))
ori_points_z$Age <- (ori_points_z$Age - 50) / 10


# baseline <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,ori_points_mean=ori_points_mean,ori_points_sd=ori_points_sd,ori_points_z=ori_points_z)
# write.csv(baseline, paste0("data/processed/", script_prefix, "_baseline_RMSE.csv"))
# mean(baseline$RMSE) # 1.602553
# sd(baseline$RMSE) # 0.01540992



out_df_rise <- BO_hypothesis(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Rise",
                             ori_points_mean = ori_points_mean, ori_points_sd = ori_points_sd, ori_points_z = ori_points_z,
                             time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_rise, paste0("data/processed/", script_prefix, "_H_rise_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_rise, col_names = c("time_e", "age_e", "mix_e", "intercept"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_rise_BO_weights.csv"))


out_df_fall <- BO_hypothesis(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Fall",
                             ori_points_mean = ori_points_mean, ori_points_sd = ori_points_sd, ori_points_z = ori_points_z,
                             time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_fall, paste0("data/processed/", script_prefix, "_H_fall_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_fall, col_names = c("time_e", "age_e", "mix_e", "intercept"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_fall_BO_weights.csv"))


out_df_trough <- BO_hypothesis(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Trough",
                               ori_points_mean = ori_points_mean, ori_points_sd = ori_points_sd, ori_points_z = ori_points_z,
                               time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_trough, paste0("data/processed/", script_prefix, "_H_trough_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_trough, col_names = c("time_e", "age_e", "mix_e", "intercept"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_trough_BO_weights.csv"))


out_df_peak <- BO_hypothesis(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Peak",
                             ori_points_mean = ori_points_mean, ori_points_sd = ori_points_sd, ori_points_z = ori_points_z,
                             time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_peak, paste0("data/processed/", script_prefix, "_H_peak_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_peak, col_names = c("time_e", "age_e", "mix_e", "intercept"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_peak_BO_weights.csv"))


out_df_all <- BO_hypothesis(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="all",
                            ori_points_mean = ori_points_mean, ori_points_sd = ori_points_sd, ori_points_z = ori_points_z,
                            time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_all, paste0("data/processed/", script_prefix, "_H_all_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_all, col_names = c("time_e", "age_e", "mix_e", "intercept"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_all_BO_weights.csv"))


out_df_ <- data.frame()
for (motif in c("Baseline", "all", "rise", "peak", "fall", "trough")) {
  weights <- read.csv(paste0("data/processed/", script_prefix, "_H_", motif, "_BO_weights.csv"), row.names = 1)
  print(motif)
  i <- 1
  while (i < 6) {
    print(i)
    if (motif == "Baseline") {
      out_df <- get_summary_single_perturbation_v2(prob_trough,prob_peak,prob_mid,slope,offset,ori_points_z=ori_points_z)
      i <- 5
    } else {
      out_df <- get_summary_single_perturbation_v2(prob_trough,prob_peak,prob_mid,slope,offset,weights=weights[i,],ori_points_z=ori_points_z)
    }
    out_df$Config <- i
    out_df$Loss <- motif
    out_df_ <- rbind(out_df_, out_df)
    write.csv(out_df_, paste0("data/processed/", script_prefix, "_perturbation_sampling.csv"))
    i <- i + 1
  }
}


col_names <- c("Peak_intercept", "Peak_time", "Peak_age", "Peak_mix", "Trough_intercept", "Trough_time", "Trough_age", "Trough_mix")
weights <- read.csv(paste0("data/processed/", script_prefix, "_H_peak_BO_weights.csv"), row.names = 1)

weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_peak_ <- data.frame()
for (i in 1 : 5) {
  print(i)
  out_df_peak <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Peak",weights=weights[i,])
  out_df_peak$Config <- i
  out_df_peak_ <- rbind(out_df_peak_, out_df_peak)
  
  obs <- density_df[, col_names]
  sim <- out_df_peak[, col_names]
  
  score <- get_sim_logscore_mvnorm(obs, sim)
  print(score[, 2])
  weights_$MD[i] <- score[, 1]
  weights_$MLD[i] <- score[, 2]
  
  write.csv(out_df_peak_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_peak.csv"))
  write.csv(weights_, paste0("data/processed/", script_prefix, "_H_peak_BO_weights_with_MD_and_MLD.csv"))
}


weights <- read.csv(paste0("data/processed/", script_prefix, "_H_trough_BO_weights.csv"), row.names = 1)

weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_trough_ <- data.frame()
for (i in 1 : 5) {
  print(i)
  out_df_trough <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                   prob_of="Trough",weights=weights[i,])
  out_df_trough$Config <- i
  out_df_trough_ <- rbind(out_df_trough_, out_df_trough)
  
  obs <- density_df[, col_names]
  sim <- out_df_trough[, col_names]
  
  score <- get_sim_logscore_mvnorm(obs, sim)
  print(score[, 2])
  
  weights_$MD[i] <- score[, 1]
  weights_$MLD[i] <- score[, 2]
  
  write.csv(out_df_trough_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_trough.csv"))
  write.csv(weights_, paste0("data/processed/", script_prefix, "_H_trough_BO_weights_with_MD_and_MLD.csv"))
}





weight_t <- read.csv(paste0("data/processed/", script_prefix, "_H_trough_BO_weights_with_MD_and_MLD.csv"), row.names = 1)[1:5,]
weight_p <- read.csv(paste0("data/processed/", script_prefix, "_H_peak_BO_weights_with_MD_and_MLD.csv"), row.names = 1)[1:5,]

weight_t <- weight_t[which.max(weight_t$MLD), ]
weight_p <- weight_p[which.max(weight_p$MLD), ]

out_df_both <- BO_hypothesis_both(prob_trough,prob_peak,prob_mid,slope,offset,
                                  ref_df_mean = ref_df_mean, ref_df_sd = ref_df_sd, density_df_z = density_df_z,
                                  weight_t = weight_t, weight_p = weight_p,
                                  time_e_t=c(-0.02, 0),age_e_t=c(0,0.005),mix_e_t=c(0, 0.01),
                                  time_e_p=c(0, 0.01),age_e_p=c(-0.001, 0),mix_e_p=c(-0.01, 0))
saveRDS(out_df_both, paste0("data/processed/", script_prefix, "_H_both_BO.rds"))

weights <- get_predicted_covariate_weights(out_df_both, col_names = c("time_e_t","age_e_t","mix_e_t","time_e_p","age_e_p","mix_e_p"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_both_BO_weights.csv"))



weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_both_ <- data.frame()
time_e_t_vec <- as.numeric(weights_$time_e_t)
age_e_t_vec <- as.numeric(weights_$age_e_t)
mix_e_t_vec <- as.numeric(weights_$mix_e_t)
time_e_p_vec <- as.numeric(weights_$time_e_p)
age_e_p_vec <- as.numeric(weights_$age_e_p)
mix_e_p_vec <- as.numeric(weights_$mix_e_p)
for (i in 1 : 5) {
  print(i)
  out_df_both <- get_summary_dual_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                               weight_t=weight_t,weight_p=weight_p,
                                               time_e_t=time_e_t_vec[i],age_e_t=age_e_t_vec[i],mix_e_t=mix_e_t_vec[i],
                                               time_e_p=time_e_p_vec[i],age_e_p=age_e_p_vec[i],mix_e_p=mix_e_p_vec[i])
  out_df_both$Config <- i
  out_df_both_ <- rbind(out_df_both_, out_df_both)
  
  obs <- density_df_z[, colnames(density_df_z)]
  sim <- out_df_both[, colnames(density_df_z)]
  sim <- (sim - ref_df_mean[rep(1,nrow(sim)), ]) / ref_df_sd[rep(1,nrow(sim)), ]
  
  score <- get_sim_logscore_mvnorm(obs, sim)
  
  weights_$MD[i] <- score[, 1]
  weights_$MLD[i] <- score[, 2]
}
write.csv(out_df_both_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_both.csv"))
write.csv(weights_, paste0("data/processed/", script_prefix, "_H_both_BO_weights_with_MD_and_MLD.csv"))


head(weights_)
head(weight_t)
head(weight_p)


