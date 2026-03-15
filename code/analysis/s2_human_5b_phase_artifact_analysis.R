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

# perturbation analysis for proportion

out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Peak", fill_trough = T)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_with_TFA.csv"))

out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Trough", fill_trough = T)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough_with_TFA.csv"))

# out_df <- dual_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset, fill_trough = T)
# write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough_with_TFA.csv"))


# out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Peak", fill_trough = F)
# write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.csv"))
# 
# out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Trough", fill_trough = F)
# write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough.csv"))

# out_df <- dual_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset, fill_trough = F)
# write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough.csv"))


model_sum <- read.csv(paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age_effect_size_summary.csv"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
model_sum$pct_int <- model_sum$Estimate / rep(model_sum$Estimate[seq(1,16,4)], each = 4)

write.csv(model_sum, paste0("data/figure/", script_prefix, "_GLMM_summary_observed_with_TFA.csv"))



for (file in c("_with_TFA")) {
  out_df_sum_ori <- data.frame()
  out_df_sum <- data.frame()
  out_df_stat <- data.frame()
  
  for (phase in c("trough", "peak")) {
    if (phase == "trough") {
      seq_rng <- seq(0.0025, 0.05, 0.005)
      br <- 0.05
      age_margin <- 0
      age_slope <- 1
    } else {
      seq_rng <- -seq(0.015, 0.3, 0.03)
      br <- 0.3
      age_margin <- 0.1
      age_slope <- 1.5
    }
    out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_", phase, file, ".csv"), row.names = 1)
    
    out_df$Peak_age <- out_df$Peak_age / 4
    out_df$Trough_age <- out_df$Trough_age / 4
    out_df$Peak_mix <- out_df$Peak_mix / 4
    out_df$Trough_mix <- out_df$Trough_mix / 4
    
    out_df[,9:11] <- out_df[,9:11] / out_df[,c(8,8,8)]
    out_df[,17:19] <- out_df[,17:19] / out_df[,c(16,16,16)]
    
    out_df$imp_group <- -seq_rng[as.numeric(cut(abs(out_df$Original_age + age_margin) * age_slope, breaks = seq(0,br,length.out = 11), labels = F))]
    out_df_sum1 <- out_df %>% group_by(imp_group, Type) %>% 
      summarise(Covariate = "Age", Imp = mean(Original_age), Peak = mean(Peak_age), Trough = mean(Trough_age), i_sd = sd(Original_age), p_sd = sd(Peak_age), t_sd = sd(Trough_age))
    out_df$imp_group <- -seq_rng[as.numeric(cut(abs(out_df$Original_time), breaks = seq(0,br,length.out = 11), labels = F))]
    out_df_sum2 <- out_df %>% group_by(imp_group, Type) %>% 
      summarise(Covariate = "Time", Imp = mean(Original_time), Peak = mean(Peak_time), Trough = mean(Trough_time), i_sd = sd(Original_time), p_sd = sd(Peak_time), t_sd = sd(Trough_time))
    out_df$imp_group <- seq_rng[as.numeric(cut(abs(out_df$Original_mix), breaks = seq(0,br,length.out = 11), labels = F))]
    out_df_sum3 <- out_df %>% group_by(imp_group, Type) %>% 
      summarise(Covariate = "Interaction", Imp = mean(Original_mix), Peak = mean(Peak_mix), Trough = mean(Trough_mix), i_sd = sd(Original_mix), p_sd = sd(Peak_mix), t_sd = sd(Trough_mix))
    df <- rbind(out_df_sum1, out_df_sum2, out_df_sum3)
    df$Perturbation <- str_to_title(phase)
    out_df_sum_ori <- rbind(out_df_sum_ori, df)
    
    out1 <- out_df %>% dplyr::filter(Type == "Estimated")
    out2 <- out_df %>% dplyr::filter(Type != "Estimated")
    
    out1[,9:11] <- out1[,9:11] - out2[,9:11]
    out1[,17:19] <- out1[,17:19] - out2[,17:19]
    
    
    out1$imp_group <- -seq_rng[as.numeric(cut(abs(out1$Original_age + age_margin) * age_slope, breaks = seq(0,br,length.out = 11), labels = F))]
    out1_sum <- out1 %>% group_by(imp_group) %>% 
      summarise(Type = "Diff", Covariate = "Age", Imp = mean(Original_age), Peak = mean(Peak_age), Trough = mean(Trough_age), i_sd = sd(Original_age), p_sd = sd(Peak_age), t_sd = sd(Trough_age))
    out1$imp_group <- -seq_rng[as.numeric(cut(abs(out1$Original_time), breaks = seq(0,br,length.out = 11), labels = F))]
    out2_sum <- out1 %>% group_by(imp_group) %>% 
      summarise(Type = "Diff", Covariate = "Time", Imp = mean(Original_time), Peak = mean(Peak_time), Trough = mean(Trough_time), i_sd = sd(Original_time), p_sd = sd(Peak_time), t_sd = sd(Trough_time))
    out1$imp_group <- seq_rng[as.numeric(cut(abs(out1$Original_mix), breaks = seq(0,br,length.out = 11), labels = F))]
    out3_sum <- out1 %>% group_by(imp_group) %>% 
      summarise(Type = "Diff", Covariate = "Interaction", Imp = mean(Original_mix), Peak = mean(Peak_mix), Trough = mean(Trough_mix), i_sd = sd(Original_mix), p_sd = sd(Peak_mix), t_sd = sd(Trough_mix))
    df <- rbind(out_df_sum1, out_df_sum2, out_df_sum3, out1_sum, out2_sum, out3_sum)
    df$Perturbation <- str_to_title(phase)
    out_df_sum <- rbind(out_df_sum, df)
    
    out1$imp_group <- str_to_title(phase)
    out_df_stat <- rbind(out_df_stat, out1)
  }
  
  write.csv(out_df_sum_ori, paste0("data/figure/", script_prefix, "_GLMM_summary_simulated", file, ".csv"))
  write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_GLMM_summary_simulated_pct_int", file, ".csv"))
  write.csv(out_df_stat, paste0("data/stat/", script_prefix, "_GLMM_summary_simulated", file, ".csv"))
}


out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak", file, ".csv"), row.names = 1)

out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

out_df[,9:11] <- out_df[,9:11] / out_df[,c(8,8,8)]
out_df[,17:19] <- out_df[,17:19] / out_df[,c(16,16,16)]
out_df_peak <- out_df
out_df_peak$Perturbation <- "Peak"

out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_trough", file, ".csv"), row.names = 1)

out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

out_df[,9:11] <- out_df[,9:11] / out_df[,c(8,8,8)]
out_df[,17:19] <- out_df[,17:19] / out_df[,c(16,16,16)]

out_df_trough <- out_df
out_df_trough$Perturbation <- "Trough"




out_df_peak$Dist <- abs(out_df_peak$Peak_age - model_sum_wide$Peak[2]) / abs(model_sum_wide$Peak[2])
out_df_trough$Dist <- abs(out_df_trough$Trough_age - model_sum_wide$Trough[2]) / abs(model_sum_wide$Trough[2])
out_df_peak_sub <- subset(out_df_peak, Type == "Estimated" & Dist < 0.25)
out_df_trough_sub <- subset(out_df_trough, Type == "Estimated" & Dist < 0.25)
out_df_peak_sub$Dist <- (out_df_peak_sub$Trough_age - model_sum_wide$Trough[2]) / abs(model_sum_wide$Trough[2])
out_df_trough_sub$Dist <- (out_df_trough_sub$Peak_age - model_sum_wide$Peak[2]) / abs(model_sum_wide$Peak[2])
g1 <- rbind(out_df_peak_sub, out_df_trough_sub) %>% 
  ggplot(aes(Perturbation, Dist, color = Perturbation)) +
  geom_violin(scale = "width") + geom_jitter(size = 0.5, width = 0.2)


out_df_peak$Dist <- abs(out_df_peak$Peak_time - model_sum_wide$Peak[1]) / abs(model_sum_wide$Peak[1])
out_df_trough$Dist <- abs(out_df_trough$Trough_time - model_sum_wide$Trough[1]) / abs(model_sum_wide$Trough[1])
out_df_peak_sub <- subset(out_df_peak, Type == "Estimated" & Dist < 0.25)
out_df_trough_sub <- subset(out_df_trough, Type == "Estimated" & Dist < 0.25)
out_df_peak_sub$Dist <- (out_df_peak_sub$Trough_time - model_sum_wide$Trough[1]) / abs(model_sum_wide$Trough[1])
out_df_trough_sub$Dist <- (out_df_trough_sub$Peak_time - model_sum_wide$Peak[1]) / abs(model_sum_wide$Peak[1])
g2 <- rbind(out_df_peak_sub, out_df_trough_sub) %>% 
  ggplot(aes(Perturbation, Dist, color = Perturbation)) +
  geom_violin(scale = "width") + geom_jitter(size = 0.5, width = 0.2)



out_df_peak$Dist <- abs(out_df_peak$Peak_mix - model_sum_wide$Peak[3]) / abs(model_sum_wide$Peak[3])
out_df_trough$Dist <- abs(out_df_trough$Trough_mix - model_sum_wide$Trough[3]) / abs(model_sum_wide$Trough[3])
out_df_peak_sub <- subset(out_df_peak, Type == "Estimated" & Dist < 0.25)
out_df_trough_sub <- subset(out_df_trough, Type == "Estimated" & Dist < 0.25)
out_df_peak_sub$Dist <- (out_df_peak_sub$Trough_mix - model_sum_wide$Trough[3]) / abs(model_sum_wide$Trough[3])
out_df_trough_sub$Dist <- (out_df_trough_sub$Peak_mix - model_sum_wide$Peak[3]) / abs(model_sum_wide$Peak[3])
g3 <- rbind(out_df_peak_sub, out_df_trough_sub) %>% 
  ggplot(aes(Perturbation, Dist, color = Perturbation)) +
  geom_violin(scale = "width") + geom_jitter(size = 0.5, width = 0.2)

g1 | g2 | g3


out_df <- single_perturbation_exp_v2(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Trough", fill_trough = T)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough_with_TFA_fixed.csv"))

out_df <- single_perturbation_exp_v2(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Peak", fill_trough = T)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_with_TFA_fixed.csv"))

out_df <- dual_perturbation_exp_v2(prob_trough,prob_peak,prob_mid,slope,offset, fill_trough = T)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_both_with_TFA_fixed.csv"))



for (file in c("_with_TFA_fixed")) {
  out_df_sum_ori <- data.frame()
  out_df_sum <- data.frame()
  out_df_stat <- data.frame()
  
  for (phase in c("trough", "peak", "both")) {
    
    out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_", phase, file, ".csv"), row.names = 1)
    
    out_df$Peak_age <- out_df$Peak_age / 4
    out_df$Trough_age <- out_df$Trough_age / 4
    out_df$Peak_mix <- out_df$Peak_mix / 4
    out_df$Trough_mix <- out_df$Trough_mix / 4
    
    out_df[,9:11] <- out_df[,9:11] / out_df[,c(8,8,8)]
    out_df[,17:19] <- out_df[,17:19] / out_df[,c(16,16,16)]
    
    out_df_sum1 <- out_df %>% group_by(Type) %>% 
      summarise(Covariate = "Age", Peak = mean(Peak_age), Trough = mean(Trough_age), p_sd = sd(Peak_age), t_sd = sd(Trough_age))
    
    out_df_sum2 <- out_df %>% group_by(Type) %>% 
      summarise(Covariate = "Time", Peak = mean(Peak_time), Trough = mean(Trough_time), p_sd = sd(Peak_time), t_sd = sd(Trough_time))
    
    out_df_sum3 <- out_df %>% group_by(Type) %>% 
      summarise(Covariate = "Interaction", Peak = mean(Peak_mix), Trough = mean(Trough_mix), p_sd = sd(Peak_mix), t_sd = sd(Trough_mix))
    df <- rbind(out_df_sum1, out_df_sum2, out_df_sum3)
    out_df_sum_ori <- rbind(out_df_sum_ori, df)
    
    out1 <- out_df %>% dplyr::filter(Type == "Estimated")
    out2 <- out_df %>% dplyr::filter(Type != "Estimated")
    
    out1[,9:11] <- out1[,9:11] - out2[,9:11]
    out1[,17:19] <- out1[,17:19] - out2[,17:19]
    
    out1_sum <- out1 %>% 
      summarise(Type = "Diff", Covariate = "Age", Peak = mean(Peak_age), Trough = mean(Trough_age), p_sd = sd(Peak_age), t_sd = sd(Trough_age))
    
    out2_sum <- out1 %>% 
      summarise(Type = "Diff", Covariate = "Time", Peak = mean(Peak_time), Trough = mean(Trough_time), p_sd = sd(Peak_time), t_sd = sd(Trough_time))
    
    out3_sum <- out1 %>% 
      summarise(Type = "Diff", Covariate = "Interaction", Peak = mean(Peak_mix), Trough = mean(Trough_mix), p_sd = sd(Peak_mix), t_sd = sd(Trough_mix))
    df <- rbind(out_df_sum1, out_df_sum2, out_df_sum3, out1_sum, out2_sum, out3_sum)
    df$Perturbation <- str_to_title(phase)
    out_df_sum <- rbind(out_df_sum, df)
    
    out1$imp_group <- str_to_title(phase)
    # out_df_stat <- rbind(out_df_stat, out1)
  }
  
  write.csv(out_df_sum_ori, paste0("data/figure/", script_prefix, "_GLMM_summary_simulated", file, ".csv"))
  write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_GLMM_summary_simulated_pct_int", file, ".csv"))
  # write.csv(out_df_stat, paste0("data/stat/", script_prefix, "_GLMM_summary_simulated", file, ".csv"))
}



out_df_sum_with_obs <- subset(out_df_sum, Type == "Estimated")
model_sum <- read.csv(paste0("data/figure/", script_prefix, "_GLMM_summary_observed_with_TFA.csv"))
model_sum <- subset(model_sum, Phase %in% c("Peak", "Trough"))
model_sum_wide <- model_sum %>% dplyr::filter(Parameter != "(Intercept)") %>% pivot_wider(id_cols = Parameter, names_from = Phase, values_from = pct_int)
model_sum_wide$Parameter <- c("Time", "Age", "Interaction")
colnames(model_sum_wide)[1] <- "Covariate"
model_sum_wide <- cbind(data.frame(Type = rep("Observed", 3)), model_sum_wide, data.frame(p_sd = NA, t_sd = NA, Perturbation = "Observed")[c(1,1,1),])

out_df_sum_with_obs <- subset(rbind(out_df_sum_with_obs, model_sum_wide), Perturbation != "Both")
out_df_sum_with_obs$Perturbation <- factor(out_df_sum_with_obs$Perturbation, levels = c("Peak", "Observed", "Trough"))

ggplot(subset(out_df_sum_with_obs, Perturbation != "Both"), aes(Covariate, Peak, color = Perturbation)) + 
  geom_point(position = position_dodge(width = 0.9)) + 
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), position = position_dodge(width = 0.9), width = 0.1)
ggplot(subset(out_df_sum_with_obs, Perturbation != "Both"), aes(Covariate, Trough, color = Perturbation)) + 
  geom_point(position = position_dodge(width = 0.9)) + 
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), position = position_dodge(width = 0.9), width = 0.1)

ggplot(subset(out_df_sum_with_obs, Perturbation != "Both"), aes(Peak, Trough, color = Perturbation)) + 
  geom_point() + facet_wrap(~Covariate, scales = "free") + 
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0) +
  geom_errorbarh(aes(xmin = Peak - p_sd, xmax = Peak + p_sd), height = 0)


