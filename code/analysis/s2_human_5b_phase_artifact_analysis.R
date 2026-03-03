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


out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Peak", fill_trough = T)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_with_TFA.csv"))

out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Trough", fill_trough = T)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough_with_TFA.csv"))

# out_df <- dual_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset, fill_trough = T)
# write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough_with_TFA.csv"))


out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Peak", fill_trough = F)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.csv"))

out_df <- single_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset,prob_of = "Trough", fill_trough = F)
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough.csv"))

# out_df <- dual_perturbation_exp(prob_trough,prob_peak,prob_mid,slope,offset, fill_trough = F)
# write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough.csv"))


models <- readRDS(paste0("data/stat/s2_4_N2_mean_phase_proportion_with_metadata_duration_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond)
  y$Parameter <- rownames(y)
  y
}))
model_sum$Phase <- rep(names(models), each = unique(table(model_sum$Parameter)))
model_sum$p.value.adjusted <- model_sum$`Pr(>|z|)` * unique(table(model_sum$Parameter))
model_sum$sig.lvl <- ifelse(model_sum$p.value.adjusted < 0.05, ifelse(model_sum$p.value.adjusted < 0.01, ifelse(model_sum$p.value.adjusted < 0.001, "***", "**"), "*"), "")
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

model_sum$pct_int <- model_sum$Estimate / rep(model_sum$Estimate[seq(1,16,4)], each = 4)

write.csv(model_sum, paste0("data/figure/", script_prefix, "_GLMM_summary_observed_with_TFA.csv"))


models <- readRDS(paste0("data/stat/s2_4a_N2_mean_phase_proportion_with_metadata_duration_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond)
  y$Parameter <- rownames(y)
  y
}))
model_sum$Phase <- rep(names(models), each = unique(table(model_sum$Parameter)))
model_sum$p.value.adjusted <- model_sum$`Pr(>|z|)` * unique(table(model_sum$Parameter))
model_sum$sig.lvl <- ifelse(model_sum$p.value.adjusted < 0.05, ifelse(model_sum$p.value.adjusted < 0.01, ifelse(model_sum$p.value.adjusted < 0.001, "***", "**"), "*"), "")
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

model_sum$pct_int <- model_sum$Estimate / rep(model_sum$Estimate[seq(1,16,4)], each = 4)

write.csv(model_sum, paste0("data/figure/", script_prefix, "_GLMM_summary_observed.csv"))


for (file in c("", "_with_TFA")) {
  out_df_sum_ori <- data.frame()
  out_df_sum <- data.frame()
  out_df_stat <- data.frame()
  
  for (phase in c("trough", "peak")) {
    if (phase == "trough") {
      seq_rng <- seq(0.0025, 0.05, 0.005)
      br <- 0.05
    } else {
      seq_rng <- -seq(0.015, 0.3, 0.03)
      br <- 0.3
    }
    out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_", phase, file, ".csv"), row.names = 1)
    
    out_df$Peak_age <- out_df$Peak_age / 4
    out_df$Trough_age <- out_df$Trough_age / 4
    out_df$Peak_mix <- out_df$Peak_mix / 4
    out_df$Trough_mix <- out_df$Trough_mix / 4
    
    out_df$imp_group <- -seq_rng[as.numeric(cut(abs(out_df$Original_age), breaks = seq(0,br,length.out = 11), labels = F))]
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
    
    out_df[,9:11] <- out_df[,9:11] / out_df[,c(8,8,8)]
    out_df[,17:19] <- out_df[,17:19] / out_df[,c(16,16,16)]
    
    out_df$imp_group <- -seq_rng[as.numeric(cut(abs(out_df$Original_age), breaks = seq(0,br,length.out = 11), labels = F))]
    out_df_sum1 <- out_df %>% group_by(imp_group, Type) %>% 
      summarise(Covariate = "Age", Imp = mean(Original_age), Peak = mean(Peak_age), Trough = mean(Trough_age), i_sd = sd(Original_age), p_sd = sd(Peak_age), t_sd = sd(Trough_age))
    out_df$imp_group <- -seq_rng[as.numeric(cut(abs(out_df$Original_time), breaks = seq(0,br,length.out = 11), labels = F))]
    out_df_sum2 <- out_df %>% group_by(imp_group, Type) %>% 
      summarise(Covariate = "Time", Imp = mean(Original_time), Peak = mean(Peak_time), Trough = mean(Trough_time), i_sd = sd(Original_time), p_sd = sd(Peak_time), t_sd = sd(Trough_time))
    out_df$imp_group <- seq_rng[as.numeric(cut(abs(out_df$Original_mix), breaks = seq(0,br,length.out = 11), labels = F))]
    out_df_sum3 <- out_df %>% group_by(imp_group, Type) %>% 
      summarise(Covariate = "Interaction", Imp = mean(Original_mix), Peak = mean(Peak_mix), Trough = mean(Trough_mix), i_sd = sd(Original_mix), p_sd = sd(Peak_mix), t_sd = sd(Trough_mix))
    df <- rbind(out_df_sum1, out_df_sum2, out_df_sum3)
    
    
    out1 <- out_df %>% dplyr::filter(Type == "Estimated")
    out2 <- out_df %>% dplyr::filter(Type != "Estimated")
    
    out1[,9:11] <- out1[,9:11] - out2[,9:11]
    out1[,17:19] <- out1[,17:19] - out2[,17:19]
    
    
    out1$imp_group <- -seq_rng[as.numeric(cut(abs(out1$Original_age), breaks = seq(0,br,length.out = 11), labels = F))]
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




