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

model_sum <- read.csv(paste0("data/figure/s2_5b_GLMM_summary_observed_with_TFA.csv"))
model_sum <- subset(model_sum, Phase %in% c("Peak", "Trough"))
model_sum_wide <- model_sum %>% dplyr::filter(Parameter != "(Intercept)") %>% pivot_wider(id_cols = Parameter, names_from = Phase, values_from = pct_int)
model_sum_wide$Parameter <- c("Time", "Age", "Interaction")
colnames(model_sum_wide)[1] <- "Covariate"
ref_df <- data.frame(model_sum_wide$Peak[1],model_sum_wide$Peak[2],model_sum_wide$Peak[3],model_sum_wide$Trough[1],model_sum_wide$Trough[2],model_sum_wide$Trough[3])


# perturbation analysis for proportion

out_df_peak <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                               prob_of="Peak",fill_trough=T,test=T,ref_df)
write.csv(out_df_peak, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_with_TFA.csv"))

out_df_trough <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Trough",fill_trough=T,test = T,ref_df)
write.csv(out_df_trough, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough_with_TFA.csv"))


out_df_peak <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                               prob_of="Peak",fill_trough=T,test=F,ref_df)
write.csv(out_df_peak, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_peak_with_TFA.csv"))

out_df_trough <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Trough",fill_trough=T,test=F,ref_df)
write.csv(out_df_trough, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_trough_with_TFA.csv"))


out_df_peak <- subset(read.csv(paste0("data/processed/", script_prefix, "_fixed_age_effect_on_peak_with_TFA.csv"), row.names = 1), Type == "Estimated")
out_df_trough <- subset(read.csv(paste0("data/processed/", script_prefix, "_fixed_age_effect_on_trough_with_TFA.csv"), row.names = 1), Type == "Estimated")

df <- rbind(out_df_peak, out_df_trough)
df_expected_p <- df[1:1000,16:18]
colnames(df_expected_p) <- c("Time_ipsi", "Age_ipsi", "Interaction_ipsi")
df_expected_t <- df[1001:2000,19:21]
colnames(df_expected_t) <- c("Time_ipsi", "Age_ipsi", "Interaction_ipsi")
df_expected <- rbind(df_expected_p, df_expected_t)

df_unexpected_p <- df[1:1000,19:21]
colnames(df_unexpected_p) <- c("Time_contra", "Age_contra", "Interaction_contra")
df_unexpected_t <- df[1001:2000,16:18]
colnames(df_unexpected_t) <- c("Time_contra", "Age_contra", "Interaction_contra")
df_unexpected <- rbind(df_unexpected_p, df_unexpected_t)

df <- cbind(df, df_expected, df_unexpected)

out_df_age <- subset(df, abs(Age_ipsi) < 0.25)
out_df_age$Dist <- out_df_age$Age_contra
out_df_age$Covariate <- "Age"

out_df_time <- subset(df, abs(Time_ipsi) < 0.25)
out_df_time$Dist <- out_df_time$Time_contra
out_df_time$Covariate <- "Time"

out_df_mix <- subset(df, abs(Interaction_ipsi) < 0.25)
out_df_mix$Dist <- out_df_mix$Interaction_contra
out_df_mix$Covariate <- "Interaction"

out_df_sum <- rbind(out_df_age, out_df_time, out_df_mix)
write.csv(out_df_sum, paste0("data/figure/", script_prefix, "_effect_on_contra.csv"))

# ggplot(out_df_sum, aes(Perturbation, Dist)) + geom_violin() + geom_jitter(width = 0.2, size = 0.25) + facet_grid(~Covariate)



stat_df <- data.frame()
for (del in seq(0.01,0.5,0.01)) {
  out_df_age <- subset(df, abs(Age_ipsi) < del)
  out_df_age$Dist <- out_df_age$Age_contra
  out_df_age$Covariate <- "Age"
  
  out_df_time <- subset(df, abs(Time_ipsi) < del)
  out_df_time$Dist <- out_df_time$Time_contra
  out_df_time$Covariate <- "Time"
  
  out_df_mix <- subset(df, abs(Interaction_ipsi) < del)
  out_df_mix$Dist <- out_df_mix$Interaction_contra
  out_df_mix$Covariate <- "Interaction"
  
  out_df_sum <- rbind(out_df_age, out_df_time, out_df_mix)
  
  res <- out_df_sum %>%
    group_by(Perturbation, Covariate) %>%
    summarise(prob = sum(abs(Dist) < del) / length(Dist), .groups = "drop")
  res$Delta <- del
  stat_df <- rbind(stat_df, res)
}
write.csv(stat_df, paste0("data/figure/", script_prefix, "_effect_on_contra_probability.csv"))
# stat_df %>% ggplot(aes(Delta, prob, color = Perturbation)) + geom_line() + facet_grid(~Covariate)




out_df_peak <- subset(read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_with_TFA.csv"), row.names = 1), Type == "Estimated")
out_df_trough <- subset(read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_trough_with_TFA.csv"), row.names = 1), Type == "Estimated")
out_df <- rbind(out_df_peak, out_df_trough)
write.csv(out_df, paste0("data/figure/", script_prefix, "_null_effect_test.csv"))
