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

model_sum <- read.csv(paste0("data/figure/s2_5b_GLMM_summary_observed_with_TFA.csv"))
model_sum <- subset(model_sum, Phase %in% c("Peak", "Trough"))

set.seed(42)
density_mat <- apply(subset(model_sum, Parameter != "(Intercept)")[,c("Estimate", "Std..Error")], 1, function(x) (rnorm(1000, mean = x[1], sd = x[2])))
colnames(density_mat) <- paste0(rep(c("Peak", "Trough"), each = 3), "_", rep(c("time_norm", "age_norm", "mix_norm"),2))
density_df <- as.data.frame(density_mat)
density_df <- density_df / rep(subset(model_sum, Parameter == "(Intercept)")$Estimate, each = 3000)

ref_df_mean <- as.data.frame(t(apply(density_df, 2, mean)))
ref_df_sd <- as.data.frame(t(apply(density_df, 2, sd)))

density_df_z <- (density_df - ref_df_mean[rep(1,nrow(density_df)),]) / ref_df_sd[rep(1,nrow(density_df)),]


# perturbation analysis for proportion

out_df_peak <- BO_hypothesis(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Peak",
                             ref_df_mean = ref_df_mean, ref_df_sd = ref_df_sd, 
                             time_e = c(0, 0.02), age_e = c(-0.003, 0.001), mix_e = c(-0.005, 0),intercept = c(0.375,0.425))
saveRDS(out_df_peak, paste0("data/processed/", script_prefix, "_H_peak_BO.rds"))

weights <- get_predicted_covariate_weights(out_df_peak)
# write.csv(weights, paste0("data/processed/", script_prefix, "_H_peak_BO_weights.csv"))
# weights <- read.csv(paste0("data/processed/", script_prefix, "_H_peak_BO_weights.csv"), row.names = 1)

weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_peak_ <- data.frame()
for (i in 1 : 5) {
  print(i)
  out_df_peak <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Peak",fill_trough=T,test=F,weights=weights[i,],
                                                 ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd)
  out_df_peak$Config <- i
  out_df_peak_ <- rbind(out_df_peak_, out_df_peak)
  
  score_ <- data.frame()
  for (n in colnames(density_df_z)) {
    obs <- density_df_z[[n]]
    sim <- out_df_peak[[n]]
    score <- get_sim_logscore(obs, sim)
    score_ <- rbind(score_, score)
  }
  
  weights_$MD[i] <- mean(score_[, 1])
  weights_$MLD[i] <- mean(score_[, 2])
}
write.csv(out_df_peak_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_peak.csv"))
write.csv(weights_, paste0("data/processed/", script_prefix, "_H_peak_BO_weights_with_MD_and_MLD.csv"))



out_df_trough <- BO_hypothesis(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Trough",
                               ref_df_mean = ref_df_mean, ref_df_sd = ref_df_sd, 
                               time_e = c(-0.02, 0), age_e = c(-0.005, 0), mix_e = c(0, 0.003),intercept = c(-0.05,0.01))
saveRDS(out_df_trough, paste0("data/processed/", script_prefix, "_H_trough_BO.rds"))

weights <- get_predicted_covariate_weights(out_df_trough)
# write.csv(weights, paste0("data/processed/", script_prefix, "_H_trough_BO_weights.csv"))
# weights <- read.csv(paste0("data/processed/", script_prefix, "_H_trough_BO_weights.csv"), row.names = 1)


weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_trough_ <- data.frame()
for (i in 1 : 5) {
  print(i)
  out_df_trough <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Trough",fill_trough=T,test=F,weights=weights[i,],
                                                 ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd)
  out_df_trough$Config <- i
  out_df_trough_ <- rbind(out_df_trough_, out_df_trough)
  
  score_ <- data.frame()
  for (n in colnames(density_df_z)) {
    obs <- density_df_z[[n]]
    sim <- out_df_trough[[n]]
    score <- get_sim_logscore(obs, sim)
    score_ <- rbind(score_, score)
  }
  
  weights_$MD[i] <- mean(score_[, 1])
  weights_$MLD[i] <- mean(score_[, 2])
}
write.csv(out_df_trough_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_trough.csv"))
write.csv(weights_, paste0("data/processed/", script_prefix, "_H_trough_BO_weights_with_MD_and_MLD.csv"))



weight_t <- read.csv(paste0("data/processed/", script_prefix, "_H_trough_BO_weights_with_MD_and_MLD.csv"), row.names = 1)[1:5,]
weight_p <- read.csv(paste0("data/processed/", script_prefix, "_H_peak_BO_weights_with_MD_and_MLD.csv"), row.names = 1)[1:5,]

weight_t <- weight_t[which.max(weight_t$MLD), ]
weight_p <- weight_p[which.max(weight_p$MLD), ]

out_df_both <- BO_hypothesis_both(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="both",
                                  ref_df_mean = ref_df_mean, ref_df_sd = ref_df_sd, 
                                  weight_t = weight_t, weight_p = weight_p,
                                  wt = c(-0.5, 1.5), wa = c(-0.5, 1.5), wm = c(-0.5, 1.5))
saveRDS(out_df_both, paste0("data/processed/", script_prefix, "_H_both_BO.rds"))

weights <- get_predicted_covariate_weights(out_df_both, col_names = c("wt", "wa", "wm"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_both_BO_weights.csv"))

weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_both_ <- data.frame()
for (i in 1 : 5) {
  print(i)
  out_df_both <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,test=F,
                                                 ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd,
                                                 )
  out_df_both$Config <- i
  out_df_both_ <- rbind(out_df_both_, out_df_both)
  for (n in colnames(density_df_z)) {
    obs <- density_df_z[[n]]
    sim <- out_df_both[[n]]
    score <- get_sim_logscore(obs, sim)
    weights_$MD[i] <- score[1]
    weights_$MLD[i] <- score[2]
  }
}
write.csv(out_df_both_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_both.csv"))
write.csv(weights_, paste0("data/processed/", script_prefix, "_H_both_BO_weights_with_MD_and_MLD.csv"))














out_df_peak <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                               prob_of="Peak",fill_trough=T,test=T,ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd)
write.csv(out_df_peak, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_with_TFA.csv"))
weights <- get_predicted_covariate_weights(out_df_peak)
out_df_peak <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                               prob_of="Peak",fill_trough=T,test=F,weights=weights,ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd)
write.csv(out_df_peak, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_peak_with_TFA.csv"))


out_df_trough <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Trough",fill_trough=T,test=T,ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd)
write.csv(out_df_trough, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough_with_TFA.csv"))
weights <- get_predicted_covariate_weights(out_df_trough)
out_df_trough <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Trough",fill_trough=T,test=F,weights=weights,ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd)
write.csv(out_df_trough, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_trough_with_TFA.csv"))


out_df_both <- get_summary_dual_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,n_seed=4000,
                                             fill_trough=T,test=T,ref_df_mean=ref_df_mean,ref_df_sd=ref_df_sd)
write.csv(out_df_both, paste0("data/processed/", script_prefix, "_null_age_effect_on_both_with_TFA.csv"))



out_df_both <- get_summary_dual_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                fill_trough=T,test=F,ref_df)
write.csv(out_df_both, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_both_with_TFA.csv"))


out_df_both <- subset(read.csv(paste0("data/processed/", script_prefix, "_fixed_age_effect_on_both_with_TFA.csv"), row.names = 1), Type == "Estimated")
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


llr_df <- data.frame()
for (n in colnames(density_df)) {
  obs <- density_df_z[[n]]
  sim_p <- subset(df, Perturbation == "Peak")[[n]]
  sim_t <- subset(df, Perturbation == "Trough")[[n]]
  score_peak   <- get_sim_logscore(obs, sim_p)
  score_trough <- get_sim_logscore(obs, sim_t)
  score_df <- rbind(score_peak, score_trough)
  score_df$Scenario <- c("H", "L")
  score_df$Covariate <- strsplit(n, "_")[[1]][2]
  score_df$Motif <- strsplit(n, "_")[[1]][1]
  score_df$Side <- c(ifelse(grepl("Peak", n), "ipsi", "contra"), ifelse(grepl("Trough", n), "ipsi", "contra"))
  llr_df <- rbind(llr_df, score_df)
}
llr_clean <- llr_df %>%
  select(Covariate, Motif, Scenario, log_mean_density) %>%
  pivot_wider(names_from = Scenario, values_from = log_mean_density) %>%
  mutate(
    H = H, L = L, LLR = L - H
  )
plot_df <- llr_clean %>%
  select(Covariate, Motif, LLR) %>%
  pivot_longer(
    cols = starts_with("LLR"),
    names_to = "Comparison",
    values_to = "LLR"
  )

ggplot(plot_df, aes(x = Covariate, y = exp(LLR), fill = Comparison)) +
  geom_col(position = "dodge") +
  facet_grid(~ Motif) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(y = "Log Likelihood Ratio (vs both)", x = "") +
  theme_bw()

for (n in colnames(density_df_z)) {
  obs <- density_df_z[[n]]
  sim_p <- subset(out_df_both)[[n]]
  score_df   <- get_sim_logscore(obs, sim_p)
  score_df$Scenario <- "B"
  score_df$Covariate <- strsplit(n, "_")[[1]][2]
  score_df$Motif <- strsplit(n, "_")[[1]][1]
  score_df$Side <- "both"
  llr_df <- rbind(llr_df, score_df)
}


ggplot(llr_df, aes(x = Scenario, y = mean_log_density, fill = Motif)) +
  geom_col(position = "dodge") +
  facet_wrap(~ Covariate) +
  labs(
    title = "Log-density at 0",
    x = "Feature",
    y = "log density at 0"
  ) +
  theme_bw()



llr_clean <- llr_df %>%
  select(Covariate, Motif, Side, log_mean_density) %>%
  pivot_wider(names_from = Side, values_from = log_mean_density) %>%
  mutate(
    LLR_ipsi   = ipsi   - both,
    LLR_contra = contra - both
  )
plot_df <- llr_clean %>%
  select(Covariate, Motif, LLR_ipsi, LLR_contra) %>%
  pivot_longer(
    cols = starts_with("LLR"),
    names_to = "Comparison",
    values_to = "LLR"
  ) %>%
  mutate(
    Comparison = recode(Comparison,
                        LLR_ipsi = "ipsi - both",
                        LLR_contra = "contra - both")
  )

ggplot(plot_df, aes(x = Covariate, y = LLR, fill = Comparison)) +
  geom_col(position = "dodge") +
  facet_grid(~ Motif) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(y = "Log Likelihood Ratio (vs both)", x = "") +
  theme_bw()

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



