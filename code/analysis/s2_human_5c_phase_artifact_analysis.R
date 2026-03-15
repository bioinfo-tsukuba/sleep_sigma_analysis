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


model_sum <- read.csv(paste0("data/figure/s2_5b_GLMM_summary_observed_with_TFA.csv"))
model_sum <- subset(model_sum, Phase %in% c("Peak", "Trough"))
model_sum_wide <- model_sum %>% dplyr::filter(Parameter != "(Intercept)") %>% pivot_wider(id_cols = Parameter, names_from = Phase, values_from = pct_int)
model_sum_wide$Parameter <- c("Time", "Age", "Interaction")
colnames(model_sum_wide)[1] <- "Covariate"
ref_df <- data.frame(model_sum_wide$Peak[1],model_sum_wide$Peak[2],model_sum_wide$Peak[3],model_sum_wide$Trough[1],model_sum_wide$Trough[2],model_sum_wide$Trough[3])

out_df <- subset(read.csv(paste0("data/processed/s2_5b_null_age_effect_on_peak", file, ".csv"), row.names = 1), Type == "Estimated")

out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

out_df[,9:11] <- out_df[,9:11] / out_df[,c(8,8,8)]
out_df[,17:19] <- out_df[,17:19] / out_df[,c(16,16,16)]
out_df_peak <- out_df[,c(1,3,9:11,17:19,4:8,16)]
out_df_peak_norm <- (out_df[,c(9:11,17:19)] - ref_df[rep(1,nrow(out_df)),]) / abs(ref_df[rep(1,nrow(out_df)),])
colnames(out_df_peak_norm) <- paste0(colnames(out_df_peak_norm), "_norm")
out_df_peak <- cbind(out_df_peak, out_df_peak_norm)
out_df_peak$Perturbation <- "Peak"

out_df <- subset(read.csv(paste0("data/processed/s2_5b_null_age_effect_on_trough", file, ".csv"), row.names = 1), Type == "Estimated")

out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

out_df[,9:11] <- out_df[,9:11] / out_df[,c(8,8,8)]
out_df[,17:19] <- out_df[,17:19] / out_df[,c(16,16,16)]

out_df_trough <- out_df[,c(1,3,9:11,17:19,4:8,16)]
out_df_trough_norm <- (out_df[,c(9:11,17:19)] - ref_df[rep(1,nrow(out_df)),]) / abs(ref_df[rep(1,nrow(out_df)),])
colnames(out_df_trough_norm) <- paste0(colnames(out_df_trough_norm), "_norm")
out_df_trough <- cbind(out_df_trough, out_df_trough_norm)
out_df_trough$Perturbation <- "Trough"

df <- rbind(out_df_peak, out_df_trough)
df_expected_p <- df[1:2000,15:17]
colnames(df_expected_p) <- c("Time_ipsi", "Age_ipsi", "Interaction_ipsi")
df_expected_t <- df[2001:4000,18:20]
colnames(df_expected_t) <- c("Time_ipsi", "Age_ipsi", "Interaction_ipsi")
df_expected <- rbind(df_expected_p, df_expected_t)

df_unexpected_p <- df[1:2000,18:20]
colnames(df_unexpected_p) <- c("Time_contra", "Age_contra", "Interaction_contra")
df_unexpected_t <- df[2001:4000,15:17]
colnames(df_unexpected_t) <- c("Time_contra", "Age_contra", "Interaction_contra")
df_unexpected <- rbind(df_unexpected_p, df_unexpected_t)

df <- cbind(df, df_expected, df_unexpected)

write.csv(df, paste0("data/figure/", script_prefix, "_null_age_effects.csv"))

# df$Class <- ifelse(abs(df$Age_ipsi) >= 0.25, "Other", ifelse(abs(df$Age_contra) < 0.25, "In delta", "Out delta"))
# ggplot(df, aes(Age_ipsi, Age_contra, color = Class)) +
#   geom_point(size = 0.5) +
#   geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.25) +
#   geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.25) +
#   facet_grid(~Perturbation) + theme_minimal()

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
    summarise(tost_onesample(Dist, delta = del), .groups = "drop")
  res$Delta <- del
  stat_df <- rbind(stat_df, res)
}
write.csv(stat_df, paste0("data/figure/", script_prefix, "_effect_on_contra_tost.csv"))
# stat_df %>% ggplot(aes(delta, p_tost, color = Perturbation)) + geom_line() + facet_grid(~Covariate)




