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

# install.packages("ggeffects") # ver 2.3.2
library(ggeffects)

# install.packages("mediation") # ver 4.5.1
library(mediation)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))

metadata <- read.csv("data/original/0_human_metadata_ver2.csv")


simu_sigma <- read.csv("data/processed/s2_3_simulated_sigma_v2.csv", row.names = 1)

simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)
NR_sigma <- infraslow_df[, -1:-10]
NR_sigma <- NR_sigma %>% group_by(data.ID, Episode) %>% summarise(Phase = paste(Phase, collapse = ""))
NR_sigma <- NR_sigma %>% group_by(data.ID) %>% mutate(n = length(data.ID)) %>% dplyr::filter(n >= 5)

# > length(unique(NR_sigma$data.ID))
# [1] 247


NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

NR_sigma_ratio <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% 
  summarise(Ratio = sum(Ratio), Duration = mean(Duration), Count = length(Phase) / (unique(L) / 60 / 7)) %>%
  group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0, Duration = 0, Count = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), Duration = mean(Duration), Count = mean(Count))
NR_sigma_ratio$Type <- "Observed"


simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 5), episode = x["Group"])
}))
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Ratio = sum(Ratio), Duration = mean(Duration), Count = length(Phase) / (unique(L) / 60 / 7)) %>%
  group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0, Duration = 0, Count = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), Duration = mean(Duration), Count = mean(Count))
simu_sigma_ratio$Type <- "Simulated"
simu_sigma_ratio$data.ID <- as.character(simu_sigma_ratio$data.ID)

sigma_phase_obs_simu <- rbind(NR_sigma_ratio, simu_sigma_ratio)
write.csv(sigma_phase_obs_simu, paste0("data/processed/", script_prefix, "_mean_phase_count_duration_ratio.csv"))

sigma_phase_ratio <- sigma_phase_obs_simu %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Ratio[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Ratio / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))

sigma_phase_ratio_summary <- sigma_phase_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))


sigma_phase_duration <- sigma_phase_obs_simu %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Duration[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Duration / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_duration, paste0("data/stat/", script_prefix, "_mean_phase_duration_within_epoch.csv"))

sigma_phase_duration_summary <- sigma_phase_duration %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_duration_summary, paste0("data/figure/", script_prefix, "_mean_phase_duration_within_epoch.csv"))


sigma_phase_count <- sigma_phase_obs_simu %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Count[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Count / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_count, paste0("data/stat/", script_prefix, "_mean_phase_count_within_epoch.csv"))

sigma_phase_count_summary <- sigma_phase_count %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_count_summary, paste0("data/figure/", script_prefix, "_mean_phase_count_within_epoch.csv"))


# sigma_phase_obs_simu <- read.csv(paste0("data/processed/", script_prefix, "_mean_phase_count_duration_ratio.csv"), row.names = 1)
NR_sigma_ratio <- subset(sigma_phase_obs_simu, Type == "Observed")

NR_sigma_ratio$Age <- metadata$Age[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Sex <- metadata$Sex[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Study <- metadata$Author[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Channel <- metadata$Regularized_channels[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Phase <- factor(c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_ratio$Phase, 1:4)],
                               levels = c("Rise", "Peak", "Fall", "Trough"))

write.csv(NR_sigma_ratio, paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))
write.csv(NR_sigma_ratio, paste0("data/stat/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))


sigma_duration_ratio <- NR_sigma_ratio
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

age_raw_vals <- seq(20, 100, 5)
age_scaled_vals <- (age_raw_vals - 50) / 10  # -1, 0, 1

pred_list <- list()
model_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID + Study), data = df, family = gaussian())
  model_list[[ph]] <- model
  pr <- ggpredict(
    model,
    terms = c(
      "Time_bin [1:7]",
      paste0("Age [", paste(age_scaled_vals, collapse = ","), "]")
    )
  )
  pr$Phase <- ph
  pr$Time_bin <- pr$x
  pr$Age_scaled <- as.numeric(as.character(pr$group))
  pr$Age <- pr$Age_scaled * 10 + 50
  pred_list[[paste0("Phase_", ph)]] <- pr
}

pred_all <- bind_rows(pred_list)
pred_all <- as.data.frame(pred_all)

write.csv(pred_all, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_duration_with_age.csv"))
saveRDS(model_list, paste0("data/processed/", script_prefix, "_N2_mean_phase_duration_with_age_model.rds"))

model_list <- readRDS(paste0("data/processed/", script_prefix, "_N2_mean_phase_duration_with_age_model.rds"))
model_sum <- do.call(rbind, lapply(model_list, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y
}))
model_sum$Phase <- rep(names(model_list), each = 4)
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$p_adj <- pmin(1, model_sum$`Pr(>|z|)` * 4) # 4 types of phases
model_sum$sig.lvl <- ifelse(model_sum$p_adj < 0.05, ifelse(model_sum$p_adj < 0.01, ifelse(model_sum$p_adj < 0.001, "***", "**"), "*"), "")
write.csv(model_sum, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_duration_with_age_effect_size_summary.csv"))


pred_list <- list()
model_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Count ~ Time_bin * Age + (1 | data.ID + Study), data = df, family = gaussian())
  model_list[[ph]] <- model
  pr <- ggpredict(
    model,
    terms = c(
      "Time_bin [1:7]",
      paste0("Age [", paste(age_scaled_vals, collapse = ","), "]")
    )
  )
  pr$Phase <- ph
  pr$Time_bin <- pr$x
  pr$Age_scaled <- as.numeric(as.character(pr$group))
  pr$Age <- pr$Age_scaled * 10 + 50
  pred_list[[paste0("Phase_", ph)]] <- pr
}

pred_all <- bind_rows(pred_list)
pred_all <- as.data.frame(pred_all)

write.csv(pred_all, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_count_with_age.csv"))
saveRDS(model_list, paste0("data/processed/", script_prefix, "_N2_mean_phase_count_with_age_model.rds"))

model_list <- readRDS(paste0("data/processed/", script_prefix, "_N2_mean_phase_count_with_age_model.rds"))
model_sum <- do.call(rbind, lapply(model_list, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y
}))
model_sum$Phase <- rep(names(model_list), each = 4)
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$p_adj <- pmin(1, model_sum$`Pr(>|z|)` * 4) # 4 types of phases
model_sum$sig.lvl <- ifelse(model_sum$p_adj < 0.05, ifelse(model_sum$p_adj < 0.01, ifelse(model_sum$p_adj < 0.001, "***", "**"), "*"), "")
write.csv(model_sum, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_count_with_age_effect_size_summary.csv"))



NR_sigma_ratio <- read.csv(paste0("data/stat/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"), row.names = 1)
sigma_duration_ratio <- NR_sigma_ratio
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

df_wide_dur <- sigma_duration_ratio %>%
  dplyr::filter(Phase %in% c("Peak", "Trough")) %>%
  dplyr::select(data.ID, Time_bin, Age, Sex, Study, Channel, Phase, Duration) %>%
  pivot_wider(names_from = Phase, values_from = Duration)
df_dur <- mediation_analysis(df_wide_dur)
df_dur_sum <- df_dur %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                       Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()

df_wide_cnt <- sigma_duration_ratio %>%
  dplyr::filter(Phase %in% c("Peak", "Trough")) %>%
  dplyr::select(data.ID, Time_bin, Age, Sex, Study, Channel, Phase, Count) %>%
  pivot_wider(names_from = Phase, values_from = Count)
df_cnt <- mediation_analysis(df_wide_cnt)
df_cnt_sum <- df_cnt %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                       Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()

write.csv(df_dur_sum, paste0("data/figure/", script_prefix, "_N2_peak_trough_duration_mediation.csv"))
write.csv(df_cnt_sum, paste0("data/figure/", script_prefix, "_N2_peak_trough_count_mediation.csv"))


df_dur <- mediation_analysis_study_fix(df_wide_dur)
df_dur_sum <- df_dur %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                       Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()
df_cnt <- mediation_analysis_study_fix(df_wide_cnt)
df_cnt_sum <- df_cnt %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                       Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()

write.csv(df_dur_sum, paste0("data/figure/", script_prefix, "_N2_peak_trough_duration_mediation_study_fix.csv"))
write.csv(df_cnt_sum, paste0("data/figure/", script_prefix, "_N2_peak_trough_count_mediation_study_fix.csv"))




NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

NR_sigma_ratio <- NR_sigma_ratio %>% group_by(Phase, data.ID, episode, L, Time_bin) %>% 
  summarise(Duration = mean(Duration)) %>%
  group_by(data.ID, episode, Phase, L) %>% complete(Time_bin = 1:7, fill = list(Duration = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(L = mean(L), Duration = mean(Duration))

df_long <- NR_sigma_ratio

df_long$Age <- metadata$Age[match(df_long$data.ID, metadata$Data_ID)]
df_long$Study <- metadata$Author[match(df_long$data.ID, metadata$Data_ID)]
df_long$Age <- (df_long$Age - 50) / 10
res_peak <- mediation_analysis_duration_study_fix(subset(df_long, Phase == "2"))
res_peak_sum <- res_peak %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                       Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()
res_trough <- mediation_analysis_duration_study_fix(subset(df_long, Phase == "4"))
res_trough_sum <- res_trough %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                           Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()

write.csv(res_peak_sum, paste0("data/figure/", script_prefix, "_N2_peak_duration_mediation_by_bout_length.csv"))
write.csv(res_trough_sum, paste0("data/figure/", script_prefix, "_N2_trough_duration_mediation_by_bout_length.csv"))


simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, L = sum(l), Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 5), 
             episode = as.numeric(x["Group"]))
}))

simu_sigma_ratio_age <- simu_sigma_ratio

simu_sigma_ratio_age$Time_bin <- cut(simu_sigma_ratio_age$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio_age <- simu_sigma_ratio_age %>% group_by(Phase, data.ID, episode, L, Time_bin) %>% 
  summarise(Duration = mean(Duration)) %>%
  group_by(data.ID, episode, Phase, L) %>% complete(Time_bin = 1:7, fill = list(Duration = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(L = mean(L), Duration = mean(Duration))

simu_sigma_ratio_age$Phase <- factor(c("Rise", "Peak", "Fall", "Trough")[match(simu_sigma_ratio_age$Phase, 1:4)],
                                     levels = c("Rise", "Peak", "Fall", "Trough"))

write.csv(simu_sigma_ratio_age, paste0("data/figure/", script_prefix, "_simu_mean_phase_duration_with_bout_length.csv"))
write.csv(simu_sigma_ratio_age, paste0("data/stat/", script_prefix, "_simu_mean_phase_duration_with_bout_length.csv"))


pred_list <- list()
dur_raw_vals <- seq(range(simu_sigma_ratio_age$L)[1], range(simu_sigma_ratio_age$L)[2], length.out = 20)
m <- mean(simu_sigma_ratio_age$L)
s <- sd(simu_sigma_ratio_age$L)
dur_scaled_vals <- (dur_raw_vals - m) / s
simu_sigma_ratio_age$L_scaled <- scale(simu_sigma_ratio_age$L)[,1]

for (ph in unique(simu_sigma_ratio_age$Phase)) {
  df <- simu_sigma_ratio_age %>% dplyr::filter(Phase == ph)
  
  model <- glmmTMB(Duration ~ Time_bin * L_scaled + (1 | data.ID), data = df, family = gaussian())
  
  pr <- ggpredict(
    model,
    terms = c(
      "Time_bin [1:7]",
      paste0("L_scaled [", paste(dur_scaled_vals, collapse = ","), "]")
    )
  )
  
  pr$Phase <- ph
  pr$Time_bin <- pr$x
  pr$L_scaled <- as.numeric(as.character(pr$group))
  pr$L <- pr$L_scaled * s + m
  
  pred_list[[paste0("Phase_", ph)]] <- pr
}

pred_all <- bind_rows(pred_list)
pred_all <- as.data.frame(pred_all)

write.csv(pred_all, paste0("data/figure/", script_prefix, "_simu_predicted_mean_phase_duration_with_bout_length.csv"))


NR_sigma_ratio$L_scaled <- scale(NR_sigma_ratio$L)[,1]
NR_sigma_ratio$Type <- "Observed"
NR_sigma_ratio$Phase <- factor(c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_ratio$Phase, 1:4)], levels = c("Rise", "Peak", "Fall", "Trough"))
simu_sigma_ratio_age$Type <- "Simulated"
simu_sigma_ratio_age$data.ID <- as.character(simu_sigma_ratio_age$data.ID)
dur_df <- rbind(NR_sigma_ratio, simu_sigma_ratio_age)

write.csv(dur_df, paste0("data/figure/", script_prefix, "_simu_obs_duration_vs_bout_length.csv"))


duration_df <- NR_sigma %>% group_by(data.ID) %>% summarise(Duration = mean(nchar(Phase)))
duration_df$Age <- metadata$Age[match(duration_df$data.ID, metadata$Data_ID)]

write.csv(duration_df, paste0("data/figure/", script_prefix, "_N2_mean_duration.csv"))
write.csv(duration_df, paste0("data/stat/", script_prefix, "_N2_mean_duration.csv"))



