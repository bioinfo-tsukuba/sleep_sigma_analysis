library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
# install.packages("lme4")
library(lme4)
# install.packages("emmeans")
library(emmeans)
# install.packages("glmmTMB")
library(glmmTMB)
# install.packages("ggeffects") # ver 2.3.2
library(ggeffects)



script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))

metadata <- read.csv("data/original/0_human_metadata_ver2.csv")


simu_sigma <- read.csv("data/processed/s2_3_simulated_sigma_v2.csv", row.names = 1)

simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)
infraslow_df$Next[infraslow_df$Next %in% c("MT", "Unknown")] <- "W"
infraslow_df$Previous[infraslow_df$Previous %in% c("MT", "Unknown")] <- "W"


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
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
NR_sigma_ratio <- NR_sigma_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
NR_sigma_ratio$Type <- "Observed"


simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 18), episode = x["Group"])
}))
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
simu_sigma_ratio$Type <- "LSS"
simu_sigma_ratio$data.ID <- as.character(simu_sigma_ratio$data.ID)

simu_sigma_ratio_low <- simu_sigma_ratio

simu_sigma <- read.csv("data/processed/s2_3_simulated_sigma_v2_RSS.csv", row.names = 1)

simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))

simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 18), episode = x["Group"])
}))
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
simu_sigma_ratio$Type <- "RSS"
simu_sigma_ratio$data.ID <- as.character(simu_sigma_ratio$data.ID)


sigma_phase_obs_simu <- rbind(NR_sigma_ratio, simu_sigma_ratio_low, simu_sigma_ratio)
write.csv(sigma_phase_obs_simu, paste0("data/processed/", script_prefix, "_mean_phase_ratio.csv"))

sigma_phase_ratio <- sigma_phase_obs_simu %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Ratio, na.rm = TRUE),
    Ratio = Ratio / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))

sigma_phase_ratio_summary <- sigma_phase_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))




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



NR_sigma_ratio <- read.csv(paste0("data/figure/s2_4b_N2_mean_phase_proportion_with_metadata.csv"), row.names = 1)
sigma_duration_ratio <- NR_sigma_ratio
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

age_raw_vals <- seq(20, 100, 5)
age_scaled_vals <- (age_raw_vals - 50) / 10  # -1, 0, 1

pred_list <- list()
model_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | Study), data = df)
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
  pr <- as.data.frame(pr)
  pr$predicted_pct_int <- pr$predicted / coefficients(summary(model))$cond[1,1]
  pred_list[[paste0("Phase_", ph)]] <- pr
}

pred_all <- bind_rows(pred_list)
pred_all <- as.data.frame(pred_all)

write.csv(pred_all, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age.csv"))
saveRDS(model_list, paste0("data/processed/", script_prefix, "_N2_mean_phase_proportion_with_age_model.rds"))

model_list <- readRDS(paste0("data/processed/", script_prefix, "_N2_mean_phase_proportion_with_age_model.rds"))
model_sum <- do.call(rbind, lapply(model_list, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y
}))
model_sum$Phase <- rep(names(model_list), each = 4)
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$p_adj <- pmin(1, model_sum$`Pr(>|z|)` * 4) # 4 types of phases
model_sum$sig.lvl <- ifelse(model_sum$p_adj < 0.05, ifelse(model_sum$p_adj < 0.01, ifelse(model_sum$p_adj < 0.001, "***", "**"), "*"), "")
write.csv(model_sum, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age_effect_size_summary.csv"))




NR_sigma_ratio <- read.csv(paste0("data/figure/s2_4b_N2_mean_phase_proportion_with_metadata.csv"), row.names = 1)
sigma_duration_ratio <- subset(NR_sigma_ratio, Time_bin %in% 2:6)
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

model_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | data.ID), data = df)
  model_list[[ph]] <- model
}

saveRDS(model_list, paste0("data/processed/s2_4b_N2_mean_phase_proportion_with_age_model_2_to_6_timebin.rds"))

model_list <- readRDS(paste0("data/processed/s2_4b_N2_mean_phase_proportion_with_age_model_2_to_6_timebin.rds"))
model_sum <- do.call(rbind, lapply(model_list, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y
}))
model_sum$Phase <- rep(names(model_list), each = 4)
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$p_adj <- pmin(1, model_sum$`Pr(>|z|)` * 4) # 4 types of phases
model_sum$sig.lvl <- ifelse(model_sum$p_adj < 0.05, ifelse(model_sum$p_adj < 0.01, ifelse(model_sum$p_adj < 0.001, "***", "**"), "*"), "")
write.csv(model_sum, paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age_effect_size_summary_2_to_6_timebin.csv"))



