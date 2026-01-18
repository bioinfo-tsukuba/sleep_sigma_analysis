library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)

# install.packages("ggeffects") # ver 2.3.2
library(ggeffects)

script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


metadata <- read.csv("data/original/0_human_metadata_ver2.csv")
infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)
NR_sigma <- infraslow_df[, -1:-10]
NR_sigma <- NR_sigma %>% group_by(data.ID, Episode) %>% summarise(Phase = paste(Phase, collapse = ""))
NR_sigma <- NR_sigma %>% group_by(data.ID) %>% mutate(n = length(data.ID)) %>% dplyr::filter(n >= 5)

# > length(unique(NR_sigma$data.ID))
# [1] 247


simu_sigma <- read.csv("data/processed/s2_3_simulated_sigma_v2.csv", row.names = 1)
simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 7), include.lowest = T, labels = F)

NR_sigma_ratio <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Ratio = sum(Ratio)) %>%
  group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:6, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
NR_sigma_ratio$Type <- "Observed"


simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 5), episode = x["Group"])
}))
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 7), include.lowest = T, labels = F)
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Ratio = sum(Ratio)) %>%
  group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:6, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
simu_sigma_ratio$Type <- "Simulated"
simu_sigma_ratio$data.ID <- as.character(simu_sigma_ratio$data.ID)


sigma_phase_ratio <- rbind(NR_sigma_ratio, simu_sigma_ratio) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Ratio[Time_bin %in% c(3, 4)], na.rm = TRUE),
    Ratio = Ratio / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))

sigma_phase_ratio_summary <- sigma_phase_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))


sigma_phase_ratio <- read.csv(paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch.csv"), row.names = 1)
sigma_phase_ratio <- subset(sigma_phase_ratio, Type == "Observed")
sigma_phase_ratio_ms <- read.csv(paste0("data/stat/s1_6_mean_phase_proportion_within_epoch.csv"), row.names = 1)
sigma_phase_ratio_ms <- subset(sigma_phase_ratio_ms, Type == "Observed")

ratio_spe_df <- cbind(rbind(sigma_phase_ratio, sigma_phase_ratio_ms), 
                      data.frame(Species = rep(c("Human", "Mouse"), c(nrow(sigma_phase_ratio), nrow(sigma_phase_ratio_ms)))))
ratio_spe_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ratio_spe_df$Phase, 1:4)]

write.csv(ratio_spe_df, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch_species.csv"))

ratio_spe_df_summary <- ratio_spe_df %>% group_by(Phase, Species, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(ratio_spe_df_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_species.csv"))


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
  
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | data.ID), data = df, family = gaussian())
  model_list[[ph]] <- model
  
  pr <- ggpredict(
    model,
    terms = c(
      "Time_bin [1:6]",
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

write.csv(pred_all, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age.csv"))
saveRDS(model_list, paste0("data/processed/", script_prefix, "_N2_mean_phase_proportion_with_age_model.rds"))


simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = sum(l), Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 5), episode = x["Group"])
}))

simu_sigma_ratio_age <- simu_sigma_ratio[order(simu_sigma_ratio$Duration), ]
simu_sigma_ratio_age$episode <- as.numeric(factor(simu_sigma_ratio_age$episode, unique(simu_sigma_ratio_age$episode)))
simu_sigma_ratio_age$data.ID <- ceiling(simu_sigma_ratio_age$episode / 5)

simu_sigma_ratio_age$Time_bin <- cut(simu_sigma_ratio_age$Time, breaks = seq(0, 1, length.out = 7), include.lowest = T, labels = F)
simu_sigma_ratio_age <- simu_sigma_ratio_age %>% group_by(Phase, data.ID, episode, Duration, Time_bin) %>% 
  summarise(Ratio = sum(Ratio)) %>%
  group_by(data.ID, episode, Phase, Duration) %>% complete(Time_bin = 1:6, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), Duration = mean(Duration))

simu_sigma_ratio_age$Phase <- factor(c("Rise", "Peak", "Fall", "Trough")[match(simu_sigma_ratio_age$Phase, 1:4)],
                                     levels = c("Rise", "Peak", "Fall", "Trough"))

write.csv(simu_sigma_ratio_age, paste0("data/figure/", script_prefix, "_simu_mean_phase_proportion_with_metadata.csv"))
write.csv(simu_sigma_ratio_age, paste0("data/stat/", script_prefix, "_simu_mean_phase_proportion_with_metadata.csv"))


pred_list <- list()
dur_raw_vals <- seq(120, 3000, length.out = 20)
m <- mean(simu_sigma_ratio_age$Duration)
s <- sd(simu_sigma_ratio_age$Duration)
dur_scaled_vals <- (dur_raw_vals - m) / s
simu_sigma_ratio_age$Duration <- scale(simu_sigma_ratio_age$Duration)[,1]

for (ph in unique(simu_sigma_ratio_age$Phase)) {
  df <- simu_sigma_ratio_age %>% filter(Phase == ph)
  
  model <- glmmTMB(Ratio ~ Time_bin * Duration + (1 | data.ID), data = df, family = gaussian())
  
  pr <- ggpredict(
    model,
    terms = c(
      "Time_bin [1:6]",
      paste0("Duration [", paste(dur_scaled_vals, collapse = ","), "]")
    )
  )
  
  pr$Phase <- ph
  pr$Time_bin <- pr$x
  pr$Dur_scaled <- as.numeric(as.character(pr$group))
  pr$Duration <- pr$Dur_scaled * s + m
  
  pred_list[[paste0("Phase_", ph)]] <- pr
}

pred_all <- bind_rows(pred_list)
pred_all <- as.data.frame(pred_all)

write.csv(pred_all, paste0("data/figure/", script_prefix, "_simu_predicted_mean_phase_proportion_with_age.csv"))


duration_df <- NR_sigma %>% group_by(data.ID) %>% summarise(Duration = mean(nchar(Phase)))
duration_df$Age <- metadata$Age[match(duration_df$data.ID, metadata$Data_ID)]

write.csv(duration_df, paste0("data/figure/", script_prefix, "_N2_mean_duration.csv"))
write.csv(duration_df, paste0("data/stat/", script_prefix, "_N2_mean_duration.csv"))



