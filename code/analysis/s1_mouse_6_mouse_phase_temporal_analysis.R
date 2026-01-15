library(dplyr)
library(purrr)
library(tibble)


setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


NR_sigma <- read.csv(paste0("data/processed/s1_5_smooth_sigma_and_predicted_phase.csv"))
simu_sigma <- read.csv(paste0("data/processed/s1_5_simulated_sigma.csv"))
simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))

NR_sigma <- NR_sigma %>% group_by(data.ID, episode) %>% summarise(Phase = paste(Phase, collapse = ""))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


NR_sigma_duration <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Count = r$lengths, Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["episode"])
}))
NR_sigma_duration$Time_bin <- cut(NR_sigma_duration$Time, breaks = seq(0, 1, length.out = 7), include.lowest = T, labels = F)
NR_sigma_duration <- NR_sigma_duration %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Count))
NR_sigma_duration$Type <- "Observed"

simu_sigma_duration <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Count = r$lengths, Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 120), episode = x["Group"])
}))
simu_sigma_duration$Time_bin <- cut(simu_sigma_duration$Time, breaks = seq(0, 1, length.out = 7), include.lowest = T, labels = F)
simu_sigma_duration <- simu_sigma_duration %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Count))
simu_sigma_duration$Type <- "Simulated"
simu_sigma_duration$data.ID <- as.character(simu_sigma_duration$data.ID)


sigma_duration_ratio <- rbind(NR_sigma_duration, simu_sigma_duration) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Duration[Time_bin %in% c(3, 4)], na.rm = TRUE),
    Ratio = Duration / baseline
  ) %>%
  ungroup()
write.csv(sigma_duration_ratio, paste0("data/stat/", script_prefix, "_mean_duration_within_epoch.csv"))

sigma_duration_ratio_summary <- sigma_duration_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_duration_ratio_summary, paste0("data/figure/", script_prefix, "_mean_duration_within_epoch.csv"))


NR_sigma <- read.csv(paste0("data/processed/s1_5_smooth_sigma_and_predicted_phase.csv"))
NR_sigma <- NR_sigma %>% group_by(data.ID, episode, next.state) %>% summarise(Phase = paste(Phase, collapse = ""))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


NR_sigma_duration <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Count = r$lengths, Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["episode"], Next = x["next.state"])
}))
NR_sigma_duration$Time_bin <- cut(NR_sigma_duration$Time, breaks = seq(0, 1, length.out = 7), include.lowest = T, labels = F)
NR_sigma_duration <- NR_sigma_duration %>% group_by(Phase, Next, data.ID, Time_bin) %>% summarise(Duration = mean(Count))

NR_sigma_duration <- NR_sigma_duration %>% dplyr::filter(Next != "Unknown")
write.csv(NR_sigma_duration, paste0("data/stat/", script_prefix, "_mean_duration_within_epoch_and_next_state.csv"))

NR_sigma_duration_summary <- NR_sigma_duration %>% group_by(Phase, Next, Time_bin) %>%
  summarise(sd = sd(Duration), Duration = mean(Duration))
write.csv(NR_sigma_duration_summary, paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_and_next_state.csv"))




NR_sigma_duration <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  ph_seq <- strsplit(x["Phase"], "")[[1]]
  r <- rle(ph_seq)
  epochs <- (cumsum(r$lengths) + cumsum(c(0, r$lengths[-length(r$lengths)]))) / 2
  df <- data.frame(Time = epochs, Phase = r$values)
  out_df <- data.frame()
  for (i in unique(df$Phase)) {
    sub_df <- subset(df, Phase == i)
    sub_df$Phase_to_phase <- diff(c(0, sub_df$Time))
    Time <- sub_df$Time[-nrow(sub_df)] + sub_df$Phase_to_phase[-1] / 2
    sub_df <- sub_df[-1, ]
    sub_df$Time <- Time
    sub_df$Scaled_time <- Time / nchar(x["Phase"])
    out_df <- rbind(out_df, sub_df)
  }
  if (nrow(out_df) > 0) {
    out_df$data.ID <- x["data.ID"]
    out_df$episode <- x["episode"]
    out_df
  }
}))
NR_sigma_duration$Time_bin <- cut(NR_sigma_duration$Scaled_time, breaks = seq(0, 1, length.out = 7), labels = F, include.lowest = T)
NR_sigma_duration$Type <- "Observed"

simu_sigma_duration <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  ph_seq <- strsplit(x["Phase"], "")[[1]]
  r <- rle(ph_seq)
  epochs <- (cumsum(r$lengths) + cumsum(c(0, r$lengths[-length(r$lengths)]))) / 2
  df <- data.frame(Time = epochs, Phase = r$values)
  out_df <- data.frame()
  for (i in unique(df$Phase)) {
    sub_df <- subset(df, Phase == i)
    sub_df$Phase_to_phase <- diff(c(0, sub_df$Time))
    Time <- sub_df$Time[-nrow(sub_df)] + sub_df$Phase_to_phase[-1] / 2
    sub_df <- sub_df[-1, ]
    sub_df$Time <- Time
    sub_df$Scaled_time <- Time / nchar(x["Phase"])
    out_df <- rbind(out_df, sub_df)
  }
  if (nrow(out_df) > 0) {
    out_df$data.ID <- as.character(ceiling(as.numeric(x["Group"]) / 120))
    out_df$episode <- x["Group"]
    out_df
  }
}))
simu_sigma_duration$Time_bin <- cut(simu_sigma_duration$Scaled_time, breaks = seq(0, 1, length.out = 7), labels = F, include.lowest = T)
simu_sigma_duration$Type <- "Simulated"


df <- rbind(NR_sigma_duration, simu_sigma_duration)
sigma_duration_ratio <- df %>%
  group_by(Type, Phase, data.ID, Time_bin) %>% summarise(Phase_to_phase = mean(Phase_to_phase)) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Phase_to_phase[Time_bin %in% c(3, 4)], na.rm = TRUE),
    Ratio = Phase_to_phase / baseline
  ) %>%
  ungroup()
write.csv(sigma_duration_ratio, paste0("data/stat/", script_prefix, "_phase_to_phase_duration.csv"))

sigma_duration_ratio_summary <- sigma_duration_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_duration_ratio_summary, paste0("data/figure/", script_prefix, "_phase_to_phase_duration.csv"))



NR_sigma_duration <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  ph_seq <- strsplit(x["Phase"], "")[[1]]
  r <- rle(ph_seq)
  epochs <- (cumsum(r$lengths) + cumsum(c(0, r$lengths[-length(r$lengths)]))) / 2
  df <- data.frame(Time = epochs, Phase = r$values)
  out_df <- data.frame()
  for (i in unique(df$Phase)) {
    sub_df <- subset(df, Phase == i)
    sub_df$Phase_to_phase <- diff(c(0, sub_df$Time))
    Time <- sub_df$Time[-nrow(sub_df)] + sub_df$Phase_to_phase[-1] / 2
    sub_df <- sub_df[-1, ]
    sub_df$Time <- Time
    sub_df$Scaled_time <- Time / nchar(x["Phase"])
    out_df <- rbind(out_df, sub_df)
  }
  if (nrow(out_df) > 0) {
    out_df$data.ID <- x["data.ID"]
    out_df$episode <- x["episode"]
    out_df$Next <- x["next.state"]
    out_df
  }
}))
NR_sigma_duration$Time_bin <- cut(NR_sigma_duration$Scaled_time, breaks = seq(0, 1, length.out = 7), labels = F, include.lowest = T)

NR_sigma_duration <- NR_sigma_duration %>% group_by(Phase, Next, data.ID, Time_bin) %>% summarise(Duration = mean(Phase_to_phase))
NR_sigma_duration <- NR_sigma_duration %>% dplyr::filter(Next != "Unknown")
write.csv(NR_sigma_duration, paste0("data/stat/", script_prefix, "_phase_to_phase_duration_and_next_state.csv"))

NR_sigma_duration_summary <- NR_sigma_duration %>% group_by(Phase, Next, Time_bin) %>%
  summarise(sd = sd(Duration), Duration = mean(Duration))
write.csv(NR_sigma_duration_summary, paste0("data/figure/", script_prefix, "_phase_to_phase_duration_and_next_state.csv"))




NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Phase = r$values, Time = time, data.ID = x["data.ID"], episode = as.numeric(x["episode"]))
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
  
  data.frame(Ratio = l / sum(l), Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 120), episode = x["Group"])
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


NR_sigma <- read.csv(paste0("data/processed/s1_5_smooth_sigma_and_predicted_phase.csv"))
NR_sigma <- NR_sigma %>% group_by(data.ID, episode, next.state) %>% summarise(Phase = paste(Phase, collapse = ""))

NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["episode"], Next = x["next.state"])
}))
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 7), include.lowest = T, labels = F)

NR_sigma_ratio <- NR_sigma_ratio %>% dplyr::filter(Next != "Unknown") %>% 
  group_by(Phase, Next, data.ID, Time_bin, episode) %>% summarise(Ratio = sum(Ratio)) %>%
  group_by(data.ID, Next, episode, Phase) %>% complete(Time_bin = 1:6, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, Next, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))

write.csv(NR_sigma_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch_and_next_state.csv"))

NR_sigma_ratio_summary <- NR_sigma_ratio %>% group_by(Phase, Next, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio))
write.csv(NR_sigma_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_and_next_state.csv"))

