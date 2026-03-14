library(dplyr)
library(purrr)
library(tibble)


setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")

NR_sigma <- read.csv(paste0("data/processed/s1_5_smooth_sigma_and_predicted_phase.csv"))
NR_sigma <- NR_sigma %>% group_by(data.ID, episode, next.state) %>% summarise(Phase = paste(Phase, collapse = ""))

simu_sigma <- read.csv(paste0("data/processed/s1_5b_simulated_sigma.csv"))
simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], 
             episode = as.numeric(x["episode"]), Next = x["next.state"])
}))

simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
             Phase = r$values, Time = time, 
             data.ID = ceiling(as.numeric(x["Group"]) / 120), episode = as.numeric(x["Group"]))
}))


NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)


## Proportion analysis
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Ratio = sum(Ratio), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Ratio[(length(n) + 1) : i] <- 0
    y
  }
}))
df_ratio <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_ratio$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Ratio = sum(Ratio))
df_simu_ratio <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_simu_ratio$Type <- "Simulated"
df_simu_ratio$data.ID <- as.character(df_simu_ratio$data.ID)

sigma_phase_ratio <- rbind(df_ratio, df_simu_ratio) %>%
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


## Duration analysis
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Duration[(length(n) + 1) : i] <- 0
    y
  }
}))
df_durat <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_durat$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_simu_durat <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Duration = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_simu_durat$Type <- "Simulated"
df_simu_durat$data.ID <- as.character(df_simu_durat$data.ID)

sigma_phase_durat <- rbind(df_durat, df_simu_durat) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Duration[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Duration / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_durat, paste0("data/stat/", script_prefix, "_mean_duration_within_epoch.csv"))

sigma_phase_durat_summary <- sigma_phase_durat %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_durat_summary, paste0("data/figure/", script_prefix, "_mean_duration_within_epoch.csv"))




## Duration analysis, no 0 filling
df_sum <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_durat <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_durat$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_simu_durat <- df_simu %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_simu_durat$Type <- "Simulated"
df_simu_durat$data.ID <- as.character(df_simu_durat$data.ID)

sigma_phase_durat <- rbind(df_durat, df_simu_durat) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Duration[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Duration / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_durat, paste0("data/stat/", script_prefix, "_mean_duration_within_epoch_no_zero_fill.csv"))

sigma_phase_durat_summary <- sigma_phase_durat %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_durat_summary, paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_no_zero_fill.csv"))



## Count analysis
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Count = length(Time) / (unique(L) / 6 / 60), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Count[(length(n) + 1) : i] <- 0
    y
  }
}))
df_count <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Count = mean(Count))
df_count$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Count = length(Time) / (unique(L) / 6 / 60), .groups = "drop")
df_simu_count <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Count = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Count = mean(Count))
df_simu_count$Type <- "Simulated"
df_simu_count$data.ID <- as.character(df_simu_count$data.ID)

sigma_phase_count <- rbind(df_count, df_simu_count) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Count[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Count / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_count, paste0("data/stat/", script_prefix, "_mean_count_within_epoch.csv"))

sigma_phase_count_summary <- sigma_phase_count %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_count_summary, paste0("data/figure/", script_prefix, "_mean_count_within_epoch.csv"))




NR_sigma <- read.csv(paste0("data/processed/s1_5_smooth_sigma_and_predicted_phase.csv"))
NR_sigma <- NR_sigma %>% group_by(data.ID, episode, next.state) %>% summarise(Phase = paste(Phase, collapse = ""))

simu_sigma <- read.csv(paste0("data/processed/s1_5_simulated_sigma.csv"))
simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  str <- strsplit(x["Phase"], "")[[1]]
  str <- str[c(-1:-5, -length(str):-(length(str)-4))]
  r <- rle(str)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], 
             episode = as.numeric(x["episode"]), Next = x["next.state"])
}))

simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  str <- strsplit(x["Phase"], "")[[1]]
  str <- str[c(-1:-5, -length(str):-(length(str)-4))]
  r <- rle(str)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
             Phase = r$values, Time = time, 
             data.ID = ceiling(as.numeric(x["Group"]) / 120), episode = as.numeric(x["Group"]))
}))


NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)


## Proportion analysis
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Ratio = sum(Ratio), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Ratio[(length(n) + 1) : i] <- 0
    y
  }
}))
df_ratio <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_ratio$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Ratio = sum(Ratio))
df_simu_ratio <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_simu_ratio$Type <- "Simulated"
df_simu_ratio$data.ID <- as.character(df_simu_ratio$data.ID)

sigma_phase_ratio <- rbind(df_ratio, df_simu_ratio) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Ratio[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Ratio / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch_10_cut.csv"))

sigma_phase_ratio_summary <- sigma_phase_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_10_cut.csv"))


## Duration analysis
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Duration[(length(n) + 1) : i] <- 0
    y
  }
}))
df_durat <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_durat$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_simu_durat <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Duration = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_simu_durat$Type <- "Simulated"
df_simu_durat$data.ID <- as.character(df_simu_durat$data.ID)

sigma_phase_durat <- rbind(df_durat, df_simu_durat) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Duration[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Duration / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_durat, paste0("data/stat/", script_prefix, "_mean_duration_within_epoch_10_cut.csv"))

sigma_phase_durat_summary <- sigma_phase_durat %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_durat_summary, paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_10_cut.csv"))




## Duration analysis, no 0 filling
df_sum <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_durat <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_durat$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop")
df_simu_durat <- df_simu %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Duration = mean(Duration))
df_simu_durat$Type <- "Simulated"
df_simu_durat$data.ID <- as.character(df_simu_durat$data.ID)

sigma_phase_durat <- rbind(df_durat, df_simu_durat) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Duration[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Duration / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_durat, paste0("data/stat/", script_prefix, "_mean_duration_within_epoch_no_zero_fill_10_cut.csv"))

sigma_phase_durat_summary <- sigma_phase_durat %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_durat_summary, paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_no_zero_fill_10_cut.csv"))



## Count analysis
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Count = length(Time) / (unique(L) / 6 / 60), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Count[(length(n) + 1) : i] <- 0
    y
  }
}))
df_count <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Count = mean(Count))
df_count$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Count = length(Time) / (unique(L) / 6 / 60), .groups = "drop")
df_simu_count <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Count = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Count = mean(Count))
df_simu_count$Type <- "Simulated"
df_simu_count$data.ID <- as.character(df_simu_count$data.ID)

sigma_phase_count <- rbind(df_count, df_simu_count) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Count[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Count / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_count, paste0("data/stat/", script_prefix, "_mean_count_within_epoch_10_cut.csv"))

sigma_phase_count_summary <- sigma_phase_count %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_count_summary, paste0("data/figure/", script_prefix, "_mean_count_within_epoch_10_cut.csv"))





## Proportion analysis, not density
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Ratio = sum(Ratio), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Ratio[(length(n) + 1) : i] <- 0
    y
  }
}))
df_ratio <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_ratio <- df_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
df_ratio$Type <- "Observed"

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Ratio = sum(Ratio))
df_simu_ratio <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_simu_ratio <- df_simu_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
df_simu_ratio$Type <- "Simulated"
df_simu_ratio$data.ID <- as.character(df_simu_ratio$data.ID)


simu_sigma <- read.csv(paste0("data/processed/s1_5_simulated_sigma.csv"))
simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))

simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
             Phase = r$values, Time = time, 
             data.ID = ceiling(as.numeric(x["Group"]) / 120), episode = as.numeric(x["Group"]))
}))

simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Ratio = sum(Ratio))
df_simu_ratio_low <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_simu_ratio_low <- df_simu_ratio_low %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
df_simu_ratio_low$Type <- "Simulated low"
df_simu_ratio_low$data.ID <- as.character(df_simu_ratio_low$data.ID)


sigma_phase_ratio <- rbind(df_ratio, df_simu_ratio, df_simu_ratio_low) %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Ratio[Time_bin %in% c(3:5)], na.rm = TRUE),
    Ratio = Ratio / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch_not_density.csv"))

sigma_phase_ratio_summary <- sigma_phase_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_not_density.csv"))




## Proportion analysis, not density
df <- NR_sigma_ratio %>% dplyr::filter(Next != "Unknown") %>%
  group_by(Phase, data.ID, Time_bin, episode, Next) %>% summarise(Ratio = sum(Ratio), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Ratio[(length(n) + 1) : i] <- 0
    y
  }
}))
df_ratio <- df_sum %>% group_by(Phase, data.ID, Time_bin, Next) %>% summarise(Ratio = mean(Ratio))
df_ratio <- df_ratio %>% group_by(data.ID, Time_bin, Next) %>% mutate(Ratio = Ratio / sum(Ratio))

write.csv(df_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch_next_state_not_density.csv"))

sigma_phase_ratio_summary <- df_ratio %>% group_by(Phase, Next, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio))
write.csv(sigma_phase_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_next_state_not_density.csv"))


