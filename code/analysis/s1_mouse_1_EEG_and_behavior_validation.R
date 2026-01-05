library(dplyr)
library(tidyr)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")

# EEG validation, based on spectral power density
mouse_idx <- 1
d <- readRDS(paste0("data/original/", mice[mouse_idx], ".rds"))
set.seed(42)
sampling <- sapply(c("W", "NR", "R"), function(x) which(d$Label == x)[sample(sum(d$Label == x), 1)])
f <- apply(d$EEG[sampling, ], 1, FFT)
EEG_df <- data.frame(Time = seq(1, ncol(d$EEG), 2), Signal = matrix(t(d$EEG[sampling, seq(1, ncol(d$EEG), 2)]), ncol = 1), 
                     Hz = (1 : (ncol(d$EEG) / 2)) / 10 - 0.05, Spectra = matrix(f, ncol = 1), 
                     Stage = rep(names(sampling), each = ncol(d$EEG) / 2), Mouse = mice[mouse_idx])
write.csv(EEG_df, paste0("data/figure/", script_prefix, "_EEG_example.csv"))

dens_summary_df <- do.call(rbind, lapply(seq_len(length(mice)), function(mouse_idx) {
  d <- readRDS(paste0("data/original/", mice[mouse_idx], ".rds"))
  f <- apply(apply(d$EEG, 1, FFT), 2, function(x) x[1:300] / sum(x[1:300])) # until 30 Hz
  f_dens <- as.data.frame(sapply(c("W", "NR", "R"), function(x) apply(f[, d$Label == x], 1, mean)))
  f_dens$Hz <- seq(0.05, 30, 0.1)
  f_dens_long <- f_dens %>% pivot_longer(!Hz, names_to = "Stage", values_to = "Density")
  f_dens_long$Mouse <- mice[mouse_idx]
  f_dens_long
}))
write.csv(dens_summary_df, paste0("data/figure/", script_prefix, "_FFT_summary.csv"))

behavior_summary_df <- do.call(rbind, lapply(seq_len(length(mice)), function(mouse_idx) {
  d <- readRDS(paste0("data/original/", mice[mouse_idx], ".rds"))
  label <- d$Label
  pct_spend <- lapply(1 : 24, function(i) data.frame(W = sum(label[((i - 1) * 360 + 1) : (i * 360)] == "W") / 360, 
                                                     NR = sum(label[((i - 1) * 360 + 1) : (i * 360)] == "NR") / 360, 
                                                     R = sum(label[((i - 1) * 360 + 1) : (i * 360)] == "R") / 360))
  pct_df <- as.data.frame(do.call(rbind, pct_spend))
  pct_df$Time <- 1 : 24
  pct_df <- pct_df %>% pivot_longer(!Time, names_to = "Stage", values_to = "Percent")
  pct_df$Mouse <- mice[mouse_idx]
  pct_df
}))
write.csv(behavior_summary_df, paste0("data/figure/", script_prefix, "_behavior_summary.csv"))

sleep_event_summary_df <- do.call(rbind, lapply(seq_len(length(mice)), function(mouse_idx) {
  d <- readRDS(paste0("data/original/", mice[mouse_idx], ".rds"))
  label <- d$Label
  label[label != "W"] <- "S"
  
  r <- rle(label)
  starts <- cumsum(c(1, head(r$lengths, -1)))   # 各runの開始位置
  ends   <- cumsum(r$lengths)                   # 各runの終了位置
  
  idx_S <- which(r$values == "S")
  
  duration <- r$lengths[idx_S]
  time <- cumsum(r$lengths)[idx_S] - duration / 2
  
  nr_ratio <- sapply(idx_S, function(i) {
    range_idx <- starts[i]:ends[i]
    sum(d$Label[range_idx] == "NR") / length(range_idx)
  })
  
  data.frame(
    Duration = duration,
    Time = time / 360,
    NR_Ratio = nr_ratio,
    Mouse = mice[mouse_idx]
  )
}))
write.csv(sleep_event_summary_df, paste0("data/figure/", script_prefix, "_sleep_event_summary.csv"))



episode_metadata <- do.call(rbind, lapply(seq_len(length(mice)), function(mouse_idx) {
  d <- readRDS(paste0("data/original/", mice[mouse_idx], ".rds"))
  label <- d$Label
  label_df <- label.modification(label)
  label_df_all <- label_df %>%filter(initial == 1) %>% group_by(label) %>% 
    summarise(Epi_num = length(unique(episode)), Mean_duration = mean(duration), 
              Median_duration = median(duration), Type = "All")
  label_df_omit_5 <- label_df %>%filter(initial == 1, duration >= 5) %>% group_by(label) %>% 
    summarise(Epi_num = length(unique(episode)), Mean_duration = mean(duration), 
              Median_duration = median(duration), Type = ">= 50 sec")
  label_df_omit_10 <- label_df %>%filter(initial == 1, duration >= 10) %>% group_by(label) %>% 
    summarise(Epi_num = length(unique(episode)), Mean_duration = mean(duration), 
              Median_duration = median(duration), Type = ">= 100 sec")
  rbind(label_df_all, label_df_omit_5, label_df_omit_10)
}))
write.csv(episode_metadata, paste0("data/figure/", script_prefix, "_episode_metadata.csv"))
