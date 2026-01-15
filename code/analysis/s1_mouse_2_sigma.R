library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")
# frequency range, e.g., 10 ~ 11 Hz, 11 ~ 12 Hz, ..., 14 ~ 15 Hz → 11:15
target_range_list <- list(Delta = 2:4, Theta = 7:10, Sigma = 11:15, Beta = 16:30)

d <- readRDS(paste0("data/original/", mice[1], ".rds"))
eeg_matrix <- d$EEG
label <- d$Label
label_df_all <- label.modification(label)
label_df <- subset(label_df_all, label == "NR" & duration == 20)

target_eeg_matrix <- eeg_matrix[label_df$epoch[label_df$episode == unique(label_df$episode)[3]], ]
signal <- as.numeric(matrix(t(target_eeg_matrix), ncol = 1))
f_1_sec <- apply(apply(matrix(t(target_eeg_matrix), ncol = 128, byrow = T), 1, FFT), 1, scale)
f_1_sec_ <- t(apply(matrix(t(target_eeg_matrix), ncol = 128, byrow = T), 1, FFT))

signal_df <- data.frame(Time = seq(1, 128 * 200, 16) / (128 * 60), Signal = signal[seq(1, 128 * 200, 16)])
f_df <- data.frame(Hz = rep(1:64-0.5, each = nrow(f_1_sec)),
                   Time = rep(1:200/60, ncol(f_1_sec)),
                   Power = matrix(f_1_sec_, ncol = 1),
                   Scaled_power = matrix(f_1_sec, ncol = 1))
write.csv(signal_df, paste0("data/figure/", script_prefix, "_example_NR_EEG_", mice[1], ".csv"))
write.csv(f_df, paste0("data/figure/", script_prefix, "_example_1_sec_power_", mice[1], ".csv"))


out_list <- list()
set.seed(42)
for (target_state in c("W", "NR", "R")) {
  print(target_state)
  for (band in names(target_range_list)) {
    target_range <- target_range_list[[band]]
    target_range_power_df <- get_time_series_spectra(mice, target_range, target_state)
    
    target_range_oscillation <- 
      do.call(rbind, 
              lapply(split(target_range_power_df, 
                           paste0(target_range_power_df$data.ID, 
                                  "_", 
                                  target_range_power_df$episode)),
                     function(x) {
                       signal <- as.numeric(matrix(t(x[, 1:10]), ncol = 1))
                       signal <- scale(signal)[, 1]
                       f <- FFT(signal) / length(signal)
                       null_signal <- as.numeric(matrix(t(x[sample(1 : nrow(x)), 1:10]), ncol = 1))
                       null_signal <- scale(null_signal)[, 1]
                       null_f <- FFT(null_signal) / length(null_signal)
                       out_df <- data.frame(Hz = seq(0.5, length(f), 1) / length(signal),
                                            Power = f, Null_power = null_f)
                       
                       out_df$data.ID <- unique(x$data.ID)
                       out_df$episode <- unique(x$episode)
                       out_df$Band <- band
                       out_df$Stage <- target_state
                       out_df
                     }))
    target_range_oscillation <- subset(target_range_oscillation, Hz < 0.1)
    out_list[[paste0(target_state, "_", band)]] <- target_range_oscillation
  }
}

saveRDS(out_list, paste0("data/processed/", script_prefix, "_band_oscillation.rds"))


out_list <- readRDS(paste0("data/processed/", script_prefix, "_band_oscillation.rds"))

out_df <- data.frame()
for (target_state in c("W", "NR", "R")) {
  for (band in names(target_range_list)) {
    for (mouse in mice) {
      target_range_oscillation <- subset(out_list[[paste0(target_state, "_", band)]], data.ID == mouse)
      binned_summary <- target_range_oscillation %>%
        mutate(
          Hz_bin = cut(Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE)
        ) %>%
        group_by(Hz_bin) %>%
        summarise(Power = mean(Power, na.rm = TRUE), Null_power = mean(Null_power, na.rm = TRUE)) %>%
        ungroup()
      binned_summary$Hz <- seq(0.0025, 0.1, 0.005)
      binned_summary$data.ID <- mouse
      binned_summary$Band <- band
      binned_summary$Stage <- target_state
      out_df <- rbind(out_df, binned_summary)
    }
  }
}
out_df$log2_ratio <- log2((out_df$Power + 1e-12) / (out_df$Null_power + 1e-12))
write.csv(out_df, paste0("data/stat/", script_prefix, "_binned_band_oscillation.csv"))

example_df <- subset(rbind(out_list[["NR_Sigma"]], out_list[["W_Sigma"]], out_list[["R_Sigma"]]), data.ID == mice[1])
write.csv(example_df, paste0("data/figure/", script_prefix, "_sigma_oscillation_", mice[1], ".csv"))


out_df_summary <- out_df %>% group_by(Hz_bin, Band, Stage) %>% 
  summarise(log2_ratio_mean = mean(log2_ratio), log2_ratio_sem = sd(log2_ratio) / 3, 
            Power_mean = mean(Power), Power_sem = sd(Power) / 3, 
            Power_null_mean = mean(Null_power), Power_null_sem = sd(Null_power) / 3) # n = 9, thus, divide by 3 (=sqrt(9)) to get sem

write.csv(out_df_summary, paste0("data/figure/", script_prefix, "_binned_band_oscillation.csv"))
