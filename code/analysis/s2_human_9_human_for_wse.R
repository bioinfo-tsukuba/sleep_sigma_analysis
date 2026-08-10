library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(data.table)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


annotated_df <- read.csv(paste0("data/processed/s2_0_noise_artifact_metadata_ver3.csv"))
metadata <- read.csv("data/original/0_human_metadata_ver2.csv")
input_dir <- paste0("data/original/s2_0_human_individuals_rds/")
labels <- c("N2")
band_list <- list(Delta = 11:40)

infraslow_df <- data.frame()
idx <- 1
set.seed(42)

pb <- txtProgressBar(min = 0, max = nrow(metadata), style = 3)
for (idx in idx : nrow(metadata)) {
  setTxtProgressBar(pb, idx)
  
  EEG_list <- readRDS(paste0(input_dir, metadata$Data_ID[idx], ".rds"))
  channels <- names(EEG_list)[names(EEG_list) != "Label"]
  
  if (metadata$Operation[idx] == "-") {
    signal_ <- EEG_list[[channels[1]]] - EEG_list[[channels[2]]]
  } else {
    signal_ <- EEG_list[[channels[1]]]
  }
  
  label_df <- label.modification(EEG_list$Label)
  label_df <- subset(label_df, (label %in% labels) & (duration >= 10))
  label_df <- subset(label_df, paste0(metadata$Data_ID[idx], "_", episode) %in%
                       paste0(annotated_df$data.ID[annotated_df$Pred == "Normal"], "_", 
                              annotated_df$episode[annotated_df$Pred == "Normal"]))
  dif_time <- diff(label_df$scaled.time[1:2])
  if (nrow(label_df) == 0) next
  signal <- signal_[label_df$epoch, ]
  
  infraslow <- do.call(rbind, 
                       lapply(split(as.data.frame(signal), paste0(label_df$label, "_", label_df$episode)), 
                              function(x) {
                                x <- matrix(t(x), ncol = ncol(x) / 10, byrow = T)
                                f <- apply(x, 1, FFT)
                                band_power <- do.call(rbind, lapply(band_list, function(band) {
                                  spectrum_signal <- apply(f[unique(floor(band / 10))[-1], ], 2, sum)
                                  matrix(spectrum_signal, ncol = 10, byrow = T)
                                }))
                                
                                pre_x <- matrix(t(signal), ncol = ncol(x) / 10, byrow = T)
                                
                                band_power <- as.data.frame(band_power)
                                rownames(band_power) <- 1 : nrow(band_power)
                                band_power
                              }))
  
  infraslow$Stage <- unlist(lapply(
    strsplit(unlist(lapply(strsplit(rownames(infraslow), "\\."), function(str) str[1])), "_"), function(str) str[1]
  ))
  infraslow$Episode <- unlist(lapply(
    strsplit(unlist(lapply(strsplit(rownames(infraslow), "\\."), function(str) str[1])), "_"), function(str) str[2]
  ))
  rownames(infraslow) <- 1 : nrow(infraslow)
  
  label_df <- label_df %>% group_by(episode, next.state, previous.state) %>% summarise(scaled.time = mean(scaled.time), .groups = "drop")
  
  infraslow$data.ID = metadata$Data_ID[idx]
  infraslow$Study = metadata$Author[idx]
  infraslow$Age = metadata$Age[idx]
  infraslow$Sex = metadata$Sex[idx]
  infraslow$Scaled.time = label_df$scaled.time[match(infraslow$Episode, label_df$episode)]
  infraslow$Abs.time.min = infraslow$Scaled.time / dif_time / 6
  infraslow$Next = label_df$next.state[match(infraslow$Episode, label_df$episode)]
  infraslow$Previous = label_df$previous.state[match(infraslow$Episode, label_df$episode)]
  infraslow_df <- rbind(infraslow_df, infraslow)
}
close(pb)

write.csv(infraslow_df, paste0("data/processed/", script_prefix, "_N2_delta_raw.csv"))



band_list <- list(Sigma = 101:150)

infraslow_df <- data.frame()
idx <- 1
set.seed(42)

pb <- txtProgressBar(min = 0, max = nrow(metadata), style = 3)
for (idx in idx : nrow(metadata)) {
  setTxtProgressBar(pb, idx)
  
  EEG_list <- readRDS(paste0(input_dir, metadata$Data_ID[idx], ".rds"))
  channels <- names(EEG_list)[names(EEG_list) != "Label"]
  
  if (metadata$Operation[idx] == "-") {
    signal <- EEG_list[[channels[1]]] - EEG_list[[channels[2]]]
  } else {
    signal <- EEG_list[[channels[1]]]
  }
  
  label_df <- label.modification(EEG_list$Label)
  label_df <- subset(label_df, (label %in% labels) & (duration >= 10))
  label_df <- subset(label_df, paste0(metadata$Data_ID[idx], "_", episode) %in%
                       paste0(annotated_df$data.ID[annotated_df$Pred == "Normal"], "_", 
                              annotated_df$episode[annotated_df$Pred == "Normal"]))
  dif_time <- diff(label_df$scaled.time[1:2])
  if (nrow(label_df) == 0) next
  signal <- signal[label_df$epoch, ]
  
  infraslow <- do.call(rbind, 
                       lapply(split(as.data.frame(signal), paste0(label_df$label, "_", label_df$episode)), 
                              function(x) {
                                x <- matrix(t(x), ncol = ncol(x) / 10, byrow = T)
                                f <- apply(x, 1, FFT)
                                band_power <- do.call(rbind, lapply(band_list, function(band) {
                                  spectrum_signal <- apply(f[unique(floor(band / 10))[-1], ], 2, sum)
                                  matrix(spectrum_signal, ncol = 10, byrow = T)
                                }))
                                band_power <- as.data.frame(band_power)
                                rownames(band_power) <- 1 : nrow(band_power)
                                band_power
                              }))
  infraslow$Stage <- unlist(lapply(
    strsplit(unlist(lapply(strsplit(rownames(infraslow), "\\."), function(str) str[1])), "_"), function(str) str[1]
  ))
  infraslow$Episode <- unlist(lapply(
    strsplit(unlist(lapply(strsplit(rownames(infraslow), "\\."), function(str) str[1])), "_"), function(str) str[2]
  ))
  rownames(infraslow) <- 1 : nrow(infraslow)
  
  label_df <- label_df %>% group_by(episode, next.state, previous.state) %>% summarise(scaled.time = mean(scaled.time), .groups = "drop")
  
  infraslow$data.ID = metadata$Data_ID[idx]
  infraslow$Study = metadata$Author[idx]
  infraslow$Age = metadata$Age[idx]
  infraslow$Sex = metadata$Sex[idx]
  infraslow$Scaled.time = label_df$scaled.time[match(infraslow$Episode, label_df$episode)]
  infraslow$Abs.time.min = infraslow$Scaled.time / dif_time / 6
  infraslow$Next = label_df$next.state[match(infraslow$Episode, label_df$episode)]
  infraslow$Previous = label_df$previous.state[match(infraslow$Episode, label_df$episode)]
  infraslow_df <- rbind(infraslow_df, infraslow)
}
close(pb)

write.csv(infraslow_df, paste0("data/processed/", script_prefix, "_N2_sigma_raw.csv"))




BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_6"]][["Best_Par"]]
simu_list <- list()
duration_df <- read.csv(paste0("data/figure/s2_2_N2_duration_distribution_v2.csv"))
comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type != "Simulated"],
  seed = 1:length(duration_df$Duration[duration_df$Type != "Simulated"])
)
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]

simu_list <- list()
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation_v3(prob_peak = prob_peak,
                                          prob_mid = prob_mid,
                                          prob_trough = prob_trough,
                                          slope = slope,
                                          offset = 0.2, Tim = Tim, 
                                          late_peak = 0, 
                                          late_mid = 0, 
                                          d_t_p = 100000, 
                                          d_t_m = 100000, 
                                          scales = F, init_low = F)
  res_df$Group <- i
  res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
  res_df$Group <- i
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)

write.csv(simu_df, paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))




