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
  if (nrow(label_df) == 0) next
  signal <- signal[label_df$epoch, ]
  
  infraslow <- do.call(rbind, 
                       lapply(split(as.data.frame(signal), paste0(label_df$label, "_", label_df$episode)), 
                              function(x) {
                                x <- matrix(t(x), ncol = ncol(x) / 10, byrow = T)
                                f <- apply(x, 1, FFT)
                                band_power <- do.call(rbind, lapply(band_list, function(band) {
                                  spectrum_signal <- scale(apply(f[unique(floor(band / 10))[-1], ], 2, sum))[,1]
                                  smooth <- my_butter(spectrum_signal, low = 0.01, high = 0.03)
                                  phase <- as.numeric(factor(hilbert_phase_custom(smooth), levels = c("Rise", "Peak", "Fall", "Trough")))
                                  cbind(matrix(spectrum_signal, ncol = 10, byrow = T),
                                        matrix(smooth, ncol = 10, byrow = T),
                                        sapply(1 : (length(phase) / 10), function(i) sum(phase[((i-1)*10+1):(i*10)] * 10^(9:0))))
                                }))
                                band_power <- as.data.frame(band_power)
                                rownames(band_power) <- 1 : nrow(band_power)
                                colnames(band_power) <- c(1:10,paste0("Smooth_", 1:10), "Phase")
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
  infraslow$Next = label_df$next.state[match(infraslow$Episode, label_df$episode)]
  infraslow$Previous = label_df$previous.state[match(infraslow$Episode, label_df$episode)]
  infraslow_df <- rbind(infraslow_df, infraslow)
}
close(pb)

write.csv(infraslow_df, paste0("data/processed/", script_prefix, "_N2_sigma_power_phase.csv"))









script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


annotated_df <- read.csv(paste0("data/processed/s2_0_noise_artifact_metadata_ver3.csv"))
metadata <- read.csv("data/original/0_human_metadata_ver2.csv")
input_dir <- paste0("data/original/s2_0_human_individuals_rds/")
labels <- c("N2")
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
  if (nrow(label_df) == 0) next
  signal <- signal[label_df$epoch, ]
  
  infraslow <- do.call(rbind, 
                       lapply(split(as.data.frame(signal), paste0(label_df$label, "_", label_df$episode)), 
                              function(x) {
                                x <- matrix(t(x), ncol = ncol(x) / 10, byrow = T)
                                f <- apply(x, 1, FFT)
                                band_power <- do.call(rbind, lapply(band_list, function(band) {
                                  spectrum_signal <- scale(apply(f[unique(floor(band / 10))[-1], ], 2, sum))[,1]
                                  smooth <- my_ma(spectrum_signal, mw = 4)
                                  phase <- as.numeric(factor(hilbert_phase_custom(smooth), levels = c("Rise", "Peak", "Fall", "Trough")))
                                  cbind(matrix(spectrum_signal, ncol = 10, byrow = T),
                                        matrix(smooth, ncol = 10, byrow = T),
                                        sapply(1 : (length(phase) / 10), function(i) sum(phase[((i-1)*10+1):(i*10)] * 10^(9:0))))
                                }))
                                band_power <- as.data.frame(band_power)
                                rownames(band_power) <- 1 : nrow(band_power)
                                colnames(band_power) <- c(1:10,paste0("Smooth_", 1:10), "Phase")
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
  infraslow$Next = label_df$next.state[match(infraslow$Episode, label_df$episode)]
  infraslow$Previous = label_df$previous.state[match(infraslow$Episode, label_df$episode)]
  infraslow_df <- rbind(infraslow_df, infraslow)
}
close(pb)

write.csv(infraslow_df, paste0("data/processed/", script_prefix, "_N2_sigma_power_phase_ma.csv"))


