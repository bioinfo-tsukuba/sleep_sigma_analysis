library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(plotly)
library(stringr)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


# check both episode and epoch number transition
annotated_df <- read.csv(paste0("data/processed/s2_0_noise_artifact_metadata_ver3.csv"))
metadata <- read.csv("data/original/0_human_metadata_ver2.csv")
input_dir <- paste0("data/original/s2_0_human_individuals_rds/")
labels <- c("N1","N2","N3","R")
band_list <- list(Delta = 11:40, Theta = 41:80, Sigma = 101:150, Beta = 151:300)

band_power_df <- data.frame()
idx <- 1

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
  
  f <- apply(signal, 1, FFT) / ncol(signal) * 1280 # to adjust power at 128 Hz sampling rate
  band_power <- do.call(cbind, lapply(band_list, function(band) {
    apply(f[band, ], 2, sum)
  }))
  mean_band_power <- apply(band_power, 2, function(x) {
    unlist(lapply(split(x, label_df$label), mean))
  })
  if (length(unique(label_df$label)) == 1) {
    band_power_df <- rbind(band_power_df, data.frame(
      Power = mean_band_power, Band = names(mean_band_power), Stage = unique(label_df$label),
      data.ID = metadata$Data_ID[idx], Study = metadata$Author[idx], Age = metadata$Age[idx], Sex = metadata$Sex[idx]
    ))
  } else {
    band_power_df <- rbind(band_power_df, data.frame(
      Power = matrix(mean_band_power, ncol = 1),
      Band = rep(colnames(mean_band_power), each = nrow(mean_band_power)),
      Stage = rep(rownames(mean_band_power), ncol(mean_band_power)),
      data.ID = metadata$Data_ID[idx], Study = metadata$Author[idx],
      Age = metadata$Age[idx], Sex = metadata$Sex[idx]
    ))
  }
}
close(pb)

write.csv(band_power_df, paste0("data/figure/", script_prefix, "_band_power.csv"))



band_power_df <- data.frame()
idx <- 1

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
  
  f <- apply(signal, 1, FFT) / ncol(signal) * 1280 # to adjust power at 128 Hz sampling rate
  band_power <- do.call(cbind, lapply(band_list, function(band) {
    apply(f[band, ], 2, sum)
  }))
  mean_band_power <- apply(band_power, 2, function(x) {
    unlist(lapply(split(x, label_df$label), median))
  })
  if (length(unique(label_df$label)) == 1) {
    band_power_df <- rbind(band_power_df, data.frame(
      Power = mean_band_power, Band = names(mean_band_power), Stage = unique(label_df$label),
      data.ID = metadata$Data_ID[idx], Study = metadata$Author[idx], Age = metadata$Age[idx], Sex = metadata$Sex[idx]
    ))
  } else {
    band_power_df <- rbind(band_power_df, data.frame(
      Power = matrix(mean_band_power, ncol = 1),
      Band = rep(colnames(mean_band_power), each = nrow(mean_band_power)),
      Stage = rep(rownames(mean_band_power), ncol(mean_band_power)),
      data.ID = metadata$Data_ID[idx], Study = metadata$Author[idx],
      Age = metadata$Age[idx], Sex = metadata$Sex[idx]
    ))
  }
}
close(pb)

write.csv(band_power_df, paste0("data/figure/", script_prefix, "_median_band_power.csv"))
write.csv(band_power_df, paste0("data/stat/", script_prefix, "_median_band_power.csv"))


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
                                  s <- FFT(spectrum_signal) / length(spectrum_signal) # normalize by length
                                  
                                  null_spectrum_signal <- matrix(spectrum_signal, ncol = 10, byrow = T)[sample(1 : (length(spectrum_signal) / 10)), ]
                                  null_spectrum_signal <- as.numeric(matrix(t(null_spectrum_signal), ncol = 1))
                                  null_s <- FFT(null_spectrum_signal) / length(null_spectrum_signal)
                                  d <- data.frame(Power = s, Hz = seq(0.5, length(s), 1) / ncol(f), Null_power = null_s)
                                  subset(d, Hz <= 0.1)
                                }))
                                band_power$Band <- unlist(lapply(strsplit(rownames(band_power), "\\."), function(str) str[1]))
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
  
  infraslow_obs <- infraslow[,which(colnames(infraslow) != "Null_power")] %>% pivot_wider(names_from = Band, values_from = Power)
  infraslow_null <- infraslow[,which(colnames(infraslow) != "Power")] %>% pivot_wider(names_from = Band, values_from = Null_power)
  colnames(infraslow_null)[colnames(infraslow_null) %in% names(band_list)] <- paste0(names(band_list), "_null")
  infraslow <- cbind(infraslow_obs, infraslow_null[, paste0(names(band_list), "_null")])
  
  infraslow$data.ID = metadata$Data_ID[idx]
  infraslow$Study = metadata$Author[idx]
  infraslow$Age = metadata$Age[idx]
  infraslow$Sex = metadata$Sex[idx]
  infraslow_df <- rbind(infraslow_df, infraslow)
}
close(pb)

write.csv(infraslow_df, paste0("data/processed/", script_prefix, "_infraslow_band_power.csv"))

infraslow_df <- read.csv(paste0("data/processed/", script_prefix, "_infraslow_band_power.csv"), row.names = 1)
infraslow_df$Hz_bin <- (seq(0.005, 0.1, 0.005) - 0.0025)[cut(infraslow_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = T, labels = F)]


infraslow_summary <- infraslow_df %>% group_by(Stage, data.ID, Study, Age, Sex, Hz_bin) %>% 
  summarise(Delta = mean(Delta), Theta = mean(Theta), Sigma = mean(Sigma), Beta = mean(Beta), n_bout = length(unique(Episode)),
            Delta_null = mean(Delta_null), Theta_null = mean(Theta_null), Sigma_null = mean(Sigma_null), Beta_null = mean(Beta_null)) %>%
  pivot_longer(c(Delta, Theta, Sigma, Beta, Delta_null, Theta_null, Sigma_null, Beta_null), names_to = "Band", values_to = "Power") %>%
  mutate(Type = ifelse(grepl("_null", Band), "Permuted", "Observed"),
         Band = gsub("_null", "", Band))


infraslow_summary_sub <- subset(infraslow_summary, n_bout >= 5)
infraslow_summary_sub <- infraslow_summary_sub %>% pivot_wider(names_from = Type, values_from = Power) %>%
  mutate(log2_ratio = log2((Observed + 1e-12) / (Permuted + 1e-12))) %>% 
  pivot_longer(c(Observed, Permuted, log2_ratio), names_to = "Type", values_to = "Power")

write.csv(subset(infraslow_summary_sub, Type == "log2_ratio"), paste0("data/stat/", script_prefix, "_individuals_infraslow_band_power.csv"))


infraslow_summary_sub_all <- infraslow_summary_sub %>% group_by(Type, Hz_bin, Stage, Band) %>%
  summarise(n = length(unique(data.ID)), sem = sd(Power) / sqrt(n), Power = mean(Power))

write.csv(infraslow_summary_sub_all, paste0("data/figure/", script_prefix, "_individuals_infraslow_band_power.csv"))


infraslow_summary_sub_study <- infraslow_summary_sub %>% group_by(Study, Type, Hz_bin, Stage, Band) %>%
  summarise(n = length(unique(data.ID)), sem = sd(Power) / sqrt(n), Power = mean(Power))

write.csv(infraslow_summary_sub_study, paste0("data/figure/", script_prefix, "_study_individuals_infraslow_band_power.csv"))


