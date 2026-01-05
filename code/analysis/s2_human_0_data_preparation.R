library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(plotly)
library(stringr)

# install.packages("edf") # ver 1.0.0
library(edf)
install.packages("signal") # ver 1.8-1
library(signal)
# install.packages("isotree") # ver 0.6.1-4
library(isotree)

library(Seurat)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


metadata <- read.csv("data/original/0_human_metadata_ver0.csv")
target_metadata <- subset(metadata, !grepl("NO", Availability))
edf_directory <- "~/EEG/human_edf/"

out_df <- data.frame()
for (i in 1 : nrow(target_metadata)) {
  EEG_file <- paste0(edf_directory, target_metadata$Datasets_ID[i], "_", target_metadata$Author[i], "/", target_metadata$Original_name[i], "_eeg.edf")
  edf.file      <- file(EEG_file, "rb")
  header.global <- edf:::parse.edf.global.header(readBin(edf.file, "raw", size = 1, n = 256, signed = FALSE, endian = "little"))
  header.signal <- edf:::parse.edf.signal.header(readBin(edf.file, "raw", size = 1, n = header.global$n.signals*256, signed = FALSE, endian = "little"), header.global = header.global)
  close(edf.file)
  out_df <- rbind(out_df, data.frame(
    Sampling_rate = header.signal[[1]]$samplingrate,
    Prefiltering = header.signal[[1]]$prefiltering,
    Channels = paste(names(header.signal), collapse = ";")
  ))
}

metadata <- cbind(target_metadata, out_df)
write.csv(metadata, paste0("data/processed/", script_prefix, "_metadata_ver1.csv"), row.names = F)


# create rds file
metadata <- read.csv("data/original/0_human_metadata_ver2.csv")
edf_directory <- "~/EEG/human_edf/"
output_dir <- paste0("data/original/", script_prefix, "_human_individuals_rds/")
edf_to_rds(metadata, edf_directory, output_dir)


# quality check
metadata <- read.csv("data/original/0_human_metadata_ver2.csv")
input_dir <- paste0("data/original/", script_prefix, "_human_individuals_rds/")
out_fig_dir <- paste0("figure/", script_prefix, "_human_individuals_QC/")
out_data_dir_sig <- paste0("data/processed/", script_prefix, "_human_individuals_QC_ signal_density/")
out_data_dir_spe <- paste0("data/processed/", script_prefix, "_human_individuals_QC_ spectral_density/")
qc_human_eeg(metadata, input_dir, out_fig_dir, out_data_dir_sig, out_data_dir_spe)


# unsupervised detection of anormal sleep episode using signal distribution density and spectral density
out_df <- data.frame()
for (stage in c("N1", "N2", "N3", "R")) {
  d_signal <- do.call(rbind, lapply(list.files(paste0(out_data_dir_sig, stage), full.names = T), read.csv))
  d_spectral <- do.call(rbind, lapply(list.files(paste0(out_data_dir_spe, stage), full.names = T), read.csv))
  
  d_signal$log_density <- log10(d_signal$Density + 1e-12)
  mat_signal <- d_signal %>% pivot_wider(id_cols = c(data.ID, Stage, episode), names_from = Amplitude, values_from = log_density)
  
  d_spectral <- d_spectral %>% group_by(data.ID, Stage, episode) %>% mutate(Density = Amplitude / sum(Amplitude))
  mat_spectral <- d_spectral %>% pivot_wider(id_cols = c(data.ID, Stage, episode), names_from = Hz, values_from = Density)
  
  df <- data.frame(Study = unlist(lapply(strsplit(mat_spectral$data.ID, "_"), function(x) x[2])),
                   data.ID = mat_signal$data.ID, episode = mat_signal$episode)
  num1 <- as.numeric(sub("_.*", "", df$data.ID))
  num2 <- as.numeric(sub(".*_", "", df$data.ID))
  num3 <- as.numeric(df$episode)
  df <- df[order(num1, num2, num3), ]
  out_df <- rbind(out_df, df)
}
# write.csv(out_df, paste0("data/processed/", script_prefix, "_noise_artifact_metadata_ver1.csv"))



annotated_df <- read.csv("data/original/0_noise_artifact_metadata_ver1.csv")
annotated_df$UMAP1 <- NA
annotated_df$UMAP2 <- NA
annotated_df$Cluster <- NA
annotated_df$Score <- NA

for (stage in c("N1", "N2", "N3", "R")) {
  d_signal <- do.call(rbind, lapply(list.files(paste0(out_data_dir_sig, stage), full.names = T), read.csv))
  d_spectral <- do.call(rbind, lapply(list.files(paste0(out_data_dir_spe, stage), full.names = T), read.csv))
  
  d_signal$log_density <- log10(d_signal$Density + 1e-12)
  mat_signal <- d_signal %>% pivot_wider(id_cols = c(data.ID, Stage, episode), names_from = Amplitude, values_from = log_density)
  
  d_spectral <- d_spectral %>% group_by(data.ID, Stage, episode) %>% mutate(Density = Amplitude / sum(Amplitude))
  mat_spectral <- d_spectral %>% pivot_wider(id_cols = c(data.ID, Stage, episode), names_from = Hz, values_from = Density)
  
  X <- cbind(scale(mat_signal[, -1:-3]), scale(mat_spectral[, -1:-3]))
  colnames(X) <- c(paste0("signal_", colnames(mat_signal)[-1:-3]), paste0("spectral_", colnames(mat_spectral)[-1:-3]))
  
  df <- seurat_umap_clustering(X)
  df$score <- isolation_forrest_score(X)
  
  ref_ann <- paste0(annotated_df$data.ID[annotated_df$Stage == stage], "_", annotated_df$episode[annotated_df$Stage == stage])
  ref_df <- paste0(mat_signal$data.ID, "_", mat_signal$episode)
  
  annotated_df$UMAP1[annotated_df$Stage == stage] <- df$UMAP1[match(ref_ann, ref_df)]
  annotated_df$UMAP2[annotated_df$Stage == stage] <- df$UMAP2[match(ref_ann, ref_df)]
  annotated_df$Cluster[annotated_df$Stage == stage] <- df$Cluster[match(ref_ann, ref_df)]
  annotated_df$Score[annotated_df$Stage == stage] <- df$score[match(ref_ann, ref_df)]
}


# write.csv(annotated_df, paste0("data/processed/", script_prefix, "_noise_artifact_metadata_ver2.csv"))
annotated_df <- read.csv(paste0("data/processed/", script_prefix, "_noise_artifact_metadata_ver2.csv"))

df_spe <- data.frame()
df_sig <- data.frame()

for (stage in c("N1", "N2", "N3", "R")) {
  d_signal <- do.call(rbind, lapply(list.files(paste0(out_data_dir_sig, stage), full.names = T), read.csv))
  d_spectral <- do.call(rbind, lapply(list.files(paste0(out_data_dir_spe, stage), full.names = T), read.csv))
  
  d_signal$log_density <- log10(d_signal$Density + 1e-12)
  mat_signal <- d_signal %>% pivot_wider(id_cols = c(data.ID, Stage, episode), names_from = Amplitude, values_from = log_density)
  
  d_spectral <- d_spectral %>% group_by(data.ID, Stage, episode) %>% mutate(Density = Amplitude / sum(Amplitude))
  mat_spectral <- d_spectral %>% pivot_wider(id_cols = c(data.ID, Stage, episode), names_from = Hz, values_from = Density)
  
  ref_ann <- paste0(annotated_df$data.ID, "_", annotated_df$episode)
  ref_df <- paste0(mat_signal$data.ID, "_", mat_signal$episode)
  
  mat_signal$Cluster <- annotated_df$Cluster[match(ref_df, ref_ann)]
  mat_spectral$Cluster <- annotated_df$Cluster[match(ref_df, ref_ann)]
  
  long_signal <- mat_signal %>% group_by(Cluster) %>% 
    pivot_longer(!c(data.ID, Stage, episode, Cluster), names_to = "AmplitudeBin", values_to = "LogDensity") %>%
    group_by(Cluster, AmplitudeBin) %>% summarise(MeanLogDensity = mean(LogDensity), Stage = stage)
  long_spectral <- mat_spectral %>% group_by(Cluster) %>% 
    pivot_longer(!c(data.ID, Stage, episode, Cluster), names_to = "Hz", values_to = "Amplitude") %>%
    group_by(Cluster, Hz) %>% summarise(MeanAmplitude = mean(Amplitude), Stage = stage)
  
  df_sig <- rbind(df_sig, long_signal)
  df_spe <- rbind(df_spe, long_spectral)
}


IF_subj_ann_df <- data.frame()
anormal_df <- data.frame()
recall_threshold_df <- data.frame()

for (stage in c("N1", "N2", "N3", "R")) {
  sub <- subset(annotated_df, Stage == stage)
  score <- sub$Score
  kneedle_thr <- my_kneedle(score)
  
  anormal_df <- rbind(anormal_df, data.frame(Rank = rank(score), Score = score, Stage = stage))
  
  IF_pred <- ifelse(score < kneedle_thr, "Normal", "Anormal")
  subj_ann <- ifelse(is.na(sub$Type), "Normal", "Anormal")
  
  sub$Pred <- IF_pred
  sub$subj <- subj_ann
  IF_subj_ann_df <- rbind(IF_subj_ann_df, sub)
  
  tab <- table(subj = subj_ann, pred = IF_pred)
  
  TP <- tab["Anormal", "Anormal"]
  FN <- tab["Anormal", "Normal"]
  
  recall <- TP / (TP + FN)
  recall_threshold_df <- rbind(recall_threshold_df, data.frame(Threshold = kneedle_thr, Recall = recall, Stage = stage))
}



# check both episode and epoch number transition
metadata <- read.csv("data/original/0_human_metadata_ver2.csv")
input_dir <- paste0("data/original/", script_prefix, "_human_individuals_rds/")

trans_df <- data.frame()

pb <- txtProgressBar(min = 0, max = nrow(metadata), style = 3)
for (idx in 1 : nrow(metadata)) {
  setTxtProgressBar(pb, idx)
  labels <- c("N1","N2","N3","R")
  
  EEG_list <- readRDS(paste0(input_dir, metadata$Data_ID[idx], ".rds"))
  label_df <- label.modification(EEG_list$Label)
  
  epoch_num_1 <- sapply(labels, function(x) sum(label_df$label == x))
  epi_num_1 <- sapply(labels, function(x) length(unique(label_df$episode[label_df$label == x])))
  
  label_df <- subset(label_df, (label %in% c("N1", "N2", "N3", "R")) & (duration >= 10))
  epoch_num_2 <- sapply(labels, function(x) sum(label_df$label == x))
  epi_num_2 <- sapply(labels, function(x) length(unique(label_df$episode[label_df$label == x])))
  
  label_df <- subset(label_df, paste0(metadata$Data_ID[idx], "_", episode) %in%
                       paste0(IF_subj_ann_df$data.ID[IF_subj_ann_df$Pred == "Normal"], "_", 
                              IF_subj_ann_df$episode[IF_subj_ann_df$Pred == "Normal"]))
  epoch_num_3 <- sapply(labels, function(x) sum(label_df$label == x))
  epi_num_3 <- sapply(labels, function(x) length(unique(label_df$episode[label_df$label == x])))
  
  trans_df <- rbind(trans_df, data.frame(data.ID = metadata$Data_ID[idx], 
                                         Epoch = c(epoch_num_1, epoch_num_2, epoch_num_3),
                                         Episode = c(epi_num_1, epi_num_2, epi_num_3),
                                         Stage = rep(labels, 3), 
                                         Step = rep(1:3, each = length(labels)),
                                         Label = rep(c("Initial", ">= 100 sec bout", "Isolation forest"), each = length(labels))))
}
close(pb)

trans_df$Sex <- metadata$Sex[match(trans_df$data.ID, metadata$Data_ID)]
trans_df$Channel <- metadata$Regularized_channels[match(trans_df$data.ID, metadata$Data_ID)]
trans_df$Study <- metadata$Author[match(trans_df$data.ID, metadata$Data_ID)]
trans_df$Age <- metadata$Age[match(trans_df$data.ID, metadata$Data_ID)]

summary_list <- list(UMAP = IF_subj_ann_df, Cluster_signal = df_sig, Cluster_spectral = df_spe, IF_curve = anormal_df, 
                     Recall = recall_threshold_df, Number_transition = trans_df)

saveRDS(summary_list, paste0("data/figure/", script_prefix, "_umap_feature_IFcurve_recall_transition.rds"))

# write.csv(IF_subj_ann_df, paste0("data/processed/", script_prefix, "_noise_artifact_metadata_ver3.csv"))