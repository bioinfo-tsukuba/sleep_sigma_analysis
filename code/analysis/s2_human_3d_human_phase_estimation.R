library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(data.table)
# install.packages("signal")
library(signal)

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
                                  smooth <- my_sg(spectrum_signal, p = 11, n = 23)
                                  phase <- hilbert_phase_custom(smooth)
                                  tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_len(length(phase)), Event_pred = phase))
                                  phase <- as.numeric(factor(tmp$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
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

write.csv(infraslow_df, paste0("data/processed/", script_prefix, "_N2_sigma_power_phase_sg.csv"))




# test analytical method artifact using simulated data
# prepare simulation dataset
BO_NR <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
duration_df <- read.csv(paste0("data/figure/s2_2_N2_duration_distribution_v2.csv"))

# > table(duration_df$Type)
# 
# Observed Simulated 
# 4496      1200 

param <- BO_NR[["seed_6"]][["Best_Par"]]
simu_list <- list()
set.seed(42)
comb <- data.frame(
  Tim = sample(duration_df$Duration[duration_df$Type != "Simulated"], 4500, replace = T),
  seed = 1:4500
)
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                       prob_mid = prob_mid,
                                       prob_trough = prob_trough,
                                       slope = slope,
                                       offset = 0.2,
                                       Tim = Tim)
  res_df$Group <- i
  res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
  res_df$Group <- i
  res_df$Smooth <- my_sg(res_df$y_obs, p = 11, n = 23)
  res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
  res_df <- fill_with_trough(res_df)
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)
write.csv(simu_df, paste0("data/processed/", script_prefix, "_simulated_sigma_sg.csv"))


param <- BO_NR[["seed_6"]][["Best_Par"]]
simu_list <- list()
set.seed(42)
comb <- data.frame(
  Tim = sample(duration_df$Duration[duration_df$Type != "Simulated"], 4500, replace = T),
  seed = 1:4500
)
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation_v2(prob_peak = prob_peak,
                                          prob_mid = prob_mid,
                                          prob_trough = prob_trough,
                                          slope = slope,
                                          offset = 0.2,
                                          Tim = Tim)
  res_df$Group <- i
  res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
  res_df$Group <- i
  res_df$Smooth <- my_sg(res_df$y_obs, p = 11, n = 23)
  res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
  res_df <- fill_with_trough(res_df)
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)
write.csv(simu_df, paste0("data/processed/", script_prefix, "_simulated_sigma_sg_RSS.csv"))




# comparison
# infraslow_df <- read.csv(paste0("data/processed/", script_prefix, "_N2_sigma_power_phase_sg.csv"), row.names = 1)
dim(infraslow_df[,1:10])
# [1] 297779     10 --> mean epoch # for each phase is 2977790/4 = 744,448
simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma_sg.csv"))
length(simu_df$y_obs)
# [1] 2988520--> mean epoch # for each phase is 2988520/4 = 747,130
simu_df$data.ID <- ceiling(simu_df$Group / 18) # 4500/18 -> 250 independent group

out_df_summary <- data.frame()
out_df_mean <- data.frame()
out_df_quant <- data.frame()

for (i in 1:4) {
  print(i)
  sub_NR_sigma <- subset(infraslow_df, grepl(i, Phase))
  sigma <- apply(sub_NR_sigma, 1, function(x) {
    as.numeric(x[which(strsplit(x[["Phase"]], "")[[1]] == i)])
  })
  sigma_simu <- subset(simu_df, Event_pred == c("Rise", "Peak", "Fall", "Trough")[i])
  sigma_simu_true <- subset(simu_df, Event_true == c("Rise", "Peak", "Fall", "Trough")[i])
  
  l <- unlist(sigma)
  out_df_quant <- rbind(out_df_quant, 
                        data.frame(Type = c("Observed", "Simulated", "Simulated_true"), 
                                   Phase = c("Rise", "Peak", "Fall", "Trough")[i],
                                   ymin = c(quantile(l, 0.025), quantile(sigma_simu$y_obs, 0.025), quantile(sigma_simu_true$y_obs, 0.025)), 
                                   ymax = c(quantile(l, 0.975), quantile(sigma_simu$y_obs, 0.975), quantile(sigma_simu_true$y_obs, 0.975)), 
                                   Sigma = c(mean(l), mean(sigma_simu$y_obs), mean(sigma_simu_true$y_obs))))
  
  subj_simu <- unique(sigma_simu$data.ID)
  mean_sigma_simu <- unlist(lapply(subj_simu, function(x) {
    mean(unlist(sigma_simu$y_obs[which(sigma_simu$data.ID == x)]))
  }))
  mean_sigma_simu_true <- unlist(lapply(subj_simu, function(x) {
    mean(unlist(sigma_simu_true$y_obs[which(sigma_simu_true$data.ID == x)]))
  }))
  subj <- unique(sub_NR_sigma$data.ID)
  mean_sigma <- unlist(lapply(subj, function(x) {
    mean(unlist(sigma[which(sub_NR_sigma$data.ID == x)]))
  }))
  df <- data.frame(Type = rep(c("Observed", "Simulated", "Simulated_true"), c(length(mean_sigma), length(mean_sigma_simu), length(mean_sigma_simu_true))), 
                   data.ID = c(subj, subj_simu, subj_simu),
                   Phase = c("Rise", "Peak", "Fall", "Trough")[i],
                   Sigma = c(mean_sigma, mean_sigma_simu, mean_sigma_simu_true))
  out_df_mean <- rbind(out_df_mean, df)
  out_df_summary <- rbind(out_df_summary, df %>% group_by(Type, Phase)%>% summarise(sd = sd(Sigma), Sigma = mean(Sigma)))
}

write.csv(out_df_mean, paste0("data/stat/", script_prefix, "_sigma_power_by_phase.csv"))
write.csv(out_df_summary, paste0("data/figure/", script_prefix, "_sigma_power_by_phase.csv"))
write.csv(out_df_quant, paste0("data/figure/", script_prefix, "_sigma_power_by_phase_all.csv"))



simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma_sg.csv"))
simu_df$data.ID <- ceiling(simu_df$Group / 18)

NR_sigma_smooth <- infraslow_df[, -1:-10]

NR_sigma_phase <- do.call(rbind, 
                          lapply(split(NR_sigma_smooth, paste0(NR_sigma_smooth$data.ID, "_", NR_sigma_smooth$Episode)),
                                 function(x) {
                                   r <- rle(strsplit(paste(x$Phase, collapse = ""), "")[[1]])
                                   data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$Episode), data.ID = unique(x$data.ID))
                                 }))
NR_sigma_phase$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_phase$Phase, 1:4)]
NR_sigma_phase$Type <- "Observed"

simu_df$Event_true <- match(simu_df$Event_true, c("Rise", "Peak", "Fall", "Trough"))
simu_df$Event_pred <- match(simu_df$Event_pred, c("Rise", "Peak", "Fall", "Trough"))
simu_df_phase <- do.call(rbind, 
                         lapply(split(simu_df, simu_df$Group),
                                function(x) {
                                  r <- rle(x$Event_pred)
                                  data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$Group), 
                                             data.ID = unique(x$data.ID))
                                }))
simu_df_phase$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(simu_df_phase$Phase, 1:4)]
simu_df_phase$Type <- "Simulated"

simu_df_phase_true <- do.call(rbind, 
                              lapply(split(simu_df, simu_df$Group),
                                     function(x) {
                                       r <- rle(x$Event_true)
                                       data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$Group), 
                                                  data.ID = unique(x$data.ID))
                                     }))
simu_df_phase_true$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(simu_df_phase_true$Phase, 1:4)]
simu_df_phase_true$Type <- "Simulated_true"

phase_duration <- rbind(NR_sigma_phase, simu_df_phase, simu_df_phase_true)
phase_duration_mean <- phase_duration %>% group_by(Type, data.ID, Phase) %>% summarise(Duration = mean(Count))
write.csv(phase_duration_mean, paste0("data/stat/", script_prefix, "_phase_duration.csv"))

phase_duration_mean_summary <- phase_duration_mean %>% group_by(Type, Phase) %>% 
  summarise(sd = sd(Duration), Duration = mean(Duration))
write.csv(phase_duration_mean_summary, paste0("data/figure/", script_prefix, "_phase_duration.csv"))

phase_duration_summary <- phase_duration %>% group_by(Type, Phase) %>% 
  summarise(ymin = quantile(Count, 0.025), ymax = quantile(Count, 0.975), Duration = mean(Count))
write.csv(phase_duration_summary, paste0("data/figure/", script_prefix, "_phase_duration_all.csv"))

# > round(table(phase_duration$Type) / 4)
# 
# Observed      Simulated Simulated_true 
# 166270         112878         102324 



NR_sigma_phase <- NR_sigma_phase %>% mutate(Phase = factor(Phase, levels = c("Fall", "Trough", "Rise", "Peak")))
NR_sigma_phase_ratio <- NR_sigma_phase %>%
  group_by(data.ID, episode, Phase) %>%
  summarise(Count = sum(Count), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0)) %>%
  mutate(Ratio = Count / sum(Count))
NR_sigma_phase_ratio$Type <- "Observed"


simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma_sg.csv"))
simu_df$data.ID <- as.character(ceiling(simu_df$Group / 18))

simu_df$Phase <- factor(simu_df$Event_pred, levels = c("Fall", "Trough", "Rise", "Peak"))
simu_df_phase_ratio <- simu_df %>%
  group_by(Group, data.ID, Phase) %>%
  summarise(Count = length(Phase), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0)) %>%
  mutate(Ratio = Count / sum(Count))
simu_df_phase_ratio$Type <- "Simulated"
simu_df_phase_ratio$Group <- NULL

simu_df$Phase <- simu_df$Event_true
simu_df_phase_ratio_true <- simu_df %>%
  group_by(Group, data.ID, Phase) %>%
  summarise(Count = length(Phase), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0)) %>%
  mutate(Ratio = Count / sum(Count))
simu_df_phase_ratio_true$Type <- "Simulated_true"
simu_df_phase_ratio_true$Group <- NULL

phase_ratio <- rbind(NR_sigma_phase_ratio[, -2], simu_df_phase_ratio, simu_df_phase_ratio_true)
phase_ratio_mean <- phase_ratio %>% group_by(Type, data.ID, Phase) %>% summarise(Ratio = mean(Ratio))
write.csv(phase_ratio_mean, paste0("data/stat/", script_prefix, "_phase_ratio_per_episode.csv"))

phase_ratio_mean_summary <- phase_ratio_mean %>% group_by(Type, Phase) %>% summarise(sd = sd(Ratio), Ratio = mean(Ratio))
write.csv(phase_ratio_mean_summary, paste0("data/figure/", script_prefix, "_phase_ratio_per_episode.csv"))

phase_ratio_summary <- phase_ratio %>% group_by(Type, Phase) %>% 
  summarise(ymin = quantile(Ratio, 0.025), ymax = quantile(Ratio, 0.975), Ratio = mean(Ratio))
write.csv(phase_ratio_summary, paste0("data/figure/", script_prefix, "_phase_ratio_per_episode_all.csv"))



simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma_sg.csv"))
simu_df$data.ID <- as.character(ceiling(simu_df$Group / 18))

NR_sigma_phase <- NR_sigma_phase %>% mutate(Phase = factor(Phase, levels = c("Fall", "Trough", "Rise", "Peak")))
NR_sigma_phase_ratio <- NR_sigma_phase %>%
  group_by(data.ID, episode) %>% mutate(n = sum(Count)) %>%
  group_by(data.ID, episode, Phase) %>%
  summarise(Count = length(Phase) / (unique(n) / 60), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0))
NR_sigma_phase_ratio$Type <- "Observed"

simu_df$Phase <- match(simu_df$Event_pred, c("Rise", "Peak", "Fall", "Trough"))
simu_df_phase <- do.call(rbind, 
                         lapply(split(simu_df, simu_df$Group),
                                function(x) {
                                  r <- rle(strsplit(paste(x$Phase, collapse = ""), "")[[1]])
                                  data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$Group), 
                                             data.ID = as.character(unique(x$data.ID)))
                                }))
simu_df_phase_ratio <- simu_df_phase %>%
  group_by(data.ID, episode) %>% mutate(n = sum(Count)) %>%
  group_by(data.ID, episode, Phase) %>%
  summarise(Count = length(Phase) / (unique(n) / 60), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0))
simu_df_phase_ratio$Type <- "Simulated"

simu_df$Phase <- match(simu_df$Event_true, c("Rise", "Peak", "Fall", "Trough"))
simu_df_phase_true <- do.call(rbind, 
                              lapply(split(simu_df, simu_df$Group),
                                     function(x) {
                                       r <- rle(strsplit(paste(x$Phase, collapse = ""), "")[[1]])
                                       data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$Group), 
                                                  data.ID = as.character(unique(x$data.ID)))
                                     }))
simu_df_phase_ratio_true <- simu_df_phase_true %>%
  group_by(data.ID, episode) %>% mutate(n = sum(Count)) %>%
  group_by(data.ID, episode, Phase) %>%
  summarise(Count = length(Phase) / (unique(n) / 60), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0))
simu_df_phase_ratio_true$Type <- "Simulated_true"

simu_df_phase_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(simu_df_phase_ratio$Phase, 1:4)]
simu_df_phase_ratio_true$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(simu_df_phase_ratio_true$Phase, 1:4)]

phase_ratio <- rbind(NR_sigma_phase_ratio[, -2], simu_df_phase_ratio, simu_df_phase_ratio_true)
phase_ratio_mean <- phase_ratio %>% group_by(Type, data.ID, Phase) %>% summarise(Count = mean(Count))
write.csv(phase_ratio_mean, paste0("data/stat/", script_prefix, "_phase_count_per_min_per_episode.csv"))

phase_ratio_mean_summary <- phase_ratio_mean %>% group_by(Type, Phase) %>% summarise(sd = sd(Count), Count = mean(Count))
write.csv(phase_ratio_mean_summary, paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode.csv"))

phase_ratio_summary <- phase_ratio %>% group_by(Type, Phase) %>% 
  summarise(ymin = quantile(Count, 0.025), ymax = quantile(Count, 0.975), Count = mean(Count))
write.csv(phase_ratio_summary, paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode_all.csv"))




NR_sigma_phase <- do.call(rbind, 
                          lapply(split(NR_sigma_smooth, paste0(NR_sigma_smooth$data.ID, "_", NR_sigma_smooth$Episode)),
                                 function(x) {
                                   phase <- paste(x$Phase, collapse = "")
                                   data.frame(Phase = phase, episode = unique(x$Episode), data.ID = unique(x$data.ID),
                                              duration = nchar(phase))
                                 }))

transition_df <- NR_sigma_phase %>%
  group_by(data.ID, episode) %>%
  group_modify(~ count_transitions(.$Phase, as.character(1:4))) %>%
  ungroup()
transition_df$Direction <- paste0(transition_df$From, "->", transition_df$To)
transition_df$Pattern <- rep(c("Canonical", "Loop", "Skip", "Reverse"), each = 4)[
  match(transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                   "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))
]

transition_df_sum <- transition_df %>% group_by(data.ID, episode, From) %>% mutate(Rate = Transitions / (sum(Transitions) + 1e-12))
transition_df_sum$Type <- "Observed"


simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma_sg.csv"))
simu_df$Phase <- as.numeric(factor(simu_df$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_df_sigma_phase <- do.call(rbind, 
                               lapply(split(simu_df, simu_df$Group),
                                      function(x) {
                                        phase <- paste(x$Phase, collapse = "")
                                        data.frame(Phase = phase, Group = unique(x$Group))
                                      }))

simu_transition_df <- simu_df_sigma_phase %>%
  group_by(Group) %>%
  group_modify(~ count_transitions(.$Phase, as.character(1:4))) %>%
  ungroup()
simu_transition_df$Direction <- paste0(simu_transition_df$From, "->", simu_transition_df$To)
simu_transition_df$Pattern <- rep(c("Canonical", "Loop", "Skip", "Reverse"), each = 4)[
  match(simu_transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                        "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))
]

simu_transition_df_sum <- simu_transition_df %>% group_by(Group, From) %>% mutate(Rate = Transitions / (sum(Transitions) + 1e-12))
simu_transition_df_sum$Type <- "Simulated"
colnames(simu_transition_df_sum)[1] <- "data.ID"
simu_transition_df_sum$data.ID <- as.character(ceiling(simu_transition_df_sum$data.ID / 18))


simu_df$Phase <- as.numeric(factor(simu_df$Event_true, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_df_sigma_phase_true <- do.call(rbind, 
                               lapply(split(simu_df, simu_df$Group),
                                      function(x) {
                                        phase <- paste(x$Phase, collapse = "")
                                        data.frame(Phase = phase, Group = unique(x$Group))
                                      }))

simu_transition_df_true <- simu_df_sigma_phase_true %>%
  group_by(Group) %>%
  group_modify(~ count_transitions(.$Phase, as.character(1:4))) %>%
  ungroup()
simu_transition_df_true$Direction <- paste0(simu_transition_df_true$From, "->", simu_transition_df_true$To)
simu_transition_df_true$Pattern <- rep(c("Canonical", "Loop", "Skip", "Reverse"), each = 4)[
  match(simu_transition_df_true$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                        "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))
]

simu_transition_df_sum_true <- simu_transition_df_true %>% group_by(Group, From) %>% mutate(Rate = Transitions / (sum(Transitions) + 1e-12))
simu_transition_df_sum_true$Type <- "Simulated_true"
colnames(simu_transition_df_sum_true)[1] <- "data.ID"
simu_transition_df_sum_true$data.ID <- as.character(ceiling(simu_transition_df_sum_true$data.ID / 18))

transition_df <- rbind(transition_df_sum[,-2], simu_transition_df_sum, simu_transition_df_sum_true)
transition_df_mean <- transition_df %>% group_by(Type, data.ID, From, To, Direction, Pattern) %>% summarise(Ratio = mean(Rate))
write.csv(transition_df_mean, paste0("data/stat/", script_prefix, "_transition_per_episode.csv"))

transition_df_mean_summary <- transition_df_mean %>% group_by(Type, From, To, Direction, Pattern) %>% 
  summarise(sd = sd(Ratio), Ratio = mean(Ratio))
write.csv(transition_df_mean_summary, paste0("data/figure/", script_prefix, "_transition_per_episode.csv"))

transition_df_summary <- transition_df %>% group_by(Type, From, To, Direction, Pattern) %>% 
  summarise(ymin = quantile(Rate, 0.025), ymax = quantile(Rate, 0.975), Ratio = mean(Rate))
write.csv(transition_df_summary, paste0("data/figure/", script_prefix, "_transition_per_episode_all.csv"))





infraslow_df <- read.csv(paste0("data/processed/", script_prefix, "_N2_sigma_power_phase_sg.csv"), row.names = 1)


samples <- table(paste0(infraslow_df$data.ID, "_", infraslow_df$Episode))
studies <- unlist(lapply(strsplit(names(samples), "_"), function(x) x[2]))

example_df <- data.frame()
ids <- c()
for (Duration in c(12, 24, 36, 48)) {
  NR_sigma_example <- names(samples)[(samples == Duration) & !(studies %in% ids)]
  set.seed(42)
  id <- sample(NR_sigma_example, 1)
  ids <- c(ids, strsplit(id, "_")[[1]][2])
  
  epi <- strsplit(id, "_")[[1]][5]
  id <- paste(strsplit(id, "_")[[1]][1:4], collapse = "_")
  
  NR_sigma_example <- subset(infraslow_df, (data.ID == id) & (Episode == epi))
  
  EEG_list <- readRDS(paste0(input_dir, id, ".rds"))
  channels <- names(EEG_list)[names(EEG_list) != "Label"]
  
  if (metadata$Operation[metadata$Data_ID == id] == "-") {
    signal <- EEG_list[[channels[1]]] - EEG_list[[channels[2]]]
  } else {
    signal <- EEG_list[[channels[1]]]
  }
  
  epochs <- as.numeric(epi) : (as.numeric(epi) + Duration - 1)
  sampling <- round(seq(1,ncol(signal), length.out = 161))
  sampling <- floor((sampling[-1] + sampling[-161]) / 2)
  
  eeg_data <- signal[epochs, sampling]
  eeg_data <- as.data.frame(matrix(t(eeg_data), ncol = 16, byrow = T))
  
  eeg_data$Phase <- strsplit(paste(NR_sigma_example$Phase, collapse = ""), "")[[1]]
  eeg_data$Sigma <- as.numeric(matrix(t(NR_sigma_example[, 1:10]), ncol = 1))
  eeg_data$Smooth <- as.numeric(matrix(t(NR_sigma_example[, 11:20]), ncol = 1))
  eeg_data$Time <- 1 : (10 * Duration)
  eeg_data$data.ID <- unique(NR_sigma_example$data.ID)
  eeg_data$episode <- unique(NR_sigma_example$episode)
  
  example_df <- rbind(example_df, eeg_data)
}

write.csv(example_df, paste0("data/figure/", script_prefix, "_example_EEGs.csv"))

