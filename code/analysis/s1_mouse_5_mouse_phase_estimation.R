library(dplyr)
library(purrr)
library(tibble)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


NR_sigma <- read.csv("data/processed/s1_3_NR_sigma.csv")
NR_sigma <- do.call(rbind, 
                    lapply(split(NR_sigma, paste0(NR_sigma$data.ID, "_", NR_sigma$episode)),
                           function(x) {
                             signal <- scale(as.numeric(matrix(t(x[, 1:10]), ncol = 1)))[, 1]
                             cbind(matrix(signal, ncol = 10, byrow = T), x[, -1:-10])
                           }))
NR_sigma_smooth <- do.call(rbind, 
                           lapply(split(NR_sigma, paste0(NR_sigma$data.ID, "_", NR_sigma$episode)),
                                  function(x) {
                                    signal <- as.numeric(matrix(t(x[, 1:10]), ncol = 1))
                                    signal <- my_loess(signal, span_sec = 30)
                                    phase <- hilbert_phase_custom(signal)
                                    phase_num <- match(phase, c("Rise", "Peak", "Fall", "Trough"))
                                    x$Phase <- sapply(1:nrow(x), function(i) paste(phase_num[((i-1)*10+1):(i*10)], collapse = ""))
                                    cbind(matrix(signal, ncol = 10, byrow = T), x[, -1:-10])
                                  }))
NR_sigma$Phase <- NR_sigma_smooth$Phase
write.csv(NR_sigma_smooth, paste0("data/processed/", script_prefix, "_smooth_sigma_and_predicted_phase.csv"))


example_df <- data.frame()
ids <- c()
for (Duration in c(10, 20, 30, 40)) {
  NR_sigma_example <- subset(NR_sigma, duration == Duration & !(data.ID %in% ids))
  set.seed(42)
  id <- sample(paste0(NR_sigma_example$data.ID, "_", NR_sigma_example$episode), 1)
  ids <- c(ids, strsplit(id, "_")[[1]][1])
  NR_sigma_example <- subset(NR_sigma_example, paste0(data.ID, "_", episode) == id)
  
  eeg_data <- readRDS(paste0("data/original/", unique(NR_sigma_example$data.ID), ".rds"))
  eeg_data <- eeg_data$EEG[NR_sigma_example$epoch, seq(1, 1280, 8)]
  eeg_data <- as.data.frame(matrix(t(eeg_data), ncol = 16, byrow = T))
  eeg_data$Phase <- strsplit(paste(NR_sigma_example$Phase, collapse = ""), "")[[1]]
  eeg_data$Sigma <- as.numeric(matrix(t(NR_sigma_example[, 1:10]), ncol = 1))
  eeg_data$Smooth <- my_loess(eeg_data$Sigma, span_sec = 30)
  eeg_data$Time <- 1 : (10 * Duration)
  eeg_data$data.ID <- unique(NR_sigma_example$data.ID)
  eeg_data$episode <- unique(NR_sigma_example$episode)
  
  example_df <- rbind(example_df, eeg_data)
}

write.csv(example_df, paste0("data/figure/", script_prefix, "_example_EEGs.csv"))



# test analytical method artifact using simulated data
# prepare simulation dataset
BO_NR <- readRDS(paste0("data/processed/s1_3_NR_sigma_simulated_bayesian_optimization.rds"))
duration_df <- read.csv(paste0("data/figure/s1_3_NREM_duration_distribution.csv"))

param <- BO_NR[["seed_46"]][["Best_Par"]]
simu_list <- list()
comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:1200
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
  res_df$Smooth <- my_loess(res_df$y_obs, span_sec = 30)
  res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)
write.csv(simu_df, paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))


# comparison
simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))

out_df <- data.frame()
for (i in 1:4) {
  sub_NR_sigma <- subset(NR_sigma, grepl(i, Phase))
  sigma <- apply(sub_NR_sigma, 1, function(x) {
    as.numeric(x[which(strsplit(x[["Phase"]], "")[[1]] == i)])
  })
  mice <- unlist(lapply(strsplit(names(sigma), "_"), function(x) x[1]))
  for (mouse in unique(mice)) {
    out_df <- rbind(out_df, data.frame(Sigma = unlist(sigma[mice == mouse]),
                                       data.ID = mouse, Phase = c("Rise", "Peak", "Fall", "Trough")[i]))
  }
}
out_df$Type <- "Observed"
out_df_simu <- simu_df %>% dplyr::select(y_obs, Group, Event_pred) %>% mutate(Type = "Simulated")
colnames(out_df_simu)[1:3] <- colnames(out_df)[1:3]
out_df_simu$data.ID <- ceiling(out_df_simu$data.ID / 120)

out_df_simu_true <- simu_df %>% dplyr::select(y_obs, Group, Event_true) %>% mutate(Type = "Simulated_true")
colnames(out_df_simu_true)[1:3] <- colnames(out_df)[1:3]
out_df_simu_true$data.ID <- ceiling(out_df_simu_true$data.ID / 120)

out_df <- rbind(out_df, out_df_simu, out_df_simu_true)
out_df_mean <- out_df %>% group_by(Type, data.ID, Phase) %>% summarise(Sigma = mean(Sigma))
write.csv(out_df_mean, paste0("data/stat/", script_prefix, "_sigma_power_by_phase.csv"))

out_df_mean_summary <- out_df_mean %>% group_by(Type, Phase) %>% summarise(sd = sd(Sigma), Sigma = mean(Sigma))
write.csv(out_df_mean_summary, paste0("data/figure/", script_prefix, "_sigma_power_by_phase.csv"))

out_df_summary <- out_df %>% group_by(Type, Phase) %>% 
  summarise(ymin = quantile(Sigma, 0.025), ymax = quantile(Sigma, 0.975), Sigma = mean(Sigma))
write.csv(out_df_summary, paste0("data/figure/", script_prefix, "_sigma_power_by_phase_all.csv"))

# > table(out_df$Type)
# 
# Observed Simulated 
# 208200    211250 


simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))

NR_sigma_phase <- do.call(rbind, 
                          lapply(split(NR_sigma_smooth, paste0(NR_sigma_smooth$data.ID, "_", NR_sigma_smooth$episode)),
                                 function(x) {
                                   r <- rle(strsplit(paste(x$Phase, collapse = ""), "")[[1]])
                                   data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$episode), data.ID = unique(x$data.ID))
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
                                             data.ID = ceiling(unique(x$Group) / 120))
                                }))
simu_df_phase$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(simu_df_phase$Phase, 1:4)]
simu_df_phase$Type <- "Simulated"

simu_df_phase_true <- do.call(rbind, 
                         lapply(split(simu_df, simu_df$Group),
                                function(x) {
                                  r <- rle(x$Event_true)
                                  data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$Group), 
                                             data.ID = ceiling(unique(x$Group) / 120))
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

# > table(phase_duration$Type)
# 
# Observed Simulated 
# 21057     19657 


simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))

NR_sigma_phase <- NR_sigma_phase %>% mutate(Phase = factor(Phase, levels = c("Fall", "Trough", "Rise", "Peak")))
NR_sigma_phase_ratio <- NR_sigma_phase %>%
  group_by(data.ID, episode, Phase) %>%
  summarise(Count = sum(Count), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0)) %>%
  mutate(Ratio = Count / sum(Count))
NR_sigma_phase_ratio$Type <- "Observed"

simu_df$Phase <- simu_df$Event_pred
simu_df_phase_ratio <- simu_df %>%
  group_by(Group, Phase) %>%
  summarise(Count = length(Phase), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0)) %>%
  mutate(Ratio = Count / sum(Count))
simu_df_phase_ratio$Type <- "Simulated"
colnames(simu_df_phase_ratio)[1] <- "data.ID"
simu_df_phase_ratio$data.ID <- as.character(ceiling(simu_df_phase_ratio$data.ID / 120))

simu_df$Phase <- simu_df$Event_true
simu_df_phase_ratio_true <- simu_df %>%
  group_by(Group, Phase) %>%
  summarise(Count = length(Phase), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0)) %>%
  mutate(Ratio = Count / sum(Count))
simu_df_phase_ratio_true$Type <- "Simulated_true"
colnames(simu_df_phase_ratio_true)[1] <- "data.ID"
simu_df_phase_ratio_true$data.ID <- as.character(ceiling(simu_df_phase_ratio_true$data.ID / 120))

phase_ratio <- rbind(NR_sigma_phase_ratio[, -2], simu_df_phase_ratio, simu_df_phase_ratio_true)
phase_ratio_mean <- phase_ratio %>% group_by(Type, data.ID, Phase) %>% summarise(Ratio = mean(Ratio))
write.csv(phase_ratio_mean, paste0("data/stat/", script_prefix, "_phase_ratio_per_episode.csv"))

phase_ratio_mean_summary <- phase_ratio_mean %>% group_by(Type, Phase) %>% summarise(sd = sd(Ratio), Ratio = mean(Ratio))
write.csv(phase_ratio_mean_summary, paste0("data/figure/", script_prefix, "_phase_ratio_per_episode.csv"))

phase_ratio_summary <- phase_ratio %>% group_by(Type, Phase) %>% 
  summarise(ymin = quantile(Ratio, 0.025), ymax = quantile(Ratio, 0.975), Ratio = mean(Ratio))
write.csv(phase_ratio_summary, paste0("data/figure/", script_prefix, "_phase_ratio_per_episode_all.csv"))





simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))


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
                                             data.ID = as.character(ceiling(unique(x$Group) / 120)))
                                }))
simu_df_phase_ratio <- simu_df_phase %>%
  group_by(data.ID, episode) %>% mutate(n = sum(Count)) %>%
  group_by(data.ID, episode, Phase) %>%
  summarise(Count = length(Phase) / (unique(n) / 60), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0))
simu_df_phase_ratio$Type <- "Simulated"
colnames(simu_df_phase_ratio)[1] <- "data.ID"
simu_df_phase_ratio$data.ID <- as.character(simu_df_phase_ratio$data.ID)

simu_df$Phase <- match(simu_df$Event_true, c("Rise", "Peak", "Fall", "Trough"))
simu_df_phase_true <- do.call(rbind, 
                         lapply(split(simu_df, simu_df$Group),
                                function(x) {
                                  r <- rle(strsplit(paste(x$Phase, collapse = ""), "")[[1]])
                                  data.frame(Count = r$lengths, Phase = r$values, episode = unique(x$Group), 
                                             data.ID = as.character(ceiling(unique(x$Group) / 120)))
                                }))
simu_df_phase_ratio_true <- simu_df_phase_true %>%
  group_by(data.ID, episode) %>% mutate(n = sum(Count)) %>%
  group_by(data.ID, episode, Phase) %>%
  summarise(Count = length(Phase) / (unique(n) / 60), .groups = "drop_last") %>% 
  complete(Phase, fill = list(Count = 0))
simu_df_phase_ratio_true$Type <- "Simulated_true"
colnames(simu_df_phase_ratio_true)[1] <- "data.ID"
simu_df_phase_ratio_true$data.ID <- as.character(simu_df_phase_ratio_true$data.ID)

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
                          lapply(split(NR_sigma_smooth, paste0(NR_sigma_smooth$data.ID, "_", NR_sigma_smooth$episode)),
                                 function(x) {
                                   phase <- paste(x$Phase, collapse = "")
                                   data.frame(Phase = phase, episode = unique(x$episode), data.ID = unique(x$data.ID),
                                              Next = unique(x$next.state), duration = unique(x$duration))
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


simu_df <- read.csv(paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))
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
simu_transition_df_sum$data.ID <- as.character(ceiling(simu_transition_df_sum$data.ID / 120))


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
simu_transition_df_sum_true$data.ID <- as.character(ceiling(simu_transition_df_sum_true$data.ID / 120))


transition_df <- rbind(transition_df_sum[,-2], simu_transition_df_sum, simu_transition_df_sum_true)
transition_df_mean <- transition_df %>% group_by(Type, data.ID, From, To, Direction, Pattern) %>% summarise(Ratio = mean(Rate))
write.csv(transition_df_mean, paste0("data/stat/", script_prefix, "_transition_per_episode.csv"))

transition_df_mean_summary <- transition_df_mean %>% group_by(Type, From, To, Direction, Pattern) %>% 
  summarise(sd = sd(Ratio), Ratio = mean(Ratio))
write.csv(transition_df_mean_summary, paste0("data/figure/", script_prefix, "_transition_per_episode.csv"))

transition_df_summary <- transition_df %>% group_by(Type, From, To, Direction, Pattern) %>% 
  summarise(ymin = quantile(Rate, 0.025), ymax = quantile(Rate, 0.975), Ratio = mean(Rate))
write.csv(transition_df_summary, paste0("data/figure/", script_prefix, "_transition_per_episode_all.csv"))
