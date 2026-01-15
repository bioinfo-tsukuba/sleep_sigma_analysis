library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)

script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)
metadata <- read.csv("data/original/0_human_metadata_ver2.csv")


NR_sigma_smooth <- infraslow_df[, -1:-10]
NR_sigma_phase <- do.call(rbind, 
                          lapply(split(NR_sigma_smooth, paste0(NR_sigma_smooth$data.ID, "_", NR_sigma_smooth$Episode)),
                                 function(x) {
                                   r <- rle(strsplit(paste(x$Phase, collapse = ""), "")[[1]])
                                   data.frame(Duration = r$lengths,
                                              Phase = r$values, 
                                              episode = unique(x$Episode), 
                                              data.ID = unique(x$data.ID))
                                 }))
NR_sigma_phase$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_phase$Phase, 1:4)]

NR_sigma_phase$Age <- metadata$Age[match(NR_sigma_phase$data.ID, metadata$Data_ID)]
NR_sigma_phase$Sex <- metadata$Sex[match(NR_sigma_phase$data.ID, metadata$Data_ID)]
NR_sigma_phase$Study <- metadata$Author[match(NR_sigma_phase$data.ID, metadata$Data_ID)]
NR_sigma_phase$Channel <- metadata$Regularized_channels[match(NR_sigma_phase$data.ID, metadata$Data_ID)]

NR_sigma_summary <- NR_sigma_phase %>% group_by(Phase, data.ID, Age, Sex, Study, Channel) %>%
  summarise(Duration = mean(Duration))


NR_sigma_phase <- NR_sigma_phase %>% mutate(Phase = factor(Phase, levels = c("Fall", "Trough", "Rise", "Peak")))

NR_sigma_phase_ratio <- NR_sigma_phase %>%
  group_by(data.ID, episode, Phase, Age, Sex, Study, Channel) %>%
  summarise(Count = sum(Duration), .groups = "drop_last") %>% 
  group_by(data.ID, episode, Age, Sex, Study, Channel) %>%
  complete(Phase, fill = list(Count = 0)) %>%
  mutate(Ratio = Count / sum(Count))

NR_sigma_phase_ratio_summary <- NR_sigma_phase_ratio %>% 
  group_by(Phase, data.ID, Age, Sex, Study, Channel) %>%
  summarise(Ratio = mean(Ratio))

ggplot(NR_sigma_phase_ratio_summary, aes(Age, Ratio)) + geom_point() + facet_wrap(~Phase)
ggplot(NR_sigma_summary, aes(Age, Duration)) + geom_point() + facet_wrap(~Phase)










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

transition_df_sum <- transition_df %>% group_by(data.ID, episode, From) %>% 
  mutate(Rate = Transitions / (sum(Transitions) + 1e-12)) %>%
  group_by(data.ID, From, To, Direction, Pattern) %>% summarise(Rate = mean(Rate))
transition_df_sum$Age <- metadata$Age[match(transition_df_sum$data.ID, metadata$Data_ID)]
transition_df_sum$Sex <- metadata$Sex[match(transition_df_sum$data.ID, metadata$Data_ID)]
transition_df_sum$Study <- metadata$Author[match(transition_df_sum$data.ID, metadata$Data_ID)]
transition_df_sum$Channel <- metadata$Regularized_channels[match(transition_df_sum$data.ID, metadata$Data_ID)]



ggplot(transition_df_sum,
       aes(x = Age, y = Rate, color = Channel)) +
  geom_point(alpha = 0.3) +
  geom_smooth(method = "loess", se = FALSE) +
  facet_wrap(paste0(From, " ->") ~ To, scales = "free") +
  theme_bw()
