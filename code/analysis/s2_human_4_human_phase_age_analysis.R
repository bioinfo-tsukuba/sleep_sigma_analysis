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


