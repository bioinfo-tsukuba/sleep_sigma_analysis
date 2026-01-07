library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(plotly)
library(stringr)

# install.packages("rBayesianOptimization") # ver 1.2.1
library(rBayesianOptimization)

script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


infraslow_df <- read.csv(paste0("data/processed/s2_1_infraslow_band_power.csv"))

infraslow_df$Hz_bin <- (seq(0.005, 0.1, 0.005) - 0.0025)[cut(infraslow_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = T, labels = F)]
infraslow_df_sub <- infraslow_df %>% group_by(Stage, data.ID) %>% mutate(n_bout = length(unique(Episode))) %>% dplyr::filter(n_bout >= 5)

N2_sigma <- subset(infraslow_df_sub, Stage == "N2")[, c("Stage", "data.ID", "Episode", "Hz", "Hz_bin", "Sigma")]
R_sigma <- subset(infraslow_df_sub, Stage == "R")[, c("Stage", "data.ID", "Episode", "Hz", "Hz_bin", "Sigma")]
colnames(N2_sigma) <- c("Stage", "data.ID", "episode", "Hz", "Hz_bin", "Power")
colnames(R_sigma) <- c("Stage", "data.ID", "episode", "Hz", "Hz_bin", "Power")

write.csv(N2_sigma, paste0("data/processed/", script_prefix, "_N2_sigma_frequency.csv"), row.names = F)
write.csv(R_sigma, paste0("data/processed/", script_prefix, "_R_sigma_frequency.csv"), row.names = F)

ggplot(N2_sigma, aes(factor(Hz_bin), Power)) + geom_boxplot()

BO_res_list <- BO_oscillation_spectra(Stage = "N2", total_n = 1200, max_dur = 300,
                                      prob_peak_delta = c(0.001, 0.799),
                                      prob_mid_delta = c(0.001, 0.799),
                                      prob_trough = c(0.8, 0.999), n_iter = 5,
                                      slope = c(0.001, 2), n_seed = 1, verbose = 1)

saveRDS(BO_res_list, paste0("data/processed/", script_prefix, "_W_sigma_simulated_bayesian_optimization.rds"))


Stage <- "R"

if (Stage == "NR") {
  stage_label <- "NREM"
} else if (Stage == "W") {
  stage_label <- "Wake"
} else if (Stage == "R") {
  stage_label <- "R"
} else if (Stage == "N2") {
  stage_label <- "N2"
}

target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_", Stage, "_sigma_frequency.csv"))
Time_seq <- as.numeric(table(paste0(target_range_oscillation$data.ID, "_", target_range_oscillation$episode)))
duration_df <- data.frame(Stage = stage_label, Type = "Observed", Duration = Time_seq * 10)

max_dur <- 3000
total_n <- 1200

if (!is.null(max_dur)) {
  Time_seq <- Time_seq[Time_seq <= max_dur]
}

set.seed(42)
if (total_n > length(Time_seq)) {
  Time_seq <- c(Time_seq, sample(Time_seq, total_n - length(Time_seq))) * 10
} else if (total_n == length(Time_seq)) {
} else {
  Time_seq <- sample(Time_seq, total_n) * 10
}

duration_df <- rbind(duration_df, data.frame(Stage = stage_label, Type = "Simulated", Duration = Time_seq))
write.csv(duration_df, paste0("data/figure/", script_prefix, "_", stage_label, "_duration_distribution.csv"))

ggplot(duration_df, aes(Duration, fill = Type, color = Type)) + geom_histogram(position = position_dodge()) +
  geom_density()




reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
Weight <- kl_weight$Weight / sum(kl_weight$Weight)
plot(Weight)

offset <- 0.2



