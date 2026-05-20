#!/usr/bin/env Rscript
# Calculate distance metrics for MOUSE data by reading from CSV files
# Usage: Rscript calculate_distances_mouse.R

setwd("~/Projects/Sigma_state_space/")

# Set paths
data_dir <- "data/figure"

# Check if running from the correct directory
if (!dir.exists(data_dir)) {
  stop("Error: Cannot find data directory. Please run this script from the sleep_sigma directory.")
}

# Create output filename with timestamp
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
output_file <- paste0("data/stat/s0_3_human_phase_metrics_report_", timestamp, ".txt")



# Start writing to file
sink(output_file)

cat("=============================================================\n")
cat("HUMAN N2 SLEEP DATA (SEED 6) - DISTANCE METRICS\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("=============================================================\n\n")

# ===== 1. SIGMA POWER AMPLITUDE =====
cat("===== 1. SIGMA POWER AMPLITUDE =====\n")
sigma_file <- file.path(data_dir, "s2_3d_sigma_power_by_phase.csv")
sigma_data <- read.csv(sigma_file, stringsAsFactors = FALSE)

# Extract values for each Type
sigma_obs <- sigma_data$Sigma[sigma_data$Type == "Observed"]
sigma_obs_sd <- sigma_data$sd[sigma_data$Type == "Observed"]
sigma_sim <- sigma_data$Sigma[sigma_data$Type == "Simulated"]
phases <- sigma_data$Phase[sigma_data$Type == "Observed"]
df <- data.frame(Abs_diff = c(abs(sigma_obs - sigma_sim), mean(abs(sigma_obs - sigma_sim))),
                 SD_scaled_diff = c(abs(sigma_obs - sigma_sim) / sigma_obs_sd, mean(abs(sigma_obs - sigma_sim) / sigma_obs_sd)),
                 Phase = c(phases, "All mean"))
print(df)


# ===== 2. PHASE DURATION =====
cat("\n\n===== 2. PHASE DURATION =====\n")
duration_file <- file.path(data_dir, "s2_3d_phase_duration.csv")
duration_data <- read.csv(duration_file, stringsAsFactors = FALSE)

sigma_obs <- duration_data$Duration[duration_data$Type == "Observed"]
sigma_obs_sd <- duration_data$sd[duration_data$Type == "Observed"]
sigma_sim <- duration_data$Duration[duration_data$Type == "Simulated"]
phases <- duration_data$Phase[duration_data$Type == "Observed"]
df <- data.frame(Abs_diff = c(abs(sigma_obs - sigma_sim), mean(abs(sigma_obs - sigma_sim))),
                 SD_scaled_diff = c(abs(sigma_obs - sigma_sim) / sigma_obs_sd, mean(abs(sigma_obs - sigma_sim) / sigma_obs_sd)),
                 Obs_scaled_diff = c(abs(sigma_obs - sigma_sim) / sigma_obs, mean(abs(sigma_obs - sigma_sim) / sigma_obs)),
                 Phase = c(phases, "All mean"))
print(df)


# ===== 3. PHASE PROPORTION PER BOUT =====
cat("\n\n===== 3. PHASE PROPORTION PER BOUT =====\n")
proportion_file <- file.path(data_dir, "s2_3d_phase_ratio_per_episode.csv")
proportion_data <- read.csv(proportion_file, stringsAsFactors = FALSE)

sigma_obs <- proportion_data$Ratio[proportion_data$Type == "Observed"]
sigma_obs_sd <- proportion_data$sd[proportion_data$Type == "Observed"]
sigma_sim <- proportion_data$Ratio[proportion_data$Type == "Simulated"]
phases <- proportion_data$Phase[proportion_data$Type == "Observed"]
df <- data.frame(Abs_diff = c(abs(sigma_obs - sigma_sim), mean(abs(sigma_obs - sigma_sim))),
                 SD_scaled_diff = c(abs(sigma_obs - sigma_sim) / sigma_obs_sd, mean(abs(sigma_obs - sigma_sim) / sigma_obs_sd)),
                 Obs_scaled_diff = c(abs(sigma_obs - sigma_sim) / sigma_obs, mean(abs(sigma_obs - sigma_sim) / sigma_obs)),
                 Phase = c(phases, "All mean"))
print(df)


# ===== 4. PHASE COUNT PER MINUTE =====
cat("\n\n===== 4. PHASE COUNT PER MINUTE (EVENT RATE) =====\n")
count_file <- file.path(data_dir, "s2_3d_phase_count_per_min_per_episode.csv")
count_data <- read.csv(count_file, stringsAsFactors = FALSE)

sigma_obs <- count_data$Count[count_data$Type == "Observed"]
sigma_obs_sd <- count_data$sd[count_data$Type == "Observed"]
sigma_sim <- count_data$Count[count_data$Type == "Simulated"]
phases <- count_data$Phase[count_data$Type == "Observed"]
df <- data.frame(Abs_diff = c(abs(sigma_obs - sigma_sim), mean(abs(sigma_obs - sigma_sim))),
                 SD_scaled_diff = c(abs(sigma_obs - sigma_sim) / sigma_obs_sd, mean(abs(sigma_obs - sigma_sim) / sigma_obs_sd)),
                 Obs_scaled_diff = c(abs(sigma_obs - sigma_sim) / sigma_obs, mean(abs(sigma_obs - sigma_sim) / sigma_obs)),
                 Phase = c(phases, "All mean"))
print(df)


# ===== 5. PHASE TRANSITIONS =====
cat("\n\n===== 5. PHASE TRANSITION PATTERNS =====\n")
transition_file <- file.path(data_dir, "s2_3d_transition_per_episode.csv")
transition_data <- read.csv(transition_file, stringsAsFactors = FALSE)

# Extract transition matrices
trans_obs <- transition_data$Ratio[transition_data$Type == "Observed"]
trans_obs_sd <- transition_data$sd[transition_data$Type == "Observed"]
trans_sim <- transition_data$Ratio[transition_data$Type == "Simulated"]
patterns <- transition_data$Pattern[transition_data$Type == "Observed"]

df <- data.frame(Abs_diff = c(abs(trans_obs - trans_sim), mean(abs(trans_obs - trans_sim))),
                 SD_scaled_diff = c(abs(trans_obs - trans_sim) / trans_obs_sd, mean(abs(trans_obs - trans_sim) / trans_obs_sd)),
                 Obs_scaled_diff = c(abs(trans_obs - trans_sim) / trans_obs, mean(abs(trans_obs - trans_sim) / trans_obs)),
                 Phase = c(patterns, "All mean"))
print(df)


cat("\n=============================================================\n")
cat("CALCULATION COMPLETE\n")
cat("Report saved to:", output_file, "\n")
cat("=============================================================\n")

# Stop writing to file and restore output to console
sink()

# Print confirmation to console
cat("\n✓ Report generated successfully!\n")
cat("  Output file:", output_file, "\n")
cat("  Location:", getwd(), "/", output_file, "\n\n", sep="")
