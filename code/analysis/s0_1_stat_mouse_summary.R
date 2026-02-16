#!/usr/bin/env Rscript
# Calculate distance metrics for MOUSE data by reading from CSV files
# Usage: Rscript calculate_distances_mouse.R

setwd("~/Projects/Sigma_state_space/")


# Calculate RMSE
calc_rmse <- function(x, y) {
  sqrt(mean((x - y)^2))
}

# Calculate standardized error metrics
calc_error_scale_metrics <- function(obs, sim, true, sd_obs = NULL, sd_sim = NULL, phases = NULL) {
  result <- list()
  
  # Basic RMSE
  rmse_obs_sim <- calc_rmse(obs, sim)
  rmse_sim_true <- calc_rmse(sim, true)
  result$rmse_obs_sim <- rmse_obs_sim
  result$rmse_sim_true <- rmse_sim_true
  
  # Error ratio
  result$error_ratio <- if (rmse_sim_true > 1e-10) rmse_obs_sim / rmse_sim_true else NA
  
  # Unitless metrics (using obs as baseline)
  mean_obs <- mean(obs)
  range_obs <- max(obs) - min(obs)
  max_diff_obs_sim <- max(abs(obs - sim))
  
  # % RMSE relative to mean
  result$pct_rmse_mean <- if (abs(mean_obs) > 1e-10) (rmse_obs_sim / abs(mean_obs)) * 100 else NA
  result$pct_rmse_mean_true <- if (abs(mean_obs) > 1e-10) (rmse_sim_true / abs(mean_obs)) * 100 else NA
  
  # % RMSE relative to range
  result$pct_rmse_range <- if (range_obs > 1e-10) (rmse_obs_sim / range_obs) * 100 else NA
  result$pct_rmse_range_true <- if (range_obs > 1e-10) (rmse_sim_true / range_obs) * 100 else NA
  
  # % Max diff relative to mean
  result$pct_maxdiff_mean <- if (abs(mean_obs) > 1e-10) (max_diff_obs_sim / abs(mean_obs)) * 100 else NA
  
  # Z-scores (if sd provided)
  if (!is.null(sd_obs) && !is.null(sd_sim)) {
    pooled_sd <- sqrt(sd_obs^2 + sd_sim^2)
    z_scores <- (obs - sim) / pooled_sd
    z_scores[pooled_sd < 1e-10] <- NA  # Avoid division by zero
    
    result$z_scores <- z_scores
    result$max_abs_z <- max(abs(z_scores), na.rm = TRUE)
    result$max_z_phase <- if (!is.null(phases)) phases[which.max(abs(z_scores))] else which.max(abs(z_scores))
  }
  
  return(result)
}

# Print error scale summary
print_error_scale_summary <- function(metrics) {
  cat("\n--- Error-scale Summaries (unitless / %) ---\n")
  cat("Basic RMSE:\n")
  cat("  RMSE(obs,sim):", round(metrics$rmse_obs_sim, 4), "\n")
  cat("  RMSE(sim,true):", round(metrics$rmse_sim_true, 4), "\n")
  cat("  Error ratio (obs-sim / sim-true):",
      if (is.na(metrics$error_ratio)) "NA" else round(metrics$error_ratio, 3), "\n")
  
  cat("\nNormalized by observed data:\n")
  cat("  %RMSE (relative to mean):\n")
  cat("    obs-sim:", if (is.na(metrics$pct_rmse_mean)) "NA" else paste0(round(metrics$pct_rmse_mean, 2), "%"), "\n")
  cat("    sim-true:", if (is.na(metrics$pct_rmse_mean_true)) "NA" else paste0(round(metrics$pct_rmse_mean_true, 2), "%"), "\n")
  
  cat("  %RMSE (relative to range):\n")
  cat("    obs-sim:", if (is.na(metrics$pct_rmse_range)) "NA" else paste0(round(metrics$pct_rmse_range, 2), "%"), "\n")
  cat("    sim-true:", if (is.na(metrics$pct_rmse_range_true)) "NA" else paste0(round(metrics$pct_rmse_range_true, 2), "%"), "\n")
  
  cat("  %MaxDiff (relative to mean):\n")
  cat("    obs-sim:", if (is.na(metrics$pct_maxdiff_mean)) "NA" else paste0(round(metrics$pct_maxdiff_mean, 2), "%"), "\n")
  
  if (!is.null(metrics$z_scores)) {
    cat("\nStandardized differences (z-scores):\n")
    cat("  z = (obs - sim) / sqrt(sd_obs^2 + sd_sim^2)\n")
    for (i in seq_along(metrics$z_scores)) {
      phase_name <- if (!is.null(names(metrics$z_scores))) names(metrics$z_scores)[i] else paste0("Phase", i)
      cat("    ", phase_name, ": ", round(metrics$z_scores[i], 3), "\n", sep="")
    }
    cat("  Max |z|:", round(metrics$max_abs_z, 3), "in phase:", metrics$max_z_phase, "\n")
  }
}

# Set paths
data_dir <- "data/figure"

# Check if running from the correct directory
if (!dir.exists(data_dir)) {
  stop("Error: Cannot find data directory. Please run this script from the sleep_sigma directory.")
}

# Create output filename with timestamp
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
output_file <- paste0("data/stat/s0_1_mouse_phase_metrics_report_", timestamp, ".txt")

# Start writing to file
sink(output_file)

cat("=============================================================\n")
cat("MOUSE NREM SLEEP DATA - DISTANCE METRICS\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("=============================================================\n\n")

# ===== 1. SIGMA POWER AMPLITUDE =====
cat("===== 1. SIGMA POWER AMPLITUDE =====\n")
sigma_file <- file.path(data_dir, "s1_5_sigma_power_by_phase.csv")
sigma_data <- read.csv(sigma_file, stringsAsFactors = FALSE)

# Extract values for each Type
sigma_obs <- sigma_data$Sigma[sigma_data$Type == "Observed"]
sigma_sim <- sigma_data$Sigma[sigma_data$Type == "Simulated"]
sigma_true <- sigma_data$Sigma[sigma_data$Type == "Simulated_true"]
phases <- sigma_data$Phase[sigma_data$Type == "Observed"]

cat("\nData read:\n")
print(sigma_data[, c("Type", "Phase", "Sigma", "sd")])

# Peak-Trough contrasts
peak_idx <- which(phases == "Peak")
trough_idx <- which(phases == "Trough")

contrast_obs <- sigma_obs[peak_idx] - sigma_obs[trough_idx]
contrast_sim <- sigma_sim[peak_idx] - sigma_sim[trough_idx]
contrast_true <- sigma_true[peak_idx] - sigma_true[trough_idx]

cat("\n--- Peak-Trough Contrasts ---\n")
cat("Observed:", round(contrast_obs, 3), "\n")
cat("Simulated:", round(contrast_sim, 3), "\n")
cat("Simulated_true:", round(contrast_true, 3), "\n")
cat("Relative error (sim vs true):", round(abs(contrast_sim - contrast_true) / abs(contrast_true) * 100, 2), "%\n")

# Distance metrics
rmse_obs_sim <- sqrt(mean((sigma_obs - sigma_sim)^2))
rmse_sim_true <- sqrt(mean((sigma_sim - sigma_true)^2))
euclidean_obs_sim <- sqrt(sum((sigma_obs - sigma_sim)^2))
euclidean_sim_true <- sqrt(sum((sigma_sim - sigma_true)^2))
max_diff_obs_sim <- max(abs(sigma_obs - sigma_sim))
max_diff_sim_true <- max(abs(sigma_sim - sigma_true))

cat("\n--- Distance Metrics ---\n")
cat("Observed vs Simulated:\n")
cat("  RMSE:", round(rmse_obs_sim, 4), "\n")
cat("  Euclidean distance:", round(euclidean_obs_sim, 4), "\n")
cat("  Max absolute difference:", round(max_diff_obs_sim, 4), "\n")
cat("\nSimulated vs Ground Truth:\n")
cat("  RMSE:", round(rmse_sim_true, 4), "\n")
cat("  Euclidean distance:", round(euclidean_sim_true, 4), "\n")
cat("  Max absolute difference:", round(max_diff_sim_true, 4), "\n")

# Calculate standardized metrics with SD
sd_obs <- sigma_data$sd[sigma_data$Type == "Observed"]
sd_sim <- sigma_data$sd[sigma_data$Type == "Simulated"]
names_vec <- phases
names(names_vec) <- phases

error_metrics <- calc_error_scale_metrics(sigma_obs, sigma_sim, sigma_true,
                                          sd_obs, sd_sim, phases)
names(error_metrics$z_scores) <- phases
print_error_scale_summary(error_metrics)

# ===== 2. PHASE DURATION =====
cat("\n\n===== 2. PHASE DURATION =====\n")
duration_file <- file.path(data_dir, "s1_5_phase_duration.csv")
duration_data <- read.csv(duration_file, stringsAsFactors = FALSE)

duration_obs <- duration_data$Duration[duration_data$Type == "Observed"]
duration_sim <- duration_data$Duration[duration_data$Type == "Simulated"]
duration_true <- duration_data$Duration[duration_data$Type == "Simulated_true"]
phases_dur <- duration_data$Phase[duration_data$Type == "Observed"]

cat("\nData read:\n")
print(duration_data[, c("Type", "Phase", "Duration", "sd")])

rmse_obs_sim <- sqrt(mean((duration_obs - duration_sim)^2))
rmse_sim_true <- sqrt(mean((duration_sim - duration_true)^2))
max_diff_obs_sim <- max(abs(duration_obs - duration_sim))
max_diff_idx <- which.max(abs(duration_obs - duration_sim))
max_diff_sim_true <- max(abs(duration_sim - duration_true))

cat("\n--- Distance Metrics ---\n")
cat("Observed vs Simulated:\n")
cat("  RMSE:", round(rmse_obs_sim, 3), "sec\n")
cat("  Max absolute difference:", round(max_diff_obs_sim, 3), "sec\n")
cat("  Largest deviation in phase:", phases_dur[max_diff_idx], "\n")
cat("\nSimulated vs Ground Truth:\n")
cat("  RMSE:", round(rmse_sim_true, 3), "sec\n")
cat("  Max absolute difference:", round(max_diff_sim_true, 3), "sec\n")

# Calculate standardized metrics with SD
sd_obs_dur <- duration_data$sd[duration_data$Type == "Observed"]
sd_sim_dur <- duration_data$sd[duration_data$Type == "Simulated"]
error_metrics_dur <- calc_error_scale_metrics(duration_obs, duration_sim, duration_true,
                                              sd_obs_dur, sd_sim_dur, phases_dur)
names(error_metrics_dur$z_scores) <- phases_dur
print_error_scale_summary(error_metrics_dur)

# ===== 3. PHASE PROPORTION PER BOUT =====
cat("\n\n===== 3. PHASE PROPORTION PER BOUT =====\n")
proportion_file <- file.path(data_dir, "s1_5_phase_ratio_per_episode.csv")
proportion_data <- read.csv(proportion_file, stringsAsFactors = FALSE)

prop_obs <- proportion_data$Ratio[proportion_data$Type == "Observed"]
prop_sim <- proportion_data$Ratio[proportion_data$Type == "Simulated"]
prop_true <- proportion_data$Ratio[proportion_data$Type == "Simulated_true"]
phases_prop <- proportion_data$Phase[proportion_data$Type == "Observed"]

cat("\nData read:\n")
print(proportion_data[, c("Type", "Phase", "Ratio", "sd")])

rmse_obs_sim <- sqrt(mean((prop_obs - prop_sim)^2))
rmse_sim_true <- sqrt(mean((prop_sim - prop_true)^2))
max_diff_obs_sim <- max(abs(prop_obs - prop_sim))
max_diff_idx <- which.max(abs(prop_obs - prop_sim))
max_diff_sim_true <- max(abs(prop_sim - prop_true))

cat("\n--- Distance Metrics ---\n")
cat("Observed vs Simulated:\n")
cat("  RMSE:", round(rmse_obs_sim, 4), "\n")
cat("  Max absolute difference:", round(max_diff_obs_sim, 4),
    "(", round(max_diff_obs_sim * 100, 2), "% absolute)\n")
cat("  Largest deviation in phase:", phases_prop[max_diff_idx], "\n")
cat("    Observed:", round(prop_obs[max_diff_idx], 4),
    "(", round(prop_obs[max_diff_idx] * 100, 1), "%)\n")
cat("    Simulated:", round(prop_sim[max_diff_idx], 4),
    "(", round(prop_sim[max_diff_idx] * 100, 1), "%)\n")
cat("\nSimulated vs Ground Truth:\n")
cat("  RMSE:", round(rmse_sim_true, 4), "\n")
cat("  Max absolute difference:", round(max_diff_sim_true, 4), "\n")

# Calculate standardized metrics with SD
sd_obs_prop <- proportion_data$sd[proportion_data$Type == "Observed"]
sd_sim_prop <- proportion_data$sd[proportion_data$Type == "Simulated"]
error_metrics_prop <- calc_error_scale_metrics(prop_obs, prop_sim, prop_true,
                                               sd_obs_prop, sd_sim_prop, phases_prop)
names(error_metrics_prop$z_scores) <- phases_prop
print_error_scale_summary(error_metrics_prop)

# ===== 4. PHASE COUNT PER MINUTE =====
cat("\n\n===== 4. PHASE COUNT PER MINUTE (EVENT RATE) =====\n")
count_file <- file.path(data_dir, "s1_5_phase_count_per_min_per_episode.csv")
count_data <- read.csv(count_file, stringsAsFactors = FALSE)

count_obs <- count_data$Count[count_data$Type == "Observed"]
count_sim <- count_data$Count[count_data$Type == "Simulated"]
count_true <- count_data$Count[count_data$Type == "Simulated_true"]
phases_count <- count_data$Phase[count_data$Type == "Observed"]

cat("\nData read:\n")
print(count_data[, c("Type", "Phase", "Count", "sd")])

rmse_obs_sim <- sqrt(mean((count_obs - count_sim)^2))
rmse_sim_true <- sqrt(mean((count_sim - count_true)^2))
max_diff_obs_sim <- max(abs(count_obs - count_sim))
max_diff_idx <- which.max(abs(count_obs - count_sim))
max_diff_sim_true <- max(abs(count_sim - count_true))

cat("\n--- Distance Metrics ---\n")
cat("Observed vs Simulated:\n")
cat("  RMSE:", round(rmse_obs_sim, 3), "counts/min\n")
cat("  Max absolute difference:", round(max_diff_obs_sim, 3), "counts/min\n")
cat("  Largest deviation in phase:", phases_count[max_diff_idx], "\n")
cat("\nSimulated vs Ground Truth:\n")
cat("  RMSE:", round(rmse_sim_true, 3), "counts/min\n")
cat("  Max absolute difference:", round(max_diff_sim_true, 3), "counts/min\n")

# Calculate standardized metrics with SD
sd_obs_count <- count_data$sd[count_data$Type == "Observed"]
sd_sim_count <- count_data$sd[count_data$Type == "Simulated"]
error_metrics_count <- calc_error_scale_metrics(count_obs, count_sim, count_true,
                                                sd_obs_count, sd_sim_count, phases_count)
names(error_metrics_count$z_scores) <- phases_count
print_error_scale_summary(error_metrics_count)

# ===== 5. PHASE TRANSITIONS =====
cat("\n\n===== 5. PHASE TRANSITION PATTERNS =====\n")
transition_file <- file.path(data_dir, "s1_5_transition_per_episode.csv")
transition_data <- read.csv(transition_file, stringsAsFactors = FALSE)

cat("\nData read (first 20 rows):\n")
print(head(transition_data[, c("Type", "From", "To", "Direction", "Pattern", "Ratio")], 20))

# Extract transition matrices
trans_obs <- transition_data$Ratio[transition_data$Type == "Observed"]
trans_sim <- transition_data$Ratio[transition_data$Type == "Simulated"]
trans_true <- transition_data$Ratio[transition_data$Type == "Simulated_true"]
patterns <- transition_data$Pattern[transition_data$Type == "Observed"]

# Aggregate by pattern type
pattern_types <- c("Loop", "Canonical", "Skip", "Reverse")

cat("\n--- Transition Pattern Summary ---\n")
for (ptype in pattern_types) {
  obs_vals <- trans_obs[patterns == ptype]
  sim_vals <- trans_sim[patterns == ptype]
  
  cat("\n", ptype, " transitions:\n", sep="")
  cat("  Observed: mean = ", round(mean(obs_vals) * 100, 2),
      "%, range = [", round(min(obs_vals) * 100, 2), " - ",
      round(max(obs_vals) * 100, 2), "%]\n", sep="")
  cat("  Simulated: mean = ", round(mean(sim_vals) * 100, 2),
      "%, range = [", round(min(sim_vals) * 100, 2), " - ",
      round(max(sim_vals) * 100, 2), "%]\n", sep="")
}

# Distance metrics for full transition matrix
rmse_obs_sim <- sqrt(mean((trans_obs - trans_sim)^2))
rmse_sim_true <- sqrt(mean((trans_sim - trans_true)^2))
euclidean_obs_sim <- sqrt(sum((trans_obs - trans_sim)^2))
euclidean_sim_true <- sqrt(sum((trans_sim - trans_true)^2))
max_diff_obs_sim <- max(abs(trans_obs - trans_sim))
max_diff_sim_true <- max(abs(trans_sim - trans_true))

cat("\n--- Transition Matrix Distance Metrics ---\n")
cat("Observed vs Simulated:\n")
cat("  Euclidean distance:", round(euclidean_obs_sim, 4), "\n")
cat("  RMSE:", round(rmse_obs_sim, 4), "\n")
cat("  Max absolute difference:", round(max_diff_obs_sim, 4), "\n")
cat("\nSimulated vs Ground Truth:\n")
cat("  Euclidean distance:", round(euclidean_sim_true, 4), "\n")
cat("  RMSE:", round(rmse_sim_true, 4), "\n")
cat("  Max absolute difference:", round(max_diff_sim_true, 4), "\n")

# Calculate standardized metrics (no SD for transitions)
error_metrics_trans <- calc_error_scale_metrics(trans_obs, trans_sim, trans_true,
                                                sd_obs = NULL, sd_sim = NULL, phases = NULL)
print_error_scale_summary(error_metrics_trans)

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
