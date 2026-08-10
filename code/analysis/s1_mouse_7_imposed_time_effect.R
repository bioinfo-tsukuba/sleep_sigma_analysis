library(dplyr)
library(purrr)
library(tibble)
library(glmmTMB)
# install.packages("rBayesianOptimization")
library(rBayesianOptimization)
library(dplyr)
library(purrr)
library(GPfit)



setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")

d <- read.csv(paste0("data/processed/s1_5_simulated_sigma.csv"))


sigma_duration_ratio <- read.csv(paste0("data/figure/s1_6b_mean_phase_proportion_within_epoch_not_density.csv"), row.names = 1)
sigma_duration_ratio <- subset(sigma_duration_ratio, Type == "Observed")
sigma_duration_ratio$Ratio <- sigma_duration_ratio$Ratio * sigma_duration_ratio$Baseline_mean
sigma_duration_ratio$sd <- sigma_duration_ratio$sd * sigma_duration_ratio$Baseline_mean


# test analytical method artifact using simulated data
# prepare simulation dataset
BO_NR <- readRDS(paste0("data/processed/s1_3_NR_sigma_simulated_bayesian_optimization.rds"))
duration_df <- read.csv(paste0("data/figure/s1_3_NREM_duration_distribution.csv"))

param <- BO_NR[["seed_29"]][["Best_Par"]]

comb <- data.frame(
  Tim = duration_df$Duration[duration_df$Type == "Simulated"],
  seed = 1:1200
)
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]



res_bo <- BO_mimic_temporal_trend(prob_peak,prob_mid,prob_trough,slope,sigma_duration_ratio = sigma_duration_ratio)

saveRDS(res_bo, paste0("data/processed/", script_prefix, "_bo_end_imposed.rds"))


param_cols <- c("late_peak", "late_mid", "d_t_p", "d_t_m")

all_history <- bind_rows(
  lapply(names(res_bo), function(nm) {
    res_bo[[nm]]$History %>%
      mutate(seed_name = nm)
  })
)

X_raw <- all_history %>%
  select(all_of(param_cols)) %>%
  as.matrix()

y <- all_history$Value

bounds <- list(
  late_peak = c(0.93,0.99),
  late_mid  = c(0.93,0.99),
  d_t_p     = c(0.5,0.99),
  d_t_m     = c(0.5,0.99)
)

lower <- sapply(bounds, `[`, 1)
upper <- sapply(bounds, `[`, 2)

scale_X <- function(X) {
  sweep(sweep(X, 2, lower, "-"), 2, upper - lower, "/")
}

unscale_X <- function(X_scaled) {
  sweep(sweep(X_scaled, 2, upper - lower, "*"), 2, lower, "+")
}

X <- scale_X(X_raw)

gp_fit <- GP_fit(
  X = X,
  Y = y,
  corr = list(type = "exponential", power = 2)
)

pred <- predict(gp_fit, xnew = X)

saveRDS(pred, paste0("data/processed/", script_prefix, "_bo_end_imposed_pred_posterior.rds"))

which.max(pred$Y_hat)

pred$Y_hat[49]
y[49]

X_raw[49,]

res_bo <- readRDS(paste0("data/processed/", script_prefix, "_bo_end_imposed.rds"))
param <- res_bo[[1]]$History[49, ]


simu_list <- list()
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation_v3(prob_peak = prob_peak,
                                          prob_mid = prob_mid,
                                          prob_trough = prob_trough,
                                          slope = slope,
                                          offset = 0.2, Tim = Tim, 
                                          late_peak = param$late_peak, 
                                          late_mid = param$late_mid, 
                                          d_t_p = param$d_t_p, 
                                          d_t_m = param$d_t_m)
  res_df$Group <- i
  res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
  res_df$Group <- i
  res_df$Smooth <- my_loess(res_df$y_obs, span_sec = 34)
  res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)

simu_sigma <- simu_df

simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))

simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
             Phase = r$values, Time = time, 
             data.ID = ceiling(as.numeric(x["Group"]) / 120), episode = as.numeric(x["Group"]))
}))

simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Ratio = sum(Ratio), .groups = "drop")
df_simu_ratio <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), .groups = "drop")
df_simu_ratio <- df_simu_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
df_simu_ratio$Type <- "Simulated"
df_simu_ratio$data.ID <- as.character(df_simu_ratio$data.ID)
df_simu_ratio$Phase <- as.numeric(df_simu_ratio$Phase)

sigma_phase_ratio <- df_simu_ratio %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Ratio, na.rm = TRUE),
    Ratio = Ratio / baseline
  ) %>%
  ungroup() %>% group_by(Phase, Type, Time_bin) %>% summarise(sd = sd(Ratio * baseline), Ratio = mean(Ratio * baseline), .groups = "drop")

rbind(sigma_phase_ratio, sigma_duration_ratio[,1:5]) %>%
  ggplot(aes(Time_bin, Ratio, ymin = Ratio - sd, ymax = Ratio + sd, color = Type)) + geom_line() + geom_errorbar(width = 0.2) + facet_grid(~Phase)



simu_list <- list()
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation_v3(prob_peak = prob_peak,
                                          prob_mid = prob_mid,
                                          prob_trough = prob_trough,
                                          slope = slope,
                                          offset = 0.2, Tim = Tim, 
                                          late_peak = param$late_peak, 
                                          late_mid = param$late_mid, 
                                          d_t_p = param$d_t_p, 
                                          d_t_m = param$d_t_m, 
                                          scales = F)
  res_df$Group <- i
  res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
  res_df$Group <- i
  res_df$Smooth <- my_loess(res_df$y_obs, span_sec = 34)
  res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)

write.csv(simu_df, paste0("data/processed/", script_prefix, "_simulated_sigma_late_imposed.csv"))


simu_list <- list()
for (i in 1 : nrow(comb)) {
  Tim <- comb$Tim[i]
  seed <- comb$seed[i]
  set.seed(seed)
  res_df <- simulate_power_fluctuation_v3(prob_peak = prob_peak,
                                          prob_mid = prob_mid,
                                          prob_trough = prob_trough,
                                          slope = slope,
                                          offset = 0.2, Tim = Tim, 
                                          late_peak = 0, 
                                          late_mid = 0, 
                                          d_t_p = 100000, 
                                          d_t_m = 100000, 
                                          scales = F, init_low = F)
  res_df$Group <- i
  res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
  res_df$Group <- i
  res_df$Smooth <- my_loess(res_df$y_obs, span_sec = 34)
  res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
  simu_list[[i]] <- res_df
}

simu_df <- do.call(rbind, simu_list)

write.csv(simu_df, paste0("data/processed/", script_prefix, "_simulated_sigma.csv"))





mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")
sleep_event_summary_df <- do.call(cbind, lapply(seq_len(length(mice)), function(mouse_idx) {
  d <- readRDS(paste0("data/original/", mice[mouse_idx], ".rds"))
  label <- d$Label
  label
})) |> as.data.frame()
colnames(sleep_event_summary_df) <- mice
sleep_event_summary_df$epoch <- 1:nrow(sleep_event_summary_df)
sleep_event_summary_df$scaled.time <- sleep_event_summary_df$epoch / nrow(sleep_event_summary_df)
write.csv(sleep_event_summary_df, "~/Projects/when_sleep_ends/data/mouse/original/stage_label.csv")
