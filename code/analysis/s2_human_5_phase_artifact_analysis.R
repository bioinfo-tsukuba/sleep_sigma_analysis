library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(lme4)
library(emmeans)
library(glmmTMB)
library(ggeffects)
library(mediation)

library(rBayesianOptimization)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


pred_real <- read.csv(paste0("data/figure/s2_4_N2_predicted_mean_phase_duration_with_age.csv"))
BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_44"]][["Best_Par"]]

out_list <- list()

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2

n_seed <- 5

objective_fun <- function(intercept, time_e, age_e, mix_e) {
  
  res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
    simulate_time_age_power_fluctuation(prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                                        slope = slope, offset = offset, comb_row = comb_row, phase = "Peak",
                                        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e)
  }))
  res_sum <- res %>% group_by(Phase, data.ID, Time_bin, Age) %>% summarise(Duration = mean(Duration), .groups = "drop")
  pred_list <- list()
  for (ph in unique(pred_real$Phase)) {
    df <- res_sum %>% filter(Phase == ph)
    model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID), data = df, family = gaussian())
    pr <- ggpredict(model, terms = c("Time_bin [1:7]", paste0("Age [", paste(seq(-1,1, length.out=17), collapse = ","), "]")))
    pr$Phase <- ph
    pr$Time_bin <- pr$x
    pr$Age <- as.numeric(as.character(pr$group))
    pred_list[[paste0("Phase_", ph)]] <- pr
  }
  pred_all <- bind_rows(pred_list)
  pred_all <- as.data.frame(pred_all)
  pred_all$predicted_obs <- pred_real$predicted
  score <- pred_all %>% group_by(Phase) %>% summarise(c = cor(predicted, predicted_obs))
  list(Score = sum(score$c), Pred = score)
}

B <- list(
  intercept = c(0, 0.5), 
  time_e = c(-0.25,0.25), 
  age_e = c(-0.25,0.25), 
  mix_e = c(-0.25,0.25)
)
BO_res_list <- list()
for (seed in 1 : n_seed) {
  print(seed)
  set.seed(seed)
  comb <- data.frame(
    Tim = 650, # close to median duration across subjects; 647 sec
    seed = sample(1000000,900),
    data.ID = rep(1:100, each = 9),
    Age = rep(seq(-1,1,length.out=9), each = 100)
  )
  init_grid <- data.frame(
    intercept = runif(20,0, 0.5),
    time_e = runif(20,-0.25,0.25),
    age_e = runif(20,-0.25,0.25),
    mix_e  = runif(20,-0.25,0.25)
  )
  set.seed(seed)
  BO_res <- BayesianOptimization(
    FUN = objective_fun, 
    bounds = B, 
    init_grid_dt = init_grid, 
    n_iter = 30,
    acq = "ucb", 
    kappa = 0.5, 
    verbose = 1
  )
  BO_res_list[[paste0("seed_", seed)]] <- BO_res
}


for (seed in 1:101) {
  set.seed(seed)
  comb <- data.frame(
    Tim = 650, # close to median duration across subjects; 647 sec
    seed = sample(1000000,900),
    data.ID = rep(1:100, each = 9),
    Age = rep(seq(-1,1,length.out=9), each = 100)
  )
  intercept <- 0.4 + runif(1,0,0.05)
  time_e <- 0.1 + runif(1,0,0.01)
  age_e <- 0.05 + runif(1,0,0.01)
  mix_e <- -0.1 + runif(1,-0.01,0)
  res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
    simulate_time_age_power_fluctuation(prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                                        slope = slope, offset = offset, comb_row = comb_row, phase = "Peak",
                                        intercept = intercept, 
                                        time_e = time_e, 
                                        age_e = age_e, 
                                        mix_e = mix_e)
  }))
  res_sum <- res %>% group_by(Phase, data.ID, Time_bin, Age) %>% summarise(Duration = mean(Duration), .groups = "drop")
  pred_list <- list()
  for (ph in unique(pred_real$Phase)) {
    df <- res_sum %>% filter(Phase == ph)
    model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID), data = df, family = gaussian())
    pr <- ggpredict(model, terms = c("Time_bin [1:7]", paste0("Age [", paste(seq(-1,1, length.out=17), collapse = ","), "]")))
    pr$Phase <- ph
    pr$Time_bin <- pr$x
    pr$Age <- as.numeric(as.character(pr$group))
    pred_list[[paste0("Phase_", ph)]] <- pr
  }
  pred_all <- bind_rows(pred_list)
  pred_all <- as.data.frame(pred_all)
  pred_all$predicted_obs <- pred_real$predicted  
}

plots <- lapply(unique(pred_all$Phase), function(p) {
  df <- subset(pred_all, Phase == p)
  g <- ggplot(df, aes(Time_bin, Age, fill = predicted)) + geom_tile() +
    scale_fill_viridis_c(name = paste0(p, " dur.    "),
                         labels = round(range(df$predicted), 2),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = 1:7, name = "Time bin", expand = expansion(mult = c(0,0))) +
    scale_y_continuous(expand = expansion(mult = c(0,0))) +
    ylab("Age (year)") +
    theme(legend.position = "top") +
    guides(fill = guide_colorbar(barwidth = 2, barheight = 0.4, angle = 90))
  if (p != unique(pred_all$Phase)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

wrap_elements(full = wrap_plots(plots, nrow = 1))




df_wide_dur <- res_sum %>%
  dplyr::filter(Phase %in% c("Peak", "Trough")) %>%
  dplyr::select(data.ID, Time_bin, Age, Phase, Duration) %>%
  pivot_wider(names_from = Phase, values_from = Duration)

sink(tempfile())
df_dur <- suppressMessages(
  mediation_analysis(df_wide_dur)
)
sink()

df_dur_sum <- df_dur %>% dplyr::select(Time_bin, a, a_p_adj, b, b_p, ACME, ACME_p_adj, ADE, ADE_p_adj, 
                                       Total, Total_p_adj, Prop_med, Prop_med_p_adj, direct_dominance) |> as_tibble()
