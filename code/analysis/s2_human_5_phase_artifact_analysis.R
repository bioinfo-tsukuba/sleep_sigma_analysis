library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)

library(glmmTMB)
library(ggeffects)

script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


models <- readRDS("data/processed/s2_4_N2_mean_phase_proportion_with_age_model.rds")
BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_44"]][["Best_Par"]]

comb <- data.frame(
  Tim = 650, # close to median duration across subjects; 650 sec
  seed = (1:900),
  data.ID = rep(1:100, each = 9),
  Age = rep((seq(20,100,10) - 50) / 10, each = 100)
)
prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2

param_list <- list(Rise = prob_mid, Peak = prob_peak, Fall = prob_mid, Trough = prob_trough, slope = slope, offset = offset)

res_trough <- simulate_age_time_bin_effect(phase = "Peak", param_list = param_list, comb = comb,
                                           intercept = 0.6, age_effect = 0.001, time_effect = 0.01, mix_effect = -0.005)
# ggplot(res_trough, aes(Age, Ratio)) + geom_point() + facet_grid(Phase ~ Time_bin, scales = "free")
pred_list <- list()
ll <- c()
for (ph in unique(res_trough$Phase)) {
  df <- res_trough %>% filter(Phase == ph)
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | data.ID), data = df, family = gaussian())
  pr <- ggpredict(model, terms = c("Time_bin [1:6]", paste0("Age [", paste(unique(comb$Age), collapse = ","), "]")))
  pr$Phase <- ph
  pr$Time_bin <- pr$x
  pr$Age <- as.numeric(as.character(pr$group))
  pred_list[[paste0("Phase_", ph)]] <- pr
  
  fit <- models[[ph]]
  mu <- predict(fit, newdata = df, type = "response", allow.new.levels = TRUE)
  sigma <- sigma(fit)
  logLik_test <- mean(dnorm(df$Ratio, mean = mu, sd = sigma, log = TRUE))
  ll <- c(ll, logLik_test)
}

pred_all <- bind_rows(pred_list)
pred_all <- as.data.frame(pred_all)


plots <- lapply(unique(pred_all$Phase), function(p) {
  df <- subset(pred_all, Phase == p)
  g <- ggplot(df, aes(Time_bin, Age, fill = predicted)) + geom_tile() +
    scale_fill_viridis_c(labels = scales::label_percent(accuracy = 0.1),
                         name = paste0(p, " ratio    "),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = 1:6, name = "Time bin") + ylab("Age (year)") +
    theme(legend.position = "top") +
    guides(fill = guide_colorbar(barwidth = 2, barheight = 0.4, angle = 90))
  if (p != unique(pred_all$Phase)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

wrap_elements(full = wrap_plots(plots, nrow = 1))

