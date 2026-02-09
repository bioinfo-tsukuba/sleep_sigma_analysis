library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(lme4)
library(data.table)
library(emmeans)
library(glmmTMB)
library(ggeffects)
library(mediation)
library(doParallel)
library(foreach)

script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

out_list <- list()

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2


# ---- parallel backend ----
ncore <- 25
cl <- parallel::makeCluster(ncore)
doParallel::registerDoParallel(cl)

# ループ回数（例: 1000サンプリング）
seeds <- 1:1000
logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
if (file.exists(logfile)) file.remove(logfile)

out_df <- foreach(seed = seeds,
                  .combine = rbind,
                  .packages = c("dplyr", "glmmTMB", "tidyr", "data.table"),
                  .export = c("simulate_time_age_power_fluctuation", "prob_mid","prob_peak","prob_trough", "slope","offset")) %dopar% {
                                
                                # 進捗表示（並列だとログが混ざるので最低限）
                                cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
                                
                                set.seed(seed)
                                
                                comb <- data.frame(
                                  Tim = 650,
                                  seed = sample(1000000, 900),
                                  data.ID = rep(1:100, each = 9),
                                  Age = rep(seq(-1, 1, length.out = 10), each = 90)
                                )
                                
                                intercept <- runif(1, -0.1, 0)
                                time_e    <- runif(1, 0, 0.2)
                                age_e     <- runif(1, 0, 0.2)
                                mix_e     <- runif(1, -0.2, 0)
                                
                                res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
                                  simulate_time_age_power_fluctuation(
                                    prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                                    slope = slope, offset = offset, comb_row = comb_row, phase = "Peak",fill_trough = T,
                                    intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
                                  )
                                }))
                                
                                res_sum <- res %>%
                                  group_by(Phase, data.ID, Time_bin, Age) %>%
                                  summarise(Duration = mean(Duration), .groups = "drop")
                                
                                # Peak
                                dfp <- res_sum %>% filter(Phase == "Peak")
                                mp  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
                                s_p <- as.data.frame(coefficients(summary(mp))$cond)
                                
                                # Trough
                                dft <- res_sum %>% filter(Phase == "Trough")
                                mt  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
                                s_t <- as.data.frame(coefficients(summary(mt))$cond)
                                
                                data.frame(
                                  Seed = seed,
                                  Original_intercept = intercept, Original_time = time_e, Original_age = age_e, Original_mix = mix_e,
                                  
                                  Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
                                  Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
                                  
                                  Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
                                  Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
                                )
                              }

parallel::stopCluster(cl)

out_df$p_age <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_age_p_adj < 0.05)*1, (out_df$Trough_age_p_adj < 0.05)*1), c("11","10","01","00"))]
out_df$p_time <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_time_p_adj < 0.05)*1, (out_df$Trough_time_p_adj < 0.05)*1), c("11","10","01","00"))]
out_df$p_mix <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_mix_p_adj < 0.05)*1, (out_df$Trough_mix_p_adj < 0.05)*1), c("11","10","01","00"))]
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.csv"))



# ---- parallel backend ----
ncore <- 25
cl <- parallel::makeCluster(ncore)
doParallel::registerDoParallel(cl)

# ループ回数（例: 1000サンプリング）
seeds <- 1:1000
logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
if (file.exists(logfile)) file.remove(logfile)

out_df <- foreach(seed = seeds,
                  .combine = rbind,
                  .packages = c("dplyr", "glmmTMB", "tidyr", "data.table"),
                  .export = c("simulate_time_age_power_fluctuation", "prob_mid","prob_peak","prob_trough", "slope","offset")) %dopar% {
                    
                    # 進捗表示（並列だとログが混ざるので最低限）
                    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
                    
                    set.seed(seed)
                    
                    comb <- data.frame(
                      Tim = 650,
                      seed = sample(1000000, 900),
                      data.ID = rep(1:100, each = 9),
                      Age = rep(seq(-1, 1, length.out = 10), each = 90)
                    )
                    
                    intercept <- runif(1, -0.15, -0.1)
                    time_e    <- runif(1, -0.05, 0)
                    age_e     <- runif(1, -0.05, 0)
                    mix_e     <- runif(1, 0, 0.05)
                    
                    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
                      simulate_time_age_power_fluctuation(
                        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                        slope = slope, offset = offset, comb_row = comb_row, phase = "Trough",fill_trough = T,
                        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
                      )
                    }))
                    
                    res_sum <- res %>%
                      group_by(Phase, data.ID, Time_bin, Age) %>%
                      summarise(Duration = mean(Duration), .groups = "drop")
                    
                    # ggplot(res_sum, aes(Age, Duration)) + geom_point() + facet_grid(Phase ~ Time_bin)
                    
                    # Peak
                    dfp <- res_sum %>% filter(Phase == "Peak")
                    mp  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
                    s_p <- as.data.frame(coefficients(summary(mp))$cond)
                    
                    # Trough
                    dft <- res_sum %>% filter(Phase == "Trough")
                    mt  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
                    s_t <- as.data.frame(coefficients(summary(mt))$cond)
                    
                    data.frame(
                      Seed = seed,
                      Original_intercept = intercept, Original_time = time_e, Original_age = age_e, Original_mix = mix_e,
                      
                      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
                      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
                      
                      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
                      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
                    )
                  }

parallel::stopCluster(cl)

out_df$p_age <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_age_p_adj < 0.05)*1, (out_df$Trough_age_p_adj < 0.05)*1), c("11","10","01","00"))]
out_df$p_time <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_time_p_adj < 0.05)*1, (out_df$Trough_time_p_adj < 0.05)*1), c("11","10","01","00"))]
out_df$p_mix <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_mix_p_adj < 0.05)*1, (out_df$Trough_mix_p_adj < 0.05)*1), c("11","10","01","00"))]
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough.csv"))



# ---- parallel backend ----
ncore <- 25
cl <- parallel::makeCluster(ncore)
doParallel::registerDoParallel(cl)

# ループ回数（例: 1000サンプリング）
seeds <- 1:1000
logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
if (file.exists(logfile)) file.remove(logfile)

out_df <- foreach(seed = seeds,
                  .combine = rbind,
                  .packages = c("dplyr", "glmmTMB", "tidyr", "data.table"),
                  .export = c("simulate_time_age_power_fluctuation", "prob_mid","prob_peak","prob_trough", "slope","offset")) %dopar% {
                    
                    # 進捗表示（並列だとログが混ざるので最低限）
                    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
                    
                    set.seed(seed)
                    
                    comb <- data.frame(
                      Tim = 650,
                      seed = sample(1000000, 900),
                      data.ID = rep(1:100, each = 9),
                      Age = rep(seq(-1, 1, length.out = 10), each = 90)
                    )
                    
                    intercept_1 <- runif(1, -0.15, -0.1)
                    time_e_1    <- runif(1, -0.05, 0)
                    age_e_1     <- runif(1, -0.05, 0)
                    mix_e_1     <- runif(1, 0, 0.05)
                    intercept_2 <- runif(1, -0.1, 0)
                    time_e_2    <- runif(1, 0, 0.2)
                    age_e_2     <- runif(1, 0, 0.2)
                    mix_e_2     <- runif(1, -0.2, 0)
                    
                    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
                      simulate_time_age_power_fluctuation_two_phases(
                        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
                        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
                        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
                      )
                    }))
                    
                    res_sum <- res %>%
                      group_by(Phase, data.ID, Time_bin, Age) %>%
                      summarise(Duration = mean(Duration), .groups = "drop")
                    
                    # ggplot(res_sum, aes(Age, Duration)) + geom_point() + facet_grid(Phase ~ Time_bin)
                    
                    # Peak
                    dfp <- res_sum %>% filter(Phase == "Peak")
                    mp  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
                    s_p <- as.data.frame(coefficients(summary(mp))$cond)
                    
                    # Trough
                    dft <- res_sum %>% filter(Phase == "Trough")
                    mt  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
                    s_t <- as.data.frame(coefficients(summary(mt))$cond)
                    
                    data.frame(
                      Seed = seed,
                      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
                      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
                      
                      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
                      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
                      
                      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
                      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
                    )
                  }

parallel::stopCluster(cl)

out_df$p_age <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_age_p_adj < 0.05)*1, (out_df$Trough_age_p_adj < 0.05)*1), c("11","10","01","00"))]
out_df$p_time <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_time_p_adj < 0.05)*1, (out_df$Trough_time_p_adj < 0.05)*1), c("11","10","01","00"))]
out_df$p_mix <- c("Both", "Peak", "Trough", "None")[match(paste0((out_df$Peak_mix_p_adj < 0.05)*1, (out_df$Trough_mix_p_adj < 0.05)*1), c("11","10","01","00"))]
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough.csv"))
