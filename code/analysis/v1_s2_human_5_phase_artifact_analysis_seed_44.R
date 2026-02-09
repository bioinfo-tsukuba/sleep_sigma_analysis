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
library(doParallel)
library(foreach)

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


# ---- parallel backend ----
ncore <- 20
cl <- parallel::makeCluster(ncore)
doParallel::registerDoParallel(cl)

# ループ回数（例: 1000サンプリング）
seeds <- 1:1000
logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
if (file.exists(logfile)) file.remove(logfile)

out_df <- foreach(seed = seeds,
                  .combine = rbind,
                  .packages = c("dplyr", "glmmTMB", "tidyr"),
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
                                
                                intercept <- runif(1, 0.1, 0.2)
                                time_e    <- runif(1, 0.1, 0.2)
                                age_e     <- runif(1, 0.1, 0.2)
                                mix_e     <- runif(1, -0.2, -0.1)
                                
                                res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
                                  simulate_time_age_power_fluctuation(
                                    prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                                    slope = slope, offset = offset, comb_row = comb_row, phase = "Peak",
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
# write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.txt"))

out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.txt"))
out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

models <- readRDS(paste0("data/stat/s2_4_N2_mean_phase_proportion_with_metadata_duration_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y}))
model_sum$Phase <- rep(names(models), each = unique(table(model_sum$Parameter)))
model_sum <- subset(model_sum, Phase %in% c("Peak", "Trough") & Parameter != "(Intercept)")
model_sum$Parameter[model_sum$Parameter == "Time_bin"] <- "Time"
model_sum$Parameter[model_sum$Parameter == "Time_bin:Age"] <- "Mix"
model_sum$Name <- paste0(model_sum$Phase, "_", tolower(model_sum$Parameter))
model_1row <- model_sum %>%
  dplyr::select(Name, Estimate) %>%
  tidyr::pivot_wider(names_from = Name, values_from = Estimate)

ggplot(out_df, aes(Peak_age, Trough_age)) + 
  geom_point(aes(color = Original_age, shape = p_age)) + 
  geom_point(data = model_1row, size = 5) +
  scale_shape_manual(values = 19:22)

ggplot(out_df, aes(Peak_time, Trough_time)) + 
  geom_point(aes(color = Original_time)) + 
  geom_point(data = model_1row, size = 5)

ggplot(out_df, aes(Peak_mix, Trough_mix)) + 
  geom_point(aes(color = Original_mix)) + 
  geom_point(data = model_1row, size = 5)








# ---- parallel backend ----
ncore <- 20
cl <- parallel::makeCluster(ncore)
doParallel::registerDoParallel(cl)

# ループ回数（例: 1000サンプリング）
seeds <- 1:100
logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
if (file.exists(logfile)) file.remove(logfile)

out_df <- foreach(seed = seeds,
                  .combine = rbind,
                  .packages = c("dplyr", "glmmTMB", "tidyr"),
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
                    time_e    <- runif(1, -0.05, -0.01)
                    age_e     <- runif(1, -0.05, -0.01)
                    mix_e     <- runif(1, 0.01, 0.05)
                    
                    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
                      simulate_time_age_power_fluctuation(
                        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                        slope = slope, offset = offset, comb_row = comb_row, phase = "Trough",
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
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_trough.txt"))


out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_trough.txt"))
out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4

models <- readRDS(paste0("data/stat/s2_4_N2_mean_phase_proportion_with_metadata_duration_glmm_id.rds"))
model_sum <- do.call(rbind, lapply(models, function(x) {y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y}))
model_sum$Phase <- rep(names(models), each = unique(table(model_sum$Parameter)))
model_sum <- subset(model_sum, Phase %in% c("Peak", "Trough"))
model_sum$Parameter[model_sum$Parameter == "Time_bin"] <- "Time"
model_sum$Parameter[model_sum$Parameter == "Time_bin:Age"] <- "Mix"
model_sum$Parameter[model_sum$Parameter == "(Intercept)"] <- "Intercept"
model_sum$Name <- paste0(model_sum$Phase, "_", tolower(model_sum$Parameter))
model_1row <- model_sum %>%
  dplyr::select(Name, Estimate) %>%
  tidyr::pivot_wider(names_from = Name, values_from = Estimate)

ggplot(out_df, aes(Peak_intercept, Trough_intercept)) + 
  geom_point(aes(color = Original_intercept)) + 
  geom_point(data = model_1row, size = 5)

ggplot(out_df, aes(Peak_age, Trough_age)) + 
  geom_point(aes(color = Original_age)) + 
  geom_point(data = model_1row, size = 5) + facet_grid(~p_age)

ggplot(out_df, aes(Peak_time, Trough_time)) + 
  geom_point(aes(color = Original_time)) + 
  geom_point(data = model_1row, size = 5) + facet_grid(~p_age)

ggplot(out_df, aes(Peak_mix, Trough_mix)) + 
  geom_point(aes(color = Original_mix)) + 
  geom_point(data = model_1row, size = 5) + facet_grid(~p_age)
