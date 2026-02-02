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
seeds <- 1:2000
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
                                time_e    <- runif(1, 0, 0.2)
                                age_e     <- runif(1, 0, 0.2)
                                mix_e     <- runif(1, -0.2, -0)
                                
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
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.txt"))

out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.txt"))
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
  geom_point(data = model_1row, size = 5) + facet_grid(~p_time)

ggplot(out_df, aes(Peak_mix, Trough_mix)) + 
  geom_point(aes(color = Original_mix)) + 
  geom_point(data = model_1row, size = 5) + facet_grid(~p_mix)




# ---- parallel backend ----
ncore <- 20
cl <- parallel::makeCluster(ncore)
doParallel::registerDoParallel(cl)

# ループ回数（例: 1000サンプリング）
seeds <- 1:2000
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
                    time_e    <- runif(1, -0.05, 0)
                    age_e     <- runif(1, -0.05, 0)
                    mix_e     <- runif(1, 0.01, 0)
                    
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

out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_peak.txt"))
out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4
out_df$Phase <- "Peak"
out_df_p <- out_df
out_df <- read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_trough.txt"))
out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4
out_df$Phase <- "Trough"
out_df_t <- out_df

out_df <- rbind(out_df_p, out_df_t)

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

g1 <- ggplot(out_df, aes(Peak_intercept, Trough_intercept)) + 
  geom_point(aes(color = Original_intercept)) + theme_minimal() +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase~., ncol = 1) + 
  scale_color_viridis_c(option = "H", name = "Original\nintercept") + 
  theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barheight = unit(3, "lines"),
                                barwidth  = unit(0.3, "lines")))

g2 <- ggplot(out_df, aes(Peak_age, Trough_age)) + 
  geom_point(aes(color = Original_age)) + theme_minimal() +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase~., ncol = 1) + 
  scale_color_viridis_c(option = "H", name = "Original\nage") + 
  theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barheight = unit(3, "lines"),
                                barwidth  = unit(0.3, "lines")))

g3 <- ggplot(out_df, aes(Peak_time, Trough_time)) + 
  geom_point(aes(color = Original_time)) + theme_minimal() +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase~., ncol = 1) + 
  scale_color_viridis_c(option = "H", name = "Original\ntime") + 
  theme(legend.position = c(1,0), legend.justification = c(1,0)) +
  guides(color = guide_colorbar(barheight = unit(3, "lines"),
                                barwidth  = unit(0.3, "lines")))

g4 <- ggplot(out_df, aes(Peak_mix, Trough_mix)) + 
  geom_point(aes(color = Original_mix)) + theme_minimal() +
  geom_point(data = model_1row, size = 5) + facet_wrap(Phase~., ncol = 1) + 
  scale_color_viridis_c(option = "H", name = "Original\nmix") + 
  theme(legend.position = c(1,1), legend.justification = c(1,0.75)) +
  guides(color = guide_colorbar(barheight = unit(3, "lines"),
                                barwidth  = unit(0.3, "lines")))


g1 | g2 | g3 | g4










# ---- parallel backend ----
ncore <- 20
cl <- parallel::makeCluster(ncore)
doParallel::registerDoParallel(cl)

# ループ回数（例: 1000サンプリング）
seeds <- 1:2000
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
                    
                    intercept_1 <- runif(1, 0.1, 0.2)
                    time_e_1    <- runif(1, 0, 0.2)
                    age_e_1     <- runif(1, 0, 0.2)
                    mix_e_1     <- runif(1, -0.2, 0)
                    
                    intercept_2 <- runif(1, -0.15, -0.1)
                    time_e_2    <- runif(1, -0.05, 0)
                    age_e_2     <- runif(1, -0.05, 0)
                    mix_e_2     <- runif(1, 0, 0.05)
                    
                    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
                      simulate_time_age_power_fluctuation_two_phases(
                        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
                        slope = slope, offset = offset, comb_row = comb_row, 
                        phase_1 = "Peak", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1, 
                        phase_2 = "Trough", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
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
                      Original_intercept_peak = intercept_1, Original_time_peak = time_e_1, Original_age_peak = age_e_1, Original_mix_peak = mix_e_1,
                      Original_intercept_trough = intercept_2, Original_time_trough = time_e_2, Original_age_trough = age_e_2, Original_mix_trough = mix_e_2,
                      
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
write.csv(out_df, paste0("data/processed/", script_prefix, "_null_age_effect_on_peak_and_trough.txt"))



out_df$Peak_age <- out_df$Peak_age / 4
out_df$Trough_age <- out_df$Trough_age / 4
out_df$Peak_mix <- out_df$Peak_mix / 4
out_df$Trough_mix <- out_df$Trough_mix / 4


plot_peak_trough_blend <- function(df, model_row, base,
                                   qcap = 0.99, invert_trough = FALSE,
                                   pt_size = 2,
                                   orange_green_weight = 0.5) {
  xcol <- paste0("Peak_", base)
  ycol <- paste0("Trough_", base)
  pcol <- paste0("Original_", base, "_peak")    # Peak -> blue
  tcol <- paste0("Original_", base, "_trough")  # Trough -> orange
  
  p_raw <- df[[pcol]]
  t_raw <- df[[tcol]]
  if (invert_trough) t_raw <- -t_raw
  
  # 外れ値カット → 0-1 スケール
  p <- scales::rescale(
    pmin(p_raw, stats::quantile(p_raw, qcap, na.rm = TRUE)),
    to = c(0, 1)
  )
  t <- scales::rescale(
    pmin(t_raw, stats::quantile(t_raw, qcap, na.rm = TRUE)),
    to = c(0, 1)
  )
  
  # 色覚多様性対応：青(Peak) × オレンジ(Trough)
  # - blue  : Peak (p)
  # - orange: Trough (t) as (R=t, G=t*orange_green_weight, B+=0)
  df$blend_col <- rgb(
    red   = t,
    green = t * orange_green_weight,
    blue  = p
  )
  
  ggplot(df, aes(.data[[xcol]], .data[[ycol]])) +
    geom_point(color = df$blend_col, size = pt_size) +
    geom_point(
      data = model_row,
      aes(.data[[xcol]], .data[[ycol]]),
      alpha = 0.5,
      size = 5, shape = 21, fill = "white", color = "black", stroke = 1
    ) +
    theme_classic() +
    labs(title = base, x = xcol, y = ycol)
}

# 4枚作る
p_intercept <- plot_peak_trough_blend(out_df, model_1row, "intercept")
p_age       <- plot_peak_trough_blend(out_df, model_1row, "age")
p_time      <- plot_peak_trough_blend(out_df, model_1row, "time")
p_mix       <- plot_peak_trough_blend(out_df, model_1row, "mix")

colmap_df <- expand.grid(
  b = seq(0, 1, length.out = 100),  # Peak
  o = seq(0, 1, length.out = 100)   # Trough
)

# 青 × オレンジ（色覚多様性対応）
colmap_df$col <- rgb(
  red   = colmap_df$o,
  green = colmap_df$o * 0.5,
  blue  = colmap_df$b
)

p_cm <- ggplot(colmap_df, aes(b, o)) +
  geom_raster(fill = colmap_df$col) +
  coord_fixed() +
  scale_x_continuous("Peak (blue)", 
                     breaks = c(0, 0.5, 1),
                     labels = c("low", "mid", "high"),
                     limits = c(0, 1)) +
  scale_y_continuous("Trough (orange)", 
                     breaks = c(0, 0.5, 1),
                     labels = c("low", "mid", "high"),
                     limits = c(0, 1)) +
  theme_classic()


# 並べる
p_cm | p_intercept | p_age | p_time | p_mix









get_nn_colormap_coords <- function(df, model_row, base,
                                   k = 20, qcap = 0.99, invert_trough = FALSE) {
  xcol <- paste0("Peak_", base)
  ycol <- paste0("Trough_", base)
  pcol <- paste0("Original_", base, "_peak")    # Peak -> blue
  tcol <- paste0("Original_", base, "_trough")  # Trough -> orange
  
  # model の座標（散布図空間）
  mx <- model_row[[xcol]][1]
  my <- model_row[[ycol]][1]
  
  # 距離（ユークリッド）
  dx <- df[[xcol]] - mx
  dy <- df[[ycol]] - my
  d  <- sqrt(dx^2 + dy^2)
  
  # 近い順にk個
  ord <- order(d)
  nn  <- df[ord[seq_len(min(k, nrow(df)))], , drop = FALSE]
  nn$dist_to_model <- d[ord[seq_len(min(k, nrow(df)))]]
  
  # 同じルールで p,t を作る（外れ値カット→rescale）
  p_raw <- df[[pcol]]
  t_raw <- df[[tcol]]
  if (invert_trough) t_raw <- -t_raw
  
  p_cap <- stats::quantile(p_raw, qcap, na.rm = TRUE)
  t_cap <- stats::quantile(t_raw, qcap, na.rm = TRUE)
  
  p_all <- scales::rescale(pmin(p_raw, p_cap), to = c(0, 1))
  t_all <- scales::rescale(pmin(t_raw, t_cap), to = c(0, 1))
  
  # 近傍点の colormap 座標
  nn$p <- p_all[ord[seq_len(min(k, nrow(df)))]]
  nn$t <- t_all[ord[seq_len(min(k, nrow(df)))]]
  
  nn$Base <- base
  
  nn
}


bases <- c("intercept", "age", "time", "mix")

nn_df <- do.call(rbind, lapply(bases, function(b) {
  get_nn_colormap_coords(out_df, model_1row, b, k = 20, qcap = 0.99, invert_trough = FALSE)
}))
nn_df$Rank <- rep(1:20, 4)

colmap_df_rep <- colmap_df[rep(1 : nrow(colmap_df), 4), ]
colmap_df_rep$Base <- rep(bases, each = nrow(colmap_df))

ggplot() +
  geom_raster(aes(b, o), colmap_df_rep, fill = colmap_df_rep$col) +
  geom_point(aes(p,t), nn_df, color = "white", size = 3) + facet_grid(~factor(Base,bases)) +
  geom_text(aes(p,t,label=Rank), nn_df, size = 3) +
  coord_fixed() +
  scale_x_continuous("Peak (blue)", 
                     breaks = c(0, 0.5, 1),
                     labels = c("low", "mid", "high"),
                     limits = c(0, 1)) +
  scale_y_continuous("Trough (orange)", 
                     breaks = c(0, 0.5, 1),
                     labels = c("low", "mid", "high"),
                     limits = c(0, 1)) +
  theme_classic()







compute_all_distances <- function(df, model_row, bases) {
  dist_mat <- sapply(bases, function(base) {
    xcol <- paste0("Peak_", base)
    ycol <- paste0("Trough_", base)
    
    mx <- model_row[[xcol]][1]
    my <- model_row[[ycol]][1]
    
    rank(sqrt((df[[xcol]] - mx)^2 + (df[[ycol]] - my)^2))
  })
  
  colnames(dist_mat) <- bases
  dist_mat
}

bases <- c("intercept", "age", "time", "mix")

dist_mat <- compute_all_distances(out_df, model_1row, bases)

d_sum <- rowSums(dist_mat, na.rm = TRUE)

k <- 20
idx_nn <- order(d_sum)[seq_len(k)]

df_nn <- out_df[idx_nn, , drop = FALSE]
df_nn$d_sum <- d_sum[idx_nn]

make_nn_colormap_long <- function(df_nn, df_all, bases, k,
                                  qcap = 0.99, invert_trough = FALSE) {
  res <- lapply(bases, function(base) {
    pcol <- paste0("Original_", base, "_peak")
    tcol <- paste0("Original_", base, "_trough")
    
    p_raw_all <- df_all[[pcol]]
    t_raw_all <- df_all[[tcol]]
    if (invert_trough) t_raw_all <- -t_raw_all
    
    p_cap <- stats::quantile(p_raw_all, qcap, na.rm = TRUE)
    t_cap <- stats::quantile(t_raw_all, qcap, na.rm = TRUE)
    
    p_all <- scales::rescale(pmin(p_raw_all, p_cap), to = c(0, 1))
    t_all <- scales::rescale(pmin(t_raw_all, t_cap), to = c(0, 1))
    
    names(p_all) <- df_all$Seed
    names(t_all) <- df_all$Seed
    
    data.frame(
      Base = base,
      p = p_all[rownames(df_nn)],
      t = t_all[rownames(df_nn)],
      Rank = 1:k
    )
  })
  
  do.call(rbind, res)
}


nn_df <- make_nn_colormap_long(
  df_nn  = df_nn,
  df_all = out_df,
  k = k,
  bases  = bases,
  qcap   = 0.99,
  invert_trough = FALSE
)


ggplot() +
  geom_raster(aes(b, o), colmap_df_rep, fill = colmap_df_rep$col) +
  geom_point(aes(p,t), nn_df, color = "white", size = 3) + facet_grid(~factor(Base,bases)) +
  geom_text(aes(p,t,label=Rank), nn_df, size = 3) +
  coord_fixed() +
  scale_x_continuous("Peak (blue)", 
                     breaks = c(0, 0.5, 1),
                     labels = c("low", "mid", "high"),
                     limits = c(0, 1)) +
  scale_y_continuous("Trough (orange)", 
                     breaks = c(0, 0.5, 1),
                     labels = c("low", "mid", "high"),
                     limits = c(0, 1)) +
  theme_classic()
