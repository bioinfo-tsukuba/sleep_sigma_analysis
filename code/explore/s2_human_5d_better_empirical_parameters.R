
get_summary_dual_perturbation_v0 <- function(prob_trough,prob_peak,prob_mid,slope,offset, 
                                             fill_trough=T,test=T,ref_df_mean,ref_df_sd) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:1000 + sample(10000,1)
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(1000000, 200),
      data.ID = rep(1:20, each = 10),
      Age = rep(seq(-3, 5, length.out = 10), each = 20)
    )
    
    # Trough
    wt <- ifelse(test, runif(1, -2, 2), 1)
    wp <- ifelse(test, runif(1, -2, 2), 1)
    intercept_1 <- 0
    # time_e_1    <- ifelse(test, runif(1, -0.003, -0.00225), 0)
    # age_e_1     <- ifelse(test, runif(1, -0.0025, -0.00225), runif(1, -0.01, 0.01))
    # mix_e_1     <- ifelse(test, runif(1, 0.00125, 0.0015), 0)
    time_e_1    <- -0.00626494 * wt
    age_e_1     <- -9.531875e-06 * wt
    mix_e_1     <- 0.00166727 * wt
    
    # Peak
    intercept_2 <- 0.4
    # time_e_2    <- ifelse(test, runif(1, 0, 0.02), 0.009)
    # age_e_2     <- ifelse(test, runif(1, -0.003, 0.002), runif(1, -0.01, 0.01))
    # mix_e_2     <- ifelse(test, runif(1, -0.005, 0), -0.003)
    time_e_2    <- 0.009904153 * wp
    age_e_2     <- -0.0008270296 * wp
    mix_e_2     <- -0.003483197 * wp
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = fill_trough,
        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated",
      Original_intercept_trough = wt, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = wp, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "True")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "True")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df2 <- data.frame(
      Seed = seed, Type = "True",
      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    df <- rbind(df1, df2)
    
    df
  }
  
  parallel::stopCluster(cl)
  
  out_df[,12:14] <- out_df[,12:14] / out_df[,c(11,11,11)]
  out_df[,20:22] <- out_df[,20:22] / out_df[,c(19,19,19)]
  out_df_trough <- out_df[,c(1:2,12:14,20:22,3:11,19)]
  out_df_trough_norm <- (out_df[,c(12:14,20:22)] - ref_df_mean[rep(1,nrow(out_df)),]) / ref_df_sd[rep(1,nrow(out_df)),]
  colnames(out_df_trough_norm) <- paste0(colnames(out_df_trough_norm), "_norm")
  out_df_trough <- cbind(out_df_trough, out_df_trough_norm)
  
  return(out_df_trough)
}

out_df_peak <- get_summary_dual_perturbation_v0(prob_trough,prob_peak,prob_mid,slope,offset,fill_trough=T,test=T,ref_df_mean,ref_df_sd)

out_df_peak <- get_summary_dual_perturbation_v0(prob_trough,prob_peak,prob_mid,slope,offset,fill_trough=T,test=T,ref_df)

((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_age_norm, Trough_age_norm)) +
    geom_point(size = 0.1) +
    theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_time_norm, Trough_time_norm)) +
     geom_point(size = 0.1) +
     theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_mix_norm, Trough_mix_norm)) +
     geom_point(size = 0.1) +
     theme_minimal(base_size = 12))) /
  ((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_peak, Peak_age_norm, color = Original_mix_peak)) +
  geom_point(size = 1) + scale_color_viridis_c(option = "D") +
  theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_time_peak, Peak_time_norm, color = Original_time_peak)) +
     geom_point(size = 1) + scale_color_viridis_c(option = "D") +
     theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_mix_peak, Peak_mix_norm, color = Original_age_peak)) +
     geom_point(size = 1) + scale_color_viridis_c(option = "D") +
     theme_minimal(base_size = 12))) /
  ((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_trough, Trough_age_norm, color = Original_age_peak)) +
    geom_point(size = 1) + scale_color_viridis_c(option = "D") +
    theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_time_trough, Trough_time_norm, color = Original_time_trough)) +
     geom_point(size = 1) + scale_color_viridis_c(option = "D") +
     theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_mix_trough, Trough_mix_norm, color = Original_mix_trough)) +
     geom_point(size = 1) + scale_color_viridis_c(option = "D") +
     theme_minimal(base_size = 12)))


out_df_peak <- get_summary_single_perturbation_v0(prob_trough,prob_peak,prob_mid,slope,offset,
                                                  prob_of="Peak",fill_trough=T,test=F,ref_df)

(ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_age_norm, Trough_age_norm)) +
    geom_point(size = 0.1) +
    theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_time_norm, Trough_time_norm)) +
     geom_point(size = 0.1) +
     theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_mix_norm, Trough_mix_norm)) +
     geom_point(size = 0.1) +
     theme_minimal(base_size = 12))






(ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age, Peak_age_norm)) +
    geom_point(size = 1) + geom_smooth(method = "lm") +
    theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_time, Peak_time_norm, 
                                                        color = Original_time)) +
     geom_point(size = 1) + scale_color_viridis_c(option = "H") +
     theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_mix, Peak_mix_norm, 
                                                        color = Original_mix)) +
     geom_point(size = 1) + scale_color_viridis_c(option = "H") +
     theme_minimal(base_size = 12))

(ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_age_norm)) +
    geom_density() +
    theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_time_norm)) +
     geom_density() +
     theme_minimal(base_size = 12)) |
  (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_mix_norm)) +
     geom_density() +
     theme_minimal(base_size = 12))



























get_summary_dual_perturbation_v0 <- function(prob_trough,prob_peak,prob_mid,slope,offset, 
                                             fill_trough=T,test=T,ref_df) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:1000 + sample(10000,1)
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(1000000, 200),
      data.ID = rep(1:20, each = 10),
      Age = rep(seq(-3, 5, length.out = 10), each = 20)
    )
    
    # Trough
    wt <- ifelse(test, runif(1, 0, 0.5), 1)
    wp <- ifelse(test, runif(1, 0, 0.5), 1)
    intercept_1 <- 0
    # time_e_1    <- ifelse(test, runif(1, -0.003, -0.00225), 0)
    # age_e_1     <- ifelse(test, runif(1, -0.0025, -0.00225), runif(1, -0.01, 0.01))
    # mix_e_1     <- ifelse(test, runif(1, 0.00125, 0.0015), 0)
    time_e_1    <- -0.00626494 * wt
    age_e_1     <- -9.531875e-06 * wt
    mix_e_1     <- 0.00166727 * wt
    
    # Peak
    intercept_2 <- 0.4
    # time_e_2    <- ifelse(test, runif(1, 0, 0.02), 0.009)
    # age_e_2     <- ifelse(test, runif(1, -0.003, 0.002), runif(1, -0.01, 0.01))
    # mix_e_2     <- ifelse(test, runif(1, -0.005, 0), -0.003)
    time_e_2    <- 0.009904153 * wp
    age_e_2     <- -0.0008270296 * wp
    mix_e_2     <- -0.003483197 * wp
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = fill_trough,
        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated",
      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "True")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "True")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df2 <- data.frame(
      Seed = seed, Type = "True",
      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    df <- rbind(df1, df2)
    
    df
  }
  
  parallel::stopCluster(cl)
  
  out_df[,12:14] <- out_df[,12:14] / out_df[,c(11,11,11)]
  out_df[,20:22] <- out_df[,20:22] / out_df[,c(19,19,19)]
  out_df_trough <- out_df[,c(1:2,12:14,20:22,3:11,19)]
  out_df_trough_norm <- (out_df[,c(12:14,20:22)] - ref_df[rep(1,nrow(out_df)),]) / abs(ref_df[rep(1,nrow(out_df)),])
  colnames(out_df_trough_norm) <- paste0(colnames(out_df_trough_norm), "_norm")
  out_df_trough <- cbind(out_df_trough, out_df_trough_norm)
  
  return(out_df_trough)
}

out_df_peak <- get_summary_dual_perturbation_v0(prob_trough,prob_peak,prob_mid,slope,offset,fill_trough=T,test=F,ref_df)



out_df_peak <- subset(read.csv(paste0("data/processed/", script_prefix, "_fixed_age_effect_on_both_with_TFA.csv"), row.names = 1), Type == "Estimated")

((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_age_norm, Trough_age_norm)) +
    geom_point(size = 0.1) +
    theme_minimal(base_size = 12)) |
    (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_time_norm, Trough_time_norm)) +
       geom_point(size = 0.1) +
       theme_minimal(base_size = 12)) |
    (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Peak_mix_norm, Trough_mix_norm)) +
       geom_point(size = 0.1) +
       theme_minimal(base_size = 12))) /
  ((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_peak, Peak_age_norm, color = Original_age_trough)) +
      geom_point(size = 1) + scale_color_viridis_c(option = "D") +
      theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_peak, Peak_time_norm, color = Original_age_trough)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_peak, Peak_mix_norm, color = Original_age_trough)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12))) /
  ((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_trough, Trough_age_norm, color = Original_age_peak)) +
      geom_point(size = 1) + scale_color_viridis_c(option = "D") +
      theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_trough, Trough_time_norm, color = Original_age_peak)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_trough, Trough_mix_norm, color = Original_age_peak)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12)))




(plot_peak_trough_blend(out_df_peak, "age", pt_size = 2) |
    plot_peak_trough_blend(out_df_peak, "time", pt_size = 2) |
    plot_peak_trough_blend(out_df_peak, "mix", pt_size = 2, show.legend = T)) /
  ((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_peak, Peak_age_norm, color = Original_age_trough)) +
      geom_point(size = 1) + scale_color_viridis_c(option = "D") +
      theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_peak, Peak_time_norm, color = Original_age_trough)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_peak, Peak_mix_norm, color = Original_age_trough)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12))) /
  ((ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_trough, Trough_age_norm, color = Original_age_peak)) +
      geom_point(size = 1) + scale_color_viridis_c(option = "D") +
      theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_trough, Trough_time_norm, color = Original_age_peak)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12)) |
     (ggplot(subset(out_df_peak, Type == "Estimated"), aes(Original_age_trough, Trough_mix_norm, color = Original_age_peak)) +
        geom_point(size = 1) + scale_color_viridis_c(option = "D") +
        theme_minimal(base_size = 12)))



plot_peak_trough_blend <- function(df, base,
                                   qcap = 0.99, abs = F,
                                   invert_trough = FALSE,
                                   pt_size = 0.5, show.legend = F,
                                   orange_green_weight = 0.5) {
  xcol <- paste0("Peak_", base, "_norm")
  ycol <- paste0("Trough_", base, "_norm")
  pcol <- paste0("Original_age_peak")
  tcol <- paste0("Original_age_trough")
  
  # raw signed values (geometry)
  p_raw <- df[[pcol]]
  t_raw <- df[[tcol]]
  if (invert_trough) t_raw <- -t_raw
  
  # magnitude for color = distance from zero
  if (abs) {
    p_mag <- abs(p_raw)
    t_mag <- abs(t_raw)
  } else {
    p_mag <- p_raw
    t_mag <- t_raw
  }
  
  
  # outlier cap + rescale
  p_cap <- stats::quantile(p_mag, qcap, na.rm = TRUE)
  t_cap <- stats::quantile(t_mag, qcap, na.rm = TRUE)
  
  p <- scales::rescale(pmin(p_mag, p_cap), to = c(0, 1))
  t <- scales::rescale(pmin(t_mag, t_cap), to = c(0, 1))
  
  # color blend
  df$blend_col <- rgb(
    red   = t,
    green = t * orange_green_weight,
    blue  = p
  )
  
  g <- ggplot(df, aes(.data[[xcol]], .data[[ycol]])) +
    geom_point(color = df$blend_col, size = pt_size) +
    theme_minimal(base_size = 12) +
    labs(subtitle = "red: trough; blue: peak",
         x = xcol,
         y = ycol) +
    theme(plot.subtitle = element_text(hjust = 0.5, size = 10))
  
  if (show.legend) {
    l <- ggplot(df, aes(.data[[pcol]], .data[[tcol]])) +
      geom_point(color = df$blend_col, size = pt_size) +
      theme_void()
    g <- g | l
  }
  g
}


out_df_peak <- subset(read.csv(paste0("data/processed/", script_prefix, "_null_age_effect_on_both_with_TFA.csv"), row.names = 1), Type == "Estimated")

x <- subset(out_df_peak, Type == "Estimated")[, c("Original_age_peak", "Original_age_trough")]
Y <- apply(subset(out_df_peak, Type == "Estimated")[,19:24], 1, function(x) mean(abs(x)))
tp <- fields::Tps(x, Y)
p <- predict(tp, x)

ggplot() + geom_point(aes(x[,1],x[,2],color=p)) + 
  scale_color_viridis_c(option = "H", trans = "log10") + theme_minimal()

ggplot() + geom_point(aes(x[,1],x[,2],color=Y)) + 
  scale_color_viridis_c(option = "H") + theme_minimal()

x_hat <- data.frame(Original_age_peak = rep(seq(-0.01,0.0025,length.out = 50),50), 
                    Original_age_trough = rep(seq(-0.01,0.0025,length.out = 50),each=50))
p <- predict(tp, x_hat)
ggplot() + geom_tile(aes(x_hat[,1],x_hat[,2],fill=p)) + 
  scale_fill_viridis_c(option = "H", trans = "log10") + theme_minimal()









library(mgcv)

df_ori <- read.csv(paste0("data/figure/", script_prefix, "_null_effect_test.csv"))
df <- subset(df_ori, Perturbation == "Trough")

df_ori <- read.csv(paste0("data/figure/", script_prefix, "_null_effect_test.csv"))

dat <- subset(df_ori, Type == "Estimated" & Perturbation == "Trough")
Y <- apply(dat[, 17:22], 1, function(z) mean(abs(z)))

fit <- gam(Y ~ te(Original_age, Original_time, Original_mix), data = dat)

# 範囲設定
age_seq  <- seq(min(dat$Original_age),  max(dat$Original_age),  length = 100)
time_seq <- seq(min(dat$Original_time), max(dat$Original_time), length = 100)
mix_seq  <- seq(min(dat$Original_mix),  max(dat$Original_mix),  length = 100)

grid <- expand.grid(
  Original_age = age_seq,
  Original_time = time_seq,
  Original_mix = mix_seq
)

# 予測
grid$pred <- predict(fit, newdata = grid)
min_row <- grid[which.min(grid$pred), ]
min_row
# Peak 
# 17:19
# Original_age Original_time Original_mix      pred
# 53827 -0.0003475211    0.01061602   -0.002855813   0.4725249
# 17:22
# Original_age Original_time Original_mix    pred
# 38723 -0.0007541279    0.009801283  -0.003467744   1.03504
# Trough
# 17:19
# Original_age Original_time Original_mix      pred
# 31787 -0.001331004    -0.005717668   0.00122629    0.6330403
# 17:22
# Original_age Original_time Original_mix     pred
# 31726 -0.002449173  -0.006125036   0.00122629 1.070881

ggplot(subset(grid, abs(Original_time - 0.009904153) < 0.0005), aes(Original_age, Original_mix, fill = pred)) + geom_tile() + 
  scale_fill_viridis_c(option = "H") + theme_minimal()



min_row <- grid %>%　group_by(Original_time) %>%　slice_min(pred, n = 1, with_ties = FALSE)
min_row %>% ggplot(aes(Original_age, pred, color = Original_time)) + geom_point()

min_row %>% ggplot(aes(Original_age, Original_mix)) + geom_density_2d()













dist_ls <- list()

set.seed(42)
for (i in 1 : 1000) {
  if (i %% 100 == 0) print(paste0(i / 10, "%"))
  NR_sigma_ratio <- NR_sigma_ratio_ori %>%
    group_by(paste0(data.ID, "_", episode)) %>%
    slice_sample(prop = 0.6) %>% ungroup() %>%
    select(data.ID, episode, Phase, Time_bin, Ratio)
  
  NR_sigma_ratio <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), .groups = "drop")
  NR_sigma_ratio <- NR_sigma_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
  
  NR_sigma_ratio$Age <- metadata$Age[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
  NR_sigma_ratio$Sex <- metadata$Sex[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
  NR_sigma_ratio$Study <- metadata$Author[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
  NR_sigma_ratio$Channel <- metadata$Regularized_channels[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
  NR_sigma_ratio$Phase <- factor(c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_ratio$Phase, 1:4)],
                                 levels = c("Rise", "Peak", "Fall", "Trough"))
  
  sigma_duration_ratio <- NR_sigma_ratio
  sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10
  
  age_raw_vals <- seq(20, 100, 5)
  age_scaled_vals <- (age_raw_vals - 50) / 10  # -1, 0, 1
  
  df <- sigma_duration_ratio %>% filter(Phase == "Peak")
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | Study), data = df)
  coef_p <- coefficients(summary(model))$cond
  df <- sigma_duration_ratio %>% filter(Phase == "Trough")
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | Study), data = df)
  coef_t <- coefficients(summary(model))$cond
  
  dist_ls[[i]] <- data.frame(Peak_intercept = coef_p[1,1], Peak_time = coef_p[2,1], Peak_age = coef_p[3,1], Peak_mix = coef_p[4,1], 
                             Trough_intercept = coef_t[1,1], Trough_time = coef_t[2,1], Trough_age = coef_t[3,1], Trough_mix = coef_t[4,1])
}

dist_df <- do.call(rbind, dist_ls)

# write.csv(dist_df, paste0("data/processed/", script_prefix, "_empirical_bootstrap.csv"))
dist_df <- read.csv(paste0("data/processed/", script_prefix, "_empirical_bootstrap.csv"))

density_df <- dist_df[, c("Peak_intercept", "Peak_time", "Peak_age", "Peak_mix", "Trough_intercept", "Trough_time", "Trough_age", "Trough_mix")]






col_names <- c("Peak_intercept", "Peak_time", "Peak_age", "Peak_mix", "Trough_intercept", "Trough_time", "Trough_age", "Trough_mix")
weights <- read.csv(paste0("data/processed/", script_prefix, "_H_peak_BO_weights.csv"), row.names = 1)

weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_peak_ <- data.frame()
for (i in 1 : 5) {
  print(i)
  out_df_peak <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                 prob_of="Peak",weights=weights[i,])
  out_df_peak$Config <- i
  out_df_peak_ <- rbind(out_df_peak_, out_df_peak)
  
  obs <- density_df[, col_names]
  sim <- out_df_peak[, col_names]
  
  score <- get_sim_logscore_mvnorm(obs, sim)
  print(score[, 2])
  weights_$MD[i] <- score[, 1]
  weights_$MLD[i] <- score[, 2]
  
  write.csv(out_df_peak_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_peak.csv"))
  write.csv(weights_, paste0("data/processed/", script_prefix, "_H_peak_BO_weights_with_MD_and_MLD.csv"))
}


weights <- read.csv(paste0("data/processed/", script_prefix, "_H_trough_BO_weights.csv"), row.names = 1)

weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_trough_ <- data.frame()
for (i in 1 : 5) {
  print(i)
  out_df_trough <- get_summary_single_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                                   prob_of="Trough",weights=weights[i,])
  out_df_trough$Config <- i
  out_df_trough_ <- rbind(out_df_trough_, out_df_trough)
  
  obs <- density_df[, col_names]
  sim <- out_df_trough[, col_names]
  
  score <- get_sim_logscore_mvnorm(obs, sim)
  print(score[, 2])
  
  weights_$MD[i] <- score[, 1]
  weights_$MLD[i] <- score[, 2]
  
  write.csv(out_df_trough_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_trough.csv"))
  write.csv(weights_, paste0("data/processed/", script_prefix, "_H_trough_BO_weights_with_MD_and_MLD.csv"))
}





weight_t <- read.csv(paste0("data/processed/", script_prefix, "_H_trough_BO_weights_with_MD_and_MLD.csv"), row.names = 1)[1:5,]
weight_p <- read.csv(paste0("data/processed/", script_prefix, "_H_peak_BO_weights_with_MD_and_MLD.csv"), row.names = 1)[1:5,]

weight_t <- weight_t[which.max(weight_t$MLD), ]
weight_p <- weight_p[which.max(weight_p$MLD), ]

out_df_both <- BO_hypothesis_both(prob_trough,prob_peak,prob_mid,slope,offset,
                                  ref_df_mean = ref_df_mean, ref_df_sd = ref_df_sd, density_df_z = density_df_z,
                                  weight_t = weight_t, weight_p = weight_p,
                                  time_e_t=c(-0.02, 0),age_e_t=c(0,0.005),mix_e_t=c(0, 0.01),
                                  time_e_p=c(0, 0.01),age_e_p=c(-0.001, 0),mix_e_p=c(-0.01, 0))
saveRDS(out_df_both, paste0("data/processed/", script_prefix, "_H_both_BO.rds"))

weights <- get_predicted_covariate_weights(out_df_both, col_names = c("time_e_t","age_e_t","mix_e_t","time_e_p","age_e_p","mix_e_p"))
write.csv(weights, paste0("data/processed/", script_prefix, "_H_both_BO_weights.csv"))



weights_ <- weights
weights_$MD <- NA
weights_$MLD <- NA
out_df_both_ <- data.frame()
time_e_t_vec <- as.numeric(weights_$time_e_t)
age_e_t_vec <- as.numeric(weights_$age_e_t)
mix_e_t_vec <- as.numeric(weights_$mix_e_t)
time_e_p_vec <- as.numeric(weights_$time_e_p)
age_e_p_vec <- as.numeric(weights_$age_e_p)
mix_e_p_vec <- as.numeric(weights_$mix_e_p)
for (i in 1 : 5) {
  print(i)
  out_df_both <- get_summary_dual_perturbation(prob_trough,prob_peak,prob_mid,slope,offset,
                                               weight_t=weight_t,weight_p=weight_p,
                                               time_e_t=time_e_t_vec[i],age_e_t=age_e_t_vec[i],mix_e_t=mix_e_t_vec[i],
                                               time_e_p=time_e_p_vec[i],age_e_p=age_e_p_vec[i],mix_e_p=mix_e_p_vec[i])
  out_df_both$Config <- i
  out_df_both_ <- rbind(out_df_both_, out_df_both)
  
  obs <- density_df_z[, colnames(density_df_z)]
  sim <- out_df_both[, colnames(density_df_z)]
  sim <- (sim - ref_df_mean[rep(1,nrow(sim)), ]) / ref_df_sd[rep(1,nrow(sim)), ]
  
  score <- get_sim_logscore_mvnorm(obs, sim)
  
  weights_$MD[i] <- score[, 1]
  weights_$MLD[i] <- score[, 2]
}
write.csv(out_df_both_, paste0("data/processed/", script_prefix, "_fixed_age_effect_on_both.csv"))
write.csv(weights_, paste0("data/processed/", script_prefix, "_H_both_BO_weights_with_MD_and_MLD.csv"))


head(weights_)
head(weight_t)
head(weight_p)


