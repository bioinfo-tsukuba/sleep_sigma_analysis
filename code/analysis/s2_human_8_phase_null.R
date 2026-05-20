# install.packages("glmmTMB")
library(glmmTMB)

library(foreach)
library(doParallel)
library(dplyr)
library(tidyr)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2


tb <- 2:6
ori_points <- read.csv(paste0("data/processed/s2_6a_empirical_raw_points.csv"), row.names = 1)
ori_points <- subset(ori_points, Time_bin %in% tb)
ori_points$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ori_points$Phase, 1:4)]
ori_points$Dim <- paste0(ori_points$Phase, "_", ori_points$Time_bin)
ori_points <- ori_points %>% pivot_wider(id_cols = c(data.ID, Age), names_from = Dim, values_from = Ratio)

ori_points$Age <- (ori_points$Age - 50) / 10

Tim <- 728
prob_mat <- matrix(c(prob_mid, 1 - prob_mid,0,0,
                     0,prob_peak, 1 - prob_peak,0,
                     0,0,prob_mid, 1 - prob_mid,
                     1 - prob_trough, 0,0, prob_trough), 
                   byrow = T, ncol = 4)
rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")



cl <- makeCluster(25)
registerDoParallel(cl)

# ここで一回だけ export
clusterExport(cl, c(
  "Tim", "prob_mat", "offset", "slope",
  "inv_logit",
  "reconstruct_from_events",
  "hilbert_phase_custom",
  "my_loess",
  "fill_with_trough"
))

clusterEvalQ(cl, {
  library(dplyr)
  library(tidyr)
  library(data.table)
})


res_df <- data.frame()
for (i in 1:1000) {
  
  if (i %% 50 == 0) {
    print(i)
  }
  
  set.seed(i)
  
  time_e = runif(1, -1, 1)
  age_e  = runif(1, -1, 1)
  mix_e  = runif(1, -1, 1)
  intercept = runif(1, -2, 2)
  
  l <- foreach(seed = 1:nrow(ori_points), .combine = rbind) %dopar% {
    
    comb <- data.frame(
      id = 1:5,
      seed = sample(1000000, 5),
      data.ID = seed,
      Age = ori_points$Age[seed]
    )
    
    df <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      
      set.seed(comb_row$seed)
      age <- comb_row$Age
      
      states <- "Trough"
      for (k in 1:(Tim - 1)) {
        states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1, prob = prob_mat[states[k], ])])
      }
      events <- data.frame(time = 1:Tim, label = states)
      
      if (length(unique(states)) == 1) {
        res_df <- data.frame(Time = 1:Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
      } else {
        res <- reconstruct_from_events(events)
        res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
      }
      
      e_mu <- intercept + age_e * age + time_e * ((1:Tim)/Tim - 0.5) * 7 + mix_e * age * ((1:Tim)/Tim - 0.5) * 7
      
      mu <- 1 + (res_df$y_true + 1)/2 * inv_logit(e_mu)
      sdlog <- offset + slope * (mu - 1)
      obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
      
      sigma_ref <- (mu - mean(obs)) / sd(obs)
      phase_true <- hilbert_phase_custom(sigma_ref)
      
      smooth <- suppressWarnings({
        my_loess(scale(obs)[,1], span_sec = 8)
      })
      
      phase <- hilbert_phase_custom(smooth)
      tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_along(phase), Event_pred = phase))
      phase <- tmp$Event_pred
      
      # pred側
      phase_num <- as.numeric(factor(phase, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_pred <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_pred$Time_bin <- cut(df_pred$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      # true側
      phase_num <- as.numeric(factor(phase_true, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_true <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_true$Time_bin <- cut(df_true$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      phase_levels <- 1:4
      time_bins <- 1:7
      
      df_simu <- df_pred %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(Simu = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true <- df_true %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(True = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true$Simu <- df_simu$Simu
      df_true$ID <- comb_row$id
      df_true
    }))

    df_sum <- df %>% group_by(Phase, Time_bin) %>% summarise(True=mean(True), Simu=mean(Simu), .groups="drop")
    df_sum$Age <- unique(comb$Age)
    df_sum$data.ID <- seed
    df_sum
  }
  
  df <- l
  
  tb <- 2:6
  res_list <- list()
  for (phase in 1:4) {
    df_sub <- subset(df, Time_bin %in% tb & Phase == phase)
    model <- glmmTMB(True ~ Time_bin * Age, data = df_sub)
    y1 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu ~ Time_bin * Age, data = df_sub)
    y2 <- as.data.frame(coefficients(summary(model))$cond)
    res <- data.frame(Phase = c("Rise", "Peak", "Fall", "Trough")[match(phase, 1:4)],
                      True_effect = y1$Estimate, Simu_effect = y2$Estimate,
                      True_p = y1$`Pr(>|z|)`, Simu_p = y2$`Pr(>|z|)`,
                      Imposed_effect = c(intercept, time_e, age_e, mix_e),
                      Coefficient = c("Intercept", "Time", "Age", "Interaction"))
    res_list[[phase]] <- res
  }
  res <- do.call(rbind, res_list)
  res$Group <- i
  res$Type <- c("Time", "Age", "Interaction")[match(i %% 3, 0:2)]
  res_df <- rbind(res_df, res)
}

stopCluster(cl)

# write.csv(res_df, paste0("data/processed/", script_prefix, "_true_simu_discrepancy.csv"))


res_df <- read.csv(paste0("data/processed/", script_prefix, "_true_simu_discrepancy.csv"))
df_plot <- res_df %>%
  mutate(
    True_sign = case_when(
      True_effect > 0 ~ "Positive",
      True_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    Simu_sign = case_when(
      Simu_effect > 0 ~ "Positive",
      Simu_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    True_sig = if_else(True_p < 0.05, "p < 0.05", "n.s."),
    Simu_sig = if_else(Simu_p < 0.05, "p < 0.05", "n.s.")
  )

sign_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sign, Simu_sign) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

sig_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sig, Simu_sig) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(sign_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign.csv"))
write.csv(sig_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_significance.csv"))




script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2


tb <- 2:6
ori_points <- read.csv(paste0("data/processed/s2_6a_empirical_raw_points.csv"), row.names = 1)
ori_points <- subset(ori_points, Time_bin %in% tb)
ori_points$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ori_points$Phase, 1:4)]
ori_points$Dim <- paste0(ori_points$Phase, "_", ori_points$Time_bin)
ori_points <- ori_points %>% pivot_wider(id_cols = c(data.ID, Age), names_from = Dim, values_from = Ratio)

ori_points$Age <- (ori_points$Age - 50) / 10

Tim <- 728
prob_mat <- matrix(c(prob_mid, 1 - prob_mid,0,0,
                     0,prob_peak, 1 - prob_peak,0,
                     0,0,prob_mid, 1 - prob_mid,
                     1 - prob_trough, 0,0, prob_trough), 
                   byrow = T, ncol = 4)
rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")



cl <- makeCluster(25)
registerDoParallel(cl)

# ここで一回だけ export
clusterExport(cl, c(
  "Tim", "prob_mat", "offset", "slope",
  "inv_logit",
  "reconstruct_from_events",
  "hilbert_phase_custom",
  "my_loess",
  "fill_with_trough"
))

clusterEvalQ(cl, {
  library(dplyr)
  library(tidyr)
  library(data.table)
})


res_df <- data.frame()
for (i in 1:1000) {
  
  if (i %% 50 == 0) {
    print(i)
  }
  
  set.seed(i)
  
  time_e = runif(1, -0.1, 0.1)
  age_e  = runif(1, -0.1, 0.1)
  mix_e  = runif(1, -0.1, 0.1)
  intercept = runif(1, -2, 2)
  
  l <- foreach(seed = 1:nrow(ori_points), .combine = rbind) %dopar% {
    
    comb <- data.frame(
      id = 1:5,
      seed = sample(1000000, 5),
      data.ID = seed,
      Age = ori_points$Age[seed]
    )
    
    df <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      
      set.seed(comb_row$seed)
      age <- comb_row$Age
      
      states <- "Trough"
      for (k in 1:(Tim - 1)) {
        states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1, prob = prob_mat[states[k], ])])
      }
      events <- data.frame(time = 1:Tim, label = states)
      
      if (length(unique(states)) == 1) {
        res_df <- data.frame(Time = 1:Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
      } else {
        res <- reconstruct_from_events(events)
        res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
      }
      
      e_mu <- intercept + age_e * age + time_e * ((1:Tim)/Tim - 0.5) * 7 + mix_e * age * ((1:Tim)/Tim - 0.5) * 7
      
      mu <- 1 + (res_df$y_true + 1)/2 * inv_logit(e_mu)
      sdlog <- offset + slope * (mu - 1)
      obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
      
      sigma_ref <- (mu - mean(obs)) / sd(obs)
      phase_true <- hilbert_phase_custom(sigma_ref)
      
      smooth <- suppressWarnings({
        my_loess(scale(obs)[,1], span_sec = 8)
      })
      
      phase <- hilbert_phase_custom(smooth)
      tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_along(phase), Event_pred = phase))
      phase <- tmp$Event_pred
      
      # pred側
      phase_num <- as.numeric(factor(phase, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_pred <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_pred$Time_bin <- cut(df_pred$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      # true側
      phase_num <- as.numeric(factor(phase_true, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_true <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_true$Time_bin <- cut(df_true$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      phase_levels <- 1:4
      time_bins <- 1:7
      
      df_simu <- df_pred %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(Simu = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true <- df_true %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(True = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true$Simu <- df_simu$Simu
      df_true$ID <- comb_row$id
      
      for (perm_rate in c(0.2,0.4,0.6,0.8)) {
        df_test <- df_pred
        df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))] <- df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))]
        df_simu <- df_test %>%
          group_by(Phase, Time_bin) %>%
          summarise(Ratio=sum(Duration), .groups="drop") %>%
          tidyr::complete(
            Phase = phase_levels,
            Time_bin = time_bins,
            fill = list(Ratio = 0)
          ) %>%
          group_by(Time_bin) %>%
          mutate(Simu = Ratio / sum(Ratio)) %>%
          arrange(Phase, Time_bin)
        df_true[[paste0("Simu", perm_rate)]] <- df_simu$Simu
      }
      
      df_true
    }))
    
    df_sum <- df %>% group_by(Phase, Time_bin) %>% 
      summarise(True=mean(True), Simu=mean(Simu), Simu1=mean(`Simu0.2`), Simu2=mean(`Simu0.4`), 
                Simu3=mean(`Simu0.6`), Simu4=mean(`Simu0.8`), .groups="drop")
    df_sum$Age <- unique(comb$Age)
    df_sum$data.ID <- seed
    df_sum
  }
  
  df <- l
  
  tb <- 2:6
  res_list <- list()
  for (phase in 1:4) {
    df_sub <- subset(df, Time_bin %in% tb & Phase == phase)
    model <- glmmTMB(True ~ Time_bin * Age, data = df_sub)
    y1 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu ~ Time_bin * Age, data = df_sub)
    y2 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu1 ~ Time_bin * Age, data = df_sub)
    y3 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu2 ~ Time_bin * Age, data = df_sub)
    y4 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu3 ~ Time_bin * Age, data = df_sub)
    y5 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu4 ~ Time_bin * Age, data = df_sub)
    y6 <- as.data.frame(coefficients(summary(model))$cond)
    res <- data.frame(Phase = c("Rise", "Peak", "Fall", "Trough")[match(phase, 1:4)],
                      True_effect = y1$Estimate, Simu_effect = y2$Estimate, Simu1_effect = y3$Estimate,
                      Simu2_effect = y4$Estimate, Simu3_effect = y5$Estimate, Simu4_effect = y6$Estimate,
                      True_p = y1$`Pr(>|z|)`, Simu_p = y2$`Pr(>|z|)`, Simu1_p = y3$`Pr(>|z|)`, 
                      Simu2_p = y4$`Pr(>|z|)`, Simu3_p = y5$`Pr(>|z|)`, Simu4_p = y6$`Pr(>|z|)`, 
                      Imposed_effect = c(intercept, time_e, age_e, mix_e),
                      Coefficient = c("Intercept", "Time", "Age", "Interaction"))
    res_list[[phase]] <- res
  }
  res <- do.call(rbind, res_list)
  res$Group <- i
  res$Type <- c("Time", "Age", "Interaction")[match(i %% 3, 0:2)]
  res_df <- rbind(res_df, res)
}

stopCluster(cl)

write.csv(res_df, paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix.csv"))




res_df <- read.csv(paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix.csv"))
df_plot <- res_df %>%
  mutate(
    True_sign = case_when(
      True_effect > 0 ~ "Positive",
      True_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    Simu_sign = case_when(
      Simu_effect > 0 ~ "Positive",
      Simu_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    True_sig = if_else(True_p < 0.05, "p < 0.05", "n.s."),
    Simu_sig = if_else(Simu_p < 0.05, "p < 0.05", "n.s.")
  )

sign_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sign, Simu_sign) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

sig_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sig, Simu_sig) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(sign_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign_no_age_time_mix.csv"))
write.csv(sig_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_significance_no_age_time_mix.csv"))







BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2


tb <- 2:6
ori_points <- read.csv(paste0("data/processed/s2_6a_empirical_raw_points.csv"), row.names = 1)
ori_points <- subset(ori_points, Time_bin %in% tb)
ori_points$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ori_points$Phase, 1:4)]
ori_points$Dim <- paste0(ori_points$Phase, "_", ori_points$Time_bin)
ori_points <- ori_points %>% pivot_wider(id_cols = c(data.ID, Age), names_from = Dim, values_from = Ratio)

ori_points$Age <- (ori_points$Age - 50) / 10

Tim <- 728
prob_mat <- matrix(c(prob_mid, 1 - prob_mid,0,0,
                     0,prob_peak, 1 - prob_peak,0,
                     0,0,prob_mid, 1 - prob_mid,
                     1 - prob_trough, 0,0, prob_trough), 
                   byrow = T, ncol = 4)
rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")



cl <- makeCluster(25)
registerDoParallel(cl)

# ここで一回だけ export
clusterExport(cl, c(
  "Tim", "prob_mat", "offset", "slope",
  "inv_logit",
  "reconstruct_from_events",
  "hilbert_phase_custom",
  "my_loess",
  "fill_with_trough"
))

clusterEvalQ(cl, {
  library(dplyr)
  library(tidyr)
  library(data.table)
})


res_df <- data.frame()
for (i in 1:1000) {
  
  if (i %% 50 == 0) {
    print(i)
  }
  
  set.seed(i)
  
  time_e = runif(1, -0.1, 0.1)
  age_e  = runif(1, -0.1, 0.1)
  mix_e  = runif(1, -0.1, 0.1)
  intercept = runif(1, -2, 2)
  
  l <- foreach(seed = 1:nrow(ori_points), .combine = rbind) %dopar% {
    
    comb <- data.frame(
      id = 1:5,
      seed = sample(1000000, 5),
      data.ID = seed,
      Age = ori_points$Age[seed]
    )
    
    df <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      
      set.seed(comb_row$seed)
      age <- comb_row$Age
      
      states <- "Trough"
      for (k in 1:(Tim - 1)) {
        states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1, prob = prob_mat[states[k], ])])
      }
      events <- data.frame(time = 1:Tim, label = states)
      
      if (length(unique(states)) == 1) {
        res_df <- data.frame(Time = 1:Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
      } else {
        res <- reconstruct_from_events(events)
        res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
      }
      
      e_mu <- intercept + age_e * age + time_e * ((1:Tim)/Tim - 0.5) * 7 + mix_e * age * ((1:Tim)/Tim - 0.5) * 7
      
      mu <- 1 + (res_df$y_true + 1)/2 * inv_logit(e_mu)
      sdlog <- offset + slope * (mu - 1)
      obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
      
      sigma_ref <- (mu - mean(obs)) / sd(obs)
      phase_true <- hilbert_phase_custom(sigma_ref)
      
      # pred側
      smooth <- my_butter(scale(obs), low = 0.01, high = 0.03)
      phase_num <- as.numeric(factor(hilbert_phase_custom(smooth), levels = c("Rise", "Peak", "Fall", "Trough")))

      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_pred <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_pred$Time_bin <- cut(df_pred$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      # true側
      phase_num <- as.numeric(factor(phase_true, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_true <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_true$Time_bin <- cut(df_true$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      phase_levels <- 1:4
      time_bins <- 1:7
      
      df_simu <- df_pred %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(Simu = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true <- df_true %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(True = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true$Simu <- df_simu$Simu
      df_true$ID <- comb_row$id
      
      for (perm_rate in c(0.2,0.4,0.6,0.8)) {
        df_test <- df_pred
        df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))] <- df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))]
        df_simu <- df_test %>%
          group_by(Phase, Time_bin) %>%
          summarise(Ratio=sum(Duration), .groups="drop") %>%
          tidyr::complete(
            Phase = phase_levels,
            Time_bin = time_bins,
            fill = list(Ratio = 0)
          ) %>%
          group_by(Time_bin) %>%
          mutate(Simu = Ratio / sum(Ratio)) %>%
          arrange(Phase, Time_bin)
        df_true[[paste0("Simu", perm_rate)]] <- df_simu$Simu
      }
      
      df_true
    }))
    
    df_sum <- df %>% group_by(Phase, Time_bin) %>% 
      summarise(True=mean(True), Simu=mean(Simu), Simu1=mean(`Simu0.2`), Simu2=mean(`Simu0.4`), 
                Simu3=mean(`Simu0.6`), Simu4=mean(`Simu0.8`), .groups="drop")
    df_sum$Age <- unique(comb$Age)
    df_sum$data.ID <- seed
    df_sum
  }
  
  df <- l
  
  tb <- 2:6
  res_list <- list()
  for (phase in 1:4) {
    df_sub <- subset(df, Time_bin %in% tb & Phase == phase)
    model <- glmmTMB(True ~ Time_bin * Age, data = df_sub)
    y1 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu ~ Time_bin * Age, data = df_sub)
    y2 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu1 ~ Time_bin * Age, data = df_sub)
    y3 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu2 ~ Time_bin * Age, data = df_sub)
    y4 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu3 ~ Time_bin * Age, data = df_sub)
    y5 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu4 ~ Time_bin * Age, data = df_sub)
    y6 <- as.data.frame(coefficients(summary(model))$cond)
    res <- data.frame(Phase = c("Rise", "Peak", "Fall", "Trough")[match(phase, 1:4)],
                      True_effect = y1$Estimate, Simu_effect = y2$Estimate, Simu1_effect = y3$Estimate,
                      Simu2_effect = y4$Estimate, Simu3_effect = y5$Estimate, Simu4_effect = y6$Estimate,
                      True_p = y1$`Pr(>|z|)`, Simu_p = y2$`Pr(>|z|)`, Simu1_p = y3$`Pr(>|z|)`, 
                      Simu2_p = y4$`Pr(>|z|)`, Simu3_p = y5$`Pr(>|z|)`, Simu4_p = y6$`Pr(>|z|)`, 
                      Imposed_effect = c(intercept, time_e, age_e, mix_e),
                      Coefficient = c("Intercept", "Time", "Age", "Interaction"))
    res_list[[phase]] <- res
  }
  res <- do.call(rbind, res_list)
  res$Group <- i
  res$Type <- c("Time", "Age", "Interaction")[match(i %% 3, 0:2)]
  res_df <- rbind(res_df, res)
}

stopCluster(cl)

write.csv(res_df, paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix_butter.csv"))


res_df <- read.csv(paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix_butter.csv"))
df_plot <- res_df %>%
  mutate(
    True_sign = case_when(
      True_effect > 0 ~ "Positive",
      True_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    Simu_sign = case_when(
      Simu_effect > 0 ~ "Positive",
      Simu_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    True_sig = if_else(True_p < 0.05, "p < 0.05", "n.s."),
    Simu_sig = if_else(Simu_p < 0.05, "p < 0.05", "n.s.")
  )

sign_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sign, Simu_sign) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

sig_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sig, Simu_sig) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(sign_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign_no_age_time_mix_butter.csv"))
write.csv(sig_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_significance_no_age_time_mix_butter.csv"))






BO_N2_v2 <- readRDS(paste0("data/processed/s2_2_N2_sigma_simulated_bayesian_optimization_v2.rds"))
param <- BO_N2_v2[["seed_6"]][["Best_Par"]]

prob_trough <- inv_logit(param[["prob_trough"]])
prob_peak <- prob_trough - inv_logit(param[["prob_peak_delta"]])
prob_mid <- prob_trough - inv_logit(param[["prob_mid_delta"]])
slope <- param[["slope"]]
offset <- 0.2


tb <- 2:6
ori_points <- read.csv(paste0("data/processed/s2_6a_empirical_raw_points.csv"), row.names = 1)
ori_points <- subset(ori_points, Time_bin %in% tb)
ori_points$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ori_points$Phase, 1:4)]
ori_points$Dim <- paste0(ori_points$Phase, "_", ori_points$Time_bin)
ori_points <- ori_points %>% pivot_wider(id_cols = c(data.ID, Age), names_from = Dim, values_from = Ratio)

ori_points$Age <- (ori_points$Age - 50) / 10

Tim <- 728
prob_mat <- matrix(c(prob_mid, 1 - prob_mid,0,0,
                     0,prob_peak, 1 - prob_peak,0,
                     0,0,prob_mid, 1 - prob_mid,
                     1 - prob_trough, 0,0, prob_trough), 
                   byrow = T, ncol = 4)
rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")



cl <- makeCluster(25)
registerDoParallel(cl)

# ここで一回だけ export
clusterExport(cl, c(
  "Tim", "prob_mat", "offset", "slope",
  "inv_logit",
  "reconstruct_from_events",
  "hilbert_phase_custom",
  "my_loess",
  "fill_with_trough"
))

clusterEvalQ(cl, {
  library(dplyr)
  library(tidyr)
  library(data.table)
})


res_df <- data.frame()
for (i in 1:1000) {
  
  if (i %% 50 == 0) {
    print(i)
  }
  
  set.seed(i)
  
  time_e = runif(1, -0.1, 0.1)
  age_e  = runif(1, -0.1, 0.1)
  mix_e  = runif(1, -0.1, 0.1)
  intercept = runif(1, -2, 2)
  
  l <- foreach(seed = 1:nrow(ori_points), .combine = rbind) %dopar% {
    
    comb <- data.frame(
      id = 1:5,
      seed = sample(1000000, 5),
      data.ID = seed,
      Age = ori_points$Age[seed]
    )
    
    df <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      
      set.seed(comb_row$seed)
      age <- comb_row$Age
      
      states <- "Trough"
      for (k in 1:(Tim - 1)) {
        states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1, prob = prob_mat[states[k], ])])
      }
      events <- data.frame(time = 1:Tim, label = states)
      
      if (length(unique(states)) == 1) {
        res_df <- data.frame(Time = 1:Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
      } else {
        res <- reconstruct_from_events(events)
        res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
      }
      
      e_mu <- intercept + age_e * age + time_e * ((1:Tim)/Tim - 0.5) * 7 + mix_e * age * ((1:Tim)/Tim - 0.5) * 7
      
      mu <- 1 + (res_df$y_true + 1)/2 * inv_logit(e_mu)
      sdlog <- offset + slope * (mu - 1)
      obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
      
      sigma_ref <- (mu - mean(obs)) / sd(obs)
      phase_true <- hilbert_phase_custom(sigma_ref)
      
      # pred側
      smooth <- my_ma(scale(obs), mw = 4)
      phase_num <- as.numeric(factor(hilbert_phase_custom(smooth), levels = c("Rise", "Peak", "Fall", "Trough")))
      
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_pred <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_pred$Time_bin <- cut(df_pred$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      # true側
      phase_num <- as.numeric(factor(phase_true, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_true <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_true$Time_bin <- cut(df_true$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      phase_levels <- 1:4
      time_bins <- 1:7
      
      df_simu <- df_pred %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(Simu = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true <- df_true %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(True = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true$Simu <- df_simu$Simu
      df_true$ID <- comb_row$id
      
      for (perm_rate in c(0.2,0.4,0.6,0.8)) {
        df_test <- df_pred
        df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))] <- df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))]
        df_simu <- df_test %>%
          group_by(Phase, Time_bin) %>%
          summarise(Ratio=sum(Duration), .groups="drop") %>%
          tidyr::complete(
            Phase = phase_levels,
            Time_bin = time_bins,
            fill = list(Ratio = 0)
          ) %>%
          group_by(Time_bin) %>%
          mutate(Simu = Ratio / sum(Ratio)) %>%
          arrange(Phase, Time_bin)
        df_true[[paste0("Simu", perm_rate)]] <- df_simu$Simu
      }
      
      df_true
    }))
    
    df_sum <- df %>% group_by(Phase, Time_bin) %>% 
      summarise(True=mean(True), Simu=mean(Simu), Simu1=mean(`Simu0.2`), Simu2=mean(`Simu0.4`), 
                Simu3=mean(`Simu0.6`), Simu4=mean(`Simu0.8`), .groups="drop")
    df_sum$Age <- unique(comb$Age)
    df_sum$data.ID <- seed
    df_sum
  }
  
  df <- l
  
  tb <- 2:6
  res_list <- list()
  for (phase in 1:4) {
    df_sub <- subset(df, Time_bin %in% tb & Phase == phase)
    model <- glmmTMB(True ~ Time_bin * Age, data = df_sub)
    y1 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu ~ Time_bin * Age, data = df_sub)
    y2 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu1 ~ Time_bin * Age, data = df_sub)
    y3 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu2 ~ Time_bin * Age, data = df_sub)
    y4 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu3 ~ Time_bin * Age, data = df_sub)
    y5 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu4 ~ Time_bin * Age, data = df_sub)
    y6 <- as.data.frame(coefficients(summary(model))$cond)
    res <- data.frame(Phase = c("Rise", "Peak", "Fall", "Trough")[match(phase, 1:4)],
                      True_effect = y1$Estimate, Simu_effect = y2$Estimate, Simu1_effect = y3$Estimate,
                      Simu2_effect = y4$Estimate, Simu3_effect = y5$Estimate, Simu4_effect = y6$Estimate,
                      True_p = y1$`Pr(>|z|)`, Simu_p = y2$`Pr(>|z|)`, Simu1_p = y3$`Pr(>|z|)`, 
                      Simu2_p = y4$`Pr(>|z|)`, Simu3_p = y5$`Pr(>|z|)`, Simu4_p = y6$`Pr(>|z|)`, 
                      Imposed_effect = c(intercept, time_e, age_e, mix_e),
                      Coefficient = c("Intercept", "Time", "Age", "Interaction"))
    res_list[[phase]] <- res
  }
  res <- do.call(rbind, res_list)
  res$Group <- i
  res$Type <- c("Time", "Age", "Interaction")[match(i %% 3, 0:2)]
  res_df <- rbind(res_df, res)
}

stopCluster(cl)

write.csv(res_df, paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix_ma.csv"))


res_df <- read.csv(paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix_ma.csv"))
df_plot <- res_df %>%
  mutate(
    True_sign = case_when(
      True_effect > 0 ~ "Positive",
      True_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    Simu_sign = case_when(
      Simu_effect > 0 ~ "Positive",
      Simu_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    True_sig = if_else(True_p < 0.05, "p < 0.05", "n.s."),
    Simu_sig = if_else(Simu_p < 0.05, "p < 0.05", "n.s.")
  )

sign_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sign, Simu_sign) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

sig_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sig, Simu_sig) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(sign_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign_no_age_time_mix_ma.csv"))
write.csv(sig_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_significance_no_age_time_mix_ma.csv"))




cl <- makeCluster(25)
registerDoParallel(cl)

# ここで一回だけ export
clusterExport(cl, c(
  "Tim", "prob_mat", "offset", "slope",
  "inv_logit",
  "reconstruct_from_events",
  "hilbert_phase_custom",
  "my_loess",
  "fill_with_trough"
))

clusterEvalQ(cl, {
  library(dplyr)
  library(tidyr)
  library(data.table)
})


res_df <- data.frame()
for (i in 1:1000) {
  
  if (i %% 100 == 0) {
    print(i)
  }
  
  set.seed(i)
  
  time_e = runif(1, -0.1, 0.1)
  age_e  = runif(1, -0.1, 0.1)
  mix_e  = runif(1, -0.1, 0.1)
  intercept = runif(1, -2, 2)
  
  l <- foreach(seed = 1:nrow(ori_points), .combine = rbind) %dopar% {
    
    comb <- data.frame(
      id = 1:5,
      seed = sample(1000000, 5),
      data.ID = seed,
      Age = ori_points$Age[seed]
    )
    
    df <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      
      set.seed(comb_row$seed)
      age <- comb_row$Age
      
      states <- "Trough"
      for (k in 1:(Tim - 1)) {
        states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1, prob = prob_mat[states[k], ])])
      }
      events <- data.frame(time = 1:Tim, label = states)
      
      if (length(unique(states)) == 1) {
        res_df <- data.frame(Time = 1:Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
      } else {
        res <- reconstruct_from_events(events)
        res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
      }
      
      e_mu <- intercept + age_e * age + time_e * ((1:Tim)/Tim - 0.5) * 7 + mix_e * age * ((1:Tim)/Tim - 0.5) * 7
      
      mu <- 1 + (res_df$y_true + 1)/2 * inv_logit(e_mu)
      sdlog <- offset + slope * (mu - 1)
      obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
      
      sigma_ref <- (mu - mean(obs)) / sd(obs)
      phase_true <- hilbert_phase_custom(sigma_ref)
      
      # pred側
      smooth <- my_sg(scale(obs), p = 11, n = 23)
      
      phase <- hilbert_phase_custom(smooth)
      tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_along(phase), Event_pred = phase))
      phase <- tmp$Event_pred
      
      # pred側
      phase_num <- as.numeric(factor(phase, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_pred <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_pred$Time_bin <- cut(df_pred$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      # true側
      phase_num <- as.numeric(factor(phase_true, c("Rise","Peak","Fall","Trough")))
      r <- rle(phase_num)
      len <- r$lengths
      time <- (cumsum(len)+cumsum(c(0,len[-length(len)])))/2/sum(len)
      df_true <- data.frame(Duration=len, Phase=r$values, Time=time)
      df_true$Time_bin <- cut(df_true$Time, breaks=seq(0,1,length.out=8), include.lowest=TRUE, labels=FALSE)
      
      phase_levels <- 1:4
      time_bins <- 1:7
      
      df_simu <- df_pred %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(Simu = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true <- df_true %>%
        group_by(Phase, Time_bin) %>%
        summarise(Ratio=sum(Duration), .groups="drop") %>%
        tidyr::complete(
          Phase = phase_levels,
          Time_bin = time_bins,
          fill = list(Ratio = 0)
        ) %>%
        group_by(Time_bin) %>%
        mutate(True = Ratio / sum(Ratio)) %>%
        arrange(Phase, Time_bin)
      
      df_true$Simu <- df_simu$Simu
      df_true$ID <- comb_row$id
      
      for (perm_rate in c(0.2,0.4,0.6,0.8)) {
        df_test <- df_pred
        df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))] <- df_test$Phase[sample(nrow(df_test), round(nrow(df_test) * perm_rate))]
        df_simu <- df_test %>%
          group_by(Phase, Time_bin) %>%
          summarise(Ratio=sum(Duration), .groups="drop") %>%
          tidyr::complete(
            Phase = phase_levels,
            Time_bin = time_bins,
            fill = list(Ratio = 0)
          ) %>%
          group_by(Time_bin) %>%
          mutate(Simu = Ratio / sum(Ratio)) %>%
          arrange(Phase, Time_bin)
        df_true[[paste0("Simu", perm_rate)]] <- df_simu$Simu
      }
      
      df_true
    }))
    
    df_sum <- df %>% group_by(Phase, Time_bin) %>% 
      summarise(True=mean(True), Simu=mean(Simu), Simu1=mean(`Simu0.2`), Simu2=mean(`Simu0.4`), 
                Simu3=mean(`Simu0.6`), Simu4=mean(`Simu0.8`), .groups="drop")
    df_sum$Age <- unique(comb$Age)
    df_sum$data.ID <- seed
    df_sum
  }
  
  df <- l
  
  tb <- 2:6
  res_list <- list()
  for (phase in 1:4) {
    df_sub <- subset(df, Time_bin %in% tb & Phase == phase)
    model <- glmmTMB(True ~ Time_bin * Age, data = df_sub)
    y1 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu ~ Time_bin * Age, data = df_sub)
    y2 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu1 ~ Time_bin * Age, data = df_sub)
    y3 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu2 ~ Time_bin * Age, data = df_sub)
    y4 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu3 ~ Time_bin * Age, data = df_sub)
    y5 <- as.data.frame(coefficients(summary(model))$cond)
    model <- glmmTMB(Simu4 ~ Time_bin * Age, data = df_sub)
    y6 <- as.data.frame(coefficients(summary(model))$cond)
    res <- data.frame(Phase = c("Rise", "Peak", "Fall", "Trough")[match(phase, 1:4)],
                      True_effect = y1$Estimate, Simu_effect = y2$Estimate, Simu1_effect = y3$Estimate,
                      Simu2_effect = y4$Estimate, Simu3_effect = y5$Estimate, Simu4_effect = y6$Estimate,
                      True_p = y1$`Pr(>|z|)`, Simu_p = y2$`Pr(>|z|)`, Simu1_p = y3$`Pr(>|z|)`, 
                      Simu2_p = y4$`Pr(>|z|)`, Simu3_p = y5$`Pr(>|z|)`, Simu4_p = y6$`Pr(>|z|)`, 
                      Imposed_effect = c(intercept, time_e, age_e, mix_e),
                      Coefficient = c("Intercept", "Time", "Age", "Interaction"))
    res_list[[phase]] <- res
  }
  res <- do.call(rbind, res_list)
  res$Group <- i
  res$Type <- c("Time", "Age", "Interaction")[match(i %% 3, 0:2)]
  res_df <- rbind(res_df, res)
}

stopCluster(cl)

write.csv(res_df, paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix_sg.csv"))


res_df <- read.csv(paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix_sg.csv"))
df_plot <- res_df %>%
  mutate(
    True_sign = case_when(
      True_effect > 0 ~ "Positive",
      True_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    Simu_sign = case_when(
      Simu_effect > 0 ~ "Positive",
      Simu_effect < 0 ~ "Negative",
      TRUE ~ "Zero"
    ),
    True_sig = if_else(True_p < 0.05, "p < 0.05", "n.s."),
    Simu_sig = if_else(Simu_p < 0.05, "p < 0.05", "n.s.")
  )

sign_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sign, Simu_sign) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

sig_mat <- df_plot %>% group_by(Phase, Coefficient) %>%
  count(True_sig, Simu_sig) %>%
  group_by(Phase, Coefficient) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

write.csv(sign_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign_no_age_time_mix_sg.csv"))
write.csv(sig_mat, paste0("data/figure/", script_prefix, "_true_simu_discrepancy_significance_no_age_time_mix_sg.csv"))




suffix_vec <- c("", "_ma", "_butter", "_sg")

get_method_label <- function(suffix) {
  case_when(
    suffix == "" ~ "Loess",
    suffix == "_ma" ~ "MA",
    suffix == "_butter" ~ "Butter",
    suffix == "_sg" ~ "SG",
    TRUE ~ suffix
  )
}

calc_metrics_one <- function(df) {
  TP <- sum(df$n[df$True_sign == "Positive" & df$Simu_sign == "Positive"], na.rm = TRUE)
  TN <- sum(df$n[df$True_sign == "Negative" & df$Simu_sign == "Negative"], na.rm = TRUE)
  FP <- sum(df$n[df$True_sign == "Negative" & df$Simu_sign == "Positive"], na.rm = TRUE)
  FN <- sum(df$n[df$True_sign == "Positive" & df$Simu_sign == "Negative"], na.rm = TRUE)
  
  accuracy <- (TP + TN) / (TP + TN + FP + FN)
  precision <- TP / (TP + FP)
  recall <- TP / (TP + FN)
  f1 <- 2 * TP / (2 * TP + FP + FN)
  
  tibble(
    Accuracy = accuracy,
    Precision = precision,
    Recall = recall,
    F1 = f1
  )
}

safe_div <- function(x, y) {
  ifelse(y == 0, NA_real_, x / y)
}

calc_metrics_one <- function(df) {
  TP <- sum(df$n[df$True_sign == "Positive" & df$Simu_sign == "Positive"], na.rm = TRUE)
  TN <- sum(df$n[df$True_sign == "Negative" & df$Simu_sign == "Negative"], na.rm = TRUE)
  FP <- sum(df$n[df$True_sign == "Negative" & df$Simu_sign == "Positive"], na.rm = TRUE)
  FN <- sum(df$n[df$True_sign == "Positive" & df$Simu_sign == "Negative"], na.rm = TRUE)
  
  tibble(
    Accuracy  = safe_div(TP + TN, TP + TN + FP + FN),
    Precision = safe_div(TP, TP + FP),
    Recall    = safe_div(TP, TP + FN),
    F1        = safe_div(2 * TP, 2 * TP + FP + FN)
  )
}

metric_df <- map_dfr(suffix_vec, function(suffix) {
  
  file_path <- paste0(
    "data/figure/",
    script_prefix,
    "_true_simu_discrepancy_sign_no_age_time_mix",
    suffix,
    ".csv"
  )
  
  read.csv(file_path) %>%
    filter(!is.na(Coefficient)) %>%
    filter(Coefficient != "Intercept") %>%
    group_by(Phase, Coefficient) %>%
    summarise(
      calc_metrics_one(pick(everything())),
      .groups = "drop"
    ) %>%
    mutate(Method = get_method_label(suffix))
}) %>%
  mutate(
    Method = factor(Method, levels = c("Loess", "MA", "Butter", "SG")),
    Phase = factor(Phase, levels = c("Rise", "Peak", "Fall", "Trough")),
    Coefficient = factor(Coefficient, levels = c("Age", "Time", "Interaction"))
  )




