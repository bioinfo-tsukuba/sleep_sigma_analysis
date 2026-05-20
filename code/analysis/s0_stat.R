
# install.packages("glmmTMB") # 1.1.13
library(glmmTMB)
# install.packages("emmeans") # 2.0.0
library(emmeans)

detach("package:signal", unload = TRUE)

setwd("~/Projects/Sigma_state_space/")



#######################
script_prefix <- "s1_2"

file_name <- "binned_band_oscillation"
out_df <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

emm_df <- data.frame()
results <- list()
ctrl <- glmmTMBControl(
  optCtrl = list(iter.max = 1e4, eval.max = 1e4)
)
for (stage in unique(out_df$Stage)) {
  for (band in unique(out_df$Band)) {
    df <- out_df %>% dplyr::filter(Stage == stage, Band == band)
    df$Hz_bin <- as.factor(df$Hz_bin)
    
    model <- glmmTMB(log2_ratio ~ 0 + Hz_bin + (1 | data.ID), data = df, dispformula = ~ Hz_bin, control = ctrl)
    
    results[[paste0("Stage_", stage, "_Band_", band, "_glmm")]] <- summary(model)
    res_df <- coefficients(summary(model))$cond |> as.data.frame()
    res_df$Stage <- stage
    res_df$Band <- band
    res_df$Parameter <- rownames(res_df)
    emm_df <- rbind(emm_df, res_df)
  }
}
rownames(emm_df) <- 1:nrow(emm_df)
emm_df$p.value.adjusted <- pmin(1, emm_df$`Pr(>|z|)` * 20 * 3 * 4) # manual bonferroni correction; No. of Hz_bin * No. of stage * No. of band
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
emm_df <- emm_df[order(emm_df$p.value.adjusted), ]
results$GLMM_summary <- emm_df

sink(paste0("data/stat/", script_prefix, "_", file_name, "_GLMM.txt")); print(emm_df, max = 100000); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_GLMM.rds"))

emm_df <- data.frame()
results <- list()
ctrl <- glmmTMBControl(
  optCtrl = list(iter.max = 1e4, eval.max = 1e4)
)
for (stage in unique(out_df$Stage)) {
  for (band in unique(out_df$Band)) {
    df <- out_df %>% dplyr::filter(Stage == stage, Band == band)
    df$Hz_bin <- as.factor(df$Hz_bin)
    
    model <- glmmTMB(log2_ratio ~ 0 + Hz_bin, data = df, dispformula = ~ Hz_bin, control = ctrl)
    
    results[[paste0("Stage_", stage, "_Band_", band, "_glm")]] <- summary(model)
    res_df <- coefficients(summary(model))$cond |> as.data.frame()
    res_df$Stage <- stage
    res_df$Band <- band
    res_df$Parameter <- rownames(res_df)
    emm_df <- rbind(emm_df, res_df)
  }
}
rownames(emm_df) <- 1:nrow(emm_df)
emm_df$p.value.adjusted <- pmin(1, emm_df$`Pr(>|z|)` * 20 * 3 * 4) # manual bonferroni correction; No. of Hz_bin * No. of stage * No. of band
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
emm_df <- emm_df[order(emm_df$p.value.adjusted), ]
results$GLM_summary <- emm_df

sink(paste0("data/stat/", script_prefix, "_", file_name, "_GLM.txt")); print(emm_df, max = 100000); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_GLM.rds"))


p <- out_df %>% group_by(Hz_bin, Stage, Band) %>% summarise(p = t.test(log2_ratio, mu = 0)$p.value)
p$p.adj <- p.adjust(p$p, method = "bonf")
p$sig.lvl <- ifelse(p$p.adj < 0.05, ifelse(p$p.adj < 0.01, ifelse(p$p.adj < 0.001, "***", "**"), "*"), "")
p$bin_numeric <- as.numeric(factor(p$Hz_bin, levels = c(unique(p$Hz_bin)[20], unique(p$Hz_bin)[-20])))
p <- as.data.frame(p[order(p$p.adj), ])

sink(paste0("data/stat/", script_prefix, "_", file_name, "_t_test.txt")); print(p, max = 100000); sink()
saveRDS(list(t_test = p), paste0("data/stat/", script_prefix, "_", file_name, "_t_test.rds"))





#######################
script_prefix <- "s1_5"

file_name <- "sigma_power_by_phase"
sigma_power_by_phase <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))
sigma_power_by_phase$Phase <- factor(sigma_power_by_phase$Phase, c("Rise", "Peak", "Fall", "Trough"))

model <- glmmTMB(Sigma ~ Phase * Type + (1 | data.ID), data = sigma_power_by_phase, dispformula = ~ Phase)
emm <- emmeans(model, ~ Type | Phase)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "phase_duration"
NR_sigma_phase <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

model <- glmmTMB(Duration ~ Phase * Type + (1 | data.ID), data = NR_sigma_phase, dispformula = ~ Phase)
emm <- emmeans(model, ~ Type | Phase)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "phase_ratio_per_episode"
NR_sigma_phase_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

model <- glmmTMB(Ratio ~ Phase * Type + (1 | data.ID), data = NR_sigma_phase_ratio, dispformula = ~ Phase)
emm <- emmeans(model, ~ Type | Phase)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "transition_per_episode"
NR_sigma_transition <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))
NR_sigma_transition$Direction <- gsub("1", "Rise", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- gsub("2", "Peak", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- gsub("3", "Fall", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- gsub("4", "Trough", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- factor(NR_sigma_transition$Direction, 
                                        levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                   "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                   "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                   "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))

NR_sigma_transition$Ratio <- NR_sigma_transition$Ratio + 1e-6
model <- glmmTMB(Ratio ~ Direction * Type + (1 | data.ID), family = beta_family(link="logit"),
                 data = NR_sigma_transition, dispformula = ~ Direction)
emm <- emmeans(model, ~ Type | Direction)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



#######################
script_prefix <- "s1_6"

file_name <- "mean_duration_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_duration_within_epoch_and_next_state"
NR_sigma_duration <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

NR_sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_duration$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(NR_sigma_duration$Phase)) {
  df <- NR_sigma_duration %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Duration ~ Time_bin * Next + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Next | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_duration_within_epoch_no_zero_fill"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_duration_within_epoch_and_next_state_no_zero_fill"
NR_sigma_duration <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

NR_sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_duration$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(NR_sigma_duration$Phase)) {
  df <- NR_sigma_duration %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Duration ~ Time_bin * Next + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Next | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



file_name <- "mean_phase_proportion_within_epoch_and_next_state"
NR_sigma_duration <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

NR_sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_duration$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(NR_sigma_duration$Phase)) {
  df <- NR_sigma_duration %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Next + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Next | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



file_name <- "mean_count_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



file_name <- "mean_count_within_epoch_and_next_state"
NR_sigma_duration <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

NR_sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_duration$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(NR_sigma_duration$Phase)) {
  df <- NR_sigma_duration %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Count ~ Time_bin * Next + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Next | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



#######################
script_prefix <- "s1_6a"

for (SEED in c(11,37,48,50)) {
  file_name <- paste0("mean_duration_within_epoch_seed_", SEED)
  sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))
  
  sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
  
  emm_df <- data.frame()
  results <- list()
  for (ph in unique(sigma_duration_ratio$Phase)) {
    df <- sigma_duration_ratio %>% filter(Phase == ph)
    df$Time_bin <- as.factor(df$Time_bin)
    
    model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm <- emmeans(model, ~ Type | Time_bin)
    emm_res <- as.data.frame(pairs(emm, adjust = "none"))
    emm_res$Phase <- ph
    emm_df <- rbind(emm_df, emm_res)
  }
  
  emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
  emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
  results$EMM_post_hoc <- emm_df
  sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
  saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))
}




#######################
script_prefix <- "s1_6b"

file_name <- "mean_duration_within_epoch_no_zero_fill_10_cut"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}
emm_df$contrast <- "Observed vs Simulated starting low state"
emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_duration_within_epoch_no_zero_fill"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}
emm_df$contrast <- "Observed vs Simulated starting random state"
emm_df_1 <- emm_df

sigma_duration_ratio <- read.csv(paste0("data/stat/s1_6_", file_name, ".csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}
emm_df$contrast <- "Observed vs Simulated starting Low state"
emm_df_2 <- emm_df

emm_df <- rbind(emm_df_1, emm_df_2)
emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}
emm_df$contrast <- "Observed vs Simulated starting random state"
emm_df_1 <- emm_df

sigma_duration_ratio <- read.csv(paste0("data/stat/s1_6_", file_name, ".csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}
emm_df$contrast <- "Observed vs Simulated starting Low state"
emm_df_2 <- emm_df

emm_df <- rbind(emm_df_1, emm_df_2)
emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_count_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}
emm_df$contrast <- "Observed vs Simulated starting random state"
emm_df_1 <- emm_df

sigma_duration_ratio <- read.csv(paste0("data/stat/s1_6_", file_name, ".csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}
emm_df$contrast <- "Observed vs Simulated starting Low state"
emm_df_2 <- emm_df

emm_df <- rbind(emm_df_1, emm_df_2)
emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


# comparison
file_name <- "mean_phase_proportion_within_epoch_not_density"
sigma_duration_ratio_ori <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio_ori$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_ori$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  for (type in unique(sigma_duration_ratio_ori$Type)) {
    df <- sigma_duration_ratio_ori %>% filter(Phase == ph, Type == type)
    df$Time_bin <- as.factor(df$Time_bin)
    df$Ratio <- df$Ratio - 1 # baseline: 1 
    model <- glmmTMB(Ratio ~ 0 + Time_bin + (1 | data.ID), data = df, dispformula = ~ Time_bin)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm_res <- as.data.frame(coefficients(summary(model))$cond)
    emm_res$Phase <- ph
    emm_res$Type <- type
    emm_df <- rbind(emm_df, emm_res)
  }
}

emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


# regression
file_name <- "mean_phase_proportion_within_epoch_not_density"
sigma_duration_ratio_ori <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio_ori$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_ori$Phase, 1:4)]
sigma_duration_ratio_ori$Ratio <- sigma_duration_ratio_ori$Ratio * sigma_duration_ratio_ori$baseline

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  for (type in unique(sigma_duration_ratio_ori$Type)) {
    df <- sigma_duration_ratio_ori %>% filter(Phase == ph, Type == type)
    
    model <- glmmTMB(Ratio ~ Time_bin + (1 | data.ID), data = df)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm_res <- as.data.frame(coefficients(summary(model))$cond)[-1,]
    emm_res$Phase <- ph
    emm_res$Type <- type
    emm_df <- rbind(emm_df, emm_res)
  }
}

emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, "_time_regression.txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_time_regression.rds"))



file_name <- "mean_phase_proportion_within_epoch_next_state_not_density"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Next + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Next | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))




#######################
script_prefix <- "s2_1"

file_name <- "median_band_power"
out_df <- read.csv(paste0("data/figure/", script_prefix, "_", file_name, ".csv"))

out_df$Channel <- ifelse(out_df$Study == "Mourtazaev", "Fpz-Cz", "F4-C4")
out_df$Age_scaled <- (out_df$Age - 50) / 10
emm_df <- data.frame()
results <- list()
ctrl <- glmmTMBControl(
  optCtrl = list(iter.max = 1e4, eval.max = 1e4)
)
for (stage in unique(out_df$Stage)) {
  for (band in unique(out_df$Band)) {
    df <- out_df %>% dplyr::filter(Stage == stage, Band == band)
    df$Power_scale <- scale(df$Power)[,1]
    
    model <- glmmTMB(Power_scale ~ Age_scaled + Age_scaled : Sex + Age_scaled : Channel + (1 | Study), 
                     data = df, control = ctrl)
    
    results[[paste0("Stage_", stage, "_Band_", band, "_glmm")]] <- summary(model)
    res_df <- coefficients(summary(model))$cond |> as.data.frame()
    res_df$Stage <- stage
    res_df$Band <- band
    res_df$Parameter <- rownames(res_df)
    emm_df <- rbind(emm_df, res_df)
  }
}
rownames(emm_df) <- 1:nrow(emm_df)
emm_df$p.value.adjusted <- pmin(1, emm_df$`Pr(>|z|)` * 4 * 4) # manual bonferroni correction; No. of stage * No. of band
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
emm_df <- emm_df[order(emm_df$p.value.adjusted), ]
results$GLMM_summary <- emm_df

sink(paste0("data/stat/", script_prefix, "_", file_name, "_GLMM.txt")); print(emm_df, max = 100000); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_GLMM.rds"))



file_name <- "individuals_infraslow_band_power"
out_df <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

out_df$Channel <- ifelse(out_df$Study == "Mourtazaev", "Fpz-Cz", "F4-C4")
out_df$Age_scaled <- (out_df$Age - 50) / 10
emm_df <- data.frame()
results <- list()
ctrl <- glmmTMBControl(
  optCtrl = list(iter.max = 1e4, eval.max = 1e4)
)
for (stage in unique(out_df$Stage)) {
  for (band in unique(out_df$Band)) {
    df <- out_df %>% dplyr::filter(Stage == stage, Band == band)
    df$Hz_bin <- as.factor(df$Hz_bin)
    
    model <- glmmTMB(Power ~ 0 + Hz_bin + Hz_bin:Age_scaled + Hz_bin:Sex + Hz_bin:Channel + (1 | data.ID + Study), 
                     data = df, dispformula = ~ Hz_bin, control = ctrl)
    
    results[[paste0("Stage_", stage, "_Band_", band, "_glmm")]] <- summary(model)
    res_df <- coefficients(summary(model))$cond |> as.data.frame()
    res_df$Stage <- stage
    res_df$Band <- band
    res_df$Parameter <- rownames(res_df)
    emm_df <- rbind(emm_df, res_df)
  }
}
rownames(emm_df) <- 1:nrow(emm_df)
emm_df$p.value.adjusted <- pmin(1, emm_df$`Pr(>|z|)` * 20 * 4 * 4) # manual bonferroni correction; No. of Hz_bin * No. of stage * No. of band
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
emm_df <- emm_df[order(emm_df$p.value.adjusted), ]
results$GLMM_summary <- emm_df

sink(paste0("data/stat/", script_prefix, "_", file_name, "_GLMM.txt")); print(emm_df, max = 100000); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_GLMM.rds"))


emm_df <- data.frame()
results <- list()
ctrl <- glmmTMBControl(
  optCtrl = list(iter.max = 1e4, eval.max = 1e4)
)
for (stage in unique(out_df$Stage)) {
  for (band in unique(out_df$Band)) {
    df <- out_df %>% dplyr::filter(Stage == stage, Band == band)
    df$Hz_bin <- as.factor(df$Hz_bin)
    
    model <- glmmTMB(Power ~ 0 + Hz_bin + Hz_bin:Age_scaled + Hz_bin:Sex + Hz_bin:Channel, 
                     data = df, dispformula = ~ Hz_bin, control = ctrl)
    
    results[[paste0("Stage_", stage, "_Band_", band, "_glm")]] <- summary(model)
    res_df <- coefficients(summary(model))$cond |> as.data.frame()
    res_df$Stage <- stage
    res_df$Band <- band
    res_df$Parameter <- rownames(res_df)
    emm_df <- rbind(emm_df, res_df)
  }
}
rownames(emm_df) <- 1:nrow(emm_df)
emm_df$p.value.adjusted <- pmin(1, emm_df$`Pr(>|z|)` * 20 * 4 * 4) # manual bonferroni correction; No. of Hz_bin * No. of stage * No. of band
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
emm_df <- emm_df[order(emm_df$p.value.adjusted), ]
results$GLM_summary <- emm_df

sink(paste0("data/stat/", script_prefix, "_", file_name, "_GLM.txt")); print(emm_df, max = 100000); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_GLM.rds"))


p <- out_df %>% group_by(Hz_bin, Stage, Band) %>% summarise(p = t.test(Power, mu = 0)$p.value)
p$p.adj <- p.adjust(p$p, method = "bonf")
p$sig.lvl <- ifelse(p$p.adj < 0.05, ifelse(p$p.adj < 0.01, ifelse(p$p.adj < 0.001, "***", "**"), "*"), "")
p$bin_numeric <- as.numeric(factor(p$Hz_bin, levels = c(unique(p$Hz_bin)[20], unique(p$Hz_bin)[-20])))
p <- as.data.frame(p[order(p$p.adj), ])

sink(paste0("data/stat/", script_prefix, "_", file_name, "_t_test.txt")); print(p, max = 100000); sink()
saveRDS(list(t_test = p), paste0("data/stat/", script_prefix, "_", file_name, "_t_test.rds"))


#######################
script_prefix <- "s2_3"

file_name <- "sigma_power_by_phase"
sigma_power_by_phase <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))
sigma_power_by_phase$Phase <- factor(sigma_power_by_phase$Phase, c("Rise", "Peak", "Fall", "Trough"))

model <- glmmTMB(Sigma ~ Phase * Type + (1 | data.ID), data = sigma_power_by_phase, dispformula = ~ Phase)
emm <- emmeans(model, ~ Type | Phase)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "phase_duration"
NR_sigma_phase <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

model <- glmmTMB(Duration ~ Phase * Type + (1 | data.ID), data = NR_sigma_phase, dispformula = ~ Phase)
emm <- emmeans(model, ~ Type | Phase)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "phase_ratio_per_episode"
NR_sigma_phase_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

model <- glmmTMB(Ratio ~ Phase * Type + (1 | data.ID), data = NR_sigma_phase_ratio, dispformula = ~ Phase)
emm <- emmeans(model, ~ Type | Phase)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "transition_per_episode"
NR_sigma_transition <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))
NR_sigma_transition$Direction <- gsub("1", "Rise", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- gsub("2", "Peak", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- gsub("3", "Fall", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- gsub("4", "Trough", NR_sigma_transition$Direction)
NR_sigma_transition$Direction <- factor(NR_sigma_transition$Direction, 
                                        levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                   "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                   "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                   "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))

NR_sigma_transition$Ratio <- NR_sigma_transition$Ratio + 1e-6
model <- glmmTMB(Ratio ~ Direction * Type + (1 | data.ID), family = beta_family(link="logit"),
                 data = NR_sigma_transition, dispformula = ~ Direction)
emm <- emmeans(model, ~ Type | Direction)
emm_res <- as.data.frame(pairs(emm, adjust = "none"))
emm_res$p.value.adjusted <- p.adjust(emm_res$p.value, method = "bonf")
emm_res$sig.lvl <- ifelse(emm_res$p.value.adjusted < 0.05, ifelse(emm_res$p.value.adjusted < 0.01, ifelse(emm_res$p.value.adjusted < 0.001, "***", "**"), "*"), "")

sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(summary(model)); print(emm_res); sink()
saveRDS(list(GLMM = summary(model), EMM_post_hoc = emm_res), 
        paste0("data/stat/", script_prefix, "_", file_name, ".rds"))




#######################
script_prefix <- "s2_4"

file_name <- "previous_state"
infraslow_df_sum <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

emm_df <- data.frame()
results <- list()
for (stage in unique(infraslow_df_sum$State)) {
  model_df <- subset(infraslow_df_sum, State == stage)
  model <- glmmTMB(n ~ Age + (1|Study), model_df, family = poisson(), offset = log(total))
  results[[paste0("Stage_", stage, "_glmm")]] <- summary(model)
  emm_res <- coefficients(summary(model))$cond |> as.data.frame()
  emm_res$Stage <- stage
  emm_res$Parameter <- rownames(emm_res)
  emm_df <- rbind(emm_df, emm_res)
}
emm_df <- emm_df[emm_df$Parameter == "Age", ]
emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "next_state"
infraslow_df_sum <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

emm_df <- data.frame()
results <- list()
for (stage in unique(infraslow_df_sum$State)) {
  model_df <- subset(infraslow_df_sum, State == stage)
  model <- glmmTMB(n ~ Age + (1|Study), model_df, family = poisson(), offset = log(total))
  results[[paste0("Stage_", stage, "_glmm")]] <- summary(model)
  emm_res <- coefficients(summary(model))$cond |> as.data.frame()
  emm_res$Stage <- stage
  emm_res$Parameter <- rownames(emm_res)
  emm_df <- rbind(emm_df, emm_res)
}
emm_df <- emm_df[emm_df$Parameter == "Age", ]
emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_phase_duration_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_phase_count_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



file_name <- "N2_mean_phase_proportion_with_metadata"
NR_sigma_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio <- NR_sigma_ratio
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

glmm_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID + Study + Sex + Channel), data = df, family = gaussian())
  glmm_list[[ph]] <- model
}
sink(paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_many_metadata.txt"))
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_many_metadata.rds"))

glmm_list <- list()
emm_df <- data.frame()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID + Study), data = df, family = gaussian())
  glmm_list[[ph]] <- model
  
  res_df <- coefficients(summary(model))$cond |> as.data.frame()
  res_df$Phase <- ph
  res_df$Parameter <- rownames(res_df)
  emm_df <- rbind(emm_df, res_df)
}
emm_df$p.value.adjusted <- emm_df$`Pr(>|z|)` * unique(table(emm_df$Parameter))
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
sink(paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_id.txt"))
print(emm_df)
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_id.rds"))


glmm_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Count ~ Time_bin * Age + (1 | data.ID + Study + Sex + Channel), data = df, family = gaussian())
  glmm_list[[ph]] <- model
}
sink(paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_many_metadata.txt"))
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_many_metadata.rds"))

glmm_list <- list()
emm_df <- data.frame()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Count ~ Time_bin * Age + (1 | data.ID + Study), data = df, family = gaussian())
  glmm_list[[ph]] <- model
  
  res_df <- coefficients(summary(model))$cond |> as.data.frame()
  res_df$Phase <- ph
  res_df$Parameter <- rownames(res_df)
  emm_df <- rbind(emm_df, res_df)
}
emm_df$p.value.adjusted <- emm_df$`Pr(>|z|)` * unique(table(emm_df$Parameter))
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
sink(paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_id.txt"))
print(emm_df)
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_id.rds"))




#######################
script_prefix <- "s2_4a"

file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_phase_duration_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))


file_name <- "mean_phase_count_within_epoch"
sigma_duration_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  df$Time_bin <- as.factor(df$Time_bin)
  
  model <- glmmTMB(Ratio ~ Time_bin * Type + (1 | data.ID), data = df, dispformula = ~ Time_bin)
  results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
  emm <- emmeans(model, ~ Type | Time_bin)
  emm_res <- as.data.frame(pairs(emm, adjust = "none"))
  emm_res$Phase <- ph
  emm_df <- rbind(emm_df, emm_res)
}

emm_df$p.value.adjusted <- p.adjust(emm_df$p.value, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



file_name <- "N2_mean_phase_proportion_with_metadata"
NR_sigma_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio <- NR_sigma_ratio
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

glmm_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID + Study + Sex + Channel), data = df, family = gaussian())
  glmm_list[[ph]] <- model
}
sink(paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_many_metadata.txt"))
print(emm_df)
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_many_metadata.rds"))

glmm_list <- list()
emm_df <- data.frame()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Duration ~ Time_bin * Age + (1 | data.ID + Study), data = df, family = gaussian())
  glmm_list[[ph]] <- model
  
  res_df <- coefficients(summary(model))$cond |> as.data.frame()
  res_df$Phase <- ph
  res_df$Parameter <- rownames(res_df)
  emm_df <- rbind(emm_df, res_df)
}
emm_df$p.value.adjusted <- emm_df$`Pr(>|z|)` * unique(table(emm_df$Parameter))
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
sink(paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_id.txt"))
print(emm_df)
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_duration_glmm_id.rds"))


glmm_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Count ~ Time_bin * Age + (1 | data.ID + Study + Sex + Channel), data = df, family = gaussian())
  glmm_list[[ph]] <- model
}
sink(paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_many_metadata.txt"))
print(emm_df)
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_many_metadata.rds"))

glmm_list <- list()
emm_df <- data.frame()
for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Count ~ Time_bin * Age + (1 | data.ID + Study), data = df, family = gaussian())
  glmm_list[[ph]] <- model
  
  res_df <- coefficients(summary(model))$cond |> as.data.frame()
  res_df$Phase <- ph
  res_df$Parameter <- rownames(res_df)
  emm_df <- rbind(emm_df, res_df)
}
emm_df$p.value.adjusted <- emm_df$`Pr(>|z|)` * unique(table(emm_df$Parameter))
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
sink(paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_id.txt"))
print(emm_df)
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_count_glmm_id.rds"))




#######################
script_prefix <- "s2_4b"

file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio_ori <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio_ori$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_ori$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio$Phase)) {
  for (type in unique(sigma_duration_ratio_ori$Type)) {
    df <- sigma_duration_ratio_ori %>% filter(Phase == ph, Type == type)
    df$Time_bin <- as.factor(df$Time_bin)
    df$Ratio <- df$Ratio - 1 # baseline: 1 
    model <- glmmTMB(Ratio ~ 0 + Time_bin + (1 | data.ID), data = df, dispformula = ~ Time_bin)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm_res <- as.data.frame(coefficients(summary(model))$cond)
    emm_res$Phase <- ph
    emm_res$Type <- type
    emm_df <- rbind(emm_df, emm_res)
  }
}

emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, ".txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, ".rds"))



# regression
file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio_ori <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio_ori$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_ori$Phase, 1:4)]
sigma_duration_ratio_ori$Ratio <- sigma_duration_ratio_ori$Ratio * sigma_duration_ratio_ori$baseline

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio_ori$Phase)) {
  for (type in unique(sigma_duration_ratio_ori$Type)) {
    df <- sigma_duration_ratio_ori %>% filter(Phase == ph, Type == type)
    
    model <- glmmTMB(Ratio ~ Time_bin + (1 | data.ID), data = df)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm_res <- as.data.frame(coefficients(summary(model))$cond)[-1,]
    emm_res$Phase <- ph
    emm_res$Type <- type
    emm_df <- rbind(emm_df, emm_res)
  }
}

emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, "_time_regression.txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_time_regression.rds"))

# regression
file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio_ori <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio_ori$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_ori$Phase, 1:4)]
sigma_duration_ratio_ori$Ratio <- sigma_duration_ratio_ori$Ratio * sigma_duration_ratio_ori$baseline

sigma_duration_ratio_ori <- subset(sigma_duration_ratio_ori, Time_bin %in% 2:6)

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio_ori$Phase)) {
  for (type in unique(sigma_duration_ratio_ori$Type)) {
    df <- sigma_duration_ratio_ori %>% filter(Phase == ph, Type == type)
    
    model <- glmmTMB(Ratio ~ Time_bin + (1 | data.ID), data = df)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm_res <- as.data.frame(coefficients(summary(model))$cond)[-1,]
    emm_res$Phase <- ph
    emm_res$Type <- type
    emm_df <- rbind(emm_df, emm_res)
  }
}

emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, "_time_regression_2_to_6_time_bin.txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_time_regression_2_to_6_time_bin.rds"))





file_name <- "N2_mean_phase_proportion_with_metadata"
NR_sigma_ratio <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio <- NR_sigma_ratio
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

sigma_duration_ratio <- subset(sigma_duration_ratio, Time_bin %in% 2:6)

glmm_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | data.ID), data = df, family = gaussian())
  glmm_list[[ph]] <- model
}
sink(paste0("data/stat/", script_prefix, "_", file_name, "_ratio_glmm_2_to_6_time_bin.txt"))
cat("\n\nRise\n\n"); print(summary(glmm_list[["Rise"]])); cat("\n\n")
cat("Peak\n\n"); print(summary(glmm_list[["Peak"]])); cat("\n\n")
cat("Fall\n\n"); print(summary(glmm_list[["Fall"]])); cat("\n\n")
cat("Trough\n\n"); print(summary(glmm_list[["Trough"]])); cat("\n\n")
sink()
saveRDS(glmm_list, paste0("data/stat/", script_prefix, "_", file_name, "_ratio_glmm_metadata_2_to_6_time_bin.rds"))



#######################

script_prefix <- "s2_4d"

# regression
file_name <- "mean_phase_proportion_within_epoch"
sigma_duration_ratio_ori <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

sigma_duration_ratio_ori$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_ori$Phase, 1:4)]

emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio_ori$Phase)) {
  for (type in unique(sigma_duration_ratio_ori$Type)) {
    df <- sigma_duration_ratio_ori %>% filter(Phase == ph, Type == type, Time_bin %in% 1:7)
    
    model <- glmmTMB(Ratio ~ Time_bin + (1 | data.ID), data = df)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm_res <- as.data.frame(coefficients(summary(model))$cond)[-1,]
    emm_res$Phase <- ph
    emm_res$Type <- type
    emm_df <- rbind(emm_df, emm_res)
  }
}

emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, "_time_regression.txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_time_regression.rds"))


emm_df <- data.frame()
results <- list()
for (ph in unique(sigma_duration_ratio_ori$Phase)) {
  for (type in unique(sigma_duration_ratio_ori$Type)) {
    df <- sigma_duration_ratio_ori %>% filter(Phase == ph, Type == type, Time_bin %in% 2:6)
    
    model <- glmmTMB(Ratio ~ Time_bin + (1 | data.ID), data = df)
    results[[paste0("Phase_", ph, "_glmm")]] <- summary(model)
    emm_res <- as.data.frame(coefficients(summary(model))$cond)[-1,]
    emm_res$Phase <- ph
    emm_res$Type <- type
    emm_df <- rbind(emm_df, emm_res)
  }
}

emm_df$p.value.adjusted <- p.adjust(emm_df$`Pr(>|z|)`, method = "bonf")
emm_df$sig.lvl <- ifelse(emm_df$p.value.adjusted < 0.05, ifelse(emm_df$p.value.adjusted < 0.01, ifelse(emm_df$p.value.adjusted < 0.001, "***", "**"), "*"), "")
results$EMM_post_hoc <- emm_df
sink(paste0("data/stat/", script_prefix, "_", file_name, "_time_regression_2_to_6_time_bin.txt")); print(emm_df); sink()
saveRDS(results, paste0("data/stat/", script_prefix, "_", file_name, "_time_regression_2_to_6_time_bin.rds"))


#######################
script_prefix <- "s2_5b"

file_name <- "GLMM_summary_simulated_with_TFA"
out_df_stat <- read.csv(paste0("data/stat/", script_prefix, "_", file_name, ".csv"))

t_df <- subset(out_df_stat, imp_group == "Trough")

g_age <- glmmTMB(Peak_age ~ Original_age, t_df)
summary(g_age)
g_time <- glmmTMB(Peak_time ~ Original_time, t_df)
summary(g_time)
g_intxn <- glmmTMB(Peak_mix ~ Original_mix, t_df)
summary(g_intxn)


p_df <- subset(out_df_stat, imp_group == "Peak")

g_age <- glmmTMB(Trough_age ~ Original_age, p_df)
summary(g_age)
g_time <- glmmTMB(Trough_time ~ Original_time, p_df)
summary(g_time)
g_intxn <- glmmTMB(Trough_mix ~ Original_mix, p_df)
summary(g_intxn)

