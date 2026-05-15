library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
# install.packages("lme4")
library(lme4)
# install.packages("emmeans")
library(emmeans)
# install.packages("glmmTMB")
library(glmmTMB)
# install.packages("ggeffects") # ver 2.3.2
library(ggeffects)



script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))

metadata <- read.csv("data/original/0_human_metadata_ver2.csv")


simu_sigma <- read.csv("data/processed/s2_3_simulated_sigma_v2.csv", row.names = 1)

simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))


infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)
infraslow_df$Next[infraslow_df$Next %in% c("MT", "Unknown")] <- "W"
infraslow_df$Previous[infraslow_df$Previous %in% c("MT", "Unknown")] <- "W"


NR_sigma <- infraslow_df[, -1:-10]
NR_sigma <- NR_sigma %>% group_by(data.ID, Episode) %>% summarise(Phase = paste(Phase, collapse = ""))
NR_sigma <- NR_sigma %>% group_by(data.ID) %>% mutate(n = length(data.ID)) %>% dplyr::filter(n >= 5)

# > length(unique(NR_sigma$data.ID))
# [1] 247


NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

NR_sigma_ratio <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
NR_sigma_ratio <- NR_sigma_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
NR_sigma_ratio$Type <- "Observed"


simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 18), episode = x["Group"])
}))
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
simu_sigma_ratio$Type <- "LSS"
simu_sigma_ratio$data.ID <- as.character(simu_sigma_ratio$data.ID)

simu_sigma_ratio_low <- simu_sigma_ratio

simu_sigma <- read.csv("data/processed/s2_3_simulated_sigma_v2_RSS.csv", row.names = 1)

simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))

simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = ceiling(as.numeric(x["Group"]) / 18), episode = x["Group"])
}))
simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
simu_sigma_ratio <- simu_sigma_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
simu_sigma_ratio$Type <- "RSS"
simu_sigma_ratio$data.ID <- as.character(simu_sigma_ratio$data.ID)


sigma_phase_obs_simu <- rbind(NR_sigma_ratio, simu_sigma_ratio_low, simu_sigma_ratio)
write.csv(sigma_phase_obs_simu, paste0("data/processed/", script_prefix, "_mean_phase_ratio.csv"))

sigma_phase_ratio <- sigma_phase_obs_simu %>%
  group_by(Type, data.ID, Phase) %>%
  mutate(
    baseline = mean(Ratio, na.rm = TRUE),
    Ratio = Ratio / baseline
  ) %>%
  ungroup()

write.csv(sigma_phase_ratio, paste0("data/stat/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))

sigma_phase_ratio_summary <- sigma_phase_ratio %>% group_by(Phase, Type, Time_bin) %>%
  summarise(sd = sd(Ratio), Ratio = mean(Ratio), Baseline_mean = mean(baseline), Baseline_sd = sd(baseline))
write.csv(sigma_phase_ratio_summary, paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))




# sigma_phase_obs_simu <- read.csv(paste0("data/processed/", script_prefix, "_mean_phase_count_duration_ratio.csv"), row.names = 1)
NR_sigma_ratio <- subset(sigma_phase_obs_simu, Type == "Observed")

NR_sigma_ratio$Age <- metadata$Age[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Sex <- metadata$Sex[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Study <- metadata$Author[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Channel <- metadata$Regularized_channels[match(NR_sigma_ratio$data.ID, metadata$Data_ID)]
NR_sigma_ratio$Phase <- factor(c("Rise", "Peak", "Fall", "Trough")[match(NR_sigma_ratio$Phase, 1:4)],
                               levels = c("Rise", "Peak", "Fall", "Trough"))

write.csv(NR_sigma_ratio, paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))
write.csv(NR_sigma_ratio, paste0("data/stat/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))



NR_sigma_ratio <- read.csv(paste0("data/figure/s2_4b_N2_mean_phase_proportion_with_metadata.csv"), row.names = 1)
sigma_duration_ratio <- NR_sigma_ratio
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

age_raw_vals <- seq(20, 100, 5)
age_scaled_vals <- (age_raw_vals - 50) / 10  # -1, 0, 1

pred_list <- list()
model_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | Study), data = df)
  model_list[[ph]] <- model
  pr <- ggpredict(
    model,
    terms = c(
      "Time_bin [1:7]",
      paste0("Age [", paste(age_scaled_vals, collapse = ","), "]")
    )
  )
  pr$Phase <- ph
  pr$Time_bin <- pr$x
  pr$Age_scaled <- as.numeric(as.character(pr$group))
  pr$Age <- pr$Age_scaled * 10 + 50
  pr <- as.data.frame(pr)
  pr$predicted_pct_int <- pr$predicted / coefficients(summary(model))$cond[1,1]
  pred_list[[paste0("Phase_", ph)]] <- pr
}

pred_all <- bind_rows(pred_list)
pred_all <- as.data.frame(pred_all)

write.csv(pred_all, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age.csv"))
saveRDS(model_list, paste0("data/processed/", script_prefix, "_N2_mean_phase_proportion_with_age_model.rds"))

model_list <- readRDS(paste0("data/processed/", script_prefix, "_N2_mean_phase_proportion_with_age_model.rds"))
model_sum <- do.call(rbind, lapply(model_list, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y
}))
model_sum$Phase <- rep(names(model_list), each = 4)
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$p_adj <- pmin(1, model_sum$`Pr(>|z|)` * 4) # 4 types of phases
model_sum$sig.lvl <- ifelse(model_sum$p_adj < 0.05, ifelse(model_sum$p_adj < 0.01, ifelse(model_sum$p_adj < 0.001, "***", "**"), "*"), "")
write.csv(model_sum, paste0("data/figure/", script_prefix, "_N2_predicted_mean_phase_proportion_with_age_effect_size_summary.csv"))




NR_sigma_ratio <- read.csv(paste0("data/figure/s2_4b_N2_mean_phase_proportion_with_metadata.csv"), row.names = 1)
sigma_duration_ratio <- subset(NR_sigma_ratio, Time_bin %in% 2:6)
sigma_duration_ratio$Age <- (sigma_duration_ratio$Age - 50) / 10

model_list <- list()

for (ph in unique(sigma_duration_ratio$Phase)) {
  df <- sigma_duration_ratio %>% filter(Phase == ph)
  model <- glmmTMB(Ratio ~ Time_bin * Age + (1 | data.ID), data = df)
  model_list[[ph]] <- model
}

saveRDS(model_list, paste0("data/processed/s2_4b_N2_mean_phase_proportion_with_age_model_2_to_6_timebin.rds"))

model_list <- readRDS(paste0("data/processed/s2_4b_N2_mean_phase_proportion_with_age_model_2_to_6_timebin.rds"))
model_sum <- do.call(rbind, lapply(model_list, function(x) {
  y <- as.data.frame(coefficients(summary(x))$cond); y$Parameter <- rownames(y); y
}))
model_sum$Phase <- rep(names(model_list), each = 4)
model_sum$ci.low <- model_sum$Estimate - 1.96 * model_sum$`Std. Error`
model_sum$ci.high <- model_sum$Estimate + 1.96 * model_sum$`Std. Error`
model_sum$p_adj <- pmin(1, model_sum$`Pr(>|z|)` * 4) # 4 types of phases
model_sum$sig.lvl <- ifelse(model_sum$p_adj < 0.05, ifelse(model_sum$p_adj < 0.01, ifelse(model_sum$p_adj < 0.001, "***", "**"), "*"), "")
write.csv(model_sum, paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age_effect_size_summary_2_to_6_timebin.csv"))






NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

test <- NR_sigma_ratio
test$Type <- ifelse(test$L > 728, "Long", "Short")
test <- test %>% group_by(Phase, data.ID, Time_bin, episode, Type) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase, Type) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin, Type) %>% summarise(Ratio = mean(Ratio))
test <- test %>% group_by(data.ID, Time_bin, Type) %>% mutate(Ratio = Ratio / sum(Ratio))

test$Age <- (metadata$Age[match(test$data.ID, metadata$Data_ID)] - 50) / 10
test %>% ggplot(aes(Age, Ratio, color = Type)) + geom_point(size = 0.1, alpha = 0.5) +
  geom_smooth(method = "lm") + theme_minimal() +
  facet_grid(Phase ~ Time_bin, scales = "free_y")


out <- data.frame()
for (stage in c("Long", "Short")) {
  for (phase in 1:4) {
    model <- glmmTMB(Ratio ~ Age * Time_bin + (1 | data.ID), subset(test, Type == stage & Phase == phase & Time_bin %in% 2:6))
    y <- as.data.frame(coefficients(summary(model))$cond)
    y$Coefficient <- c("Intercept", "Age", "Time", "Interaction")
    y$Next <- stage
    y$Phase <- c("Rise", "Peak", "Fall", "Trough")[phase]
    out <- rbind(out, y)
  }
}

out$P <- pmin(1, out$`Pr(>|z|)` * 8)
out$Sig <- ifelse(out$P < 0.05, "*", "")
out$CI <- out$`Std. Error` * 1.96
out %>% dplyr::filter(Coefficient != "Intercept") %>% 
  ggplot(aes(Coefficient, Estimate, ymin = Estimate - CI, ymax = Estimate + CI, color = Next)) +
  geom_text(aes(y = Estimate + CI + 0.005, label = Sig), position = position_dodge(width = 0.7)) +
  geom_point(position = position_dodge(width = 0.7)) + geom_errorbar(width = 0.25, position = position_dodge(width = 0.7)) +
  theme_minimal() + facet_grid(~Phase)




NR_sigma <- infraslow_df[, -1:-10]
NR_sigma <- NR_sigma %>% group_by(data.ID, Episode, Next) %>% summarise(Phase = paste(Phase, collapse = ""))
NR_sigma <- NR_sigma %>% group_by(data.ID) %>% mutate(n = length(data.ID)) %>% dplyr::filter(n >= 5)

NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l), Next = x["Next"],
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

test <- NR_sigma_ratio
test$Type <- test$Next
test <- test %>% group_by(Phase, data.ID, Time_bin, episode, Type) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase, Type) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin, Type) %>% summarise(Ratio = mean(Ratio))
test <- test %>% group_by(data.ID, Time_bin, Type) %>% mutate(Ratio = Ratio / sum(Ratio))

test$Age <- (metadata$Age[match(test$data.ID, metadata$Data_ID)] - 50) / 10

test %>% ggplot(aes(Age, Ratio, color = Type)) + #geom_point(size = 0.1, alpha = 0.5) +
  geom_smooth(method = "lm") + theme_minimal() +
  facet_grid(Phase ~ Time_bin, scales = "free_y")

test %>% dplyr::filter(Phase == 4, Time_bin %in% c(1,7), Type %in% c("W", "R")) %>% 
  ggplot(aes(Age, Ratio, color = Type)) + geom_point(size = 1, alpha = 0.5) +
  theme_minimal() +
  facet_grid(Type ~ Time_bin, scales = "free_y")


out <- data.frame()
for (stage in c("W", "N1", "N3", "R")) {
  for (phase in 1:4) {
    model <- glmmTMB(Ratio ~ Age * Time_bin + (1 | data.ID), subset(test, Type == stage & Phase == phase & Time_bin %in% 2:6))
    y <- as.data.frame(coefficients(summary(model))$cond)
    y$Coefficient <- c("Intercept", "Age", "Time", "Interaction")
    y$Next <- stage
    y$Phase <- c("Rise", "Peak", "Fall", "Trough")[phase]
    out <- rbind(out, y)
  }
}

out$P <- pmin(1, out$`Pr(>|z|)` * 16)
out$Sig <- ifelse(out$P < 0.05, "*", "")
out$CI <- out$`Std. Error` * 1.96
out %>% dplyr::filter(Coefficient != "Intercept") %>% 
  ggplot(aes(Coefficient, Estimate, ymin = Estimate - CI, ymax = Estimate + CI, color = Next)) +
  geom_text(aes(y = Estimate + CI + 0.005, label = Sig), position = position_dodge(width = 0.7)) +
  geom_point(position = position_dodge(width = 0.7)) + geom_errorbar(width = 0.1, position = position_dodge(width = 0.7)) +
  theme_minimal() + facet_grid(~Phase)

test$Motif <- c("Rise", "Peak", "Fall", "Trough")[as.numeric(test$Phase)]

write.csv(out, paste0("data/figure/", script_prefix, "_subsequent_stage_motif_age_time_glmm.csv"))
write.csv(test, paste0("data/figure/", script_prefix, "_subsequent_stage_motif_age_time_raw_points.csv"))
