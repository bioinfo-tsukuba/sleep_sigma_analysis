library(dplyr)
library(data.table)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(lme4)
# install.packages("emmeans")
library(emmeans)
library(glmmTMB)
# install.packages("ggeffects")
library(ggeffects)
library(doParallel)
library(foreach)
library(mgcv)
library(mvtnorm)
# install.packages("rBayesianOptimization")
library(rBayesianOptimization)
library(GPfit)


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


model_sum <- read.csv(paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age_effect_size_summary_2_to_6_timebin.csv"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

set.seed(42)
density_mat <- apply(model_sum[,c("Estimate", "Std..Error")], 1, function(x) (rnorm(10000, mean = x[1], sd = x[2])))
colnames(density_mat) <- paste0(rep(c("Rise", "Peak", "Fall", "Trough"), each = 4), "_", rep(c("int", "time", "age", "mix"),2))
density_df <- as.data.frame(density_mat)

ref_df_mean <- as.data.frame(t(apply(density_df, 2, mean)))
ref_df_sd <- as.data.frame(t(apply(density_df, 2, sd)))

model_sum$mean <- as.numeric(ref_df_mean)
model_sum$sd <- as.numeric(ref_df_sd)

tb <- 2:6
ori_points <- read.csv(paste0("data/processed/s2_6a_empirical_raw_points.csv"), row.names = 1)
ori_points <- subset(ori_points, Time_bin %in% tb)
ori_points$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ori_points$Phase, 1:4)]
ori_points$Dim <- paste0(ori_points$Phase, "_", ori_points$Time_bin)
ori_points <- ori_points %>% pivot_wider(id_cols = c(data.ID, Age), names_from = Dim, values_from = Ratio)

ori_points$Age <- (ori_points$Age - 50) / 10



out_df_peak <- BO_hypothesis_v2(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Peak",
                             ori_points = ori_points, model_sum = model_sum,
                             time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_peak, paste0("data/processed/", script_prefix, "_H_peak_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_peak, col_names = c("time_e", "age_e", "mix_e", "intercept"), n = 25)
write.csv(weights, paste0("data/processed/", script_prefix, "_H_peak_BO_weights.csv"))

out_df_trough <- BO_hypothesis_v2(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Trough",
                               ori_points = ori_points, model_sum = model_sum,
                               time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_trough, paste0("data/processed/", script_prefix, "_H_trough_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_trough, col_names = c("time_e", "age_e", "mix_e", "intercept"), n = 25)
write.csv(weights, paste0("data/processed/", script_prefix, "_H_trough_BO_weights.csv"))

out_df_rise <- BO_hypothesis_v2(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Rise",
                             ori_points = ori_points, model_sum = model_sum,
                             time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_rise, paste0("data/processed/", script_prefix, "_H_rise_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_rise, col_names = c("time_e", "age_e", "mix_e", "intercept"), n = 25)
write.csv(weights, paste0("data/processed/", script_prefix, "_H_rise_BO_weights.csv"))

out_df_fall <- BO_hypothesis_v2(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="Fall",
                             ori_points = ori_points, model_sum = model_sum,
                             time_e = c(-1,1), age_e = c(-1,1), mix_e = c(-1,1), intercept = c(-2,2))
saveRDS(out_df_fall, paste0("data/processed/", script_prefix, "_H_fall_BO.rds"))
weights <- get_predicted_covariate_weights(out_df_fall, col_names = c("time_e", "age_e", "mix_e", "intercept"), n = 25)
write.csv(weights, paste0("data/processed/", script_prefix, "_H_fall_BO_weights.csv"))


eps <- 1e-6
res <- data.frame()
tb <- 2:6
n_subj <- 247
col_names <- paste0(rep(c("Rise_", "Peak_", "Fall_", "Trough_"),each=5),rep(tb,4))
for (motif in c("Baseline", "rise", "peak", "fall", "trough")) {
  print(motif)
  i <- 1
  while (i < 6) {
    print(i)
    if (motif == "Baseline") {
      out_df <- get_summary_single_perturbation_v3(prob_trough,prob_peak,prob_mid,slope,offset,ori_points=ori_points)
      i <- 100000
    } else {
      weights <- read.csv(paste0("data/processed/", script_prefix, "_H_", motif, "_BO_weights.csv"), row.names = 1)
      weights <- subset(weights, Rank == 1)
      weights <- weights[order(-weights$mu),]
      out_df <- get_summary_single_perturbation_v3(prob_trough,prob_peak,prob_mid,slope,offset,weights=weights[i,],ori_points=ori_points)
    }
    
    df <- out_df
    
    for (phase in c("Rise", "Peak", "Fall", "Trough")) {
      for (run in 1:100) {
        sim <- subset(df, Run == run & Phase == phase & Time_bin %in% tb)
        model <- glmmTMB(Ratio ~ Time_bin * Age, data = sim)
        y <- as.data.frame(coefficients(summary(model))$cond)
        emp <- model_sum %>% dplyr::filter(Phase == phase)
        sim$Class <- paste0(sim$Phase, "_", sim$Time_bin)
        score <- sqrt(sum(((y$Estimate - emp$mean) / emp$sd)^2) / nrow(y))
        res <- rbind(res, data.frame(Config = i, Sample = run, Constrain = str_to_title(motif), Target = phase, RMSE = score))
      }
    }
    i <- i + 1
  }
}

write.csv(res, paste0("data/processed/", script_prefix, "_RMSE_five_configs.csv"))



res <- read.csv(paste0("data/processed/s2_6b_RMSE_five_configs.csv"))
res_2 <- read.csv(paste0("data/processed/s2_6a_RMSE_bootstrap.csv"))

res_sum_all <- res %>%
  group_by(Constrain, Config, Target) %>%
  summarise(
    mean = mean(RMSE),
    sd = sd(RMSE),
    rank_weight = ifelse(grepl(unique(Target), unique(Constrain)), mean, 1000000),
    .groups = "drop"
  )

res_sum_config <- res_sum_all %>%
  group_by(Constrain) %>%
  mutate(Rank = rank(rank_weight, ties.method = "min")) %>%
  filter(Rank == 1) %>%
  ungroup()

res_sum <- res %>%
  filter(paste0(Constrain, "_", Config) %in%
           paste0(res_sum_config$Constrain, "_", res_sum_config$Config))

bootstrap_ref <- res_2 %>%
  group_by(Target) %>%
  summarise(
    ref_mean = mean(RMSE),
    ref_sd = sd(RMSE),
    .groups = "drop"
  )

combined <- bind_rows(res_sum, res_2) %>%
  left_join(bootstrap_ref, by = "Target")

combined$rel_mean <- combined$ref_mean / combined$RMSE

write.csv(combined, paste0("data/figure/", script_prefix, "_RMSE_comparison.csv"))


combined <- read.csv(paste0("data/figure/", script_prefix, "_RMSE_comparison.csv"), row.names = 1)
combined_sum <- combined %>% group_by(Constrain, Target) %>% summarise(mean = mean(RMSE), sd = sd(RMSE))
write.csv(combined_sum, paste0("data/stat/", script_prefix, "_RMSE_comparison_summary.csv"))


threshold_df <- combined %>%
  dplyr::filter(Constrain == "Bootstrap") %>%
  dplyr::group_by(Target) %>%
  dplyr::summarise(threshold = quantile(RMSE, 0.95), .groups = "drop")

result <- combined %>%
  dplyr::left_join(threshold_df, by = "Target") %>%
  dplyr::group_by(Constrain, Target) %>%
  dplyr::summarise(
    n = dplyr::n(),
    n_within = sum(RMSE <= threshold),
    prop_within = mean(RMSE <= threshold),
    threshold = unique(threshold),
    .groups = "drop"
  )

write.csv(result, paste0("data/stat/", script_prefix, "_RMSE_based_reproducibility_summary.csv"))


res <- list()
tb <- 2:6
n_subj <- 247
col_names <- paste0(rep(c("Rise_", "Peak_", "Fall_", "Trough_"),each=5),rep(tb,4))

for (motif in c("Baseline", "rise", "peak", "fall", "trough")) {
  print(motif)
  
  if (motif == "Baseline") {
    out_df <- get_summary_single_perturbation_v3(prob_trough,prob_peak,prob_mid,slope,offset,ori_points=ori_points)
  } else {
    weights <- read.csv(paste0("data/processed/", script_prefix, "_H_", motif, "_BO_weights.csv"), row.names = 1)
    weights <- subset(weights, Rank == 1)
    weights <- weights[order(-weights$mu),]
    i <- res_sum_config$Config[res_sum_config$Constrain == str_to_title(motif)]
    out_df <- get_summary_single_perturbation_v3(prob_trough,prob_peak,prob_mid,slope,offset,weights=weights[i,],ori_points=ori_points)
  }
  
  res[[motif]] <- out_df
}

saveRDS(res, paste0("data/processed/", script_prefix, "_perturbation_sampling.rds"))



ori_points <- read.csv(paste0("data/processed/s2_6a_empirical_raw_points.csv"), row.names = 1)
ori_points$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(ori_points$Phase, 1:4)]
ori_points$Age <- (ori_points$Age - 50) / 10
ori_points$Type <- "Empirical"
res <- readRDS(paste0("data/processed/", script_prefix, "_perturbation_sampling.rds"))

out_df <- data.frame()
for (i in names(res)[-1]){
  ori_df <- subset(ori_points, Phase == str_to_title(i) & Time_bin %in% 2:6)
  df <- subset(res[[i]], Run == 1 & Phase == str_to_title(i) & Time_bin %in% 2:6)[,colnames(ori_df)]
  df$Type <- str_to_title(i)
  out_df <- rbind(out_df, ori_df, df)
}

write.csv(out_df, paste0("data/figure/", script_prefix, "_raw_points_simulated.csv"))





# make subsampling null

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


# create bootstrap empirical distribution of age, time, and interaction effect on peak and trough proportion


metadata <- read.csv("data/original/0_human_metadata_ver2.csv")

infraslow_df <- read.csv("data/processed/s2_3_N2_sigma_power_phase.csv", row.names = 1)
infraslow_df$Next[infraslow_df$Next %in% c("MT", "Unknown")] <- "W"
infraslow_df$Previous[infraslow_df$Previous %in% c("MT", "Unknown")] <- "W"

NR_sigma_ori <- infraslow_df[, -1:-10]
NR_sigma_ori <- NR_sigma_ori %>% group_by(data.ID, Episode) %>% summarise(Phase = paste(Phase, collapse = ""))
NR_sigma_ori <- NR_sigma_ori %>% group_by(data.ID) %>% mutate(n = length(data.ID)) %>% dplyr::filter(n >= 5)

NR_sigma_ratio_ori <- do.call(rbind, apply(NR_sigma_ori, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio_ori$Time_bin <- cut(NR_sigma_ratio_ori$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

NR_sigma_ratio_ori <- NR_sigma_ratio_ori %>% group_by(Phase, data.ID, Time_bin, episode) %>% 
  summarise(Ratio = sum(Ratio), .groups = "drop") %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup()



res <- data.frame()
for (i in 1:1000) {
  if (i %% 50 == 0) print(i)
  set.seed(i)
  subset_df <- NR_sigma_ratio_ori %>%
    group_by(data.ID) %>%
    group_modify(~{
      episodes <- unique(.x$episode)
      sampled_episodes <- sample(episodes, size = ceiling(0.6 * length(episodes)))
      .x %>% filter(episode %in% sampled_episodes, Time_bin %in% 2:6)
    }) %>%
    ungroup()
  subset_df <- subset_df %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), .groups = "drop")
  subset_df <- subset_df %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
  subset_df$Age <- (metadata$Age[match(subset_df$data.ID, metadata$Data_ID)] - 50) / 10
  
  for (phase in 1:4) {
    sim <- subset(subset_df, Phase == phase)
    model <- glmmTMB(Ratio ~ Time_bin * Age, data = sim)
    y <- as.data.frame(coefficients(summary(model))$cond)
    y$Coefficients <- rownames(y)
    y$Run <- i
    y$Phase <- phase
    res <- rbind(res, y)
  }
}
res$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(res$Phase, 1:4)]
# write.csv(res, paste0("data/processed/", script_prefix, "_effect_subsampling.csv"))


res_qunat <- res %>% group_by(Phase, Coefficients) %>% summarise(Low = quantile(Estimate, 0.025), High = quantile(Estimate, 0.975))

res <- readRDS(paste0("data/processed/s2_6b_perturbation_sampling.rds"))
tb <- 2:6
out <- data.frame()
for (target in c("rise", "peak", "fall", "trough")) {
  print(target)
  for (phase in c("rise", "peak", "fall", "trough")) {
    ref <- subset(res_qunat, Phase == str_to_title(phase))[c(1,3,2,4),]
    for (i in 1:100) {
      sim <- subset(res[[target]], Run == i & Phase == str_to_title(phase) & Time_bin %in% tb)
      model <- glmmTMB(Ratio ~ Time_bin * Age, data = sim)
      y <- as.data.frame(coefficients(summary(model))$cond)
      y$Coefficients <- rownames(y)
      y$Run <- i
      y$Phase <- str_to_title(phase)
      y$Scenario <- str_to_title(target)
      
      y$In <- (y$Estimate > ref$Low) & (y$Estimate < ref$High)
      y$In_joint <- all((y$Estimate > ref$Low) & (y$Estimate < ref$High))
      
      out <- rbind(out, y)
    }
  }
}


# write.csv(out, paste0("data/figure/", script_prefix, "_raw_points_estimated.csv"))

# ggplot(subset(out, In == TRUE), aes(Coefficients, 1 / 95)) + geom_bar(stat = "identity") + facet_grid(Scenario ~ Phase)
# ggplot(subset(out, In_joint == TRUE), aes(Coefficients, 1)) + geom_bar(stat = "identity") + facet_grid(Scenario ~ Phase)


out_cm <- out %>% group_by(Phase, Scenario, Run) %>% summarise(Count = sum(In), Count_joint = sum(In_joint))
out_cm <- out_cm %>% group_by(Phase, Scenario) %>% summarise(Pct = sum(Count) / (95 * 4), Pct_joint = sum(Count_joint) / (95 * 4))
write.csv(out_cm, paste0("data/figure/", script_prefix, "_raw_points_estimated_summary.csv"))

out_cm <- out %>% dplyr::filter(Coefficients != "(Intercept)") %>% group_by(Phase, Scenario, Run) %>% summarise(Count = sum(In), Count_joint = sum(In_joint))
out_cm <- out_cm %>% group_by(Phase, Scenario) %>% summarise(Pct = sum(Count) / (95 * 3), Pct_joint = sum(Count_joint) / (95 * 3))
write.csv(out_cm, paste0("data/figure/", script_prefix, "_raw_points_estimated_summary_without_intercept.csv"))


ggplot(out_cm, aes(Phase, Pct, fill = Phase)) + geom_bar(stat = "identity") + facet_grid(~Scenario)
ggplot(out_cm, aes(Phase, Pct_joint, fill = Phase)) + geom_bar(stat = "identity") + facet_grid(~Scenario)




ggplot(res, aes(Coefficients, Estimate)) + geom_jitter(width = 0.2, size = 0.2) + 
  facet_grid((Coefficients == "(Intercept)") ~ Phase, scales = "free_y")

res <- read.csv(paste0("data/processed/", script_prefix, "_effect_subsampling.csv"))
out <- read.csv(paste0("data/figure/", script_prefix, "_raw_points_estimated.csv"))

d1 <- res[, c("Estimate", "Coefficients", "Phase")]
d1$Type <- "Subsampling"
d2 <- subset(out, Scenario == "Rise")[, c("Estimate", "Coefficients", "Phase")]
d2$Type <- "Simulated"

rbind(d1, d2) %>% dplyr::filter(Coefficients != "(Intercept)") %>%
  ggplot(aes(Coefficients, Estimate, color = Type)) + 
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9), size = 0.2) + 
  facet_grid( ~ Phase, scales = "free_y")



d2 <- subset(out, Scenario == "Fall")[, c("Estimate", "Coefficients", "Phase", "In")]
g2 <- d2 %>% dplyr::filter(Phase == "Fall") %>%
  ggplot(aes(Coefficients, Estimate, color = In)) + 
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9), size = 0.2) + 
  facet_grid((Coefficients == "(Intercept)") ~ Phase, scales = "free_y")

g1 | g2
