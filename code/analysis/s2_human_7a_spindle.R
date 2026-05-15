library(ggplot2)
library(dplyr)
library(tidyr)
# install.packages("glmmTMB")
library(glmmTMB)

# install.packages("signal")
library(signal)


script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")
setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))


metadata <- read.csv("data/original/0_human_metadata_ver2.csv")


n2_df <- read.csv(paste0("data/processed/s2_3_N2_sigma_power_phase.csv"))
d <- read.csv("data/processed/s2_7_spindle_detect_idx1_256.csv")

# sp_df <- data.frame()
# for (i in 1:10) {
#   yn <- paste0("yasa_", i/10)
#   d$val <- d[[yn]]
#   d_sum <- d[, c("data.ID", "episode", "val")] %>% group_by(data.ID) %>% summarise(n = sum(floor(nchar(val) / 8)), l = length(val) / 6)
#   n <- d_sum$n / d_sum$l
#   sp_df <- rbind(sp_df, data.frame(n = n, Method = "yasa", Threshold = i))
# }
# ggplot(sp_df, aes(Threshold, n, color = Method)) + geom_jitter(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.9))

d2 <- d %>%
  mutate(
    episode_num = as.numeric(episode),
    within_episode_idx = ave(episode, data.ID, episode, FUN = seq_along)
  )

sp_out_df <- data.frame()
for (i in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) {
  print(i)
  n2_df2 <- n2_df %>%
    mutate(
      episode_num = as.numeric(Episode),
      within_episode_idx = ave(Episode, data.ID, Episode, FUN = seq_along)
    )
  d2$test <- d2[[paste0("yasa_", i)]]
  n2_df2 <- n2_df2 %>%
    left_join(
      d2 %>% select(data.ID, episode_num, within_episode_idx, test),
      by = c("data.ID", "episode_num", "within_episode_idx")
    ) %>%
    select(-episode_num, -within_episode_idx)
  
  n2_df2$spindle <- sapply(
    n2_df2$test,
    function(x) {
      l <- rep("_",10)
      if (is.na(x) || x == "") return(paste0(l, collapse = ""))
      
      vals <- strsplit(x, ";")[[1]]
      vals <- as.numeric(vals)
      vals <- floor(vals)
      vals <- unique(vals)
      l[vals + 1] <- 1
      paste0(l, collapse = "")
    }
  )
  
  NR_sigma <- n2_df2[, -1:-21]
  sp_out <- NR_sigma %>% mutate(count = floor(nchar(test) / 8)) %>%
    group_by(data.ID, Age, Study) %>% summarise(Rate = sum(count) / (length(count) / 6))
  sp_out$Threshold <- i
  sp_out_df <- rbind(sp_out_df, sp_out)
}

write.csv(sp_out_df, paste0("data/figure/", script_prefix, "_spindle_rate_over_age.csv"))
ggplot(sp_out_df, aes(Age, Rate, color = Threshold, group = Threshold)) + 
  geom_smooth(method = "lm", alpha = 0) + theme_minimal() + 
  scale_color_viridis_b(option = "H", breaks = seq(0,1,0.1)) + theme(panel.grid.minor = element_blank()) +
  scale_x_continuous(breaks = seq(20,100,10))+  ylab("Regressed spindle rate (#/min)")



eeg <- readRDS("data/original/s2_0_human_individuals_rds/1_Wei_Healthy_1.rds")
signal <- eeg$F4 - eeg$C4

y <- as.numeric(as.matrix(t(signal[67:108,]), ncol = 1))
y_ <- my_butter(y, low = 1, high = 30, Fs = 1000)

y_df <- data.frame(Time = seq(0,10,length.out = 10000), EEG = y_[18001:28000])
y_df$Time_bin <- cut(y_df$Time, breaks = seq(0,10,length.out = 11), include.lowest = T, labels = F)
y_df$Motif <- c("Rise", "Peak", "Fall", "Trough")[c(1,2,2,3,3,4,1,1,1,1)[match(y_df$Time_bin, 1:10)]]

spindle_times <- c(2.228000, 7.634000)
spindle_idx <- sapply(spindle_times, function(t) which.min(abs(y_df$Time - t)))
y_df$Spindle <- FALSE
y_df$Spindle[spindle_idx] <- TRUE
y_df$data.ID <- "1_Wei_Healthy_1"
eeg_df <- y_df
s <- n2_df[n2_df$data.ID == "1_Wei_Healthy_1" & n2_df$Episode == 67, ][2:3, ]
s_df <- data.frame(Time = 1:10 - 0.5, 
                   Sigma = c(as.numeric(s[1,10:11]), as.numeric(s[2,2:9])),
                   Smooth = c(as.numeric(s[1,20:21]), as.numeric(s[2,12:19])),
                   Motif = c("Rise", "Peak", "Fall", "Trough")[c(1,2,2,3,3,4,1,1,1,1)],
                   data.ID = "1_Wei_Healthy_1")

s <- n2_df[n2_df$data.ID == "3_Terzano_Healthy_1" & n2_df$Episode == 373, ][10:11, ]
s_df <- rbind(s_df, 
              data.frame(Time = 1:10 - 0.5, 
                         Sigma = c(as.numeric(s[1,4:11]), as.numeric(s[1,12:13])),
                         Smooth = c(as.numeric(s[1,14:21]), as.numeric(s[2,12:13])),
                         Motif = c("Rise", "Peak", "Fall", "Trough")[c(1,1,2,2,3,4,1,2,2,3)],
                         data.ID = "3_Terzano_Healthy_1"))

eeg_2 <- readRDS("data/original/s2_0_human_individuals_rds/3_Terzano_Healthy_1.rds")

signal <- eeg_2$F4_C4

y <- as.numeric(as.matrix(t(signal[373:420,]), ncol = 1))
y_ <- my_butter(y, low = 1, high = 30, Fs = 1000)

y_df <- data.frame(Time = seq(0,10,length.out = 5120), EEG = y_[47105:52224])
y_df$Time_bin <- cut(y_df$Time, breaks = seq(0,10,length.out = 11), include.lowest = T, labels = F)
y_df$Motif <- c("Rise", "Peak", "Fall", "Trough")[c(1,1,2,2,3,4,1,2,2,3)[match(y_df$Time_bin, 1:10)]]

spindle_times <- c(1.589844)
spindle_idx <- sapply(spindle_times, function(t) which.min(abs(y_df$Time - t)))
y_df$Spindle <- FALSE
y_df$Spindle[spindle_idx] <- TRUE
y_df$data.ID <- "3_Terzano_Healthy_1"
eeg_df <- rbind(eeg_df, y_df)

write.csv(eeg_df, paste0("data/figure/", script_prefix, "_spindle_eeg_example.csv"))
write.csv(s_df, paste0("data/figure/", script_prefix, "_spindle_motif_example.csv"))



for (i in 0.4) {
  print(i)
  n2_df2 <- n2_df %>%
    mutate(
      episode_num = as.numeric(Episode),
      within_episode_idx = ave(Episode, data.ID, Episode, FUN = seq_along)
    )
  d2$test <- d2[[paste0("yasa_", i)]]
  n2_df2 <- n2_df2 %>%
    left_join(
      d2 %>% select(data.ID, episode_num, within_episode_idx, test),
      by = c("data.ID", "episode_num", "within_episode_idx")
    ) %>%
    select(-episode_num, -within_episode_idx)
  
  n2_df2$spindle <- sapply(
    n2_df2$test,
    function(x) {
      l <- rep("_",10)
      if (is.na(x) || x == "") return(paste0(l, collapse = ""))
      
      vals <- strsplit(x, ";")[[1]]
      vals <- as.numeric(vals)
      vals <- floor(vals)
      vals <- unique(vals)
      l[vals + 1] <- 1
      paste0(l, collapse = "")
    }
  )
}
NR_sigma <- n2_df2[, -1:-21]
NR_sigma <- NR_sigma %>% group_by(data.ID, Episode) %>% summarise(Phase = paste(Phase, collapse = ""), Spindle = paste(spindle, collapse = ""))
NR_sigma <- NR_sigma %>% group_by(data.ID) %>% mutate(n = length(data.ID)) %>% dplyr::filter(n >= 5)

# > length(unique(NR_sigma$data.ID))
# [1] 247


NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  sp <- strsplit(x["Spindle"], "")[[1]]
  ph <- strsplit(x["Phase"], "")[[1]]
  ph[sp != "_"] <- paste0(strsplit(x["Phase"][[1]], "")[[1]][sp != "_"], "'")
  r <- rle(ph)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Ratio = l / sum(l), Duration = l, L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], episode = x["Episode"])
}))
NR_sigma_ratio <- subset(NR_sigma_ratio, Phase != "_")
NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)

ratio <- table(rep(NR_sigma_ratio$Phase, NR_sigma_ratio$Duration))
# ratio
# 1        1'     2        2'     3        3'    4         4' 
# 552322   26642  395836   57271  557478   16528 1324471   28402 
plot(ratio[seq(2,8,2)] / (ratio[seq(1,8,2)] + ratio[seq(2,8,2)]))
plot(ratio[seq(2,8,2)])

sp_np <- data.frame(Phase = rep(NR_sigma_ratio$Phase, NR_sigma_ratio$Duration),
                    data.ID = rep(NR_sigma_ratio$data.ID, NR_sigma_ratio$Duration))
sp_np_sum <- sp_np %>% group_by(data.ID, Phase) %>% summarise(Count = n())
sp_np_sum$Motif <- c("Rise", "Peak", "Fall", "Trough")[as.numeric(gsub("'", "", sp_np_sum$Phase))]

write.csv(sp_np_sum, paste0("data/figure/", script_prefix, "_spindle_motif_count.csv"))

sp_np_sum <- sp_np_sum %>% group_by(data.ID) %>% mutate(N = sum(Count)) %>% group_by(data.ID, Motif) %>% mutate(n = sum(Count))
sp_np_sum <- sp_np_sum %>% group_by(Phase) %>% 
  summarise(Motif = unique(Motif), Rate = mean(Count / N), Rate_sd = sd(Count / N),
            Rate_cond = mean(Count / n), Rate_cond_sd = sd(Count / n))
write.csv(sp_np_sum, paste0("data/figure/", script_prefix, "_spindle_motif_count_summary.csv"))


NR_sigma_count <- NR_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% 
  summarise(Ratio = sum(Ratio)) %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
NR_sigma_count <- NR_sigma_count %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))

NR_sigma_count$Age <- (metadata$Age[match(NR_sigma_count$data.ID, metadata$Data_ID)] - 50) / 10
NR_sigma_count$Study <- metadata$Author[match(NR_sigma_count$data.ID, metadata$Data_ID)]

out <- data.frame()
for (i in 1:4) {
  x <- subset(NR_sigma_count, Time_bin %in% 2:6 & Phase == i)
  model <- glmmTMB(Ratio ~ Age * Time_bin + (1 | data.ID), x)
  y <- as.data.frame(coefficients(summary(model))$cond)
  y$p <- pmin(1, y$`Pr(>|z|)` * 8)
  y$Coefficient <- c("Intercept", "Age", "Time", "Interaction")
  y$Phase <- i
  y$Sp <- "not sp"
  y$Pct <- y$Estimate / sd(x$Ratio)
  y$SE <- y$`Std. Error` / sd(x$Ratio)
  out <- rbind(out, y)
  
  x <- subset(NR_sigma_count, Time_bin %in% 2:6 & Phase == paste0(i, "'"))
  model <- glmmTMB(Ratio ~ Age * Time_bin + (1 | data.ID), x)
  y <- as.data.frame(coefficients(summary(model))$cond)
  y$p <- pmin(1, y$`Pr(>|z|)` * 8)
  y$Coefficient <- c("Intercept", "Age", "Time", "Interaction")
  y$Phase <- i
  y$Sp <- "yes sp"
  y$Pct <- y$Estimate / sd(x$Ratio)
  y$SE <- y$`Std. Error` / sd(x$Ratio)
  out <- rbind(out, y)
}
out$sig <- ifelse(out$p < 0.05, ifelse(out$p < 0.01, ifelse(out$p < 0.001, "***", "**"), "*"), "")

write.csv(out, paste0("data/figure/", script_prefix, "_spindle_motif_age_time_glmm.csv"))
write.csv(NR_sigma_count, paste0("data/figure/", script_prefix, "_spindle_motif_age_time_raw_points.csv"))



ggplot(subset(NR_sigma_count, grepl(2, Phase)), aes(Age, Ratio, color = Study)) + geom_point() + 
  facet_grid(Phase~Time_bin, scales = "free") +
  scale_y_continuous(labels = scales::label_percent(accuracy = 0.1))


NR_sigma_ratio <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% 
  summarise(Ratio = sum(Ratio), Duration = mean(Duration), Count = length(Phase) / (unique(L) / 60)) %>%
  group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0, Count = 0)) %>% ungroup() %>%
  group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), Duration = mean(Duration, na.rm = T), Count = mean(Count))



