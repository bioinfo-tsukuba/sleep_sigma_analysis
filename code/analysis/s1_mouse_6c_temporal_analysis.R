library(dplyr)
library(purrr)
library(tibble)
library(glmmTMB)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")

NR_sigma <- read.csv(paste0("data/processed/s1_5c_smooth_sigma_and_predicted_phase.csv"))
NR_sigma <- NR_sigma %>% group_by(data.ID, episode, next.state) %>% summarise(Phase = paste(Phase, collapse = ""))


NR_sigma_ratio <- do.call(rbind, apply(NR_sigma, 1, function(x) {
  r <- rle(strsplit(x["Phase"], "")[[1]])
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
             Phase = r$values, Time = time, data.ID = x["data.ID"], 
             episode = as.numeric(x["episode"]), Next = x["next.state"])
}))

NR_sigma_ratio$Time_bin <- cut(NR_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)


## Proportion analysis, not density
df <- NR_sigma_ratio %>% group_by(Phase, data.ID, Time_bin, episode) %>% summarise(Ratio = sum(Ratio), .groups = "drop")
df_sum <- do.call(rbind, lapply(split(df, paste0(df$data.ID, "_", df$episode, "_", df$Phase)), function(x) {
  n <- x$Time_bin; i <- 7
  if (length(n) == i) {
    x
  } else {
    y <- rbind(x, x[rep(1, i - length(n)), ])
    y$Time_bin[(length(n) + 1) : i] <- c(1 : i)[!((1 : i) %in% n)]
    y$Ratio[(length(n) + 1) : i] <- 0
    y
  }
}))
df_ratio <- df_sum %>% group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio))
df_ratio <- df_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
df_ratio$Type <- "Observed"

df_ratio %>% ggplot(aes(Time_bin, Ratio)) + geom_line(stat = "summary") + facet_grid(~Phase)

ph <- 3
df <- df_ratio %>% dplyr::filter(Phase == ph)
model <- glmmTMB(Ratio ~ Time_bin + (1 | data.ID), data = df)
summary(model)




# sigma power or delta power changes

d <- read.csv("data/processed/s1_3_NR_sigma.csv")

sigma <- d %>% dplyr::filter(next.state != "Unknown") %>%
  group_by(data.ID, episode) %>% pivot_longer(1:10, values_to = "power", names_to = "time") %>%
  group_by(data.ID, episode, next.state) %>% mutate(power = scale(power), n = floor(((1:length(power))-1)/(length(power)/7)) + 1) %>%
  group_by(data.ID, episode, n, next.state) %>% summarise(power = mean(power)) %>%
  group_by(data.ID, n, next.state) %>% summarise(power = mean(power))
sigma %>% ggplot(aes(n, power, group = data.ID, color = next.state)) + geom_line() + facet_wrap(~next.state)
sigma %>% ggplot(aes(next.state, power, group = data.ID)) + geom_line() + facet_grid(~n)
sigma %>% group_by(next.state, n) %>% summarise(sd = sd(power), power = mean(power)) %>%
  ggplot(aes(next.state, power, ymin = power - sd, ymax = power + sd)) + 
  geom_point() + geom_errorbar(width = 0.2) + facet_grid(~n)

test <- sigma
for (i in 1:7) {
  model <- glmmTMB(power ~ next.state + (1 | data.ID), subset(sigma, n == i))
  y <- as.data.frame(coefficients(summary(model))$cond)
  y$Stat <- ifelse((y$`Pr(>|z|)` * 7) < 0.05, "*", "")
  print(i)
  print(y)
}



d <- read.csv("data/processed/s1_3_NR_delta.csv")

sigma <- d %>% dplyr::filter(next.state != "Unknown") %>%
  group_by(data.ID, episode) %>% pivot_longer(1:10, values_to = "power", names_to = "time") %>%
  group_by(data.ID, episode, next.state) %>% mutate(power = scale(power), n = floor(((1:length(power))-1)/(length(power)/7)) + 1) %>%
  group_by(data.ID, episode, n, next.state) %>% summarise(power = mean(power)) %>%
  group_by(data.ID, n, next.state) %>% summarise(power = mean(power))
sigma %>% ggplot(aes(n, power, group = data.ID, color = next.state)) + geom_line() + facet_wrap(~next.state)
sigma %>% ggplot(aes(next.state, power, group = data.ID)) + geom_line() + facet_grid(~n)
sigma %>% group_by(next.state, n) %>% summarise(sd = sd(power), power = mean(power)) %>%
  ggplot(aes(next.state, power, ymin = power - sd, ymax = power + sd)) + 
  geom_point() + geom_errorbar(width = 0.2) + facet_grid(~n)
