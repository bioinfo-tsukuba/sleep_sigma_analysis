library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggtext)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")



sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- gsub("Simulated", "RSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- gsub("RSS low", "LSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))
sigma_duration_ratio$Ratio <- sigma_duration_ratio$Ratio * sigma_duration_ratio$Baseline_mean
sigma_duration_ratio$sd <- sigma_duration_ratio$sd * sigma_duration_ratio$Baseline_mean

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s2_4b_mean_phase_proportion_within_epoch_time_regression_2_to_6_time_bin.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 3),
                      x = rep(1,12), Star = gsub(" ", "", substr(stat_df[,1],99,117)),
                      Effect = round(as.numeric(gsub(" ", "", substr(stat_df[,1],11,24)))*100, 2),
                      Type = rep(c("Observed", "LSS", "RSS"), 4))
stat_df$Star[stat_df$Star == ""] <- "ns"
stat_df$Type <- factor(stat_df$Type, c("Observed", "LSS", "RSS"))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

lab_df <- stat_df %>%
  mutate(
    Type = factor(Type, levels = c("Observed", "LSS", "RSS")),
    Star2 = gsub("\\*", "&#42;", Star),   # <- ここが重要
    txt = sprintf("%.2f (%s)", Effect, Star2),
    txt = case_when(
      Type == "Observed" ~ paste0("<span style='color:", col3[1], ";'>", txt, "</span>"),
      Type == "LSS"      ~ paste0("<span style='color:", col3[2], ";'>", txt, "</span>"),
      Type == "RSS"      ~ paste0("<span style='color:", col3[3], ";'>", txt, "</span>")
    )
  ) %>%
  group_by(Phase) %>%
  summarise(
    label = paste(txt, collapse = "; "),
    .groups = "drop"
  )

g2 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_richtext(aes(0, ifelse(Phase == "Trough", 0.275, 0.375), label = label), lab_df, fill = "white", label.color = NA, hjust = 0, vjust = 1, size = 3) +
  geom_text(aes(0.5, ifelse(Phase == "Trough", 0.3, 0.4), label = label), 
            data.frame(label = "Time effect at 2:6 time bins (unit: %/bin)", 
                       Phase = factor(c("Rise", "Peak", "Fall", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))), size = 3, hjust = 0) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "N2 sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = scales::label_percent(accuracy = 1), limits = c(0.05,0.6)) +
  ylab(expression(atop("Mean motif proportion     ", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = col3, name = "Data type", labels = c("Empirical", "Simulation low", "Simulation stationary")) +
  theme(panel.grid.minor.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0))))

g2 <- wrap_elements(full = g2)





N2_sigma <- read.csv(paste0("data/figure/", script_prefix, "_N2_mean_phase_proportion_with_metadata.csv"))
N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))
N2_sigma$Age_d <- c(seq(17,101,length.out=8)[-1] + seq(17,101,length.out=8)[-8])[cut(N2_sigma$Age, breaks = seq(17,101,length.out=8))] / 2


ggplot(N2_sigma, aes(Time_bin, Ratio, color = Age_d, group = Age_d)) + 
  geom_line(stat = "summary") + facet_wrap(~Phase, scales = "free_y", nrow = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_binned(low = "blue",high = "gray80",breaks = scales::breaks_pretty(n = 7)) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), name = "Mean motif proportion")


model_sum <- read.csv(paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age_effect_size_summary_2_to_6_timebin.csv"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

plot2 <- lapply(unique(model_sum$Phase), function(p) {
  model_sum_sub <- subset(model_sum, Phase == p)
  g2 <- ggplot(subset(model_sum_sub, !grepl("Intercept", Parameter)), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(y = ci.high, label = sig.lvl), position = position_nudge(y = 0.001)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + 
    scale_x_discrete(labels = c("Age", "Time", "Intrxn.")) +
    theme(axis.title.x = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), 
          axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5)) +
    scale_y_continuous(breaks = seq(-0.015, 0.01, 0.005), limits = c(-0.015, 0.012), 
                       labels = scales::label_percent(accuracy = 0.1), name = expression("Mean" %+-% "95% CI")) +
    ggtitle(ifelse(p == "Rise", paste0("Effect on ", p, " %"), paste0("on ", p, " %")))
  
  
  if (p != unique(model_sum$Phase)[1]) {
    g2 <- g2 + theme(axis.title.y = element_blank(), axis.text.y = element_blank())
  }
  g2
})

g4 <- wrap_elements(full = wrap_plots(plot2, nrow = 1))



