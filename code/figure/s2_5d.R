library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggtext)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")



col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")


df_ori <- read.csv(paste0("data/figure/", script_prefix, "_null_effect_test.csv"))
df <- subset(df_ori, Perturbation == "Peak")

ggplot(subset(df, abs(Original_mix+0.003)<0.0005), aes(Original_age, Peak_age_norm, color = Original_mix)) +
  geom_point(size = 1) + geom_smooth(method = "lm", fill = NA) +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H")
ggplot(df, aes(Original_age, Peak_age_norm, color = Original_mix)) +
  geom_point(size = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H")
ggplot(df, aes(Original_time, Peak_time_norm, color = Original_age)) +
  geom_point(size = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H")
ggplot(df, aes(Original_mix, Peak_mix_norm, color = Original_age)) +
  geom_point(size = 1) + geom_smooth(method = "lm") +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H")



ggplot(df, aes(Original_age, Peak_age_norm, color = Original_mix)) +
  geom_point(size = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H")
ggplot(df, aes(Original_time, Peak_time_norm, color = Original_age)) +
  geom_point(size = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H")
ggplot(df, aes(Original_mix, Trough_mix_norm, color = Original_age)) +
  geom_point(size = 1) + geom_smooth(method = "lm") +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H")

g1 <- ggplot(df, aes(Trough_age_norm, Peak_age_norm, color = Original_mix)) +
  geom_point(size = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_viridis_c(option = "H") +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Age effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))

g5 <- ggplot(df, aes(Time_ipsi, Time_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Time effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))

g6 <- ggplot(df, aes(Original_mix, Peak_mix_norm)) +
  geom_point(size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Interaction effect") + 
  theme(plot.title = element_text(size = 12, hjust = 0.5), 
        legend.text = element_text(hjust = 0), legend.position = "")



df_ori <- read.csv(paste0("data/figure/", script_prefix, "_effect_on_contra.csv"))


# Scenario H

g0 <- ggplot() + geom_text(aes(1,1,label="Scenario P"), angle = 90, size = 6) + theme_void()

df <- subset(df_ori, Perturbation == "Peak")
df$Class <- ifelse(abs(df$Age_ipsi) >= 0.25, "Other", ifelse(abs(df$Age_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
df_den <- data.frame(x = c(density(df$Age_contra, from = -1, to = 1)$y * 0.1 - 1,seq(-1,1,length.out=512)), 
                     y = c(seq(-1,1,length.out=512), density(df$Age_ipsi, from = -1, to = 1)$y * 0.1 - 1),
                     group = rep(1:2,each = 512))
g1 <- ggplot(df, aes(Age_ipsi, Age_contra)) +
  geom_polygon(aes(x,y,group = group), df_den, fill = "gray80") +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_path(aes(1,y),data.frame(y=c(-0.2375,0.2375)), arrow = arrow(length = unit(0.25,"lines"), ends="both")) +
  geom_path(aes(x,1),data.frame(x=c(-0.2375,0.2375)), arrow = arrow(length = unit(0.25,"lines"), ends="both")) +
  theme_minimal(base_size = 12) + 
  geom_text(aes(x,y,label=label, hjust = c(1,0)),
            data = data.frame(x=c(1,0.3), y=c(0.375,1), label = c("'\u00B1'~epsilon[~contra]","'\u00B1'~italic(epsilon)[~ipsi]")),parse=T) +
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Age effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))



df$Class <- ifelse(abs(df$Time_ipsi) >= 0.25, "Other", ifelse(abs(df$Time_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
df_den <- data.frame(x = c(density(df$Time_contra, from = -1, to = 1)$y * 0.1 - 1,seq(-1,1,length.out=512)), 
                     y = c(seq(-1,1,length.out=512), density(df$Time_ipsi, from = -1, to = 1)$y * 0.1 - 1),
                     group = rep(1:2,each = 512))
g2 <- ggplot(df, aes(Time_ipsi, Time_contra)) +
  geom_polygon(aes(x,y,group = group), df_den, fill = "gray80") +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)], 
                     labels = c(expression(Estimated~effect~within~both~allowable~errors~italic(epsilon)[~ipsi]~and~italic(epsilon)[~contra]~"   "),
                                expression(Estimated~effect~within~allowable~error~italic(epsilon)[~ipsi]~"   "), "Otherwise")) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Time effect") + theme(legend.position = "top", legend.title = element_blank(),
                                 plot.title = element_text(size = 12, hjust = 0.5)) + 
  guides(color = guide_legend(override.aes = list(size = 1.5)))

df$Class <- ifelse(abs(df$Interaction_ipsi) >= 0.25, "Other", ifelse(abs(df$Interaction_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
df_den <- data.frame(x = c(density(df$Interaction_contra, from = -1, to = 1)$y * 0.1 - 1,seq(-1,1,length.out=512)), 
                     y = c(seq(-1,1,length.out=512), density(df$Interaction_ipsi, from = -1, to = 1)$y * 0.1 - 1),
                     group = rep(1:2,each = 512))
g3 <- ggplot(df, aes(Interaction_ipsi, Interaction_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  geom_polygon(aes(x,y,group = group), df_den, fill = "gray80") +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Interaction effect") + 
  theme(plot.title = element_text(size = 12, hjust = 0.5), 
        legend.text = element_text(hjust = 0), legend.position = "")


p1 <- (g0 | g1 | g2 | g3) + plot_layout(widths = c(1,5,5,5))
p1 <- wrap_elements(full = p1)




# Scenario L

g0 <- ggplot() + geom_text(aes(1,1,label="Scenario T"), angle = 90, size = 6) + theme_void()

df <- subset(df_ori, Perturbation == "Trough")
df$Class <- ifelse(abs(df$Age_ipsi) >= 0.25, "Other", ifelse(abs(df$Age_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
df_den <- data.frame(x = c(density(df$Age_contra, from = -1, to = 1)$y * 0.1 - 1,seq(-1,1,length.out=512)), 
                     y = c(seq(-1,1,length.out=512), density(df$Age_ipsi, from = -1, to = 1)$y * 0.1 - 1),
                     group = rep(1:2,each = 512))
g4 <- ggplot(df, aes(Age_ipsi, Age_contra)) +
  geom_polygon(aes(x,y,group = group), df_den, fill = "gray80") +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Age effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))

df$Class <- ifelse(abs(df$Time_ipsi) >= 0.25, "Other", ifelse(abs(df$Time_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
df_den <- data.frame(x = c(density(df$Time_contra, from = -1, to = 1)$y * 0.1 - 1,seq(-1,1,length.out=512)), 
                     y = c(seq(-1,1,length.out=512), density(df$Time_ipsi, from = -1, to = 1)$y * 0.1 - 1),
                     group = rep(1:2,each = 512))
g5 <- ggplot(df, aes(Time_ipsi, Time_contra)) +
  geom_polygon(aes(x,y,group = group), df_den, fill = "gray80") +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Time effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))

df$Class <- ifelse(abs(df$Interaction_ipsi) >= 0.25, "Other", ifelse(abs(df$Interaction_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
df_den <- data.frame(x = c(density(df$Interaction_contra, from = -1, to = 1)$y * 0.1 - 1,seq(-1,1,length.out=512)), 
                     y = c(seq(-1,1,length.out=512), density(df$Interaction_ipsi, from = -1, to = 1)$y * 0.1 - 1),
                     group = rep(1:2,each = 512))
g6 <- ggplot(df, aes(Interaction_ipsi, Interaction_contra)) +
  geom_polygon(aes(x,y,group = group), df_den, fill = "gray80") +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1,1)) +
  ggtitle("Interaction effect") + 
  theme(plot.title = element_text(size = 12, hjust = 0.5), 
        legend.text = element_text(hjust = 0), legend.position = "")


p2 <- (g0 | g4 | g5 | g6) + plot_layout(widths = c(1,5,5,5))
p2 <- wrap_elements(full = p2)

p3 <- (p1 / p2) + plot_layout(heights = c(1.2,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_proportion_and_perturbation_raw.png"), p3, width = 11, height = 7.5)





sigma_duration_ratio <- read.csv(paste0("data/figure/s2_4b_mean_phase_proportion_within_epoch.csv"))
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
stat_df <- read.table("data/stat/s2_4b_mean_phase_proportion_within_epoch_time_regression.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 3),
                      x = rep(1,12), Star = gsub(" ", "", substr(stat_df[,1],99,117)),
                      Effect = round(as.numeric(gsub(" ", "", substr(stat_df[,1],11,20)))*100, 2),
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
            data.frame(label = "Time effect (unit: %/bin)", 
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


N2_pred_dur <- read.csv(paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age.csv"))
N2_pred_dur$Phase <- factor(N2_pred_dur$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

model_sum <- read.csv(paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age_effect_size_summary.csv"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
model_sum$pct_int <- model_sum$Estimate / rep(model_sum$Estimate[seq(1,16,4)], each = 4)

plot1 <- lapply(unique(N2_pred_dur$Phase), function(p) {
  df <- subset(N2_pred_dur, Phase == p)
  g <- ggplot(df, aes(Time_bin, Age, fill = predicted)) + geom_tile() +
    scale_fill_viridis_c(name = paste0(p, " %     "),
                         labels = scales::label_percent(accuracy = 0.1),
                         breaks = range(df$predicted)) + 
    theme_minimal(base_size = 12) +
    scale_x_continuous(breaks = c(1,7), name = "N2 episode", expand = expansion(mult = c(0,0)), labels = c("On", "Off")) +
    scale_y_continuous(expand = expansion(mult = c(0,0))) +
    ylab("Age (year)") +
    theme(legend.position = "top", axis.title.x = element_blank()) +
    guides(fill = guide_colorbar(barwidth = 2, barheight = 0.4, angle = 90,
                                 title.theme = element_text(size = 8),
                                 label.theme = element_text(size = 8)))
  
  if (p != unique(N2_pred_dur$Phase)[1]) {
    g <- g + theme(axis.title.y = element_blank())
  }
  g
})

plot2 <- lapply(unique(N2_pred_dur$Phase), function(p) {
  model_sum_sub <- subset(model_sum, Phase == p)
  g2 <- ggplot(subset(model_sum_sub, !grepl("Intercept", Parameter)), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(y = 0.003)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + 
    scale_x_discrete(labels = c("Age", "Time", "Intrxn.")) +
    theme(axis.title.x = element_blank(), plot.title = element_text(size = 10, hjust = 0.5), 
          axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5)) +
    scale_y_continuous(breaks = seq(-0.015, 0.01, 0.005), limits = c(-0.015, 0.012), 
                       labels = scales::label_percent(accuracy = 0.1), name = expression("Mean" %+-% "95% CI"),
                       sec.axis = sec_axis(~ . / model_sum_sub$Estimate[1], name = "% intercept",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = seq(-0.015, 0.01, 0.005) / model_sum_sub$Estimate[1])) +
    ggtitle(ifelse(p == "Rise", paste0("Effect on ", p, " %"), paste0("on ", p, " %")))
  
  
  if (p != unique(N2_pred_dur$Phase)[1]) {
    g2 <- g2 + theme(axis.title.y.left = element_blank())
  }
  if (p != unique(N2_pred_dur$Phase)[4]) {
    g2 <- g2 + theme(axis.title.y.right = element_blank())
  }
  g2
})

g3 <- wrap_elements(full = wrap_plots(plot1, nrow = 1))
g4 <- wrap_elements(full = wrap_plots(plot2, nrow = 1))



tost_df <- read.csv(paste0("data/figure/s2_5d_effect_on_contra_probability.csv"))
tost_df$Covariate <- factor(tost_df$Covariate, levels = c("Age", "Time", "Interaction"))

g5 <- tost_df %>% 
  ggplot(aes(Delta, prob, color = Perturbation)) + 
  geom_line(linewidth = 1) + 
  facet_grid(~Covariate) +
  ylab("\nExplainability") +
  theme_minimal(base_size = 10) + 
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), breaks = seq(-0.5,1.5,0.25)) +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1), 
                     breaks = seq(0.05,0.5,0.2), name = expression(Shared~allowable~error~epsilon)) +
  scale_color_manual(values = c("skyblue", "orange"), name = "Condition",
                     labels = c("Scenario P", "Scenario T")) +
  theme(legend.position = "top",legend.title = element_blank(),
        legend.box.margin = margin(b = -10),legend.key.size = unit(0.5, "lines"))


simu_df <- read.csv(paste0("data/figure/s2_5d_effect_on_contra.csv"))
simu_df$Covariate <- factor(simu_df$Covariate, levels = c("Age", "Time", "Interaction"))
g6 <- ggplot(simu_df, aes(Perturbation, Dist, color = Perturbation)) + 
  geom_hline(yintercept = 0, linewidth = 0.25, color = "gray30") +
  geom_violin(scale = "width") + 
  geom_jitter(width = 0.2, size = 0.05) + facet_grid(~Covariate) +
  theme_minimal(base_size = 10) +
  scale_x_discrete(name = "Scenario", labels = c(1,2)) +
  theme(legend.position = "top", legend.title = element_blank(), legend.box.margin = margin(b = -10),
        panel.grid.minor.y = element_blank(),
        legend.key.size = unit(0.5, "lines"), axis.text.x = element_blank(), axis.title.x = element_blank()) +
  scale_color_manual(values = c("skyblue", "orange"), labels = c("Scenario P  ", "Scenario T")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), 
                     name = expression(atop("",Cond.~Delta*italic(E)[contra])),
                     breaks = seq(-0.5,1.5,0.5))


g5 <- wrap_elements(full = g5)
g6 <- wrap_elements(full = g6)


lightning <- data.frame(
  x = c(0.00, 0.05, -0.025, 0.1, 0.05, 0.125) * (-2),
  y = c(0.00, -0.33, -0.66, -1.00, -0.67, -0.33) * 0.5
)
lab_df2 <- data.frame(label = paste0(
  "Scenario P, ",
  "<span style='color:skyblue;'><b>Trough</b></span>: contra; ",
  "<span style='color:orange;'><b>Peak</b></span>: ipsi<br>",
  "Scenario T, ",
  "<span style='color:skyblue;'><b>Trough</b></span>: ipsi; ",
  "<span style='color:orange;'><b>Peak</b></span>: contra"
))


g7 <- ggplot(mapping = aes(x,y)) +
  geom_path(data = data.frame(x=c(1,5,5,7,7,9,9,10,10,15),y=c(1,1,2,2,3,3,2,2,1,1))) +
  geom_polygon(aes(x = x * 6 + 8.5, y = y * 2 + 3.5), lightning, fill = "yellow",color = "black", linewidth = 0.2) +
  geom_path(data = data.frame(x=c(1,5,5,7,7,11,11,12,12,13,13) + 17,y=c(1,1,2,2,3,3,2,2,1,1,1))) +
  geom_path(data = data.frame(x=c(15, 18), y = 2), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_path(data = data.frame(x=c(15, 17) + 16, y = c(2,1.25)), arrow = arrow(length = unit(0.25, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), 
            data.frame(x=59,y=1.85,
                       label="1. Synthesis & ME & GLMM for % motif\n\n"), 
            size = 3) +
  geom_text(aes(label = label), 
            data.frame(x = 59, y = 1.1,
                       label = "'2.'~Delta*italic(E)[motif] == frac(Effect[motif]^sim-Effect[motif]^emp,'|'~Effect[motif]^emp~'|')"), 
            size = 3, parse = T) +
  geom_text(aes(label = label), 
            data.frame(x=46,y=-0.5,
                       label="3. Explainability ="), 
            size = 3) +
  geom_text(aes(label = label), 
            data.frame(x = 59, y = -1.5,
                       label = "'P(|'*Delta*italic(E)[contra]*'|' < epsilon ~ ' given' ~ '|'*Delta*italic(E)[ipsi]*'|' < epsilon*' )'"), 
            size = 3, parse = T) +
  geom_text(aes(label = label), data.frame(x=13,y=4.25,label="Scenario P"), size = 4) +
  geom_polygon(aes(x = x * 6 + 30, y = y * 2 + 4.5), lightning, fill = "yellow",color = "black", linewidth = 0.2) +
  geom_text(aes(label = label), data.frame(x=32,y=4,label="Imposed age, time, and interaction effects"), size = 3, hjust = 0) +
  theme_void() + xlim(0,80) + scale_y_continuous(expand = expansion(mult = c(0,0)), limits = c(-4,5)) +
  
  geom_path(data = data.frame(x=c(1,5,5,7,7,9,9,10,10,15),y=c(1,1,2,2,3,3,2,2,1,1)-4)) +
  geom_polygon(aes(x = x * 6 + 3.5, y = y * 2 + 1.5-4), lightning, fill = "yellow",color = "black", linewidth = 0.2) +
  geom_polygon(aes(x = x * 6 + 13, y = y * 2 + 1.5-4), lightning, fill = "yellow",color = "black", linewidth = 0.2) +
  geom_path(data = data.frame(x=c(1,3,3,5,5,7,7,8,8,9,9,12,12,13) + 17,y=c(1,1,2,2,3,3,2,2,1,1,2,2,3,3)-4)) +
  geom_path(data = data.frame(x=c(15, 18), y = 2-4), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_path(data = data.frame(x=c(15, 17) + 16, y = c(2,2.75)-4), arrow = arrow(length = unit(0.25, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=13,y=3.75-4,label="Scenario T"), size = 4) +
  geom_richtext(aes(58, -3, label = label), lab_df2, fill = NA, label.color = NA, size = 3)



g7 <- wrap_elements(full = g7)


p2 <- (g2 / (((g3 / g4) | ((g7 / g6 / g5) + plot_layout(heights = c(1.1,1,1.25)))) + plot_layout(widths = c(4,2)))) + plot_layout(heights = c(1.5,3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_proportion_and_perturbation.png"), p2, width = 11, height = 7.5)


