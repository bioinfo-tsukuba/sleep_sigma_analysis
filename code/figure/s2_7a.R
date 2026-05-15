library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggtext)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


sp_out_df <- read.csv(paste0("data/figure/", script_prefix, "_spindle_rate_over_age.csv"))
ggplot(sp_out_df, aes(Age, Rate, color = Threshold, group = Threshold)) + 
  geom_smooth(method = "lm", alpha = 0.1) + theme_minimal() + 
  scale_color_viridis_b(option = "H", breaks = seq(0,0.9,0.1), limits = c(0,0.9),
                        labels = c("", paste0("\n",seq(0.1,0.9,0.1)))) + 
  theme(panel.grid.minor = element_blank()) +
  scale_x_continuous(breaks = seq(20,100,10))+  ylab("Regressed spindle rate (#/min)") +
  theme(legend.position = c(1,1), legend.justification = c(1,0.9), legend.title = element_blank())

df <- read.csv(paste0("data/figure/", script_prefix, "_spindle_motif_count_summary.csv"))
df$Motif <- factor(df$Motif, levels = c("Rise", "Peak", "Fall", "Trough"))
df$Spindle <- ifelse(grepl("'", df$Phase), "+", "-")

df %>% dplyr::filter(Spindle == "+") %>%
  ggplot() + 
  geom_bar(aes(Motif, Rate), stat = "identity", position = position_nudge(x = -0.21), width = 0.4, fill = "gray40") +
  geom_errorbar(aes(Motif, ymin = Rate - Rate_sd, ymax = Rate + Rate_sd), position = position_nudge(x = -0.21), width = 0.1) +
  geom_bar(aes(Motif, Rate_cond / 5), stat = "identity", position = position_nudge(x = 0.21), width = 0.4, fill = "gray90") +
  geom_errorbar(aes(Motif, ymin = Rate_cond / 5 - Rate_cond_sd / 5, ymax = Rate_cond / 5 + Rate_cond_sd / 5),
                position = position_nudge(x = 0.21), width = 0.1) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0,0.04),
                     expand = expansion(mult = c(0, 0.05)), breaks = seq(0,0.04,0.01),
                     name = expression(frac(spindle^"+" ~ motif ~ "#", entire ~ N2 ~ time ~ (s))),
                     sec.axis = sec_axis(
                       trans = ~ . * 5, breaks = seq(0,0.2,0.05),
                       labels = scales::label_percent(accuracy = 1),
                       name = expression(frac(spindle^"+" ~ motif ~ "#", each ~ motif ~ "#"))
                     )) +
  theme_classic(base_size = 12) +
  theme(axis.ticks.y.right = element_line(color = "gray80"), axis.line.y.right  = element_line(color = "gray80"))


eeg_df <- read.csv(paste0("data/figure/", script_prefix, "_spindle_eeg_example.csv"))
s_df <- read.csv(paste0("data/figure/", script_prefix, "_spindle_motif_example.csv"))
eeg_df$Motif <- factor(eeg_df$Motif, levels = c("Rise", "Peak", "Fall", "Trough"))
g1 <- ggplot() + theme_classic() +
  geom_line(aes(Time, EEG, color = Motif, group = 1), subset(eeg_df, data.ID == "1_Wei_Healthy_1")) +
  geom_point(aes(Time, c(17,24)), subset(eeg_df, Spindle & data.ID == "1_Wei_Healthy_1"), color = "red") +
  scale_x_continuous(breaks = seq(0,10,2), limits = c(0,10)) + ylab(expression(EEG~(mu * V))) +
  scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
  theme(legend.position = "top") + theme(axis.title.x = element_blank(), axis.ticks.x = element_blank(),
                                         axis.line.x = element_blank(), axis.text.x = element_blank()) +
  guides(color = guide_legend(override.aes = list(linewidth = 1)))
g2 <- ggplot(subset(s_df, data.ID == "1_Wei_Healthy_1"), aes(Time)) + theme_classic() +
  geom_line(aes(y=Sigma), linewidth = 1) + 
  geom_line(aes(y=Smooth), linewidth = 1.5, color = "pink") +
  ylab(expression(sigma~power)) +
  scale_x_continuous(breaks = seq(0,10,2), limits = c(0,10), name = "Time (sec)")

g3 <- ggplot() + theme_classic() +
  geom_line(aes(Time, EEG, color = Motif, group = 1), subset(eeg_df, data.ID == "3_Terzano_Healthy_1")) +
  geom_point(aes(Time, 17), subset(eeg_df, Spindle & data.ID == "3_Terzano_Healthy_1"), color = "red") +
  scale_x_continuous(breaks = seq(0,10,2), limits = c(0,10)) + ylab(expression(EEG~(mu * V))) +
  scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
  theme(legend.position = "top") + theme(axis.title.x = element_blank(), axis.ticks.x = element_blank(),
                                         axis.line.x = element_blank(), axis.text.x = element_blank()) +
  guides(color = guide_legend(override.aes = list(linewidth = 1)))
g4 <- ggplot(subset(s_df, data.ID == "3_Terzano_Healthy_1"), aes(Time)) + theme_classic() +
  geom_line(aes(y=Sigma), linewidth = 1) + 
  geom_line(aes(y=Smooth), color = "pink", linewidth = 1.5) +
  ylab(expression(sigma~power)) +
  scale_x_continuous(breaks = seq(0,10,2), limits = c(0,10), name = "Time (sec)")



(((g1 / g2) + plot_layout(heights = c(1.5,1))) | ((g3 / g4) + plot_layout(heights = c(1.5,1))))


out <- read.csv(paste0("data/figure/", script_prefix, "_spindle_motif_age_time_glmm.csv"))
out$Coefficient <- factor(out$Coefficient, levels = c("Intercept", "Age", "Time", "Interaction"))
out$Motif <- c("Rise", "Peak", "Fall", "Trough")[out$Phase]
out$Motif <- factor(out$Motif, levels = c("Rise", "Peak", "Fall", "Trough"))
out %>% dplyr::filter(Coefficient != "Intercept") %>% 
  ggplot(aes(Coefficient, Pct, color = factor(Sp, c("yes sp", "not sp")))) + geom_point(position = position_dodge(width = 0.7)) + 
  geom_text(aes(y = Pct + SE * 1.96 + 0.015, label = ifelse(sig == "", "", "*"), group = factor(Sp, c("yes sp", "not sp"))), 
            position = position_dodge(width = 0.7), color = "black") +
  geom_errorbar(aes(ymin = Pct - SE * 1.96, ymax = Pct + SE * 1.96), position = position_dodge(width = 0.7), width = 0.5) +
  facet_grid(~Motif) + theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(name = "Effect size (% s.d. of motif prop.)", labels = scales::label_percent(accuracy = 1)) + 
  scale_color_manual(values = c("red", "blue"), name = "Spindle", labels = c("Positive", "Negative"))




NR_sigma_count <- read.csv(paste0("data/figure/", script_prefix, "_spindle_motif_age_time_raw_points.csv"))
subset(NR_sigma_count, grepl(2, Phase) & Time_bin %in% c(1,7)) %>% 
  ggplot(aes(Age * 10 + 50, Ratio)) + geom_point(size = 0.5) + 
  facet_grid(factor(ifelse(Phase == "2", "Negative", "Positive"), c("Positive", "Negative"))~Time_bin, scales = "free") +
  geom_smooth(aes(color = factor(ifelse(Phase == "2", "Negative", "Positive"), c("Positive", "Negative"))), method = "lm") +
  scale_color_manual(values = c("red", "blue")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 0.1), name = "Peak proportion") +
  theme_minimal() + theme(legend.position = "") + xlab("Age")

ggplot(subset(NR_sigma_count, grepl(2, Phase) & Time_bin %in% c(2,6)), 
       aes(Time_bin, Ratio, color = Age, group = data.ID)) + geom_line() + 
  facet_grid(Phase~., scales = "free") +
  scale_y_continuous(labels = scales::label_percent(accuracy = 0.1))


# p2 <- (g2 / 
#          ((((wrap_elements(full = g3) / g4_2) + plot_layout(heights = c(1.2,1))) |
#              ((g6 / g5) + plot_layout(heights = c(1,1.2)))) + plot_layout(widths = c(1,1)))) + 
#   plot_layout(heights = c(1.5,3)) +
#   plot_annotation(tag_levels = "a") &
#   theme(plot.tag = element_text(face = 'bold', size = 20))
# 
# ggsave(paste0("figure/", script_prefix, "_3_proportion_and_consistency_score.png"), p2, width = 11, height = 7.5)

