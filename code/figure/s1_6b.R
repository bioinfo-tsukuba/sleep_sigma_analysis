library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]


sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- ifelse(sigma_duration_ratio$Type == "Observed", "Observed", "RSS")
sigma_duration_ratio_low <- read.csv(paste0("data/figure/s1_6_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio_low$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_low$Phase, 1:4)]
sigma_duration_ratio_low$Phase <- factor(sigma_duration_ratio_low$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio_low$Type <- ifelse(sigma_duration_ratio_low$Type == "Observed", "Observed", "LSS")
sigma_duration_ratio <- rbind(sigma_duration_ratio, sigma_duration_ratio_low[sigma_duration_ratio_low$Type != "Observed", ])
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

sigma_duration <- read.csv(paste0("data/figure/s1_6_mean_phase_proportion_within_epoch_and_next_state.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_phase_proportion_within_epoch.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],115,117)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g5 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.45, 1.65)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 1.95, 2.05), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.1, 2.3, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.3,2.1)) +
  ylab(expression(atop("Mean motif proportion", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))

stat_df <- read.table("data/stat/s1_6_mean_phase_proportion_within_epoch_and_next_state.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],82,83)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g6 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Ratio, color = Next)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_text(aes(x - 0.5, 0.06, label = Star), stat_df,
            size = 4, color = "black") +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 0.1, 0.025), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif proportion", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))




sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- ifelse(sigma_duration_ratio$Type == "Observed", "Observed", "RSS")
sigma_duration_ratio_low <- read.csv(paste0("data/figure/s1_6_mean_duration_within_epoch.csv"))
sigma_duration_ratio_low$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_low$Phase, 1:4)]
sigma_duration_ratio_low$Phase <- factor(sigma_duration_ratio_low$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio_low$Type <- ifelse(sigma_duration_ratio_low$Type == "Observed", "Observed", "LSS")
sigma_duration_ratio <- rbind(sigma_duration_ratio, sigma_duration_ratio_low[sigma_duration_ratio_low$Type != "Observed", ])
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_duration_within_epoch.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],115,118)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g1 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.35, 1.55)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 1.7, 1.8), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif-bout duration", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))



sigma_duration <- read.csv(paste0("data/figure/s1_6_mean_duration_within_epoch_and_next_state.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

stat_df <- read.table("data/stat/s1_6_mean_duration_within_epoch_and_next_state.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],79,83)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g2 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Duration, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x - 0.5, 12, label = Star), stat_df,
            size = 4, color = "black") +
  geom_line(linewidth = 1) + 
  geom_errorbar(aes(ymin = Duration - sd, ymax = Duration + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  ylab(expression(atop("Mean motif-bout duration", "(mean" %+-% "sd; sec)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())



sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_count_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- ifelse(sigma_duration_ratio$Type == "Observed", "Observed", "RSS")
sigma_duration_ratio_low <- read.csv(paste0("data/figure/s1_6_mean_count_within_epoch.csv"))
sigma_duration_ratio_low$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_low$Phase, 1:4)]
sigma_duration_ratio_low$Phase <- factor(sigma_duration_ratio_low$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio_low$Type <- ifelse(sigma_duration_ratio_low$Type == "Observed", "Observed", "LSS")
sigma_duration_ratio <- rbind(sigma_duration_ratio, sigma_duration_ratio_low[sigma_duration_ratio_low$Type != "Observed", ])
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_count_within_epoch.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],115,118)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


g3 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.45, 1.8)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd))), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 2.45, 2.6), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.2, 3, 0.4), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif bout # / min", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))


sigma_count <- read.csv(paste0("data/figure/s1_6_mean_count_within_epoch_and_next_state.csv"))
sigma_count$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_count$Phase, 1:4)]
sigma_count$Phase <- factor(sigma_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

stat_df <- read.table("data/stat/s1_6_mean_count_within_epoch_and_next_state.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],79,83)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g4 <- ggplot(sigma_count, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Count, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x - 0.5, 2, label = Star), stat_df,
            size = 4, color = "black") +
  geom_line(linewidth = 1) + 
  geom_errorbar(aes(ymin = Count - sd, ymax = Count + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  ylab(expression(atop("Mean motif bout # / min", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())




p1 <- (g5 / g2 / g4 / g6) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_phase_proportion.png"), plot = p1, width = 11, height = 10)



p2 <- (g1 / g3) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_phase_durations.png"), plot = p2,  width = 11, height = 5)






sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- ifelse(sigma_duration_ratio$Type == "Observed", "Observed", "RSS")
sigma_duration_ratio_low <- read.csv(paste0("data/figure/s1_6_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio_low$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_low$Phase, 1:4)]
sigma_duration_ratio_low$Phase <- factor(sigma_duration_ratio_low$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio_low$Type <- ifelse(sigma_duration_ratio_low$Type == "Observed", "Observed", "LSS")
sigma_duration_ratio <- rbind(sigma_duration_ratio, sigma_duration_ratio_low[sigma_duration_ratio_low$Type != "Observed", ])
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

sigma_duration <- read.csv(paste0("data/figure/s1_6_mean_phase_proportion_within_epoch_and_next_state.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_phase_proportion_within_epoch.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],115,117)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g5 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.45, 1.75)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 1.95, 2.05), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.1, 2.3, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.3,2.1)) +
  ylab(expression(atop("Mean motif proportion", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))

stat_df <- read.table("data/stat/s1_6_mean_phase_proportion_within_epoch_and_next_state.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],82,83)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g6 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Ratio, color = Next)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_text(aes(x - 0.5, 0.06, label = Star), stat_df,
            size = 4, color = "black") +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 0.1, 0.025), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif proportion", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))




sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_no_zero_fill.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- ifelse(sigma_duration_ratio$Type == "Observed", "Observed", "RSS")
sigma_duration_ratio_low <- read.csv(paste0("data/figure/s1_6_mean_duration_within_epoch_no_zero_fill.csv"))
sigma_duration_ratio_low$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_low$Phase, 1:4)]
sigma_duration_ratio_low$Phase <- factor(sigma_duration_ratio_low$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio_low$Type <- ifelse(sigma_duration_ratio_low$Type == "Observed", "Observed", "LSS")
sigma_duration_ratio <- rbind(sigma_duration_ratio, sigma_duration_ratio_low[sigma_duration_ratio_low$Type != "Observed", ])
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_duration_within_epoch_no_zero_fill.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],115,118)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g1 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.35, 1.55)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 1.7, 1.8), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif-bout duration", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))



sigma_duration <- read.csv(paste0("data/figure/s1_6_mean_duration_within_epoch_and_next_state_no_zero_fill.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

stat_df <- read.table("data/stat/s1_6_mean_duration_within_epoch_and_next_state_no_zero_fill.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],79,83)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g2 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Duration, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x - 0.5, 12, label = Star), stat_df,
            size = 4, color = "black") +
  geom_line(linewidth = 1) + 
  geom_errorbar(aes(ymin = Duration - sd, ymax = Duration + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  ylab(expression(atop("Mean motif-bout duration", "(mean" %+-% "sd; sec)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())



sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_count_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- ifelse(sigma_duration_ratio$Type == "Observed", "Observed", "RSS")
sigma_duration_ratio_low <- read.csv(paste0("data/figure/s1_6_mean_count_within_epoch.csv"))
sigma_duration_ratio_low$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio_low$Phase, 1:4)]
sigma_duration_ratio_low$Phase <- factor(sigma_duration_ratio_low$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio_low$Type <- ifelse(sigma_duration_ratio_low$Type == "Observed", "Observed", "LSS")
sigma_duration_ratio <- rbind(sigma_duration_ratio, sigma_duration_ratio_low[sigma_duration_ratio_low$Type != "Observed", ])
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_count_within_epoch.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],115,118)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))


g3 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.45, 1.8)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd))), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 2.45, 2.6), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.2, 3, 0.4), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif bout # / min", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))


sigma_count <- read.csv(paste0("data/figure/s1_6_mean_count_within_epoch_and_next_state.csv"))
sigma_count$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_count$Phase, 1:4)]
sigma_count$Phase <- factor(sigma_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

stat_df <- read.table("data/stat/s1_6_mean_count_within_epoch_and_next_state.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],79,83)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g4 <- ggplot(sigma_count, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Count, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x - 0.5, 2, label = Star), stat_df,
            size = 4, color = "black") +
  geom_line(linewidth = 1) + 
  geom_errorbar(aes(ymin = Count - sd, ymax = Count + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  ylab(expression(atop("Mean motif bout # / min", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())




p3 <- (g5 / g2 / g4 / g6) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_3_phase_proportion_no_zero_fill_correction.png"), plot = p3, width = 11, height = 10)



p4 <- (g1 / g3) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_4_phase_durations_no_zero_fill_correction.png"), plot = p4,  width = 11, height = 5)





sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_not_density.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- gsub("Simulated", "RSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- gsub("RSS low", "LSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

sigma_duration <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_next_state_not_density.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_phase_proportion_within_epoch_not_density.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),2),
                      x = rep(1:7,8), Star = gsub(" ", "", substr(stat_df[,1],115,117)),
                      Group = rep(c("Obs. vs RSS", "Obs. vs LSS"), each = 28))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g5 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.6, ifelse(Type == "LSS", 1.45, 1.75)), color = Type, 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x - 0.5, ifelse(grepl("LSS", Group), 1.95, 2.05), label = Star, color = Group), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.1, 2.3, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.3,2.1)) +
  ylab(expression(atop("Mean motif proportion", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3, "red", "blue"), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0,6,6), linewidth = c(1,1,1,0,0), label = "*")))

stat_df <- read.table("data/stat/s1_6b_mean_phase_proportion_within_epoch_next_state_not_density.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],79,83)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g6 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Ratio, color = Next)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_text(aes(x - 0.5, 0.4, label = Star), stat_df,
            size = 4, color = "black") +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 0.6, 0.1), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif proportion", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))


p3 <- (g5 / g6) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_5_phase_proportion.png"), plot = p3, width = 11, height = 5)





sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_no_zero_fill_10_cut.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- ifelse(sigma_duration_ratio$Type == "Observed", "Observed", "Simulated")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s1_6b_mean_duration_within_epoch_no_zero_fill_10_cut.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 7),
                      x = rep(1:7,4), Star = gsub(" ", "", substr(stat_df[,1],112,118)))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

g1 <- ggplot(sigma_duration_ratio, aes(x, Ratio)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x - 0.5, 1.25, label = Star), stat_df) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.1, 2, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.38,1.3)) +
  ylab(expression(atop("Mean motif-bout duration", "(% to middle; mean" %+-% "sd)"))) +
  scale_color_manual(values = c(col3[-3]), name = "") +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank()) + facet_wrap(~Phase, nrow = 1)