library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]


sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_and_next_state.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")

g5 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=3.5,y=c(1.3,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.375, 1.65), 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = 7 - 0.5, 
                       y = 1.85, Type = "Observed",
                       label = c("***","***","***","***"),
                       Phase = factor(c("Rise","Peak","Fall","Trough"), 
                                      levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_duration_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_duration_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.1, 2, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.3,1.9)) +
  ylab(expression(atop("Mean motif proportion", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 9)", "Simulated\n(10 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())


g6 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Ratio, color = Next)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(6, 7) - 0.5, 
                       y = c(0.06), Type = "Observed",
                       label = c("*"),
                       Phase = factor(c("Rise", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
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
sigma_duration <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_and_next_state.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

sigma_count_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_count_within_epoch.csv"))
sigma_count_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_count_ratio$Phase, 1:4)]
sigma_count_ratio$Phase <- factor(sigma_count_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_count <- read.csv(paste0("data/figure/", script_prefix, "_mean_count_within_epoch_and_next_state.csv"))
sigma_count$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_count$Phase, 1:4)]
sigma_count$Phase <- factor(sigma_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))



g1 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=3.5,y=c(1.3,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.3, 1.5), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(1,6,7,7,7,7) - 0.5, 
                       y = 1.7, Type = "Observed",
                       label = c("*","*", "**", "***", "***", "***"),
                       Phase = factor(c("Rise", "Rise", "Rise", "Peak", "Fall", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_duration_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_duration_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif-bout duration", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 9)", "Simulated\n(10 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())


g2 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Duration, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(6,7) - 0.5, 
                       y = c(10,10), Type = "Observed",
                       label = c("*", "*"),
                       Phase = factor(c("Rise", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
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


g3 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=3.5,y=c(1.5,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.5, 1.75), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd))), 
             subset(sigma_count_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(1,7,6,1,7) - 0.5, 
                       y = 2.3, Type = "Observed",
                       label = c("*", "***", "***", "***", "***"),
                       Phase = factor(c("Rise", "Rise", "Fall", "Trough", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_count_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_count_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.2, 3, 0.4), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif bout # / min", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 9)", "Simulated\n(10 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())


g4 <- ggplot(sigma_count, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Count, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = 3.5, 
                       y = 2.5, Type = "Observed",
                       label = "n.s.",
                       Phase = factor(c("Rise", "Peak", "Fall", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(linewidth = 1) + 
  geom_errorbar(aes(ymin = Count - sd, ymax = Count + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  ylab(expression(atop("Mean motif bout # / min", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))



p1 <- (g5 / g2 / g4 / g6) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_phase_proportion.png"), plot = p1, width = 11, height = 10)



p2 <- (g1 / g3) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_phase_durations.png"), plot = p2,  width = 11, height = 5)



knee_df <- read.csv(paste0("data/figure/", script_prefix, "_time_bin_stat.csv"))

g1 <- ggplot(knee_df, aes(Bin_num, mean, ymin = mean - sd, ymax = mean + sd)) + geom_line() + geom_errorbar(width = 0.05) +
  theme_minimal(base_size = 12) + xlab("Time bin #") + scale_x_continuous(breaks = seq(2,100,2)) +
  ylab(expression(atop("% of SPF-state missing", "(mean" %+-% "sd; n = 9)"))) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1))
g2 <- ggplot(knee_df, aes(Bin_num, EO)) + geom_line() +
  theme_minimal(base_size = 12) + xlab("Time bin #") + scale_x_continuous(breaks = seq(2,100,2)) +
  ylab(expression(atop("Mean effective observation", "(bin # * (1 - % missing))")))
g3 <- ggplot(knee_df, aes(Bin_num, knee)) + geom_line() + 
  geom_point(data = subset(knee_df, Bin_num == 7), color = "red", size = 2) +
  theme_minimal(base_size = 12) + xlab("Time bin #") + scale_x_continuous(breaks = seq(2,100,2)) +
  ylab("Kneedle score of the\neffective observation")

p3 <- (g1 | g2 | g3) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_3_time_bin_kneedle.png"), plot = p3, width = 11, height = 2.5)







sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch_and_next_state.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")

g5 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.375, 1.65), 
                 label = paste0(sprintf("%.2f", Baseline_mean * 100), " %+-% ", sprintf("%.2f", Baseline_sd * 100), "~\"%\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(6,7,6,7,6,7,3,6,7) - 0.5, 
                       y = 1.85, Type = "Observed",
                       label = c("**", "***", "*", "***", "**", "***", "**", "*", "***"),
                       Phase = factor(rep(c("Rise","Peak","Fall","Trough"), c(2,2,2,3)), 
                                      levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_duration_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_duration_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.1, 2, 0.3), labels = scales::label_percent(accuracy = 1), limits = c(0.3,1.9)) +
  ylab(expression(atop("Mean motif proportion", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 9)", "Simulated\n(10 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())


g6 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Ratio, color = Next)) + 
  geom_line(linewidth = 1) + 
  theme_minimal(base_size = 12) +
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(6, 7) - 0.5, 
                       y = c(0.06), Type = "Observed",
                       label = c("*"),
                       Phase = factor(c("Rise", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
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
sigma_duration <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_and_next_state_no_zero_fill.csv"))
sigma_duration$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration$Phase, 1:4)]
sigma_duration$Phase <- factor(sigma_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

sigma_count_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_count_within_epoch.csv"))
sigma_count_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_count_ratio$Phase, 1:4)]
sigma_count_ratio$Phase <- factor(sigma_count_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_count <- read.csv(paste0("data/figure/", script_prefix, "_mean_count_within_epoch_and_next_state.csv"))
sigma_count$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_count$Phase, 1:4)]
sigma_count$Phase <- factor(sigma_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))



g1 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 0.7, 0.55), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
             subset(sigma_duration_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(6,7,6,7,7,1,7) - 0.5, 
                       y = 1.25, Type = "Observed",
                       label = c("*","**", "***", "***", "***", "***","*"),
                       Phase = factor(c("Rise", "Rise", "Peak", "Peak", "Fall", "Trough","Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_duration_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_duration_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif-bout duration", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 9)", "Simulated\n(10 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())


g2 <- ggplot(sigma_duration, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Duration, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(4) - 0.5, 
                       y = c(19), Type = "Observed",
                       label = c("n.s.")),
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


g3 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
  theme_minimal(base_size = 12) +
  geom_label(aes(3.5, ifelse(Type == "Observed", 1.5, 1.85), 
                 label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd))), 
             subset(sigma_count_ratio, Time_bin == 1), 
             parse = T, show.legend = F, size = 3) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(7,6,1,7) - 0.5, 
                       y = 2.3, Type = "Observed",
                       label = c("***", "***", "***", "***"),
                       Phase = factor(c("Rise", "Fall", "Trough", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(data = subset(sigma_count_ratio, Type != "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type != "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  geom_line(data = subset(sigma_count_ratio, Type == "Observed"), linewidth = 1) + 
  geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_count_ratio, Type == "Observed"),
                width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0.2, 3, 0.4), labels = scales::label_percent(accuracy = 1)) +
  ylab(expression(atop("Mean motif bout # / min", "relative to middle (mean" %+-% "sd)"))) +
  scale_color_manual(values = col3[-3], name = "",
                     labels = c("Observed (n = 9)", "Simulated\n(10 random seed groups)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.title.x = element_blank())


g4 <- ggplot(sigma_count, aes(Time_bin - 0.5 + ifelse(Next == "R", 0.1, -0.1), Count, color = Next)) + 
  theme_minimal(base_size = 12) +
  geom_text(aes(x, y, label = label), 
            data.frame(x = c(5,6,6,7) - 0.5, 
                       y = 2.1, Type = "Observed",
                       label = c("**", "*", "*", "**"),
                       Phase = factor(c("Rise", "Rise", "Peak", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))),
            size = 4, color = "black") +
  geom_line(linewidth = 1) + 
  geom_errorbar(aes(ymin = Count - sd, ymax = Count + sd), width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "NREM sleep bout", limits = c(0, 7)) +
  ylab(expression(atop("Mean motif bout # / min", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = c("#00BA38", "#619CFF"), name = "Subsequent stage",
                     labels = c("REM (n = 9)", "Wake (n = 9)")) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5))



p1 <- (g5 / g2 / g4 / g6) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_4_phase_proportion_no_zero_fill.png"), plot = p1, width = 11, height = 10)



p2 <- (g1 / g3) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_5_phase_durations_no_zero_fill.png"), plot = p2,  width = 11, height = 5)
