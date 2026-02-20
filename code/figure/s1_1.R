library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

EEG_df <- read.csv(paste0("data/figure/", script_prefix, "_EEG_example.csv"))
dens_summary_df <- read.csv(paste0("data/figure/", script_prefix, "_FFT_summary.csv"))
behavior_summary_df <- read.csv(paste0("data/figure/", script_prefix, "_behavior_summary.csv"))
sleep_event_summary_df <- read.csv(paste0("data/figure/", script_prefix, "_sleep_event_summary.csv"))
episode_metadata <- read.csv(paste0("data/figure/", script_prefix, "_episode_metadata.csv"))

EEG_df$Stage[EEG_df$Stage == "W"] <- "Wake"
EEG_df$Stage[EEG_df$Stage == "NR"] <- "NREM"
EEG_df$Stage[EEG_df$Stage == "R"] <- "REM"

g1 <- ggplot(EEG_df, aes(Time, Signal)) + geom_line(linewidth = 0.2) + facet_wrap(~ Stage) +
  geom_line(data = data.frame(Time = rep(c(0, 2 * 128), 3), 
                              Signal = -350, Stage = rep(c("Wake", "NREM", "REM"), each = 2)),
            linewidth = 1) + theme_classic(base_size = 12) + 
  geom_text(aes(label = "2 sec"), data.frame(Time = 1, Signal = -500, Stage = c("Wake", "NREM", "REM")), 
            hjust = 0) + ylim(-575, 400) + 
  ylab(expression("EEG (" * mu * V * ")")) +
  theme(strip.background = element_rect(color = NA), 
        axis.text.x = element_blank(), axis.ticks.x = element_blank(), 
        axis.title.x = element_blank(), axis.line.x = element_blank())
g2 <- ggplot(subset(EEG_df, Hz < 30), aes(Hz, Spectra)) + geom_line(linewidth = 0.2) + facet_wrap(~ Stage) +
  theme_classic(base_size = 12) + ylab(expression(atop("Spectral power", "(" * mu * V^2 / 0.1~Hz * ")"))) +
  theme(strip.background = element_rect(color = NA, fill = NA), strip.text = element_blank())


dens_summary_df$Stage[dens_summary_df$Stage == "W"] <- "Wake"
dens_summary_df$Stage[dens_summary_df$Stage == "NR"] <- "NREM"
dens_summary_df$Stage[dens_summary_df$Stage == "R"] <- "REM"
g3 <- dens_summary_df %>% group_by(Stage, Hz) %>% 
  summarise(SEM = sd(Density) / sqrt(length(Mouse)), Density = mean(Density)) %>%
  ggplot(aes(Hz, Density, ymin = Density - SEM, ymax = Density + SEM)) +
  geom_ribbon(aes(fill = Stage), alpha = 0.5) +
  geom_line(aes(color = Stage), linewidth = 1) +
  ylab(expression(
    atop("Mean spectral power density", "(mean" %+-% "sem; n = 9)")
  )) + scale_y_continuous(labels = scales::label_percent(accuracy = 0.1)) +
  theme_classic(base_size = 12)

episode_metadata$label[episode_metadata$label == "W"] <- "Wake"
episode_metadata$label[episode_metadata$label == "NR"] <- "NREM"
episode_metadata$label[episode_metadata$label == "R"] <- "REM"

g7 <- ggplot(subset(episode_metadata, Type == "All"), aes(label, Epi_num)) + 
  geom_bar(stat = "summary", fill = "gray95", color = "gray20") +
  geom_errorbar(stat = "summary", width = 0, color = "gray20") +
  theme_classic(base_size = 12) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  ylab(expression(
    atop("# of episode", "(mean" %+-% "sem; n = 9)")
  )) +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 30, hjust = 0.8))
g8 <- episode_metadata %>% filter(Type == "All") %>% pivot_longer(4:5, names_to = "Metric", values_to = "Duration") %>%
  ggplot(aes(label, Duration * 10)) + 
  geom_point(aes(shape = Metric), stat = "summary", size = 2) +
  geom_errorbar(aes(group = Metric), stat = "summary", width = 0, color = "gray20") +
  theme_minimal(base_size = 12) + 
  scale_y_continuous(limits = c(0, 160)) +
  ylab(expression(
    atop("Episode duration", "(mean" %+-% "sem; n = 9; sec)")
  )) +
  scale_shape_discrete(label = c("Mean", "Median"), name = "") +
  theme(axis.title.x = element_blank(), legend.position = "top",
        axis.text.x = element_text(angle = 30, hjust = 0.8))

g9 <- ggplot(subset(episode_metadata, Type == ">= 100 sec"), aes(label, Epi_num)) + 
  geom_bar(stat = "summary", fill = "gray95", color = "gray20") +
  geom_errorbar(stat = "summary", width = 0, color = "gray20") +
  theme_classic(base_size = 12) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  ylab(expression(
    atop("# of " * "\u2265" * " 100 sec epi.", "(mean" %+-% "sem; n = 9)")
  )) +
  theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 30, hjust = 0.8))
g10 <- episode_metadata %>% filter(Type == ">= 100 sec") %>% 
  pivot_longer(4:5, names_to = "Metric", values_to = "Duration") %>%
  ggplot(aes(label, Duration * 10)) + 
  geom_point(aes(shape = Metric), stat = "summary", size = 2) +
  geom_errorbar(aes(group = Metric), stat = "summary", width = 0, color = "gray20") +
  theme_minimal(base_size = 12) + 
  ylab(expression(
    atop("Duration of " * "\u2265" * " 100 sec epi.", "(mean" %+-% "sem; n = 9; sec)")
  )) +
  scale_shape_discrete(label = c("Mean", "Median"), name = "") +
  theme(axis.title.x = element_blank()) + 
  ggforce::facet_row(vars(label == "Wake"), scales = "free", space='free') +
  theme(strip.text = element_blank(), legend.position = "top",
        axis.text.x = element_text(angle = 30, hjust = 0.8))


g4 <- ggplot(sleep_event_summary_df, aes(Time, ymin = 0, ymax = Duration)) +
  geom_errorbar(width = 0, linewidth = 0.2) + facet_grid(Mouse ~ .) +
  scale_y_continuous(trans = "log10", breaks = c(1, 6, 36), labels = c(10, 60, 360)) +
  ylab(expression(
    atop("Individual's NREM + REM duration", "(sec; log scale)")
  )) +
  scale_x_continuous(name = "ZT", limits = c(0, 24), breaks = seq(0, 24, 4), expand = expansion(mult = c(0.02, 0.02))) +
  theme_classic(base_size = 12) + 
  theme(strip.text = element_blank(), strip.background = element_blank())


behavior_summary_df$Stage[behavior_summary_df$Stage == "W"] <- "Wake"
behavior_summary_df$Stage[behavior_summary_df$Stage == "NR"] <- "NREM"
behavior_summary_df$Stage[behavior_summary_df$Stage == "R"] <- "REM"
g5 <- behavior_summary_df %>% group_by(Stage, Time) %>% 
  summarise(SEM = sd(Percent) / sqrt(length(Mouse)), Percent = mean(Percent)) %>%
  ggplot(aes(Time - 0.5, Percent, ymin = Percent - SEM, ymax = Percent + SEM, color = Stage)) +
  geom_errorbar(linewidth = 1, width = 0) +
  geom_line(linewidth = 1) +
  ylab(expression(
    atop(
      "% time spent / 1 h",
      "(mean" %+-% "sem; n = 9)"
    )
  )) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  scale_x_continuous(name = "ZT", limits = c(0, 24), breaks = seq(0, 24, 4), expand = expansion(mult = c(0.02, 0.02))) +
  theme_classic(base_size = 12)

behavior_summary_df$ZT <- ifelse(behavior_summary_df$Time <= 12, "0~12", "12~24")
g6 <- behavior_summary_df %>% group_by(Stage, ZT, Mouse) %>% summarise(Percent = mean(Percent)) %>%
  group_by(Stage, ZT) %>%
  summarise(SEM = sd(Percent) / sqrt(length(Mouse)), Percent = mean(Percent)) %>%
  ggplot(aes(ZT, Percent, ymin = Percent - SEM, ymax = Percent + SEM, fill = Stage)) +
  geom_bar(stat = "identity", alpha = 0.25, color = "gray20") +
  geom_errorbar(linewidth = 1, width = 0.1, color = "gray20") +
  geom_line(linewidth = 1) +
  ylab(expression(
    atop(
      "% time spent / 12 h",
      "(mean" %+-% "sem; n = 9)"
    )
  )) + 
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(0, 0.05)),
                     breaks = seq(0, 1, 0.2), limits = c(0, 1)) +
  theme_classic(base_size = 12) + facet_wrap(~Stage) +
  theme(strip.text = element_blank(), strip.background = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 0.8))


p <- ((((g1 / g2) | g3) + plot_layout(widths = c(2, 1))) / 
    ((g7 | g8 | g9 | g10) + plot_layout(widths = c(1,1,1,1.5))) /
    ((g4 | (g5 / g6)) + plot_layout(widths = c(2, 1)))) +
  plot_layout(heights = c(1,1,2), guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_EEG_and_behavior_validation.png"), plot = p, width = 11, height = 10)
