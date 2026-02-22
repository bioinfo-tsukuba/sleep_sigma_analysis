library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")
signal_df <- read.csv(paste0("data/figure/", script_prefix, "_example_NR_EEG_", mice[1], ".csv"))
f_df <- read.csv(paste0("data/figure/", script_prefix, "_example_1_sec_power_", mice[1], ".csv"))

g3 <- ggplot(signal_df, aes(Time, Signal)) + geom_line(linewidth = 0.1) +
  theme_classic(base_size = 12) + ylab(expression("EEG (" * mu * V * ")")) +
  theme(axis.line.x = element_blank(), axis.text.x = element_blank(), 
        axis.title.x = element_blank(), axis.ticks.x = element_blank()) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  ggtitle("Example NREM-sleep EEG and 1-Hz binned spectra at every second") +
  theme(plot.title = element_text(size = 10))
g4 <- ggplot(f_df, aes(Time, Hz, fill = Power)) + geom_tile() +
  scale_fill_viridis_c(option = "A",
                       name = expression(atop("Spectral power", "(" * mu * V^2 / 1~Hz * ")"))) +
  scale_y_continuous(breaks = seq(0, 64, 16)) +
  theme_classic(base_size = 12) +
  theme(axis.line.x = element_blank(), axis.text.x = element_blank(), 
        axis.title.x = element_blank(), axis.ticks.x = element_blank()) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  guides(
    fill = guide_colorbar(
      barwidth = 0.4,   # カラーバーの幅（単位: "npc"）
      barheight = 3
    )
  )
g5 <- ggplot(f_df, aes(Time, Hz, fill = Scaled_power)) + geom_tile() +
  scale_fill_viridis_c(option = "A",
                       name = "Z-score power") +
  scale_y_continuous(breaks = seq(0, 64, 16)) +
  theme_classic(base_size = 12) + xlab("Time (min)") +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  guides(
    fill = guide_colorbar(
      barwidth = 0.4,   # カラーバーの幅（単位: "npc"）
      barheight = 3
    )
  )



out_df <- read.csv(paste0("data/figure/", script_prefix, "_binned_band_oscillation.csv"))
out_df$Stage[out_df$Stage != "W"] <- paste0(out_df$Stage[out_df$Stage != "W"], "EM")
out_df$Stage[out_df$Stage == "W"] <- "Wake"
example_df <- read.csv(paste0("data/figure/", script_prefix, "_sigma_oscillation_M24355.csv"))
example_df$Stage[example_df$Stage != "W"] <- paste0(example_df$Stage[example_df$Stage != "W"], "EM")
example_df$Stage[example_df$Stage == "W"] <- "Wake"

example_summary <- example_df
example_summary$Hz_bin <- as.numeric(cut(example_summary$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE)) / 200 - 0.0025
example_summary <- example_summary %>% group_by(Hz_bin, Stage) %>% summarize(Power = mean(Power), Null_power = mean(Null_power)) %>%
  pivot_longer(c(Power, Null_power), names_to = "Type", values_to = "Power")
example_summary$Type <- factor(example_summary$Type, levels = c("Power", "Null_power"))
g1 <- ggplot(example_df, aes(Hz, Power)) + 
  geom_line(aes(group = episode, alpha = Stage), linewidth = 0.1) +
  geom_line(aes(Hz_bin, color = Type), example_summary, linewidth = 1) +
  theme_minimal(base_size = 12) + ylab("Power (a.u.)") +
  ggtitle("Example frequency property in sigma power fluctuation during NREM, REM, and Wake episodes\nred: sample-mean spectrum computed in 5 mHz bins\nblue: sample-mean spectrum computed from a single 10-s block-permuted surrogate per sample") +
  scale_x_continuous(breaks = seq(0, 0.1, 0.02), labels = seq(0, 100, 20), name = "mHz") +
  scale_alpha_manual(values = c(0.1, 0.5, 0.1)) + 
  scale_color_manual(values = c("Power" = "red", "Null_power" = "blue"), name = "",
                     labels = c("Observed", "Permuted")) +
  facet_wrap(~ Stage) + coord_cartesian(ylim = c(0, 15)) +
  theme(plot.title = element_text(size = 10)) + 
  guides(alpha = "none")


out_df$Band[out_df$Band == "Delta"] <- "Delta (1~4 Hz)"
out_df$Band[out_df$Band == "Theta"] <- "Theta (6~10 Hz)"
out_df$Band[out_df$Band == "Sigma"] <- "Sigma (10~15 Hz)"
out_df$Band[out_df$Band == "Beta"] <- "Beta (15~30 Hz)"
out_df$Band <- factor(out_df$Band, levels = c("Delta (1~4 Hz)", "Theta (6~10 Hz)", "Sigma (10~15 Hz)", "Beta (15~30 Hz)"))
out_df$Hz <- as.numeric(factor(out_df$Hz_bin, levels = unique(out_df$Hz_bin))) / 200 - 0.0025

stat_df <- readRDS("data/stat/s1_2_binned_band_oscillation_t_test.rds")
stat_df <- subset(stat_df$t_test, p.adj < 0.05)
stat_df$Hz <- stat_df$bin_numeric / 200 - 0.0025
stat_df$Stage <- ifelse(stat_df$Stage == "NR", "NREM", "Wake")
stat_df$y <- ifelse(stat_df$Stage == "NREM", 1.5, 2)
stat_df$Band[stat_df$Band == "Delta"] <- "Delta (1~4 Hz)"
stat_df$Band[stat_df$Band == "Theta"] <- "Theta (6~10 Hz)"
stat_df$Band[stat_df$Band == "Sigma"] <- "Sigma (10~15 Hz)"
stat_df$Band[stat_df$Band == "Beta"] <- "Beta (15~30 Hz)"
stat_df$Band <- factor(stat_df$Band, levels = c("Delta (1~4 Hz)", "Theta (6~10 Hz)", "Sigma (10~15 Hz)", "Beta (15~30 Hz)"))

g2 <- ggplot(out_df, aes(Hz, log2_ratio_mean)) +
  geom_hline(yintercept = 0, color = "gray30") +
  geom_ribbon(aes(ymin = log2_ratio_mean - log2_ratio_sem, 
                  ymax = log2_ratio_mean + log2_ratio_sem, 
                  fill = Stage), alpha = 0.25) +
  geom_line(aes(color = Stage), linewidth = 1) +
  geom_text(aes(y = y, label = sig.lvl, color = Stage), stat_df, angle = 90, size = 5, show.legend = F,
            position = position_nudge(x = 0.003)) +
  scale_x_continuous(breaks = seq(0, 0.1, 0.02), labels = seq(0, 100, 20), name = "mHz") +
  facet_grid(~Band) + theme_minimal(base_size = 12) + 
  ylab(expression(atop(Mean~log[2](power[obs. / perm.]),"(mean"~"\u00B1"~"SEM; n = 9)"))) +
  coord_cartesian(ylim = c(-0.5, 2.2)) +
  theme(plot.title = element_text(size = 10))


p <- ((g3 + theme(plot.margin = margin(0,0,0,0, "lines"))) / g4 / g5 / g1 / g2) + 
  plot_layout(heights = c(0.75, 1,1,1,1)) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_sigma_fluctuation.png"), plot = p, width = 9, height = 10)



out_long <- out_df %>%
  pivot_longer(
    cols = matches("^Power(_null)?_(mean|sem)$"),
    names_to = c("Type", "Stat"),
    names_pattern = "^Power(_null)?_(mean|sem)$",
    values_to = "Value"
  ) %>%
  mutate(
    Type = ifelse(Type == "", "Observed", "Permuted"),
    Type = factor(Type, levels = c("Observed", "Permuted"))
  ) %>%
  pivot_wider(
    names_from = Stat,
    values_from = Value  )


ggplot(out_long, aes(Hz, mean, fill = Type)) +
  geom_hline(yintercept = 0, color = "gray30") +
  geom_ribbon(aes(ymin = mean - sem, ymax = mean + sem), alpha = 0.25) +
  geom_line(aes(color = Type), linewidth = 1, alpha = 0.5) +
  scale_x_continuous(breaks = seq(0, 0.1, 0.02), labels = seq(0, 100, 20), name = "mHz") +
  facet_grid(Stage~Band, scales = "free") + theme_minimal(base_size = 12) + 
  ylab(expression(atop(Mean~power, "(mean"~"\u00B1"~"SEM; n = 9; a.u.)"))) +
  scale_color_manual(values = c("red", "blue"), name = "") +
  scale_fill_manual(values = c("red", "blue"), name = "")

ggsave(paste0("figure/", script_prefix, "_2_sigma_fluctuation_original.png"), width = 9, height = 4)

