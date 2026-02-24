library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]


col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")

stat_df <- data.frame(seed = rep(c(11,37,48,50), each = 28),
                      Phase = rep(rep(c("Rise", "Peak", "Fall", "Trough"), each = 7), 4),
                      x = rep(1:7,16) - 0.5, y = 1.7,
                      label = c(rep("",4),"***","","***",rep("",6),"***",rep("",5),"***","***",rep("",6),"***",
                                rep("",5),"*","**","**",rep("",5),"***",rep("",5),"**","***",rep("",5),"***","***",
                                rep("",6),"*","*",rep("",5),"***",rep("",6),"***",rep("",6),"***",
                                rep("",6),"**",rep("",6),"***",rep("",5),"***","***",rep("",6),"***"))
stat_df$Phase <- factor(stat_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

plot_list <- list()

for (SEED in c(11,37,48,50)) {
  sigma_duration_ratio <- read.csv(paste0("data/figure/", script_prefix, "_mean_duration_within_epoch_seed_", SEED, ".csv"))
  sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
  sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  
  g1 <- ggplot(mapping = aes(Time_bin - 0.5 + ifelse(Type == "Observed", 0.1, -0.1), Ratio, color = Type)) + 
    theme_minimal(base_size = 12) +
    geom_path(aes(x,y), data.frame(x=3.5,y=c(1.3,1.1),Type="Observed"), arrow = arrow(length = unit(0.2, "lines"), type = "closed"), color="gray30") +
    geom_label(aes(3.5, ifelse(Type == "Observed", 1.3, 1.5), 
                   label = paste0(sprintf("%.2f", Baseline_mean), " %+-% ", sprintf("%.2f", Baseline_sd), "~\"sec\"")), 
               subset(sigma_duration_ratio, Time_bin == 1), 
               parse = T, show.legend = F, size = 3) +
    geom_text(aes(x, y, label = label), subset(stat_df, seed == SEED),
              size = 4, color = "black") +
    geom_line(data = subset(sigma_duration_ratio, Type != "Observed"), linewidth = 1) + 
    geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type != "Observed"),
                  width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
    geom_line(data = subset(sigma_duration_ratio, Type == "Observed"), linewidth = 1) + 
    geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd), data = subset(sigma_duration_ratio, Type == "Observed"),
                  width = 0.1, linewidth = 1) + facet_wrap(~Phase, nrow = 1) +
    scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                       name = "NREM sleep bout", limits = c(0, 7)) +
    scale_y_continuous(breaks = seq(0, 2, 0.2), labels = scales::label_percent(accuracy = 1)) +
    ylab("Mean motif-bout duration\nrelative to middle") +
    scale_color_manual(values = col3[-3], name = "",
                       labels = c("Observed (n = 9)", "Simulated\n(10 random seed groups)")) +
    theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5),
          axis.title.x = element_blank()) +
    ggtitle(paste0("    Seed: ", SEED))
  
  plot_list[[paste0("seed_", SEED)]] <- g1
}

p <- wrap_plots(plot_list, ncol = 1) + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_phase_durations_other_seed.png"), plot = p,  width = 11, height = 10)

