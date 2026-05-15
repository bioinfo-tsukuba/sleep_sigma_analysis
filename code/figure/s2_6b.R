library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
# install.packages("ggtext")
library(ggtext)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


NR_sigma_ratio <- read.csv(paste0("data/figure/s2_4b_N2_mean_phase_proportion_with_metadata.csv"))
col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

N2_sigma <- read.csv(paste0("data/figure/s2_4b_N2_mean_phase_proportion_with_metadata.csv"))
N2_pred <- read.csv(paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age.csv"))
N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
N2_pred$Phase <- factor(N2_pred$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))

g1 <- ggplot() +
  geom_point(aes(Age, Ratio, color = n), N2_sigma, size = 0.25) + 
  scale_color_manual(values = col8[1:7], name = "Study") +
  geom_ribbon(aes(Age, ymin = conf.low, ymax = conf.high), N2_pred, alpha = 0.2, fill = "blue") +
  geom_line(aes(Age, predicted), N2_pred, alpha = 0.8, color = "blue") +
  facet_grid(Phase ~ paste0("Time bin ", Time_bin), scales = "free") + theme_minimal(base_size = 12) +
  scale_y_continuous(name = "Mean motif proportion", labels = scales::label_percent(accuracy = 1)) +
  theme(legend.position = "top") + xlab("Age (year)") + 
  guides(color = guide_legend(override.aes = list(size = 1.5), nrow = 1))



res <- read.csv(paste0("data/processed/", script_prefix, "_effect_subsampling.csv"))
out <- read.csv(paste0("data/figure/", script_prefix, "_raw_points_estimated.csv"))

d1 <- res[, c("Estimate", "Coefficients", "Phase")]
d1$Type <- "Subsampling"

pl <- list()
for (s in c("Rise", "Peak", "Fall", "Trough")) {
  d2 <- subset(out, Scenario == s)[, c("Estimate", "Coefficients", "Phase")]
  d2$Type <- "Simulated"
  d3 <- rbind(d1, d2)
  d3$Scenario <- paste0("Scenario\n", s)
  d3$Phase <- factor(d3$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  g <- d3 %>% dplyr::filter(Coefficients != "(Intercept)") %>%
    ggplot(aes(Coefficients, Estimate, color = Type)) + 
    geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9), size = 0.1) + 
    facet_grid(Scenario ~ Phase, scales = "free_y") + theme_minimal(base_size = 12) +
    labs(y = "Effect size", color = "")
  
  if (s == "Trough") {
    g <- g + scale_x_discrete(labels = c("Age", "Time", "Interaction"))
    g <- g + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  } else {
    g <- g + theme(axis.text.x = element_blank(), axis.title.x = element_blank())
  }
  
  if (s != "Rise") {
    g <- g + theme(strip.text.x = element_blank(), legend.position = "")
  } else {
    g <- g + guides(color = guide_legend(override.aes = list(size = 1.5), nrow = 1)) + theme(legend.position = "top")
  }
  pl[[s]] <- g
}

g2 <- pl[[1]] / pl[[2]] / pl[[3]] / pl[[4]]

p1 <- (g1 / wrap_elements(full = g2)) + plot_layout(heights = c(1,1.5)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_emp_sim_proportion_points.png"), plot = p1, width = 7.5, height = 10)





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
  geom_richtext(aes(0, ifelse(Phase == "Trough", 0.2, 0.375), label = label), lab_df, fill = "white", label.color = NA, hjust = 0, vjust = 1, size = 3) +
  geom_text(aes(0.5, ifelse(Phase == "Trough", 0.275, 0.45), label = label), 
            data.frame(label = "Time effect at 2:6 time bins\n(unit: %/bin)", 
                       Phase = factor(c("Rise", "Peak", "Fall", "Trough"), levels = c("Rise", "Peak", "Fall", "Trough"))), size = 3, hjust = 0) +
  geom_line(aes(color = Type)) + geom_errorbar(aes(ymin = Ratio - sd, ymax = Ratio + sd, color = Type), width = 0, linewidth = 1) +
  scale_x_continuous(breaks = seq(0,7,1), labels = c("Onset", rep("", 6), "Offset"), 
                     name = "N2 sleep episode", limits = c(0, 7)) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = scales::label_percent(accuracy = 1), limits = c(0.05,0.6)) +
  ylab(expression(atop("Mean motif proportion     ", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = col3, name = "Motif proportion", labels = c("Empirical", "Simulation low", "Simulation stationary")) +
  theme(panel.grid.minor.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0))))

g2 <- wrap_elements(full = g2)



N2_sigma <- read.csv(paste0("data/figure/s2_4b_N2_mean_phase_proportion_with_metadata.csv"))
N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))
N2_sigma$Age_d <- c(seq(17,101,length.out=6)[-1] + seq(17,101,length.out=6)[-6])[cut(N2_sigma$Age, breaks = seq(17,101,length.out=6))] / 2


g3 <- ggplot(N2_sigma, aes(Time_bin, Ratio, color = Age_d, group = Age_d)) + 
  geom_line(stat = "summary") + facet_wrap(~Phase, scales = "free_y", nrow = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_binned(low = "blue",high = "red",breaks = scales::breaks_pretty(n = 5), name = "Age bin") +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), name = "Mean motif proportion") +
  scale_x_continuous(breaks = 1:7, name = "Time bin within N2 episode", labels = c("1 (onset)", 2:6, "7 (offset)")) + 
  theme(panel.grid.minor.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(legend.position = "top", legend.box.margin = margin(b = -15)) +
  guides(color = guide_colorbar(direction = "horizontal", barheight = unit(0.5, "lines"), barwidth = unit(7.5, "lines")))


model_sum <- read.csv(paste0("data/figure/s2_4b_N2_predicted_mean_phase_proportion_with_age_effect_size_summary_2_to_6_timebin.csv"))
model_sum$Phase <- factor(model_sum$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

plot2 <- wrap_plots(lapply(unique(model_sum$Phase), function(p) {
  model_sum_sub <- subset(model_sum, Phase == p)
  g2 <- ggplot(subset(model_sum_sub, !grepl("Intercept", Parameter)), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(y = ci.high, label = sig.lvl), position = position_nudge(y = 0.001)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + 
    scale_x_discrete(labels = c("Age", "Time", "    Interaction")) +
    theme(plot.title = element_text(size = 10, hjust = 0.5), 
          axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank()) +
    scale_y_continuous(breaks = seq(-0.015, 0.01, 0.005), limits = c(-0.015, 0.012), 
                       labels = scales::label_percent(accuracy = 0.1), name = expression("Mean" %+-% "95% CI")) +
    ggtitle(ifelse(p == "Rise", paste0("Effect on ", p, " %"), paste0("on ", p, " %")))
  
  
  if (p != unique(model_sum$Phase)[1]) {
    g2 <- g2 + theme(axis.title.y = element_blank(), axis.text.y = element_blank())
  }
  g2
}), nrow = 1)
g4 <- wrap_elements(full = plot2)
g4_2 <- g4 + labs(caption = "Coefficients except for intercept") + theme(plot.caption = element_text(hjust = 0.55, size = 12))



result <- read.csv(paste0("data/figure/", script_prefix, "_raw_points_estimated_summary.csv"))
result$Phase <- factor(result$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
result$Scenario <- factor(paste0("Scenario\n", result$Scenario), levels = paste0("Scenario\n", c("Rise", "Peak", "Fall", "Trough")))
g5 <- ggplot(result, aes(Phase, Pct, fill = Phase)) + geom_bar(stat = "identity") + facet_grid(~Scenario) +
  geom_text(aes(label = round(Pct, 3)), nudge_y = 0.075, size = 3) +
  theme_classic(base_size = 12) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(strip.background = element_rect(color = NA), strip.text = element_text(size = 10), 
        legend.box.margin = margin(b = -15), legend.position = "top") +
  scale_fill_manual(values = c("gray50", "orange", "gray80", "skyblue", "gray92"), name = "Score for coefficients of",
                    labels = paste0(c("Rise", "Peak", "Fall", "Trough"), " %")) +
  labs(x = "Score for", y = "Mean consistency score") +
  scale_y_continuous(limits = c(0,1.2), expand = expansion(mult = c(0,0)), breaks = seq(0,1,0.25)) +
  scale_x_discrete(expand = expansion(mult = c(0.25,0.25)))

g5 <- wrap_elements(full = g5)
ggsave(paste0("test/figs_for_ozaki_lab_wip.png"), g5, width = 8, height = 3)



out <- read.csv(paste0("data/figure/", script_prefix, "_raw_points_estimated.csv"))
out$Phase <- factor(paste0(out$Phase, " %"), levels = c("Rise %", "Peak %", "Fall %", "Trough %"))
out$Scenario <- factor(paste0("Scenario\n", out$Scenario), levels = paste0("Scenario\n", c("Rise", "Peak", "Fall", "Trough")))

out_cm <- out %>% group_by(Phase, Scenario, Run, Coefficients) %>% summarise(Count = sum(In), Count_joint = sum(In_joint))
out_cm <- out_cm %>% group_by(Phase, Scenario, Coefficients) %>% summarise(Pct = sum(Count) / 95, Pct_joint = sum(Count_joint) / 95)

g5_2 <- ggplot(subset(out_cm, Coefficients != "(Intercept)"), aes(Coefficients, Pct)) + geom_bar(stat = "identity") + facet_grid(Scenario ~ Phase) +
  theme_minimal(base_size = 12) + geom_hline(yintercept = 0) +
  scale_x_discrete(labels = c("Age", "Time", "Interaction")) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(breaks = seq(0,1,0.5), labels = scales::label_percent(accuracy = 1), name = "Consistency score")
g5_2 <- wrap_elements(full = g5_2)


lightning <- data.frame(
  x = c(0.00, 0.05, -0.025, 0.1, 0.05, 0.125) * (-2),
  y = c(0.00, -0.33, -0.66, -1.00, -0.67, -0.33) * 0.5
)

exp_df <- read.csv(paste0("data/figure/s2_6a_perturbation_example.csv"), row.names = 1)
colnames(exp_df)[2:3] <- c("y", "x")
exp_df <- subset(exp_df, x < 751)

g6 <- ggplot(mapping = aes(x,y)) +
  theme_void() +
  
  geom_path(aes(x + 250, y - 0.25), subset(exp_df, Type == "Baseline" & Age == -3), linewidth = 0.2) +
  geom_path(aes(x + 1200, y - 0.25), subset(exp_df, Type != "Baseline" & Age == -3), linewidth = 0.2) +
  geom_polygon(aes(x = x * 300 + 1125, y = y * 0.75 + 1.45), lightning, fill = "yellow",color = "black", linewidth = 0.2) +
  geom_path(data = data.frame(x=c(1050, 1150), y = 1), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=1100,y=1.6,label="gamma~~'(age, time, and interaction)'"), 
            size = 3, hjust = 0, parse = T) +
  geom_text(aes(label = label), data.frame(x=275,y=2,label="sigma[~~ref]~of~simulated~subject~italic(k)"), 
            size = 3, hjust = 0, parse = T) +
  
  geom_text(aes(label = label), data.frame(x=2650,y=2.3, label="When target motif is q (Scenario q)"), size = 3, vjust = 1) +
  geom_text(aes(label = label), data.frame(x=2650,y=1.9, label="'1. SPF generation via'~gamma"), size = 3, vjust = 1, parse = T) +
  geom_text(aes(label = label), data.frame(x=2650,y=1.5, label="'2. compute coefficients'~beta~~'for % motif'"), size = 3, vjust = 1, parse = T) +
  geom_text(aes(label = label), data.frame(x=2650,y=1, label="atop('3. Consistency score for'~beta~' =        ',~~~~~~~~~~~~~~~~Pr(~beta~~within~empirical~range))"), 
            size = 3, vjust = 1, parse = T) +
  xlim(250, 3100) + ylim(0.5,2.5)
g6 <- wrap_elements(full = g6)


p2 <- (g2 / 
         ((((wrap_elements(full = g3) / g4_2) + plot_layout(heights = c(1.2,1))) |
             ((g6 / g5_2) + plot_layout(heights = c(1,3.5)))) + plot_layout(widths = c(1,1)))) + 
  plot_layout(heights = c(1.5,3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_proportion_and_consistency_score.png"), p2, width = 11, height = 7.5)

