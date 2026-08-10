library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
# install.packages("ggtext")
library(ggtext)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

N2_sigma <- read.csv(paste0("data/figure/s2_4d_N2_mean_phase_proportion_with_metadata.csv"))
N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))


g1 <- ggplot(N2_sigma) +
  geom_point(aes(Age, Ratio, color = n), size = 0.25) + 
  scale_color_manual(values = col8[1:7], name = "Study") +
  geom_smooth(aes(Age, Ratio), method = "lm", alpha = 0.8, color = "blue", linewidth = 0.5) +
  facet_grid(Phase ~ paste0("Time bin ", Time_bin), scales = "free") + theme_minimal(base_size = 12) +
  scale_y_continuous(name = "Mean motif proportion", labels = scales::label_percent(accuracy = 1)) +
  theme(legend.position = "top") + xlab("Age (year)") + 
  guides(color = guide_legend(override.aes = list(size = 1.5), nrow = 1))

ggsave(paste0("figure/", script_prefix, "_1_emp_proportion_points_sg.png"), plot = g1, width = 7.5, height = 5)






sigma_duration_ratio <- read.csv(paste0("data/figure/s2_4d_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- gsub("Simulated_LSS", "LSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- gsub("Simulated_RSS", "RSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s2_4d_mean_phase_proportion_within_epoch_time_regression_2_to_6_time_bin.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 3),
                      x = rep(1,12), Star = gsub(" ", "", substr(stat_df[,1],101,117)),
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
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = scales::label_percent(accuracy = 1), limits = c(0.08,0.65)) +
  ylab(expression(atop("Mean proportion     ", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = col3, name = "Proportion", labels = c("Empirical", "Low-onset simulation", "Stationary simulation")) +
  theme(panel.grid.minor.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0))))

g2 <- wrap_elements(full = g2)




N2_sigma <- read.csv(paste0("data/figure/s2_4d_N2_mean_phase_proportion_with_metadata.csv"))
N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))
N2_sigma$Age_d <- c(seq(17,101,length.out=6)[-1] + seq(17,101,length.out=6)[-6])[cut(N2_sigma$Age, breaks = seq(17,101,length.out=6))] / 2


g3 <- ggplot(N2_sigma, aes(Time_bin, Ratio, color = Age_d, group = Age_d)) + 
  geom_line(stat = "summary") + facet_wrap(~Phase, scales = "free_y", nrow = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_binned(low = "blue",high = "red",breaks = scales::breaks_pretty(n = 5), name = "Age bin") +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), name = "Mean proportion") +
  scale_x_continuous(breaks = 1:7, name = "Time bin within N2 episode", labels = c("1 (onset)", 2:6, "7 (offset)")) + 
  theme(panel.grid.minor.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(legend.position = "top", legend.box.margin = margin(b = -15)) +
  guides(color = guide_colorbar(direction = "horizontal", barheight = unit(0.5, "lines"), barwidth = unit(7.5, "lines")))


model_sum <- read.csv(paste0("data/figure/s2_4d_N2_predicted_mean_phase_proportion_with_age_effect_size_summary_2_to_6_timebin.csv"))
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
    scale_y_continuous(breaks = seq(-0.015, 0.01, 0.005), limits = c(-0.0175, 0.012), 
                       labels = scales::label_percent(accuracy = 0.1), name = expression("Mean" %+-% "95% CI")) +
    ggtitle(ifelse(p == "Rise", paste0("Effect on ", p, " %"), paste0("on ", p, " %")))
  
  
  if (p != unique(model_sum$Phase)[1]) {
    g2 <- g2 + theme(axis.title.y = element_blank(), axis.text.y = element_blank())
  }
  g2
}), nrow = 1)
g4 <- wrap_elements(full = plot2)
g4_2 <- g4 + labs(caption = "Coefficients except for intercept") + theme(plot.caption = element_text(hjust = 0.55, size = 12))





sign_mat <- read.csv(paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign_no_age_time_mix_sg.csv"))

df <- data.frame(
  x = c("A", "B", "A", "B"),
  y = c("C", "C", "D", "D"),
  value = c(0.1, 0.8, 0.9, 0.3)
)

df_rect <- df %>%
  mutate(
    x_id = as.numeric(factor(x)),
    y_id = as.numeric(factor(y)),
    xmin = x_id - 0.5,
    xmax = x_id + 0.5,
    ymin = y_id - 0.5,
    ymax = y_id + 0.5
  )

lightning <- data.frame(
  x = c(0.00, 0.05, -0.025, 0.1, 0.05, 0.125) * (-2),
  y = c(0.00, -0.33, -0.66, -1.00, -0.67, -0.33) * 0.5
)

exp_df <- read.csv(paste0("data/figure/s2_6a_perturbation_example.csv"), row.names = 1)
colnames(exp_df)[2:3] <- c("y", "x")
exp_df <- subset(exp_df, x < 501)

g6 <- ggplot(mapping = aes(x,y)) +
  theme_void() +
  
  geom_path(aes(x + 725, y - 0.25), subset(exp_df, Type == "Baseline" & Age == -3), linewidth = 0.2) +
  geom_path(aes(x + 1425, y - 0.15), subset(exp_df, Type != "Baseline" & Age == -3), linewidth = 0.2) +
  geom_polygon(aes(x = x * 300 + 1350, y = y * 0.75 + 1.45), lightning, fill = "yellow",color = "black", linewidth = 0.2) +
  geom_path(data = data.frame(x=c(1050, 1150)+225, y = 1), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=1300,y=1.6,label="gamma~~'(age, time, interaction)'"), 
            size = 3, hjust = 0, parse = T) +
  geom_text(aes(label = label), data.frame(x=750,y=2,label="sigma[~~ref]~of~a~simulated~subject"), 
            size = 3, hjust = 0, parse = T) +
  
  geom_path(data = data.frame(x=c(2000, 2050) - 25, y = 1.6 - 0.6), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2365 - 200,y=1.8,label="\nSPF state"), size = 3) +
  geom_text(aes(label = label), data.frame(x=2365 - 200,y=1.6 - 0.6,label="Ref."), size = 3) +
  geom_path(data = data.frame(x=c(2225, 2275) + 105, y = 1.6 - 0.6), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2450 + 100,y=1.8,label="GLMM-based\neffect"), size = 3) +
  geom_text(aes(label = label), data.frame(x=2450 + 100,y=1.6 - 0.6,label="Ref."), size = 3) +
  
  geom_path(data = data.frame(x=c(2000, 2050) - 250, y = 1 - 0.55), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2140 - 250,y=1 - 0.55,label="sigma[~~sim]"), size = 3, parse = T) +
  geom_path(data = data.frame(x=c(2225, 2275) - 250, y = 1 - 0.55), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  # geom_text(aes(label = label), data.frame(x=2250 + 25,y=0.8 - 0.1,label="SG+HT\nLoess+HT\n..."), size = 3, vjust = 1) +
  geom_path(data = data.frame(x=c(2225, 2275) + 105, y = 1 - 0.55), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2365 - 200,y=1 - 0.55,label="Recov."), size = 3) +
  geom_text(aes(label = label), data.frame(x=2450 + 100,y=1 - 0.55,label="Recov."), size = 3) +
  
  geom_text(aes(label = label), data.frame(x=2950,y=2,label="Effect sign"), size = 3) +
  geom_text(aes(label = label), data.frame(x=2875,y=1.65,label="Recov."), size = 3, hjust = 0) +
  geom_text(aes(label = label), data.frame(x=c(2850,2950)+25,y=1.4,label=c("+", "-")), size = c(4,5), hjust = 0) +
  geom_text(aes(label = label), data.frame(x=2820 - 80,y=0.75,label="Ref."), size = 3, angle = 90) +
  geom_text(aes(label = label), data.frame(x=2875 - 50,y=c(1,0.5),label=c("+", "-")), size = c(4,5)) +
  geom_rect(aes(xmin = xmin * 100 + 2850 - 50, xmax = xmax * 100 + 2850 - 50, ymin = ymin * 0.5-0.05, ymax = ymax * 0.5-0.05, fill = value),
            df_rect, color = "white", show.legend = F, inherit.aes = FALSE) +
  geom_text(aes(label = label), data.frame(x=c(2850,2950,2850,2950)+50,y=c(1,0.5,0.5,1) - 0.025,label=c("a", "d", "c", "b")), size = 3) +
  geom_text(aes(label = label), data.frame(x=2880,y=-0.17,label="Accu. == frac(a + d, a + b + c + d)"),
            size = 3, parse = T) +
  scale_fill_gradient(low = "gray90", high = "red", limits = c(0,1.5)) +
  
  xlim(700, 3100) + ylim(-0.4,2.5)
g6 <- wrap_elements(full = g6)



metric_df <- read.csv(paste0("data/figure/", script_prefix, "_true_simu_effect_sign_metric.csv"))
metric_df$Method <- factor(metric_df$Method, levels = c("sg", "ma", "loess", "butter"))
metric_df$Coefficient <- factor(metric_df$Coefficient, levels = c("Age", "Time", "Interaction"))
metric_df$Phase <- factor(metric_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
g5 <- ggplot(metric_df, aes(x = Method, y = Accuracy, fill = Method)) +
  geom_label(aes(label = round(F1, 3)), nudge_y = 0.1, size = 3, fill = "white", color = NA) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(Accuracy * 100, 1)), nudge_y = 0.1, size = 2.5) +
  scale_x_discrete(labels = c("SG", "MA", "Loess", "Butter"), name = "Pipeline via") +
  scale_y_continuous(limits = c(0, 1.2), expand = expansion(mult = c(0, 0.08)), breaks = seq(0,1,0.5),
                     labels = scales::label_percent(accuracy = 1)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_grid(Coefficient ~ Phase)
g5 <- wrap_elements(full = g5)

p2 <- (g2 / 
         ((((wrap_elements(full = g3) / g4_2) + plot_layout(heights = c(1.2,1))) |
             ((g6 / g5) + plot_layout(heights = c(1,3)))) + plot_layout(widths = c(1,1)))) + 
  plot_layout(heights = c(1.5,3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_proportion_accuracy.png"), p2, width = 11, height = 7.5)







end_labels <- function(x) {
  ifelse(
    x == min(x, na.rm = TRUE) | x == max(x, na.rm = TRUE),
    scales::number(x*100, accuracy = 0.1),
    ""
  )
}
end_zero_breaks <- function(x) {
  b <- pretty(x)
  b <- b[b >= min(x, na.rm = TRUE) & b <= max(x, na.rm = TRUE)]
  
  out <- c(min(b), 0, max(b))
  out <- unique(out)
  
  out[out >= min(x, na.rm = TRUE) & out <= max(x, na.rm = TRUE)]
}

res_df_ori <- read.csv(paste0("data/processed/", script_prefix, "_true_simu_discrepancy_no_age_time_mix.csv"))
suffix_vec <- c("loess", "ma", "butter", "sg")
p_list <- lapply(suffix_vec, function(x) {
  method <- ifelse(x == "loess", "Loess", ifelse(x == "ma", "MA", ifelse(x == "butter", "Butter", "SG")))
  res_df <- res_df_ori[,c("Coefficient", "True_effect", paste0("Simu_", x, "_effect"), "Phase")]
  colnames(res_df)[3] <- "Simu_effect"
  res_df$Coefficient[res_df$Coefficient == "Interaction"] <- "Intrxn."
  res_df$Coefficient <- factor(res_df$Coefficient, levels = c("Age", "Time", "Intrxn."))
  
  l <- list()
  for (i in c("Rise", "Peak", "Fall", "Trough")) {
    g <- res_df %>% dplyr::filter(Coefficient != "Intercept", Phase == i) %>%
      ggplot(aes(True_effect, Simu_effect)) + 
      geom_point(size = 0.01, color = "gray30") + facet_wrap(~ Coefficient, scales = "free", ncol = 3) +
      geom_hline(yintercept = 0, color = "red", linewidth = 0.5, linetype = "dotted") + 
      geom_vline(xintercept = 0, color = "red", linewidth = 0.5, linetype = "dotted") +
      geom_abline(slope = 1, intercept = 0, color = "red", linewidth = 0.5) +
      scale_x_continuous(breaks = end_zero_breaks, labels = end_labels, name = paste0("True effect on ", i, " %")) +
      scale_y_continuous(breaks = end_zero_breaks, labels = end_labels, name = paste0("Estimated effect\non ", i, " %")) +
      theme_classic(base_size = 10) + 
      theme(strip.background = element_rect(color = NA), plot.title = element_text(hjust = 0.5, size = 12))
    if (i == "Rise") g <- g + ggtitle(paste0("Method: ", method, " + HT"))
    if (x != "_sg") {
      g <- g + theme(axis.title.y = element_blank())
    }
    l[[i]] <- g
  }
  l$Rise / l$Peak / l$Fall / l$Trough
})

p <- wrap_elements(full = p_list[[4]]) | 
  wrap_elements(full = p_list[[2]]) |
  wrap_elements(full = p_list[[1]]) | 
  wrap_elements(full = p_list[[3]])
p <- p + plot_layout(widths = c(1.15,1,1,1)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = 'bold', size = 20))
ggsave(paste0("figure/", script_prefix, "_3_true_estimated_raw.png"), p, width = 11, height = 6)






sigma_duration_ratio <- read.csv(paste0("data/figure/s2_4d_mean_phase_proportion_within_epoch.csv"))
sigma_duration_ratio$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(sigma_duration_ratio$Phase, 1:4)]
sigma_duration_ratio$Phase <- factor(sigma_duration_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sigma_duration_ratio$Type <- gsub("Simulated_LSS", "LSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- gsub("Simulated_RSS", "RSS", sigma_duration_ratio$Type)
sigma_duration_ratio$Type <- factor(sigma_duration_ratio$Type, c("Observed", "LSS", "RSS"))

col3 <- c("#1B1F3B", "#00C2D1", "#B000B5")
sigma_duration_ratio$x <- sigma_duration_ratio$Time_bin -0.5 +
  ifelse(sigma_duration_ratio$Type == "Observed", 0.15, ifelse(sigma_duration_ratio$Type == "RSS", 0, -0.15)) 
stat_df <- read.table("data/stat/s2_4d_mean_phase_proportion_within_epoch_time_regression_2_to_6_time_bin.txt", sep = "\t", header = T)
stat_df <- data.frame(Phase = rep(c("Rise", "Peak", "Fall", "Trough"), each = 3),
                      x = rep(1,12), Star = gsub(" ", "", substr(stat_df[,1],101,117)),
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
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = scales::label_percent(accuracy = 1), limits = c(0.08,0.65)) +
  ylab(expression(atop("Mean proportion     ", "(mean" %+-% "sd)"))) +
  scale_color_manual(values = col3, name = "Proportion", labels = c("Empirical", "Low-onset simulation", "Stationary simulation")) +
  theme(panel.grid.minor.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) + facet_wrap(~Phase, nrow = 1) +
  guides(color = guide_legend(override.aes = list(size = c(0,0,0))))

g2 <- wrap_elements(full = g2)




N2_sigma <- read.csv(paste0("data/figure/s2_4d_N2_mean_phase_proportion_with_metadata.csv"))
N2_sigma$Phase <- factor(N2_sigma$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))

N2_sigma <- N2_sigma %>% group_by(Study) %>% mutate(n = paste0(Study, "\nn = ", length(unique(data.ID))))
N2_sigma$Age_d <- c(seq(17,101,length.out=6)[-1] + seq(17,101,length.out=6)[-6])[cut(N2_sigma$Age, breaks = seq(17,101,length.out=6))] / 2


g3 <- ggplot(N2_sigma, aes(Time_bin, Ratio, color = Age_d, group = Age_d)) + 
  geom_line(stat = "summary") + facet_wrap(~Phase, scales = "free_y", nrow = 1) +
  theme_minimal(base_size = 12) + 
  scale_color_binned(low = "blue",high = "red",breaks = scales::breaks_pretty(n = 5), name = "Age bin") +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), name = "Mean proportion") +
  scale_x_continuous(breaks = 1:7, name = "Time bin within N2 episode", labels = c("1 (onset)", 2:6, "7 (offset)")) + 
  theme(panel.grid.minor.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(legend.position = "top", legend.box.margin = margin(b = -15)) +
  guides(color = guide_colorbar(direction = "horizontal", barheight = unit(0.5, "lines"), barwidth = unit(7.5, "lines")))


model_sum <- read.csv(paste0("data/figure/s2_4d_N2_predicted_mean_phase_proportion_with_age_effect_size_summary_2_to_6_timebin.csv"))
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
    scale_y_continuous(breaks = seq(-0.015, 0.01, 0.005), limits = c(-0.0175, 0.012), 
                       labels = scales::label_percent(accuracy = 0.1), name = expression("Mean" %+-% "95% CI")) +
    ggtitle(ifelse(p == "Rise", paste0("Effect on ", p, " %"), paste0("on ", p, " %")))
  
  
  if (p != unique(model_sum$Phase)[1]) {
    g2 <- g2 + theme(axis.title.y = element_blank(), axis.text.y = element_blank())
  }
  g2
}), nrow = 1)
g4 <- wrap_elements(full = plot2)
g4_2 <- g4 + labs(caption = "Coefficients except for intercept") + theme(plot.caption = element_text(hjust = 0.55, size = 12))





sign_mat <- read.csv(paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign_no_age_time_mix_sg.csv"))

df <- data.frame(
  x = c("A", "B", "A", "B"),
  y = c("C", "C", "D", "D"),
  value = c(0.1, 0.8, 0.9, 0.3)
)

df_rect <- df %>%
  mutate(
    x_id = as.numeric(factor(x)),
    y_id = as.numeric(factor(y)),
    xmin = x_id - 0.5,
    xmax = x_id + 0.5,
    ymin = y_id - 0.5,
    ymax = y_id + 0.5
  )

lightning <- data.frame(
  x = c(0.00, 0.05, -0.025, 0.1, 0.05, 0.125) * (-2),
  y = c(0.00, -0.33, -0.66, -1.00, -0.67, -0.33) * 0.5
)

exp_df <- read.csv(paste0("data/figure/s2_6a_perturbation_example.csv"), row.names = 1)
colnames(exp_df)[2:3] <- c("y", "x")
exp_df <- subset(exp_df, x < 501)

g6 <- ggplot(mapping = aes(x,y)) +
  theme_void() +
  
  geom_path(aes(x + 725, y - 0.25), subset(exp_df, Type == "Baseline" & Age == -3), linewidth = 0.2) +
  geom_path(aes(x + 1425, y - 0.15), subset(exp_df, Type != "Baseline" & Age == -3), linewidth = 0.2) +
  geom_polygon(aes(x = x * 300 + 1350, y = y * 0.75 + 1.45), lightning, fill = "yellow",color = "black", linewidth = 0.2) +
  geom_path(data = data.frame(x=c(1050, 1150)+225, y = 1), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=1300,y=1.6,label="gamma~~'(age, time, interaction)'"), 
            size = 3, hjust = 0, parse = T) +
  geom_text(aes(label = label), data.frame(x=750,y=2,label="sigma[~~ref]~of~a~simulated~subject"), 
            size = 3, hjust = 0, parse = T) +
  
  geom_path(data = data.frame(x=c(2000, 2050) - 25, y = 1.6 - 0.6), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2365 - 200,y=1.8,label="\nSPF state"), size = 3) +
  geom_text(aes(label = label), data.frame(x=2365 - 200,y=1.6 - 0.6,label="Ref."), size = 3) +
  geom_path(data = data.frame(x=c(2225, 2275) + 105, y = 1.6 - 0.6), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2450 + 100,y=1.8,label="GLMM-based\neffect"), size = 3) +
  geom_text(aes(label = label), data.frame(x=2450 + 100,y=1.6 - 0.6,label="Ref."), size = 3) +
  
  geom_path(data = data.frame(x=c(2000, 2050) - 250, y = 1 - 0.55), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2140 - 250,y=1 - 0.55,label="sigma[~~sim]"), size = 3, parse = T) +
  geom_path(data = data.frame(x=c(2225, 2275) - 250, y = 1 - 0.55), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  # geom_text(aes(label = label), data.frame(x=2250 + 25,y=0.8 - 0.1,label="SG+HT\nLoess+HT\n..."), size = 3, vjust = 1) +
  geom_path(data = data.frame(x=c(2225, 2275) + 105, y = 1 - 0.55), arrow = arrow(length = unit(0.2, "lines")), linewidth = 0.5) +
  geom_text(aes(label = label), data.frame(x=2365 - 200,y=1 - 0.55,label="Recov."), size = 3) +
  geom_text(aes(label = label), data.frame(x=2450 + 100,y=1 - 0.55,label="Recov."), size = 3) +
  
  geom_text(aes(label = label), data.frame(x=2950,y=2,label="Effect sign"), size = 3) +
  geom_text(aes(label = label), data.frame(x=2875,y=1.65,label="Recov."), size = 3, hjust = 0) +
  geom_text(aes(label = label), data.frame(x=c(2850,2950)+25,y=1.4,label=c("+", "-")), size = c(4,5), hjust = 0) +
  geom_text(aes(label = label), data.frame(x=2820 - 80,y=0.75,label="Ref."), size = 3, angle = 90) +
  geom_text(aes(label = label), data.frame(x=2875 - 50,y=c(1,0.5),label=c("+", "-")), size = c(4,5)) +
  geom_rect(aes(xmin = xmin * 100 + 2850 - 50, xmax = xmax * 100 + 2850 - 50, ymin = ymin * 0.5-0.05, ymax = ymax * 0.5-0.05, fill = value),
            df_rect, color = "white", show.legend = F, inherit.aes = FALSE) +
  geom_text(aes(label = label), data.frame(x=c(2850,2950,2850,2950)+50,y=c(1,0.5,0.5,1) - 0.025,label=c("a", "d", "c", "b")), size = 3) +
  geom_text(aes(label = label), data.frame(x=2880,y=-0.17,label="Accu. == frac(a + d, a + b + c + d)"),
            size = 3, parse = T) +
  scale_fill_gradient(low = "gray90", high = "red", limits = c(0,1.5)) +
  
  xlim(700, 3100) + ylim(-0.4,2.5)
g6 <- wrap_elements(full = g6)



metric_df <- read.csv(paste0("data/figure/", script_prefix, "_true_simu_effect_sign_metric.csv"))
metric_df <- subset(metric_df, Method != "ma")
metric_df$Method <- factor(metric_df$Method, levels = c("sg", "loess", "butter"))
metric_df$Coefficient <- factor(metric_df$Coefficient, levels = c("Age", "Time", "Interaction"))
metric_df$Phase <- factor(metric_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
g5 <- ggplot(metric_df, aes(x = Method, y = Accuracy, fill = Method)) +
  geom_label(aes(label = round(F1, 3)), nudge_y = 0.1, size = 3, fill = "white", color = NA) +
  geom_col(width = 0.7) +
  geom_text(aes(label = round(Accuracy * 100, 1)), nudge_y = 0.1, size = 2.5) +
  scale_x_discrete(labels = c("SG", "Loess", "Butter"), name = "Pipeline via") +
  scale_y_continuous(limits = c(0, 1.2), expand = expansion(mult = c(0, 0.08)), breaks = seq(0,1,0.5),
                     labels = scales::label_percent(accuracy = 1)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_grid(Coefficient ~ Phase)
g5 <- wrap_elements(full = g5)

p2 <- (g2 / 
         ((((wrap_elements(full = g3) / g4_2) + plot_layout(heights = c(1.2,1))) |
             ((g6 / g5) + plot_layout(heights = c(1,3)))) + plot_layout(widths = c(1,1)))) + 
  plot_layout(heights = c(1.5,3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_4_proportion_accuracy.png"), p2, width = 11, height = 7.5)


