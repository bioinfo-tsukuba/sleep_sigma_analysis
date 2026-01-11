library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

simulated_and_actual_signal <- read.csv(paste0("data/figure/", script_prefix, "_NR_sigma_simulated_example.csv"))
simu_dist <- read.csv(paste0("data/figure/", script_prefix, "_NR_sigma_simulated_at_best_parameter.csv"))

grid_df <- read.csv(paste0("data/figure/", script_prefix, "_parameter_umap.csv"))

best_sub <- read.csv(paste0("data/figure/", script_prefix, "_NR_W_sigma_best_parameter.csv"))

label <- c("'20-iter. random sampling'", 
           "'+ 30-iter.'~BO~'(x 50 runs)'",
           "italic(p)[peak]*','~italic(p)[mid]*','~italic(p)[trough]*','~italic(s)",
           "plain('s.t.')~italic(p)[peak]*','~italic(p)[mid]  < italic(p)[trough]")

g1 <- ggplot(data.frame(x=1, y=4:1, label=label), aes(x, y, label=label)) +
  geom_text(parse = TRUE) + ylim(-1,5) +
  theme_void()

prob_trans_df <- data.frame(Probability = matrix(c(0.85,0.15,0,0,0,0.8,0.2,0,0,0,0.85,0.15,0.1,0,0,0.9), ncol = 1),
                            From = rep(c("Rise", "Peak", "Fall", "Trough"), each = 4),
                            To = rep(c("Rise", "Peak", "Fall", "Trough"), 4),
                            label = "")
prob_trans_df$From <- factor(prob_trans_df$From, levels = c("Rise", "Peak", "Fall", "Trough")[4:1])
prob_trans_df$To <- factor(prob_trans_df$To, levels = c("Rise", "Peak", "Fall", "Trough"))
prob_trans_df$label[prob_trans_df$From == prob_trans_df$To] <- "italic(p)[plain(mid)]"
prob_trans_df$label[prob_trans_df$From == "Peak" & prob_trans_df$To == "Peak"] <- "italic(p)[plain(peak)]"
prob_trans_df$label[prob_trans_df$From == "Trough" & prob_trans_df$To == "Trough"] <- "italic(p)[plain(trough)]"
g2 <- ggplot(prob_trans_df, aes(To, From, fill = Probability, label = label)) + geom_tile() + 
  geom_text(parse = TRUE, size = 3) +
  scale_fill_viridis_c(option = "E", limits = c(0, 1), breaks = c(0, 1), name = "") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0),
        legend.position = c(-0.25,1), legend.justification = c(1,0.25)) +
  scale_x_discrete(position = "top") +
  labs(x = "To", y = "From", fill = "Probability") +
  guides(fill = guide_colorbar(barwidth = 0.4, barheight = 4)) + coord_fixed()


simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "trough"] <- "Trough"
simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "mid_down"] <- "Fall"
simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "mid_up"] <- "Rise"
simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "peak"] <- "Peak"
simulated_and_actual_signal$Event <- factor(simulated_and_actual_signal$Event, c("Rise", "Peak", "Fall", "Trough")[c(4,3,1,2)])
g3 <- ggplot(simulated_and_actual_signal, aes(Time, Event, group = 1)) + geom_step() +
  geom_hline(yintercept = 1:4, color = "gray90", linetype = "dashed") +
  geom_step(linewidth = 0.25) + theme_classic(base_size = 12) +
  geom_text(
    data = data.frame(Time = 75, y = 4.3),
    aes(x = Time, y = y, label = "bold(Provisional)~state~generation~by~'first-order'~Markov~chain"),
    parse = TRUE,
    size = 3
  ) + theme(axis.title = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank())
g4 <- ggplot(simulated_and_actual_signal, aes(Time, y_true)) +
  geom_line() + theme_classic(base_size = 12) + ylab(expression(italic(y)[plain(true)])) +
  geom_text(aes(y = 1.2, label = label), data.frame(Time = 75, label = "Spline interpolation"), size = 3) +
  theme(axis.title.x = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank())
g5 <- ggplot(simulated_and_actual_signal, aes(Time, y_obs)) +
  geom_hline(yintercept = 0, color = "gray90") +
  geom_line(linewidth = 0.25) + theme_classic(base_size = 10) + 
  ylab(expression(italic(y)[plain(sim)] * " (scaled)")) +
  geom_text(aes(y = 7.4, label = label), 
            data.frame(Time = 75, label = "+~Noise~f[italic(s)](y[true](t))"), 
            size = 3, parse = T) + ylim(-1.5, 7.6) +
  theme(axis.line.y = element_blank(), axis.ticks = element_blank()) + xlab("Time (sec)")


f <- Mod(fft(simulated_and_actual_signal$y_obs)) ^ 2
f <- f[((1:length(f))/length(f)) < 0.1] / length(f)
g7 <- ggplot(data.frame(Power = f, Hz = (1:length(f))/150), aes(Hz, Power)) + geom_line() +
  scale_x_continuous(limits = c(0, 0.1), breaks = seq(0, 0.1, 0.02), labels = seq(0, 100, 20), name = "mHz") +
  scale_y_continuous(breaks = seq(0,10,2), name = "Power (a.u.)", limits = c(0, 10)) + theme_classic(base_size = 12) + 
  geom_text(aes(label = label), data.frame(Hz = 0.05, label = "FFT of the simulated signal", Power = 9), size = 3)
g8 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), Power, fill = Type)) + 
  geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
  theme_minimal(base_size = 12) + ylab(paste0("Power (a.u.)")) +
  scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
  coord_cartesian(ylim = c(0, 20)) +
  theme(legend.position = c(1,1), legend.justification = c(1,0.7)) +
  scale_fill_manual(values = c("orange", "lightblue"), name = "",
                    labels = c("Observed\n(n=9; 1,183 bouts)", "Simulated\n(1,200 bouts)")) +
  ggtitle("Repeat state generation many times,\ncompare with observed distribution") +
  theme(plot.title = element_text(size = 10, hjust = 0.5))


grid_df$Score_bin <- cut(-grid_df$Score, breaks = c(0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 100), include.lowest = T)
grid_df <- grid_df %>% group_by(Stage) %>% mutate(Rank = rank(Score))
g10 <- ggplot(grid_df, aes(UMAP1, UMAP2)) +
  geom_point(aes(color = Rank, size = Score_bin)) +
  scale_color_gradient(low = "gray92", high = "orange", breaks = c(1, 2500), labels = c(2500, 1)) +
  scale_size_manual(values = seq(0.25, 1, length.out = 6)[6:1], name = "wsKL") + 
  facet_wrap( ~ paste0("\n", Stage), scales = "free") + theme_void(base_size = 12) +
  geom_path(aes(x,y), data.frame(x=c(-8,-8,-6),y=c(-5.5,-7.5,-7.5),Stage="NREM"),color = "black",
            arrow = arrow(length = unit(0.25, "lines"), ends = "both")) +
  geom_text(aes(x,y,label=label), data.frame(x=c(-5.5,-8),y=c(-7.5,-5),label=c("UMAP1","UMAP2"),Stage="NREM"),
            color = "black", angle = c(0, 90), size = 3, hjust = c(0, 0)) +
  guides(color = guide_colorbar(barwidth = 3, barheight = 0.6, direction = "horizontal",
                                title.position = "top"),
         size = guide_legend(keyheight = unit(0.5, "lines")))

best_sub_prob <- best_sub %>% 
  group_by(Stage, Seed) %>%
  dplyr::filter(Value == max(Value)) %>% 
  group_by(Stage) %>%
  mutate(Rank = rank(-Value)) %>%
  ungroup() %>%
  pivot_longer(c(5,6,10,11), names_to = "Parameter", values_to = "val") %>%
  dplyr::filter(Rank < 6)
best_sub_prob$Parameter <- factor(best_sub_prob$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))
best_sub_prob <- rbind(subset(best_sub_prob, Rank != 1), subset(best_sub_prob, Rank == 1))
param_labeller <- as_labeller(c(
  prob_peak   = "italic(p)[plain(peak)]",
  prob_mid    = "italic(p)[plain(mid)]",
  prob_trough = "italic(p)[plain(trough)]",
  slope      = "italic(s)"
), default = label_parsed)
g12 <- ggplot(best_sub_prob, aes(Stage, val, color = Rank != 1)) +
  facet_wrap(~Parameter, scales = "free", nrow = 1, labeller = param_labeller) +
  scale_color_manual(values = c("red", "gray30"), name = "",
                     labels = c("wsKL Rank 1 (minimum)", "wsKL Rank 2–5")) +
  theme_minimal(base_size = 12) +
  geom_text_repel(aes(label = round(val, 3)), subset(best_sub_prob, Rank == 1), 
                  color = "black", size = 3, 
                  nudge_x = ifelse(subset(best_sub_prob, Rank == 1)$Stage == "NREM", 0.75, -0.75),
                  nudge_y = ifelse(subset(best_sub_prob, Rank == 1)$Parameter == "prob_trough", -0.01, -0.05),
                  segment.curvature = -0.1,
                  segment.ncp = 1,
                  segment.angle = 20) +
  geom_point() + ylab("Value") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank(),
        axis.title.x = element_blank(), legend.position = "top",
        legend.margin = margin(b = -5), legend.box.margin = margin(b = -5))


p1 <- ((wrap_elements(full = g1)/g2) | (g3/g4/g5) | ((g7/g8) + plot_layout(heights = c(1,1.5)))) +
  plot_layout(width = c(1,1.75,1.75))

p <- (p1 / ((wrap_elements(full = g10) | wrap_elements(full = g12)) + 
          plot_layout(width = c(1,1.5)))) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_BO_process.png"), plot = p,
       width = 11, height = 7)


duration_df <- rbind(read.csv(paste0("data/figure/", script_prefix, "_NREM_duration_distribution.csv")),
                     read.csv(paste0("data/figure/", script_prefix, "_Wake_duration_distribution.csv")))
weight_df <- rbind(read.csv(paste0("data/figure/", script_prefix, "_NREM_KL_weight.csv")),
                     read.csv(paste0("data/figure/", script_prefix, "_Wake_KL_weight.csv")))
weight_df$Stage <- rep(c("NREM", "Wake"), each = 20)
simu_dist <- read.csv(paste0("data/figure/", script_prefix, "_W_sigma_simulated_at_best_parameter.csv"))

g13 <- ggplot(duration_df, aes(Duration / 60)) +
  geom_histogram(aes(fill = Type), position = position_dodge()) +
  geom_density(aes(y = after_stat(density) * rep(c(750, 3000), each = 1024), color = Type), linewidth = 1) +
  facet_wrap( ~ Stage, scales = "free") +
  scale_fill_manual(values = c("orange", "lightblue"), name = "") +
  scale_color_manual(values = c("orange", "lightblue"), name = "") +
  theme_minimal(base_size = 12) + labs(x = "Duration (min)", y = "Count") +
  theme(legend.position = c(1,1), legend.justification = c(1,0.7))

scales::hue_pal()(3) # "#F8766D" "#00BA38" "#619CFF"

g14 <- ggplot(weight_df, aes(mHz, Weight, color = Stage)) + geom_line(linewidth = 1.5) +
  scale_color_manual(values = c("#F8766D", "#619CFF")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = c(1,1), legend.justification = c(1,1)) +
  ggtitle("")

g16 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), Power, fill = Type)) + 
  geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
  theme_minimal(base_size = 12) + ylab(paste0("\nPower (a.u.)")) +
  scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
  coord_cartesian(ylim = c(0, 40)) +
  theme(legend.position = c(1,1), legend.justification = c(1,0.7)) +
  scale_fill_manual(values = c("orange", "lightblue"), name = "",
                    labels = c("Observed\n(n=9; 252 bouts)", "Simulated\n(250 bouts)")) +
  theme(plot.title = element_text(size = 10, hjust = 0.5)) +
  ggtitle("")

(wrap_elements(full = g13) | wrap_elements(full = g14) | wrap_elements(full = g16)) + 
  plot_layout(widths = c(1.5,0.75,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_BO_process_Wake.png"), width = 11, height = 2.3)

