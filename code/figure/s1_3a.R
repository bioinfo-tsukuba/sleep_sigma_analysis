library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

simulated_and_actual_signal <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_example.csv"))
simu_dist <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_at_best_parameter.csv"))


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
  theme(axis.title.x = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank()) +
  scale_y_continuous(breaks = c(-1,1), labels = c(0,1))
g5 <- ggplot(simulated_and_actual_signal, aes(Time, y_obs)) +
  geom_hline(yintercept = 0, color = "gray90") +
  geom_line(linewidth = 0.25) +
  theme_classic(base_size = 10) +
  ylab(expression(italic(y)[plain(sim)] * " (scaled)")) +
  geom_text(
    data = data.frame(Time = 75, y = 7.4),
    aes(Time, y, label =
          'italic(y)[sim](t) * " ~ " *
          LogNormal(log(1 + italic(y)[true](t)), 0.2 + italic(s) * italic(y)[true](t))'
    ),
    size = 3, parse = TRUE
  ) +
  coord_cartesian(ylim = c(-1.5, 7.6)) +
  theme(axis.line.y = element_blank(), axis.ticks = element_blank()) +
  xlab("Time (sec)")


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


pareto <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))
pareto_sum <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto_summary.csv"))
pareto_param <- read.csv(paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))
pareto_param$Parameter <- factor(pareto_param$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))

g9 <- ggplot(mapping = aes(KL, km)) +
  geom_point(data = dplyr::filter(pareto, !pareto), alpha = 0.35) +
  geom_point(aes(color = seed), dplyr::filter(pareto, pareto), size = 2.5) +
  geom_step(
    data = dplyr::filter(pareto, pareto) %>% arrange(KL, km),
    aes(KL, km),
    inherit.aes = FALSE
  ) + theme_minimal(base_size = 12) + theme(legend.position = "") +
  scale_color_manual(values = col8[c(1,2,4,5,8)]) +
  labs(
    x = "Mean wsKL",
    y = expression(paste("Mean of |log"[2], "(", frac(N[obs], N[sim]), ")| avg."))
  )


g10 <- ggplot(mapping = aes(KL, km, color = seed)) + 
  geom_text_repel(aes(label = "Bootstrap null by\nobserved data\n(50 generations)"), 
                  subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", size = 3, nudge_x = 0.03, nudge_y = 0.03) +
  geom_point(data = subset(pareto_sum, seed %in% pareto$seed[pareto$pareto])) +
  geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), width = 0) +
  geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), height = 0) + 
  scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Seed", labels = c(11,29,37,48,50)) +
  geom_point(data = subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10") +
  geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", width = 0) +
  geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", height = 0) +
  theme_minimal(base_size = 12) +
  labs(y = expression("Mean" %+-% "s.d."), x = expression("Mean" %+-% "s.d."))

param_labeller <- as_labeller(c(
  prob_peak   = "italic(p)[plain(peak)]",
  prob_mid    = "italic(p)[plain(mid)]",
  prob_trough = "italic(p)[plain(trough)]",
  slope      = "italic(s)"
), default = label_parsed)
g11 <- ggplot(pareto_param, aes(1, Value, color = factor(Seed))) + geom_point() +
  facet_wrap(~Parameter, scales = "free", nrow = 1, labeller = param_labeller) + theme_minimal(base_size = 12) +
  scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Seed", labels = c(11,29,37,48,50)) +
  theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank(),
        axis.text.x = element_blank(), axis.title.x = element_blank()) +
  scale_y_continuous(expand = expansion(mult = c(0.15,0.2)))


p2 <- g9 | g10


p1 <- ((wrap_elements(full = g1)/g2) | (g3/g4/g5) | ((g7/g8) + plot_layout(heights = c(1,1.5)))) +
  plot_layout(width = c(1,1.75,1.75))

p <- (p1 / ((wrap_elements(full = p2) | wrap_elements(full = g11)) + 
          plot_layout(width = c(1.25,1)))) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_BO_process.png"), plot = p,
       width = 11, height = 7)

