library(ggrepel)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))

# main fig 1 
{
    lightning <- data.frame(
      x = c(0.00, 0.05, -0.025, 0.1, 0.05, 0.125) * (-2),
      y = c(0.00, -0.33, -0.66, -1.00, -0.67, -0.33) * 0.5
    )
    p0 <- ggplot(mapping = aes(x,y)) +
      geom_text(aes(label = label), 
                data.frame(x = c(0,3.75,8.75,12),
                           y = 0.5,
                           label = c("Observation model", "Data generation", "SSSI framework", "Application")),
                size = 5) +
      geom_label(aes(label = label, fill = progress),
                 data.frame(x = 1.45, y = 0, progress = 1,
                            label = "\nA process \n↓       \n σ power ~ LogNormal \n"),
                 hjust = 1, vjust = 1, alpha = 0.5) +
      geom_path(aes(group = group),
                data.frame(x = c(1.55,2.2,1.55,2.2), y = c(-0.375,-0.375,-2,-2), group = c(1,1,2,2)),
                arrow = arrow(length = unit(0.3, "lines"))) +
      geom_polygon(
        data = lightning,
        aes(x = x + 2, y = y - 1.325),
        fill = "yellow",
        color = "black"
      ) +
      geom_label(aes(label = label, fill = progress),
                 data.frame(x = 3.75, y = c(0, -1.575), progress = c(2,5),
                            label = c(" Simulated process & \nσ power", " Perturbed process & \nσ power")),
                 vjust = 1, alpha = 0.5) +
      geom_path(aes(group = group),
                data.frame(x = c(5.3,7.3), y = c(-0.375,-0.6), group = c(1,1)),
                arrow = arrow(length = unit(0.3, "lines"))) +
      geom_text(aes(label = label), 
                data.frame(x = 6.3, y = -0.3, label = "Benchmark"),
                vjust = 0) +
      geom_label(aes(label = label, fill = progress),
                 data.frame(x = 8.75, y = 0, progress = 3,
                            label = " Loess smoothing \n+\n Hilbert phase motifs "),
                 vjust = 1, alpha = 0.5) +
      geom_path(aes(group = group),
                data.frame(x = c(10.15,10.9), y = c(-0.7,-0.7), group = c(1,1)),
                arrow = arrow(length = unit(0.3, "lines"))) +
      geom_label(aes(label = label, fill = progress),
                 data.frame(x = 12, y = 0, progress = 4,
                            label = "\n Mouse NREM \n\nHuman N2\n"),
                 vjust = 1, alpha = 0.5) +
      geom_path(aes(group = group),
                data.frame(x = c(5.3,11.25), y = c(-2,-2), group = c(1,1)),
                arrow = arrow(length = unit(0.3, "lines"))) +
      geom_text(aes(label = "Evaluation of artifacts of SSSI"), 
                data.frame(x = 6, y = -2.3),
                hjust = 0) +
      scale_fill_gradient(low = "lightblue", high = "orange", name = "Study progress  ") +
      theme_void() + xlim(-1.5,13) + ylim(-3,1.25)
    
    
    
    script_prefix <- "s1_3"
    
    simulated_and_actual_signal <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_example.csv"))
    simu_dist <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_at_best_parameter.csv"))
    
    
    simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Trough"] <- "Low"
    simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Peak"] <- "High"
    simulated_and_actual_signal$Event[simulated_and_actual_signal$Event %in% c("Rise", "Fall")] <- "Up/Down"
    simulated_and_actual_signal$Event <- factor(simulated_and_actual_signal$Event, c("High", "Up/Down", "Low")[c(3,2,1)])
    simulated_and_actual_signal <- subset(simulated_and_actual_signal, Time <= 100)
    g2 <- ggplot(simulated_and_actual_signal, aes(Time, Event, group = 1)) + geom_step() +
      geom_hline(yintercept = 1:3, color = "gray90", linetype = "dashed") +
      geom_step(linewidth = 0.25) + theme_classic(base_size = 10) +
      theme(axis.title = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank()) +
      geom_text(data = data.frame(Time = 50, y = 4), aes(x = Time, y = y, label = "\nScaffold ~ Malcov Chain"),size = 3)
    
    g3 <- ggplot(simulated_and_actual_signal, aes(Time, y_true)) +
      geom_line() + theme_classic(base_size = 10) + 
      geom_text(aes(y = 1.35, label = label), data.frame(Time = 50, label = "Underlying~process~(italic(sigma)[~~plain(proc)])"), size = 3, parse = T) +
      theme(axis.title = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank()) +
      scale_y_continuous(breaks = c(-1,1), labels = c(0,1), limits = c(-1.1, 1.5))
    
    g4 <- ggplot(simulated_and_actual_signal, aes(Time, y_obs)) +
      geom_hline(yintercept = 0, color = "gray90") +
      geom_line(linewidth = 0.25) +
      theme_classic(base_size = 10) +
      geom_text(
        data = data.frame(Time = 50, y = 7),
        aes(Time, y, label = "Simulated~italic(sigma)~~power~(italic(sigma)[~~plain(sim)])"),
        size = 3, parse = TRUE
      ) +
      coord_cartesian(ylim = c(-1.5, 7.6)) +
      theme(axis.line.y = element_blank(), axis.ticks = element_blank(), axis.title.y = element_blank()) +
      xlab("Time (sec)")
    
    g5 <- ggplot(data.frame(x = 1,y = seq(1,0,length.out=100),progress = seq(1,2,length.out=100),group = 1),
                 aes(x,y,color=progress,group=group)) + geom_path(linewidth = 1) +
      geom_segment(aes(x=1,y=0.02,xend=1,yend=0),arrow = arrow(length = unit(0.3,"lines"))) +
      scale_color_gradient(low = "lightblue", high = "orange", limits = c(1,5)) +
      theme_void() + theme(legend.position = "")
    
    p1 <- ((g2 / g3 / g4) | g5) + plot_layout(width = c(6,1))
    
    
    
    script_prefix <- "s1_4"
    out_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))
    smooth_simu_df <- read.csv(paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))
    df <- data.frame(y = c(smooth_simu_df$y_obs[seq(1,400,2)], smooth_simu_df$y_true_scaled[seq(1,400,2)],
                           smooth_simu_df$Smooth[seq(1,400,2)]),
                     Type = rep(c("y_sim", "y_true", "Loess"), each = 200),
                     Time = rep(1:200, 3))
    df$Type <- factor(df$Type, levels = c("y_sim", "y_true", "Loess"))
    
    g1 <- ggplot(df, aes(Time / 60, y, color = Type, linewidth = Type)) + 
      geom_line() + theme_minimal(base_size = 10) + labs(x = "Time (min)", y = "Power (z.s.)", color = "") +
      scale_color_manual(values = c("gray60", "gray30", "pink"),
                         labels = c(
                           expression(italic(sigma)[~~sim]),
                           expression(Scaled~italic(sigma)[~~proc]~(italic(sigma)[~~ref])),
                           expression(Smoothed~italic(sigma)[~~sim]~with~Loess))) +
      coord_cartesian(ylim = c(-1, 4.5)) +
      scale_linewidth_manual(values = c(0.25, 0.5, 1, 1)) + guides(linewidth = "none") +
      theme(panel.grid.minor.y = element_blank(), legend.text = element_text(hjust = 0))
    
    df <- df %>% group_by(Type) %>% mutate(Phase = hilbert_phase_custom(y))
    df$Phase <- factor(df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    df_sub <- subset(df, Time < 100)
    
    g2 <- ggplot(df_sub, aes(Time, y)) + 
      geom_line(aes(color = Type)) + theme_void() + facet_grid(Type~.) +
      geom_text(aes(101,0,label=label), 
                data.frame(label = "...",Type=factor(c("y_sim", "y_true", "Loess"),c("y_sim", "y_true", "Loess"))), 
                hjust = 0) +
      scale_color_manual(values = c("gray60", "gray30", "pink")) +
      theme(legend.position = "", strip.text = element_blank()) + xlim(0,105)
    g3 <- ggplot(mapping = aes(x,y)) + 
      geom_path(data = data.frame(x = rep(c(0,1),3),y = 1,group = rep(1:3,each=2)), 
                linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
      geom_text(aes(label = label), data.frame(x = rep(0.5,3),y = 1.1,group = 1:3,label = "HT"), size = 3,vjust = 0) +
      theme_void() + theme(legend.position = "") + facet_grid(group~.) +
      theme(legend.position = "", strip.text = element_blank()) + ylim(0.9,1.5) + xlim(-0.25,1.1)
    g4 <- ggplot(df_sub, aes(Time, 1)) + 
      geom_bar(aes(fill = Phase), stat = "identity", width = 1) + theme_void() + facet_grid(Type~.) +
      geom_text(aes(101,0.7,label=label), 
                data.frame(label = "...",Type=factor(c("y_sim", "y_true", "Loess"),c("y_sim", "y_true", "Loess"))), 
                hjust = 0) +
      geom_text(aes(0,2,label=label), 
                data.frame(label=c("italic(M)[baseline]","italic(M)[ref]","italic(M)[estimated~via~Loess]"),
                           Type=factor(c("y_sim", "y_true", "Loess"),c("y_sim", "y_true", "Loess"))), 
                hjust = 0, parse = T) +
      scale_fill_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "") +
      theme(strip.text = element_blank(), legend.text = element_text(size = 8),
            legend.position = c(1,1), legend.justification = c(1,0.3)) +
      ylim(-0.25,4) + xlim(0,106) +
      guides(fill = guide_legend(keywidth = unit(0.6, "lines"), keyheight = unit(0.6, "lines"), nrow = 2,byrow = TRUE))
    g5 <- ggplot() +
      geom_text(aes(1,1,label = "Benchmark to\ndetermine SSSI"), size = 4) +
      geom_text(aes(1,-1,label = "italic(M)[ref]~vs~italic(M)[est.~via~Loess]"),parse = T, size = 3) +
      geom_text(aes(1,-2,label = "italic(M)[ref]~vs~italic(M)[est.~via~Butterworth]"),parse = T, size = 3) +
      geom_text(aes(0.9,-3,label = "..."),angle = 90) +
      theme_void() +
      ylim(-3.25,1.4) + xlim(0,2)
    g6 <- wrap_elements(full = ((g2 | g3 | g4) + plot_layout(widths = c(5,1,5))))
    g7 <- wrap_elements(full = ((g6 | g5) + plot_layout(widths = c(9,4))))
    p2 <- (g1 / g7) + plot_layout(height = c(1,3))
    
    
    
    
    simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Trough"] <- "Low"
    simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Peak"] <- "High"
    simulated_and_actual_signal$Event[simulated_and_actual_signal$Event %in% c("Rise", "Fall")] <- "Up/Down"
    simulated_and_actual_signal$Event <- factor(simulated_and_actual_signal$Event, c("High", "Up/Down", "Low")[c(3,2,1)])
    simulated_and_actual_signal <- subset(simulated_and_actual_signal, Time <= 50)
    g1 <- ggplot(simulated_and_actual_signal, aes(Time, Event, group = 1)) + geom_step() +
      geom_hline(yintercept = 1:3, color = "gray90", linetype = "dashed") +
      geom_step(linewidth = 0.25) + theme_classic(base_size = 10) +
      geom_polygon(data = lightning,aes(x = x * 15 + 50, y = y * 1.5 + 2.9),fill = "yellow",color = "black") +
      theme(axis.title = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
            axis.text.x = element_blank(), plot.title = element_text(size = 10, hjust = 0.5)) +
      geom_text(aes(y = 3.75, label = label), data.frame(Time = 50, label = "Add biological effect"), size = 3, hjust = 1) +
      ggtitle("Artifact analyses") +
      scale_y_discrete(expand = expansion(mult = 0, 1.1))
    
    g2 <- ggplot() +
      geom_text(aes(0.75,1,label = "↓")) +
      geom_text(aes(2.25,1,label = "↓")) +
      geom_text(aes(0.75,0,label = "italic(M)[ref]"),parse = T) +
      geom_text(aes(2.25,0,label = "italic(M)[est.~via~SSSI]"),parse = T) +
      geom_text(aes(0.75,-1,label = "↓")) +
      geom_text(aes(2.25,-1,label = "↓")) +
      geom_text(aes(1.5,-2,label = "Estimate~biological~effects~italic(E)"),parse = T) +
      geom_text(aes(1.5,-3,label = "↓")) +
      geom_text(aes(1.5,-4,label = "SSSI~artifact == italic(E)[est.] - italic(E)[ref]"), parse = T) +
      theme_void() +
      ylim(-4.25,1.05) + xlim(0,3)
    
    
    p2_5 <- (wrap_elements(full = g1) / g2) + plot_layout(heights = c(1,2))
    
    
    
    p3 <- (p0 / ((wrap_elements(full = p1) | wrap_elements(full = p2) | wrap_elements(full = p2_5)) + plot_layout(widths = c(1.25,2,0.5)))) +
      plot_layout(heights = c(1,1.5))
    p3 <- wrap_elements(p3)
    
    p3 <- p3 +
      labs(caption = "SSSI: Sleep Sigma Structure Identification; HT: Hilbert transform") +
      theme(
        plot.caption = element_text(hjust = 0.1, size = 10)
      )
    
    
    script_prefix <- "s1_5"
    
    
    example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
    example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
    example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    
    sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase.csv"))
    sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration.csv"))
    phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode.csv"))
    phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode.csv"))
    phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    
    transition_df <- read.csv(paste0("data/figure/", script_prefix, "_transition_per_episode.csv"))
    transition_df$Pattern <- rep(c("Forward", "Loop", "Skip", "Backward"), each = 4)[
      match(transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                       "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))]
    transition_df$Direction <- gsub("1", "Rise", transition_df$Direction)
    transition_df$Direction <- gsub("2", "Peak", transition_df$Direction)
    transition_df$Direction <- gsub("3", "Fall", transition_df$Direction)
    transition_df$Direction <- gsub("4", "Trough", transition_df$Direction)
    transition_df$Direction <- factor(transition_df$Direction, levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                                          "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                                          "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                                          "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))
    
    
    g2 <- (
      example_df %>% dplyr::filter(data.ID == "M27904") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
        ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
        ylab(expression(mu * V)) + ggtitle("Mouse NREM sleep EEG") +
        scale_y_continuous(breaks = c(-200,0,200)) +
        theme_classic(base_size = 12) + theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
                                              axis.ticks.x = element_blank(), axis.text.x = element_blank())
    ) / (
      example_df %>% dplyr::filter(data.ID == "M27904") %>%
        ggplot(aes(Time - 0.5, Sigma)) +
        geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
        geom_line(linewidth = 0.25) +
        geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
        scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
        scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
        theme_classic(base_size = 12) + ylab(expression(italic(sigma)[~~obs])) + theme(legend.position = "")
    ) + plot_layout(heights = c(1, 1.25))
    g3 <- (
      example_df %>% dplyr::filter(data.ID == "M24355") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
        ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
        theme_classic(base_size = 12) + ylab("") + ggtitle("Mouse NREM sleep EEG") +
        theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
              axis.ticks.x = element_blank(), axis.text.x = element_blank())
    ) / (
      example_df %>% dplyr::filter(data.ID == "M24355") %>%
        ggplot(aes(Time - 0.5, Sigma)) +
        geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
        geom_line(linewidth = 0.25) +
        geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
        scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
        scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
        theme_classic(base_size = 12) + theme(axis.title.y = element_blank())
    ) + plot_layout(heights = c(1, 1.25))
    
    
    
    script_prefix <- "s2_3"
    
    example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
    example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
    example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    
    
    sigma_power_phase <- read.csv(paste0("data/figure/", script_prefix, "_sigma_power_by_phase.csv"))
    sigma_power_phase$Phase <- factor(sigma_power_phase$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    phase_duration <- read.csv(paste0("data/figure/", script_prefix, "_phase_duration.csv"))
    phase_duration$Phase <- factor(phase_duration$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    phase_ratio <- read.csv(paste0("data/figure/", script_prefix, "_phase_ratio_per_episode.csv"))
    phase_ratio$Phase <- factor(phase_ratio$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    phase_count <- read.csv(paste0("data/figure/", script_prefix, "_phase_count_per_min_per_episode.csv"))
    phase_count$Phase <- factor(phase_count$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
    
    transition_df <- read.csv(paste0("data/figure/", script_prefix, "_transition_per_episode.csv"))
    transition_df$Pattern <- rep(c("Forward", "Loop", "Skip", "Backward"), each = 4)[
      match(transition_df$Direction, c("1->2", "2->3", "3->4", "4->1", "1->1", "2->2", "3->3", "4->4",
                                       "1->3", "2->4", "3->1", "4->2", "1->4", "2->1", "3->2", "4->3"))]
    transition_df$Direction <- gsub("1", "Rise", transition_df$Direction)
    transition_df$Direction <- gsub("2", "Peak", transition_df$Direction)
    transition_df$Direction <- gsub("3", "Fall", transition_df$Direction)
    transition_df$Direction <- gsub("4", "Trough", transition_df$Direction)
    transition_df$Direction <- factor(transition_df$Direction, levels = c("Rise->Rise","Peak->Peak","Fall->Fall","Trough->Trough",
                                                                          "Rise->Peak","Peak->Fall","Fall->Trough","Trough->Rise",
                                                                          "Rise->Trough","Peak->Rise","Fall->Peak","Trough->Fall",
                                                                          "Rise->Fall","Peak->Trough","Fall->Rise","Trough->Peak"))
    
    g4 <- (
      example_df %>% dplyr::filter(data.ID == "10_Larraz_Healthy_15") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
        ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
        ylab(expression(mu * V)) + ggtitle("Human N2 sleep EEG") +
        scale_y_continuous(breaks = c(200,300,400)) +
        theme_classic(base_size = 12) + theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
                                              axis.ticks.x = element_blank(), axis.text.x = element_blank())
    ) / (
      example_df %>% dplyr::filter(data.ID == "10_Larraz_Healthy_15") %>%
        ggplot(aes(Time - 0.5, Sigma)) +
        geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
        geom_line(linewidth = 0.25) + 
        geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
        scale_x_continuous(breaks = seq(0, 300, 50), name = "Time (sec)") +
        scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "Motif") +
        theme_classic(base_size = 12) + ylab(expression(italic(sigma)[~~obs])) + theme(legend.position = "")
    ) + plot_layout(heights = c(1, 1.25))
    
    g5 <- (
      example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48") %>% pivot_longer(2:17, names_to = "EEG", values_to = "Voltage") %>%
        ggplot(aes(1 : length(Voltage) - 0.5, Voltage)) + geom_line(linewidth = 0.1, color = "gray20") + 
        theme_classic(base_size = 12) + ylab("") +ggtitle("Human N2 sleep EEG") +
        scale_x_continuous(expand = expansion(mult = c(0.025,0.025))) +
        theme(axis.title.x = element_blank(), axis.line.x = element_blank(),
              axis.ticks.x = element_blank(), axis.text.x = element_blank())
    ) / (
      example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48") %>%
        ggplot(aes(Time - 0.5, Sigma)) +
        geom_line(aes(y = Smooth), color = "pink", linewidth = 1.5) + 
        geom_line(linewidth = 0.25) +
        geom_path(aes(y = -2, group = 1, color = Phase), linewidth = 3) +
        scale_x_continuous(breaks = seq(0, 600, 50), name = "Time (sec)", expand = expansion(mult = c(0.025,0.025))) +
        scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
        theme_classic(base_size = 12) + theme(legend.position = "", axis.title.y = element_blank())
    ) + plot_layout(heights = c(1, 1.25))
    
    
    p4 <- ((wrap_elements(full = g2) | wrap_elements(full = g3)) + plot_layout(widths = c(2,3))) /
      ((wrap_elements(full = g4) | wrap_elements(full = g5)) + plot_layout(widths = c(1.1,3)))
    
    p5 <- (p3 / p4) +
      plot_layout(height = c(1.2,1)) +
      plot_annotation(tag_levels = "a") &
      theme(plot.tag = element_text(face = 'bold', size = 20))
    
    
    ggsave(paste0("figure/0m_fig_1_graphical_abstract.png"), plot = p5, width = 11, height = 10)
  }

# main fig 1 v2
{
  lightning <- data.frame(
    x = c(0.00, 0.05, -0.025, 0.1, 0.05, 0.125) * (-2),
    y = c(0.00, -0.33, -0.66, -1.00, -0.67, -0.33) * 0.5
  )
  triangle <- data.frame(
    x = c(0, 0.05, 0.025, 0),
    y = c(0, 0, 0.025, 0)
  )
  
  script_prefix <- "s1_5"
  example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
  example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
  example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  m_df <- example_df %>% dplyr::filter(data.ID == "M27904")
  
  script_prefix <- "s2_3"
  
  example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
  example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
  example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  h_df <- example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48")
  
  script_prefix <- "s1_3"
  
  simulated_and_actual_signal <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_example.csv"))
  simu_dist <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_at_best_parameter.csv"))
  
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Trough"] <- "Low"
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Peak"] <- "High"
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event %in% c("Rise", "Fall")] <- "Up/Down"
  simulated_and_actual_signal$Event <- factor(simulated_and_actual_signal$Event, c("High", "Up/Down", "Low")[c(3,2,1)])
  simulated_and_actual_signal <- subset(simulated_and_actual_signal, Time <= 75)
  simulated_and_actual_signal$Phase <- hilbert_phase_custom(simulated_and_actual_signal$y_true_scaled)
  
  
  
  p0 <- ggplot(mapping = aes(x,y)) + xlim(-1.5,13.5) + ylim(-4,1.25) +
    theme_void() + 
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    
    geom_text(aes(label = label), 
              data.frame(x = c(2,10), y = 1.15,
                         label = c("Simulation", "Investigation")),
              size = 6) +
    geom_text(aes(label = label), 
              data.frame(x = c(0,4,8,12), y = 0.5,
                         label = c("Observation~model", "Data~synthesis", "Motif~Estimation~(ME)", "Real~data~italic(sigma)[~~real]")),
              size = 5, parse = T) +
    geom_label(aes(label = label),
               data.frame(x = 0, y = 0.2,
                          label = "                                                \n\n\n\n\n\n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_step(aes(Time*0.03-1.15, as.numeric(Event)*0.15-1, group = 1), simulated_and_actual_signal) +
    geom_line(aes(Time*0.03-1.15, y_true*0.15-2.25), simulated_and_actual_signal) +
    geom_text(aes(0,-0.25,label="Scaffold ~ Markov Chain")) +
    geom_text(aes(0,-1.75,label="Underlying~process~(italic(sigma)[~~proc])"), parse = T) +
    geom_text(aes(0, -3.25, label = "italic(sigma)~~pow.~'~'~italic(LN)*\"(\"*med[sigma[~~proc]]*\", \"*sd[sigma[~~proc]]*\")\""), parse = TRUE) +
    geom_polygon(aes(x = (x - 0.025) * 10, y = -y*5-1.2), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_polygon(aes(x = (x - 0.025) * 10, y = -y*5-2.7), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    
    geom_polygon(aes(x = y * 7 + 2.15, y = -x*7.5-0.45), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_label(aes(label = label),
               data.frame(x = 4, y = 0.2,
                          label = "                                     \n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_text(aes(label = label),data.frame(x = 4, y = -0.25 ,label = "italic(sigma)[~~syn]"), parse = T) +
    geom_line(aes(Time*0.03+2.85, y_obs*0.15-1.5), simulated_and_actual_signal) +
    
    geom_polygon(aes(x = -y * 7 + 10.2, y = -x*7.5-0.45), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_label(aes(label = label),
               data.frame(x = 12, y = 0.2,
                          label = "                                       \n\n\n\n\n\n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_text(aes(12,-0.25,label="Mouse~NREM~italic(sigma)~~pow."), parse = T) +
    geom_text(aes(12,-2.25,label="Human~N2~italic(sigma)~~pow."), parse = T) +
    geom_line(aes(Time*0.03+10.875, Sigma*0.15-1.4), subset(m_df, Time < 75)) +
    geom_line(aes(Time*0.03+10.875, Sigma*0.15-3.5), subset(h_df, Time < 75)) +
    
    geom_polygon(aes(x = y * 7 + 5.75, y = -x*7.5-0.45), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_label(aes(label = label),
               data.frame(x = 8, y = 0.2,
                          label = "                                                 \n\n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_text(aes(label = label),data.frame(x = 8, y = -0.25 ,label = "'Loess + HT → motifs'~italic(M)"), parse = T) +
    geom_path(aes(Time*0.025+7.75, -2, group = 1, color = Phase), subset(h_df, Time < 75), linewidth = 3, show.legend = F) +
    geom_path(aes(Time*0.025+7.75, -1.4, group = 1, color = Phase), subset(m_df, Time < 75), linewidth = 3, show.legend = F) +
    geom_path(aes(Time*0.025+7.75, -0.8, group = 1, color = Phase), subset(simulated_and_actual_signal, Time < 75), linewidth = 3, show.legend = F) +
    geom_text(aes(label = label),
              data.frame(x = 7.05, y = c(-0.8,-1.4,-2),
                         label = c("italic(M)[syn]","italic(M)[real~(mouse)]","italic(M)[real~(human)]")), 
              parse = T) +
    
    geom_polygon(aes(x = (x - 0.025) * 10 + 6.6, y = -y*5-2.65), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_polygon(aes(x = (x - 0.025) * 10 + 9.4, y = -y*5-2.65), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(x,y,label = label),
              data.frame(x=c(8,6.6,9.4),y=c(-2.7,-3.1,-3.1),label=c("Compare motif %","real vs syn.", "within real"))) +
    
    geom_polygon(aes(x = y * 7 + 2.15, y = -x*7.5-3.3), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_label(aes(label = label),
               data.frame(x = 4, y = -3.2,
                          label = "                                     \n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_text(aes(label = label),data.frame(x = 4, y = -3.65 ,label = "Perturbed~italic(sigma)[~~syn]"), parse = T) +
    geom_polygon(data = lightning,aes(x = x + 2.4, y = y-2.75),fill = "yellow",color = "black") +
    geom_text(aes(label = label),data.frame(x = 2.5, y = -2.75 ,label = "latent biological effects"), hjust = 0) +
    geom_curve(aes(x = 5.5, y = -3.65, xend = 8.6, yend = -3.175),
               curvature = 0.1, arrow = arrow(length = unit(0.3, "lines"))) +
    geom_text(aes(label = label),data.frame(x = 6.7, y = -3.85 ,label = "Mechanism inference"), hjust = 0)
  
  
  
  
  script_prefix <- "s1_4"
  out_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))
  smooth_simu_df <- read.csv(paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))
  df <- data.frame(y = c(smooth_simu_df$y_obs[seq(1,400,2)], smooth_simu_df$y_true_scaled[seq(1,400,2)],
                         smooth_simu_df$Smooth[seq(1,400,2)]),
                   Type = rep(c("y_sim", "y_true", "Loess"), each = 200),
                   Time = rep(1:200, 3))
  df$Type <- factor(df$Type, levels = c("y_sim", "y_true", "Loess"))
  df <- subset(df, Time <= 100)
  g1 <- ggplot(df, aes(Time, y, color = Type, linewidth = Type)) + 
    geom_line() + theme_minimal(base_size = 10) + labs(x = "Time (sec)", y = "Power (z.s.)", color = "") +
    scale_color_manual(values = c("gray60", "gray30", "pink"),
                       labels = c(
                         expression(italic(sigma)[~~syn]),
                         expression(Scaled~italic(sigma)[~~proc]~(italic(sigma)[~~tilde(proc)])),
                         expression(Processed~italic(sigma)[~~syn]~with~Loess))) +
    coord_cartesian(ylim = c(-1, 4.5)) +
    scale_linewidth_manual(values = c(0.25, 0.5, 1, 1)) + guides(linewidth = "none") +
    theme(panel.grid.minor.y = element_blank(), legend.text = element_text(hjust = 0), 
          legend.position = "top", legend.box.margin = margin(b = -15)) +
    guides(color = guide_legend(keywidth = unit(0.6, "lines"), keyheight = unit(0.2, "lines"), nrow = 3,byrow = TRUE))
  
  df <- df %>% group_by(Type) %>% mutate(Phase = hilbert_phase_custom(y))
  df$Phase <- factor(df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  df_sub <- df
  
  g2 <- ggplot(df_sub, aes(Time, y)) + 
    geom_line(aes(color = Type)) + theme_void() + facet_grid(Type~.) +
    scale_color_manual(values = c("gray60", "gray30", "pink")) +
    theme(legend.position = "", strip.text = element_blank()) + xlim(0,101)
  g3 <- ggplot(mapping = aes(x,y)) + 
    geom_path(data = data.frame(x = rep(c(0,1),3),y = 1,group = rep(1:3,each=2)), 
              linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(label = label), data.frame(x = rep(0.5,3),y = 1.1,group = 1:3,label = "HT"), size = 3,vjust = 0) +
    theme_void() + theme(legend.position = "") + facet_grid(group~., scales = "free_y") +
    theme(legend.position = "", strip.text = element_blank()) + ylim(0.9,1.5) + xlim(-0.25,1.1)
  g4 <- ggplot(df_sub, aes(Time, 1)) + 
    geom_bar(aes(fill = Phase), stat = "identity", width = 1) + theme_void() + facet_grid(Type~.) +
    geom_text(aes(0,2,label=label), 
              data.frame(label=c("italic(M)[baseline]","italic(M)[tilde(proc)]","italic(M)[syn~via~Loess]"),
                         Type=factor(c("y_sim", "y_true", "Loess"),c("y_sim", "y_true", "Loess"))), 
              hjust = 0, parse = T) +
    scale_fill_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "") +
    theme(strip.text = element_blank(), legend.text = element_text(size = 8),
          legend.position = c(1,1), legend.justification = c(1,0.3)) +
    ylim(-0.25,4) + xlim(0,101) +
    guides(fill = guide_legend(keywidth = unit(0.6, "lines"), keyheight = unit(0.6, "lines"), nrow = 1,byrow = TRUE))
  g5 <- ggplot() +
    geom_text(aes(1,-0.5,label = "Evaluation of procedures"), size = 4) +
    geom_text(aes(1,-2,label = "italic(M)[tilde(proc)]~vs~italic(M)[syn~via~Loess]~'→ F1 score'"),parse = T, size = 4) +
    geom_text(aes(1,-3.25,label = "italic(M)[tilde(proc)]~vs~italic(M)[syn~via~Butterworth]~'→ F1 score'"),parse = T, size = 4) +
    geom_text(aes(0.9,-4.5,label = "..."),angle = 90) +
    theme_void() +
    ylim(-5.4,1) + xlim(-2,4)
  g6 <- wrap_elements(full = ((g2 | g3 | g4) + plot_layout(widths = c(5,1,5))))
  g7 <- ggplot() + geom_text(aes(1,1,label="Benchmark to determine ME procedure"), size = 6) + theme_void()
  g8 <- ggplot() + geom_text(aes(1,1,label=" "), size = 6) + theme_void()
  p1 <- wrap_elements(full = ((g7 / g8 / ((g1 | g6 | wrap_elements(full = g5)) + plot_layout(widths = c(4,9,6.5)))) + plot_layout(heights = c(3,1,7))))
  
  p2 <- wrap_elements(full = (p0 / g8 / p1) + plot_layout(heights = c(2,0.1,1.25)))
  
  p3 <- p2 +
    labs(caption = "\nLN: Log Normal; HT: Hilbert transform") +
    theme(
      plot.caption = element_text(hjust = 0.95, size = 10)
    )
  
  ggsave(paste0("figure/0m_fig_1_graphical_abstract_v2.png"), plot = p3, width = 11, height = 5.25)
}


# main fig 1 v3
{
  
  triangle <- data.frame(
    x = c(0, 0.05, 0.025, 0),
    y = c(0, 0, 0.025, 0)
  )
  crown <- data.frame(
    x = c(0, 1, 1, 0.75,0.5,0.25,0),
    y = c(0, 0, 1,0.75,1,0.75,1)
  )
  
  script_prefix <- "s1_5"
  example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
  example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
  example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  m_df <- example_df %>% dplyr::filter(data.ID == "M27904")
  
  script_prefix <- "s2_3"
  
  example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
  example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
  example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  h_df <- example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48")
  
  script_prefix <- "s1_3"
  
  simulated_and_actual_signal <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_example.csv"))
  simu_dist <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_at_best_parameter.csv"))
  
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Trough"] <- "Low"
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Peak"] <- "High"
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event %in% c("Rise", "Fall")] <- "Up/Down"
  simulated_and_actual_signal$Event <- factor(simulated_and_actual_signal$Event, c("High", "Up/Down", "Low")[c(3,2,1)])
  simulated_and_actual_signal <- subset(simulated_and_actual_signal, Time <= 75)
  simulated_and_actual_signal$Phase <- hilbert_phase_custom(simulated_and_actual_signal$y_true_scaled)
  
  
  
  p0 <- ggplot(mapping = aes(x,y)) + xlim(-1.1,13) + ylim(-4.5,-0.4) +
    theme_void() + 
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    
    geom_text(aes(label = label), 
              data.frame(x = c(0,4,8,12), y = c(-0.5, -1.5, -0.95, -0.5),
                         label = c("SPF~observation~model", "Simulated~SPF~(sigma[~~sim])", "Motif~identification", "Empirical~SPF~(sigma[~~emp])")),
              size = 5, parse = T) +
    geom_label(aes(label = label),
               data.frame(x = 0, y = -0.8,
                          label = "                                                \n\n\n\n\n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_line(aes(Time*0.03-1.15, y_true*0.15-1.9), simulated_and_actual_signal) +
    geom_path(data = data.frame(x = c(-1.1,-0.7),y = -2.2), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(-0.9,-2.4,label="Time"), size = 3) +
    geom_text(aes(0,-1.3,label="Reference~trajectory~(sigma[~~ref])"), parse = T) +
    geom_text(aes(0, -3.15, label = "SPF~'~'~italic(LN)*\"(\"*median*\", \"*sd*\")\""), parse = TRUE) +
    geom_text(aes(0, -3.65, label = "median==f[1](sigma[~~ref])*','~sd==f[2](sigma[~~ref])"), parse = TRUE, size = 3.5) +
    geom_polygon(aes(x = (x - 0.025) * 7.5, y = -y*7.5-2.5), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    
    geom_polygon(aes(x = y * 7 + 2.05, y = -x*7.5-2.5), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_point(aes(2.1, -2.22), size = 7, shape = 21) +
    geom_text(aes(2.1, -2.22, label = "1")) +
    geom_label(aes(label = label),
               data.frame(x = 4, y = -1.8,
                          label = "                                       \n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_line(aes(Time*0.03+2.85, y_obs*0.15-3.2), simulated_and_actual_signal) +
    geom_point(aes(3.6, -4.2), size = 7, shape = 21) +
    geom_text(aes(3.6, -4.2, label = "2")) +
    geom_polygon(aes(x = (x - 0.025) * 7.5 + 4, y = -y*7.5-4.2), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    
    geom_polygon(aes(x = -y * 7 + 10.2, y = -x*7.5-2.5), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_point(aes(10.1, -2.22), size = 7, shape = 21) +
    geom_text(aes(10.1, -2.22, label = "3")) +
    geom_label(aes(label = label),
               data.frame(x = 12, y = -0.8,
                          label = "                                       \n\n\n\n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_text(aes(12,-1.2,label="Mouse~NREM~SPF"), parse = T) +
    geom_text(aes(12,-2.75,label="Human~N2~SPF"), parse = T) +
    geom_line(aes(Time*0.03+10.875, Sigma*0.1-2), subset(m_df, Time < 75)) +
    geom_line(aes(Time*0.03+10.875, Sigma*0.1-3.6), subset(h_df, Time < 75)) +
    
    geom_polygon(aes(x = y * 7 + 5.75, y = -x*7.5-2.5), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_point(aes(5.8, -2.22), size = 7, shape = 21) +
    geom_text(aes(5.8, -2.22, label = "3")) +
    geom_label(aes(label = label),
               data.frame(x = 8, y = -1.25,
                          label = "                                                 \n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_text(aes(label = label),
              data.frame(x = c(7.35,8.6,8), y = c(-1.85,-1.8,-1.6),
                         label = c("sigma", "italic(M)", "'MIO*'")), 
              parse = T) +
    geom_path(data = data.frame(x = c(7.575,8.4),y = -1.8), 
              linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_path(aes(Time*0.025+7.55, -2.8, group = 1, color = Phase), subset(m_df, Time < 75), linewidth = 3, show.legend = F) +
    geom_path(aes(Time*0.025+7.55, -2.2, group = 1, color = Phase), subset(simulated_and_actual_signal, Time < 75), linewidth = 3, show.legend = F) +
    geom_text(aes(label = label),
              data.frame(x = 6.9, y = c(-2.2,-2.8),
                         label = c("italic(M)[sim]","italic(M)[emp]")), 
              parse = T) +
    
    geom_polygon(aes(x = (x - 0.025) * 7.5 + 6.6, y = -y*7.5-3.65), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_polygon(aes(x = (x - 0.025) * 7.5 + 9.4, y = -y*7.5-3.65), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(x,y,label = label),
              data.frame(x=c(8,6.6,9.4),y=c(-3.7,-4.25,-4.25),label=c("Temporal analysis","emp. vs sim.", "within emp.")))
  p0 <- wrap_elements(full = p0)
  
  
  
  script_prefix <- "s1_4"
  out_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))
  out_df <- subset(out_df, Group == 1 & Metric == "F1")[c(1,2,2),]
  out_df$Type[3] <- "..."
  out_df$Value[3] <- 0.5
  smooth_simu_df <- read.csv(paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))
  df <- data.frame(y = c(smooth_simu_df$y_obs[seq(1,400,2)], smooth_simu_df$y_true_scaled[seq(1,400,2)],
                         smooth_simu_df$Smooth[seq(1,400,2)], smooth_simu_df$Smooth[seq(2,400,2)]),
                   Type = rep(c("y_sim", "y_true", "Loess", "Butter"), each = 200),
                   Time = rep(1:200, 4))
  df$Type <- factor(df$Type, levels = c("y_sim", "y_true", "Loess", "Butter"))
  df <- subset(df, Time <= 100)
  g1 <- ggplot(subset(df, Type == "y_sim"), aes(Time, y)) + 
    geom_line() + theme_void() + 
    geom_text(aes(x,y,label = label), data.frame(x=50,y=3,label="sigma[~~sim]"), parse = T, size = 4) +
    geom_path(data = data.frame(Time = c(3,21),y = -2.2), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(label="Time"),data = data.frame(Time = 12,y = -3.5), size = 3) +
    theme(legend.position = "", strip.text = element_blank()) + 
    xlim(0,101) + ylim(-7,9)
  g1.5 <- ggplot(mapping = aes(x,y,group = group)) + 
    geom_path(data = data.frame(x = rep(c(0,1),4),y = c(0.3,0.7,0,0,-0.3,-0.7,-0.5,-1.25), group = rep(1:4,each=2)), 
              linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(label = label), 
              data.frame(x = 0.5,y = c(0.65,0.15,-0.35,-0.7),group = 1:4,
                         label = c("sigma[~~ref]", "Loess", "band*'-'*pass", "'...'")),
              size = c(4,3,3,4),parse = T, angle = c(30,0,-20,-30)) +
    theme_void() + theme(legend.position = "") + 
    theme(legend.position = "", strip.text = element_blank()) + ylim(-1.25,1.25) + xlim(0,1)
  
  df <- df %>% group_by(Type) %>% mutate(Phase = hilbert_phase_custom(y))
  df$Phase <- factor(df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  df_sub <- df
  
  g2 <- ggplot(subset(df_sub, Type != "y_sim"), aes(Time, y)) + 
    geom_line(aes(color = Type)) + theme_void() + facet_grid(Type~.) +
    scale_color_manual(values = c("gray30", "pink", "skyblue")) +
    theme(legend.position = "", strip.text = element_blank()) + xlim(0,101)
  g3 <- ggplot(mapping = aes(x,y)) + 
    geom_path(data = data.frame(x = rep(c(0,1),3),y = 1,group = rep(1:3,each=2)), 
              linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(label = label), data.frame(x = rep(0.5,3),y = 1.1,group = 1:3,label = "HT"), size = 3,vjust = 0) +
    theme_void() + theme(legend.position = "") + facet_grid(group~., scales = "free_y") +
    theme(legend.position = "", strip.text = element_blank()) + ylim(0.9,1.5) + xlim(-0.25,1.1)
  g4 <- ggplot(subset(df_sub, Type != "y_sim"), aes(Time, 1)) + 
    geom_bar(aes(fill = Phase), stat = "identity", width = 1) + theme_void() + facet_grid(Type~.) +
    geom_text(aes(0,2,label=label), 
              data.frame(label=c("italic(M)[ref]","italic(M)[sim]","italic(M)[sim]"),
                         Type=factor(c("y_true", "Loess", "Butter"),c("y_true", "Loess", "Butter"))), 
              hjust = 0, parse = T) +
    scale_fill_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "") +
    theme(strip.text = element_blank(), legend.text = element_text(size = 8),
          legend.position = c(1,1), legend.justification = c(1,0.3)) +
    ylim(-0.25,4) + xlim(0,101) +
    guides(fill = guide_legend(keywidth = unit(0.6, "lines"), keyheight = unit(0.6, "lines"), nrow = 1,byrow = TRUE))
  g4.5 <- ggplot() + theme_void() + xlim(-0.0125,0.0375) + ylim(-0.17,0.18) +
    geom_polygon(aes(x = y, y = -x), data = triangle, fill = "gray92", color = "black", linewidth = 0.25)
  g5 <- ggplot() +
    geom_bar(aes(factor(Type, levels = c("Loess", "Butter", "...")), Value, fill = factor(Type, levels = c("Loess", "Butter", "..."))),
             out_df, stat = "identity") + theme_classic() + ylab("F1 score") +
    geom_polygon(aes(x*0.7+0.65,y*0.1 + 0.8),crown, fill = "yellow", color = "gray30") +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
    scale_fill_manual(values = c("pink", "skyblue", "gray70"),
                      name = "MIO",
                      labels = c("via Loess → MIO*", "via band-pass", "via ...")) +
    ggtitle(expression(MIO~performance~(italic(M)[ref]~vs~italic(M)[sim]))) + ylim(0,1) +
    theme(plot.title = element_text(hjust = 0, size = 10), legend.text = element_text(size = 10)) +
    theme(
      legend.key.size = unit(0.4, "lines"),
      legend.key.width = unit(0.4, "lines"),
      legend.key.height = unit(0.4, "lines"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.spacing = unit(0, "lines")
    )
  g6 <- wrap_elements(full = ((g1 | g1.5 | g2 | g3 | g4 | g4.5) + plot_layout(widths = c(5,1.5,5,1.5,5,0.5))))
  g7 <- ggplot() + geom_text(aes(1,1,label="Motif identification operator (MIO) evaluation"), size = 5, hjust = 0.8) + theme_void()
  g8 <- ggplot() + geom_text(aes(1,1,label=" "), size = 6) + theme_void()
  p1 <- wrap_elements(full = ((g7 / g8 / ((g6 | wrap_elements(full = g5)) + plot_layout(widths = c(6,2)))) + plot_layout(heights = c(1,0.4,7))))
  
  p2 <- wrap_elements(full = (p0 / p1) + plot_layout(heights = c(1.25,1.1)))
  
  ggsave(paste0("figure/0m_fig_1_graphical_abstract_v3.png"), plot = p2, width = 11, height = 5)
}

# main fig 1 v4
{
  p0 <- ggplot(mapping = aes(x,y)) + xlim(-2,12) + ylim(-4.4,-0.4) +
    theme_void() + 
    scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
    
    geom_label(aes(label = label),
               data.frame(x = 0, y = -0.4,
                          label = "                                               \n\n\n\n\n\n\n\n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_label(aes(label = label),
               data.frame(x = 5.5, y = -0.4,
                          label = "                                                    \n\n\n\n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_label(aes(label = label),
               data.frame(x = 10, y = -2.4,
                          label = "                                                 \n\n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_label(aes(label = label),
               data.frame(x = 4.75, y = -3.15,
                          label = "                                                                             \n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    geom_label(aes(label = label),
               data.frame(x = 10, y = -0.4,
                          label = "                                                 \n\n\n"),
               hjust = 0.5, vjust = 1, alpha = 0.5) +
    
    geom_text(aes(label = label), 
              data.frame(x = c(0,5.5), y = c(-0.75, -0.75),
                         label = c("SPF~simulation", "Empirical~SPF~sigma[~~emp]")),
              size = 5, parse = T) +
    
    geom_text(aes(0,-1.1,label="Scaffold ~ Markov Chain")) +
    geom_step(aes(Time*0.03-1, as.numeric(Event)*0.15-1.85, group = 1), simulated_and_actual_signal) +
    geom_text(aes(-1.15,c(-1.675,-1.375),label=c("low","high")), size = 3) +
    geom_path(data = data.frame(x = c(-1.1,-0.7),y = -1.9), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(-0.9,-2.05,label="Time"), size = 3) +
    geom_polygon(aes(x = (x - 0.025) * 7.5, y = -y*7.5-1.925), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(0,-2.4,label="Reference~trajectory~sigma[~~ref]"), parse = T) +
    geom_line(aes(Time*0.03-1, y_true*0.15-2.75), simulated_and_actual_signal) +
    geom_polygon(aes(x = (x - 0.025) * 7.5, y = -y*7.5-3.075), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(0, -3.55, label = "SPF~'~'~italic(LN)*\"(\"*median*\", \"*sd*\")\""), parse = TRUE) +
    geom_text(aes(0, -3.95, label = "median==f[1](sigma[~~ref])*','~sd==f[2](sigma[~~ref])"), parse = TRUE, size = 3.5) +
    
    geom_polygon(aes(x = y * 7 + 1.85, y = -x*7.5-3.4), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(3.75, -3.5, label = "Simulated~SPF~sigma[~~sim]"), size = 5, parse = T) +
    geom_line(aes(Time*0.03+4.75, y_obs*0.08-3.85), simulated_and_actual_signal) +
    geom_text(aes(5.5, -4.325, label = "2. Evaluation of MAOs"), hjust = 1) +
    geom_polygon(aes(x = (x - 0.025) * 7.5 + 5.9, y = -y*7.5-4.21), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    
    geom_polygon(aes(x = -y * 7 + 2.735, y = -x*7.5-1.65), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(2.65, -1.3, label = "1. Parameter tuning")) +
    geom_text(aes(4.3,-1.55,label="Mouse")) +
    geom_text(aes(4.3,-2.55,label="Human")) +
    geom_line(aes(Time*0.03+4.75, Sigma*0.1-1.7), subset(m_df, Time < 75)) +
    geom_line(aes(Time*0.03+4.75, Sigma*0.1-2.7), subset(h_df, Time < 75)) +
    
    geom_polygon(aes(x = (x - 0.025) * 7.5 + 9, y = y*7.5-4.3875), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(9.4,-4.325,label="3. MAO* application"), hjust = 0) +
    
    geom_text(aes(label = label),
              data.frame(x = c(9.35,10.6,10), y = c(-1.85,-1.8,-1.6)-1.975,
                         label = c("sigma", "italic(M)", "'MAO*'")), 
              parse = T) +
    geom_path(data = data.frame(x = c(9.575,10.4),y = -1.8-1.975), 
              linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_path(aes(Time*0.025+9.55, -2.2-0.575, group = 1, color = Phase), subset(m_df, Time < 75), linewidth = 3, show.legend = F) +
    geom_path(aes(Time*0.025+9.55, -2.65-0.575, group = 1, color = Phase), subset(simulated_and_actual_signal, Time < 75), linewidth = 3, show.legend = F) +
    geom_text(aes(label = label),
              data.frame(x = 8.9, y = c(-2.65,-2.2)-0.575,
                         label = c("italic(M)[sim]","italic(M)[emp]")), 
              parse = T) +
    geom_polygon(aes(x = (x - 0.025) * 7.5 + 8.9, y = y*7.5-2.15), data = triangle, fill = "gray92", color = "black", linewidth = 0.25) +
    geom_text(aes(9.3,-2.05,label="4. Temporal analysis"), hjust = 0) +
    geom_line(aes(x*0.15+8.55,y*10-2.4), subset(peak_df, Type == "Observed")) + 
    geom_line(aes(x*0.15+8.55,y*10-2.4), subset(peak_df, Type != "Observed"), color = "red") +
    geom_path(data = data.frame(x = c(-1.35,-0.9) + 9.9,y = -1.45), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_path(data = data.frame(x = -1.35 + 9.9,y = c(-1.45, -1)), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(9.1,-1.45,label="Time bin"), size = 3, hjust = 0) +
    geom_text(aes(9.7,c(-0.7, -1.15),label=c("Empirical Peak %", "Simulated Peak %")), size = 3.75, hjust = 0) +
    geom_text(aes(-1.125 + 9.7,-0.85,label="%"), size = 3) +
    
    geom_path(data = data.frame(x = c(7.1, 9),y = c(-2.9,-3.65)), linewidth = 0.25, 
              arrow = arrow(length = unit(0.3,"lines"))) +
    geom_path(data = data.frame(x = c(7.1, 9),y = c(-3.8,-3.75)), linewidth = 0.25, 
              arrow = arrow(length = unit(0.3,"lines")))
  
  p0 <- wrap_elements(full = p0)
  
  
  
  script_prefix <- "s1_4"
  out_df <- read.csv(paste0("data/figure/", script_prefix, "_loess_vs_butter.csv"))
  out_df <- subset(out_df, Group == 1 & Metric == "F1")[c(1,2,2),]
  out_df$Type[3] <- "..."
  out_df$Value[3] <- 0.5
  smooth_simu_df <- read.csv(paste0("data/figure/", script_prefix, "_smooth_fit_loess_vs_butter.csv"))
  df <- data.frame(y = c(smooth_simu_df$y_obs[seq(1,400,2)], smooth_simu_df$y_true_scaled[seq(1,400,2)],
                         smooth_simu_df$Smooth[seq(1,400,2)], smooth_simu_df$Smooth[seq(2,400,2)]),
                   Type = rep(c("y_sim", "y_true", "Loess", "Butter"), each = 200),
                   Time = rep(1:200, 4))
  df$Type <- factor(df$Type, levels = c("y_sim", "y_true", "Loess", "Butter"))
  df <- subset(df, Time <= 100)
  g1 <- ggplot(subset(df, Type == "y_sim"), aes(Time, y)) + 
    geom_line() + theme_void() + 
    geom_text(aes(x,y,label = label), data.frame(x=50,y=3,label="sigma[~~sim]"), parse = T, size = 4) +
    geom_path(data = data.frame(Time = c(3,21),y = -2.2), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(label="Time"),data = data.frame(Time = 12,y = -3.5), size = 3) +
    theme(legend.position = "", strip.text = element_blank()) + 
    xlim(0,101) + ylim(-7,9)
  g1.5 <- ggplot(mapping = aes(x,y,group = group)) + 
    geom_path(data = data.frame(x = rep(c(0,1),4),y = c(0.3,0.7,0,0,-0.3,-0.7,-0.6,-1.25), group = rep(1:4,each=2)), 
              linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(label = label), 
              data.frame(x = 0.5,y = c(0.65,0.15,-0.35,-0.825),group = 1:4,
                         label = c("sigma[~~ref]", "Loess", "band*'-'*pass", "'...'")),
              size = c(4,3,3,4),parse = T, angle = c(30,0,-15,-30)) +
    theme_void() + theme(legend.position = "") + 
    theme(legend.position = "", strip.text = element_blank()) + ylim(-1.25,1.25) + xlim(0,1)
  
  df <- df %>% group_by(Type) %>% mutate(Phase = hilbert_phase_custom(y))
  df$Phase <- factor(df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  df_sub <- df
  
  g2 <- ggplot(subset(df_sub, Type != "y_sim"), aes(Time, y)) + 
    geom_line(aes(color = Type)) + theme_void() + facet_grid(Type~.) +
    scale_color_manual(values = c("gray30", "pink", "skyblue")) +
    theme(legend.position = "", strip.text = element_blank()) + xlim(0,101)
  g3 <- ggplot(mapping = aes(x,y)) + 
    geom_path(data = data.frame(x = rep(c(0,1),3),y = 1,group = rep(1:3,each=2)), 
              linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
    geom_text(aes(label = label), data.frame(x = rep(0.5,3),y = 1.1,group = 1:3,label = "HT"), size = 4,vjust = 0) +
    theme_void() + theme(legend.position = "") + facet_grid(group~., scales = "free_y") +
    theme(legend.position = "", strip.text = element_blank()) + ylim(0.9,1.5) + xlim(-0.25,1.1)
  g4 <- ggplot(subset(df_sub, Type != "y_sim"), aes(Time, 1)) + 
    geom_bar(aes(fill = Phase), stat = "identity", width = 1) + theme_void() + facet_grid(Type~.) +
    geom_text(aes(0,2,label=label), 
              data.frame(label=c("italic(M)[ref]","italic(M)[sim]","italic(M)[sim]"),
                         Type=factor(c("y_true", "Loess", "Butter"),c("y_true", "Loess", "Butter"))), 
              hjust = 0, parse = T) +
    scale_fill_manual(values = c("gray50", "orange", "gray80", "skyblue"), name = "") +
    theme(strip.text = element_blank(), legend.text = element_text(size = 8),
          legend.position = c(1,1), legend.justification = c(1,0.425)) +
    ylim(-0.25,4) + xlim(0,101) +
    guides(fill = guide_legend(keywidth = unit(0.6, "lines"), keyheight = unit(0.6, "lines"), nrow = 2,byrow = TRUE))
  g4.5 <- ggplot() + theme_void() + xlim(-0.0125,0.0375) + ylim(-0.17,0.18) +
    geom_polygon(aes(x = y, y = -x), data = triangle, fill = "gray92", color = "black", linewidth = 0.25)
  g5 <- ggplot() +
    geom_bar(aes(factor(Type, levels = c("Loess", "Butter", "...")), Value, fill = factor(Type, levels = c("Loess", "Butter", "..."))),
             out_df, stat = "identity") + theme_classic() + ylab("F1 score") +
    geom_polygon(aes(x*0.7+0.65,y*0.1 + 0.8),crown, fill = "yellow", color = "gray30") +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
    scale_fill_manual(values = c("pink", "skyblue", "gray70"),
                      name = "MAO",
                      labels = c("via Loess → MAO*", "via band-pass", "via ...")) +
    ggtitle(expression(MAO~performance~(italic(M)[ref]~vs~italic(M)[sim]))) + ylim(0,1) +
    theme(plot.title = element_text(hjust = 0, size = 10), legend.text = element_text(size = 10)) +
    theme(
      legend.key.size = unit(0.4, "lines"),
      legend.key.width = unit(0.4, "lines"),
      legend.key.height = unit(0.4, "lines"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.spacing = unit(0, "lines")
    )
  g6 <- wrap_elements(full = ((g1 | g1.5 | g2 | g3 | g4 | g4.5) + plot_layout(widths = c(4,1.5,4,1.5,4,0.5))))
  g9 <- ggplot() + theme_void() + xlim(-1,1) +
    geom_label(aes(x,y,label = label),
               data.frame(x = 0, y = 0,
                          label = paste0(paste(rep(" ", 225), collapse = ""), paste(rep("\n", 10), collapse = ""))),
               hjust = 0.5, vjust = 1, alpha = 0.5)
  p1 <- wrap_elements(full = (g9 / ((g6 | wrap_elements(full = g5)) + plot_layout(widths = c(6,2))) + plot_layout(heights = c(1,10))))
  
  p2 <- wrap_elements(full = (p0 / p1) + plot_layout(heights = c(1.25,0.75)))
  
  ggsave(paste0("figure/0m_fig_1_graphical_abstract_v4.png"), plot = p2, width = 11, height = 5)
}


# fig1 v5
{
  out_df <- data.frame(Group = 1, Value = c(0.729,0.643,0.5),Type=c("Loess", "Butter", "..."))
  # X Group     Value Metric   Type
  # 3     3     1 0.7292244     F1  Loess
  # 53   53     1 0.6433013     F1 Butter
  # 53.1 53     1 0.5000000     F1    ...
  
  triangle <- data.frame(
    x = c(0, 0.05, 0.025, 0),
    y = c(0, 0, 0.025, 0)
  )
  crown <- data.frame(
    x = c(0, 1, 1, 0.75,0.5,0.25,0),
    y = c(0, 0, 1,0.75,1,0.75,1)
  )
  
  script_prefix <- "s1_5"
  example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
  example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
  example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  m_df <- example_df %>% dplyr::filter(data.ID == "M27904")
  
  script_prefix <- "s2_3"
  
  example_df <- read.csv(paste0("data/figure/", script_prefix, "_example_EEGs.csv"))
  example_df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(example_df$Phase, 1:4)]
  example_df$Phase <- factor(example_df$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
  h_df <- example_df %>% dplyr::filter(data.ID == "7_Mourtazaev_Healthy_48")
  
  script_prefix <- "s2_4d"
  example_df <- read.csv(paste0("data/figure/", script_prefix, "_mean_phase_proportion_within_epoch.csv"))
  peak_df <- example_df %>% dplyr::filter(Phase == 4, Type != "Simulated_RSS")
  
  
  
  script_prefix <- "s1_3"
  
  simulated_and_actual_signal <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_example.csv"))
  smooth <- my_loess(simulated_and_actual_signal$y_obs)
  simulated_and_actual_signal$Phase_loess <- hilbert_phase_custom(smooth)
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Trough"] <- "Low"
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event == "Peak"] <- "High"
  simulated_and_actual_signal$Event[simulated_and_actual_signal$Event %in% c("Rise", "Fall")] <- "Up/Down"
  simulated_and_actual_signal$Event <- factor(simulated_and_actual_signal$Event, c("High", "Up/Down", "Low")[c(3,2,1)])
  simulated_and_actual_signal <- subset(simulated_and_actual_signal, Time <= 75)
  simulated_and_actual_signal$Phase <- hilbert_phase_custom(simulated_and_actual_signal$y_true_scaled)
  
  
  p1 <- ((ggplot() + theme_void() + xlim(0,10) + ylim(0,10) +
            geom_text(aes(5,9.2,label = "1. SPF simulation"), size = 5)) |
           (ggplot(mapping = aes(x,y)) + theme_void() + xlim(-1.25,7.25) + ylim(-2.25,-0.9) +
              geom_text(aes(0.125,-1.1,label="Scaffold"), size = 5) +
              geom_step(aes(Time*0.03-1, as.numeric(Event)*0.15-1.85, group = 1), simulated_and_actual_signal) +
              geom_text(aes(-1.15,c(-1.675,-1.375),label=c("low","high")), size = 4) +
              geom_path(data = data.frame(x = c(-1.1,-0.7),y = -1.9), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_text(aes(-0.9,-2.05,label="Time"), size = 4) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+2.6,y = -1.55), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_text(aes(3.125,-1.1,label="Reference~SPF~sigma[~~ref]"), parse = T, size = 5) +
              geom_line(aes(Time*0.03+2, y_true*0.15-1.55), simulated_and_actual_signal) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+5.6,y = -1.55), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_text(aes(6.25, -1.1, label = "Generate~SPF~sigma[~~sim]"), parse = T, size = 5) +
              geom_line(aes(Time*0.03+5, y_obs*0.06-1.7), simulated_and_actual_signal, linewidth = 0.4) +
              geom_text(aes(6.25, -1.9, label = "SPF~'~'~LN*\"(\"*median*\", \"*sd*\")\""), parse = TRUE, size = 4) +
              geom_text(aes(6.25, -2.1, label = "median~and~sd~depend~on~sigma[~~ref]"), parse = TRUE, size = 4) +
              geom_segment(aes(2,-2.25,xend=7.24,yend=-2.25), color = "gray30", linewidth = 0.25))) +
    plot_layout(widths = c(1,5))
  
  p1.5 <- ggplot() + theme_void() + xlim(-1.25,7.25) + ylim(0,1) +
    geom_path(aes(c(5.25,5.25,1.5,1.5),c(0.99,0.5,0.5,0.01)), arrow = arrow(length = unit(0.3,"lines")),
              linewidth=0.25, linetype = "dashed") +
    geom_path(aes(c(1.5,1.5),c(0.25,0.01)), arrow = arrow(length = unit(0.3,"lines")),
              linewidth=0.25)
  
  (p1 /p1.5) + plot_layout(heights = c(5,1))
  
  
  g1 <- ggplot() +
    geom_bar(aes(factor(Type, levels = c("Loess", "Butter", "...")), Value),
             out_df, stat = "identity", fill = c("gray50", "gray80", "gray80")) + 
    theme_classic() + ylab("F1 score") +
    geom_polygon(aes(x*0.5+0.75,y*0.2 + 0.8),crown, fill = "yellow", color = "gray30", linewidth = 0.25) +
    scale_x_discrete(labels = c("via\nLoess\n\n", "via\nButter\n\n", "Other\n\n"), name = "Candidate") +
    scale_y_continuous(breaks = c(0,1), limits = c(0,1)) +
    theme(axis.ticks.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 0, vjust = 0.5, size = 10),
          axis.title.x = element_blank()) +
    ggtitle("Reference vs\nRecovered") + theme(plot.title = element_text(size = 11, hjust = 0.5),
                                               plot.margin = ggplot2::margin(0,0.5,-2.5,0.5,"lines"))
  g1 <- (wrap_elements(full = g1) | plot_spacer()) + plot_layout(widths = c(10,1))
  p2 <- ((ggplot() + theme_void() + xlim(0,10) + ylim(0,10) +
            geom_text(aes(5,9.2,label = "2. Pipeline\nevaluation"), size = 5, vjust = 1)) |
           (ggplot(mapping = aes(x,y)) + theme_void() + ylim(-2.3,-1) +
              scale_x_continuous(limits = c(-1.25,6), expand = expansion(mult = c(0.05,0))) +
              scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
              geom_text(aes(-1, -1.35, label = "sigma[~~ref]"), parse = TRUE, size = 5) +
              geom_line(aes(Time*0.03-0.75, y_true*0.15-1.4), simulated_and_actual_signal) +
              geom_text(aes(-1, -2, label = "sigma[~~sim]"), parse = TRUE, size = 5) +
              geom_line(aes(Time*0.03-0.75, y_obs*0.06-2.2), simulated_and_actual_signal, linewidth = 0.4) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+3.05,y = -1.525), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_text(aes(2.1, -1.375, label = "HT"), size = 4) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+3.05,y = -2.2), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_text(aes(2.1, -1.95, label = "Candidate\npipeline"), size = 4) +
              geom_text(aes(3.8,-1.025,label="SPF states"), size = 5) +
              geom_text(aes(3.8,-1.325,label="Reference"), size = 5) +
              geom_text(aes(3.8,-2,label="Recovered"), size = 5) +
              geom_point(aes(c(4.8,5.5,4.8,5.5) - 0.2, 
                             c(-1.525,-1.525,-1.725,-1.725)+0.5),
                         fill = c("gray50", "orange", "gray80", "skyblue"), 
                         shape = 22, size = 4) +
              geom_text(aes(c(4.95,5.65,4.95,5.65) - 0.2, c(-1.525,-1.525,-1.725,-1.725)+0.5, label = c("Rise","Peak","Fall","Trough")), size = 4, hjust = 0) +
              geom_path(aes(Time*0.03+2.7,-1.525,color=Phase,group = 1), simulated_and_actual_signal, show.legend = F, linewidth = 3) +
              geom_path(aes(Time*0.03+2.7,-2.2,color=Phase_loess,group = 1), simulated_and_actual_signal, show.legend = F, linewidth = 3) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+6.55,y = c(-1.55,-1.65)), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+6.55,y = c(-2.1, -2)), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines")))) |
           (wrap_elements(full = g1))) +
    plot_layout(widths = c(1,4,1.25))
  
  p2.5 <- ggplot() + theme_void() + xlim(-1.25,7.25) + ylim(0,1) +
    geom_text(aes(6.8,0.2,label = "Pipeline")) + theme(plot.margin = ggplot2::margin(-0.5,0.5,-0.25,0.5,"lines")) +
    geom_path(aes(c(6.3,6.2,2.8,2.8),c(0.8,0.5,0.5,0)), linewidth = 0.25, linetype = "dashed")
  p2.5 <- wrap_elements(full = p2.5)
  
  
  p3 <- ((ggplot() + theme_void() + xlim(0,10) + ylim(0,10) +
            geom_text(aes(5,9.2,label = "3. Application"), size = 5)) |
           (ggplot(mapping = aes(x,y)) + theme_void() + xlim(-1.25,8) + ylim(-2.15,-0.9) +
              scale_color_manual(values = c("gray50", "orange", "gray80", "skyblue")) +
              geom_text(aes(0, -1.2, label = "Empirical~SPF~sigma[~~emp]"), parse = TRUE, size = 5) +
              geom_line(aes(Time*0.03-1.1, Sigma*0.075-1.9), subset(h_df, Time < 75)) +
              geom_text(aes(1.9, -1.6, label = "Selected pipeline"), size = 4) +
              geom_path(data = data.frame(x = 2.05,y = c(-0.9,-1.4)), linewidth = 0.25, linetype = "dashed") +
              geom_path(data = data.frame(x = 2.05,y = c(-1.35,-1.4)), linewidth = 0.25, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+2.85,y = -1.8), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_path(aes(Time*0.03+2.65, -1.8, color = Phase, group = 1), subset(h_df, Time < 75), show.legend = F, linewidth = 4) +
              geom_text(aes(3.7, -1.2, label = "Identified"), size = 5) +
              geom_path(data = data.frame(x = c(-1.1,-0.8)+6.5,y = -1.8), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_line(aes(Time_bin*0.175+6.25,Ratio*2.9-3.2), subset(peak_df, Type == "Observed")) + 
              geom_line(aes(Time_bin*0.175+6.25,Ratio*2.9-3.2), subset(peak_df, Type != "Observed"), color = "red") +
              geom_text(aes(7, -1.15, label = "Temporal analysis"), size = 5) +
              geom_path(data = data.frame(x = c(6.25,7.75),y = -2), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_path(data = data.frame(x = 6.25,y = c(-2, -1.5)), linewidth = 0.5, arrow = arrow(length = unit(0.3,"lines"))) +
              geom_text(aes(7,-2.1,label="Time"), size = 4) +
              geom_text(aes(7.5,-1.45,label="Simulated (control)"), size = 4, color = "red") +
              geom_text(aes(7.5,-1.775,label="Empirical"), size = 4) +
              geom_text(aes(6.25,-1.4,label="%"), size = 4) +
              theme(plot.margin = ggplot2::margin(0,0.5,0.5,0.5,"lines")))) +
    plot_layout(widths = c(1,5))
  
  p4 <- (p1 / p1.5 / p2 / p2.5 / p3) + 
    plot_layout(heights = c(5,1,5,0.25,5))
  
  ggsave(paste0("figure/0m_fig_1_graphical_abstract_v5.png"), plot = p4, width = 11, height = 5)
}


# main fig 2
{
  script_prefix <- "s1_3a"
  
  # https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
  col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")
  
  simu_dist <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_at_best_parameter.csv"))
  
  g1 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), Power, fill = Type)) + 
    geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
    theme_minimal(base_size = 12) + ylab(paste0("Power (a.u.)")) +
    scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
    coord_cartesian(ylim = c(0, 20)) +
    theme(legend.position = c(1,1), legend.justification = c(1,0.7)) +
    scale_fill_manual(values = c("orange", "lightblue"), name = "",
                      labels = c("Observed\n(n=9; 1,183 epi.)", "Simulated\n(1,200 epi.)")) +
    theme(plot.title = element_text(size = 12, hjust = 0.5)) +
    ggtitle(expression(italic(sigma)~"-power spectra (mouse NREM vs simulated)"))
  
  pareto <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))
  pareto_sum <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))
  pareto_param <- read.csv(paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))
  pareto_param$Parameter <- factor(pareto_param$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))
  
  g2 <- ggplot(mapping = aes(KL, km)) +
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
      y = "Mean TSD"
    )
  
  
  g3 <- ggplot(mapping = aes(KL, km, color = seed)) + 
    geom_text_repel(aes(label = "Bootstrap null of\nobserved data"), 
                    subset(pareto_sum, Type == "Obs vs Obs"), color = "gray10", size = 3, nudge_x = 0.75, nudge_y = 0.1) +
    geom_text_repel(aes(label = "Randomized\nparameter null"), 
                    subset(pareto_sum, Type == "Obs vs Sim null"), color = "gray10", size = 3, nudge_x = -1, nudge_y = 0.1) +
    geom_point(data = subset(pareto_sum, seed %in% pareto$seed[pareto$pareto])) +
    geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), height = 0) + 
    scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Seed", labels = c(11,29,37,48,50)) +
    geom_point(data = subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10") +
    geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", height = 0) +
    theme_minimal(base_size = 12) +
    labs(y = expression("Mean" %+-% "s.d. (log scale)"), x = expression("Mean" %+-% "s.d. (log scale)")) +
    scale_y_continuous(trans = "log10") +
    scale_x_continuous(trans = "log10")
  
  param_labeller <- as_labeller(c(
    prob_peak   = "italic(p)[plain(high)]",
    prob_mid    = "italic(p)[plain(mid)]",
    prob_trough = "italic(p)[plain(low)]",
    slope      = "italic(s)"
  ), default = label_parsed)
  g4 <- ggplot(pareto_param, aes(1, Value, color = factor(Seed))) + geom_point() +
    facet_wrap(~Parameter, scales = "free", nrow = 1, labeller = param_labeller) + theme_minimal(base_size = 12) +
    scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Seed", labels = c(11,29,37,48,50)) +
    theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank(),
          axis.text.x = element_blank(), axis.title.x = element_blank()) +
    scale_y_continuous(expand = expansion(mult = c(0.15,0.2)))
  
  p1 <- g1 / wrap_elements(full = g2 | g3) / g4
  
  
  
  script_prefix <- "s2_2"
  
  simu_dist <- read.csv(paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter_v2_seed_6.csv"))
  
  g5 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), 1 + Power, fill = Type)) + 
    geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
    theme_minimal(base_size = 12) + ylab(paste0("1 + Power (a.u.; log scale)")) +
    scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
    scale_y_continuous(trans = "log10") + 
    scale_fill_manual(values = c("orange", "lightblue"), name = "", guide = guide_legend(nrow = 1),
                      labels = c("Observed\n(n = 247; 4,496 epi.)", "Simulated\n(1,200 epi.)")) +
    theme(legend.position = c(0.5, 1), legend.justification = c(0.5,0.5)) +
    theme(plot.title = element_text(size = 12, hjust = 0.5)) +
    ggtitle(expression(italic(sigma)~"-power spectra (human N2 vs simulated)"))
  
  pareto <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))
  pareto_sum <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))
  pareto_param <- read.csv(paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))
  pareto_param$Parameter <- factor(pareto_param$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))
  
  g6 <- ggplot(mapping = aes(KL, km)) +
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
      y = "Mean TSD"
    )
  
  
  g7 <- ggplot(mapping = aes(KL, km, color = seed)) + 
    geom_text_repel(aes(label = "Bootstrap null of\nobserved data"), 
                    subset(pareto_sum, Type == "Obs vs Obs"), color = "gray10", size = 3, nudge_x = 0.75, nudge_y = 0.1) +
    geom_text_repel(aes(label = "Randomized\nparameter null"), 
                    subset(pareto_sum, Type == "Obs vs Sim null"), color = "gray10", size = 3, nudge_x = -1, nudge_y = 0.1) +
    geom_point(data = subset(pareto_sum, seed %in% pareto$seed[pareto$pareto])) +
    geom_errorbar(aes(ymin = ifelse(km - sd_km < 0, 0.03, km - sd_km), ymax = km + sd_km), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), height = 0) + 
    scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Seed", labels = c(6, 8, 33, 42, 44),
                       breaks = c("seed_6", "seed_8", "seed_33", "seed_42", "seed_44")) +
    geom_point(data = subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10") +
    geom_errorbar(aes(ymin = ifelse(km - sd_km < 0, 0.03, km - sd_km), ymax = km + sd_km), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% "seed_1-50"), color = "gray10", height = 0) +
    theme_minimal(base_size = 12) +
    labs(y = expression("Mean" %+-% "s.d. (log scale)"), x = expression("Mean" %+-% "s.d. (log scale)")) +
    scale_y_continuous(trans = "log10") +
    scale_x_continuous(trans = "log10")
  
  param_labeller <- as_labeller(c(
    prob_peak   = "italic(p)[plain(high)]",
    prob_mid    = "italic(p)[plain(mid)]",
    prob_trough = "italic(p)[plain(low)]",
    slope      = "italic(s)"
  ), default = label_parsed)
  g8 <- ggplot(pareto_param, aes(1, Value, color = factor(Seed))) + geom_point() +
    facet_wrap(~Parameter, scales = "free", nrow = 1, labeller = param_labeller) + theme_minimal(base_size = 12) +
    scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Seed", labels = c(6, 8, 33, 42, 44),
                       breaks = c("6", "8", "33", "42", "44")) +
    theme(panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank(),
          axis.text.x = element_blank(), axis.title.x = element_blank()) +
    scale_y_continuous(expand = expansion(mult = c(0.15,0.2)))
  
  p2 <- g5 / wrap_elements(full = g6 | g7) / g8
  
  
  p5 <- (p1 | p2) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = 'bold', size = 20))
  
  
  ggsave(paste0("figure/0s_fig_2_BO_summary.png"), plot = p5, width = 11, height = 8)
}

# main fig 2 v2
{
  script_prefix <- "s1_3a"
  
  # https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
  col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")
  
  simu_dist <- read.csv(paste0("data/figure/s1_3_NR_sigma_simulated_at_best_parameter.csv"))
  
  g1 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), Power, fill = Type)) + 
    geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
    theme_minimal(base_size = 16) + ylab(paste0("Power (a.u.)")) +
    scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
    coord_cartesian(ylim = c(0, 20)) +
    theme(legend.position = c(1,1), legend.justification = c(1,0.7)) +
    scale_fill_manual(values = c("orange", "lightblue"), name = "",
                      labels = c("Empirical\n(n=9; 1,183 SPFs)", "Simulated\n(1,200 SPFs)")) +
    theme(plot.title = element_text(size = 12, hjust = 0.5)) +
    ggtitle("SPF power spectra (mouse NREM vs simulated)")
  
  pareto <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))
  pareto_sum <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))
  pareto_param <- read.csv(paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))
  pareto_param$Parameter <- factor(pareto_param$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))
  
  g2 <- ggplot(mapping = aes(KL, km)) +
    geom_point(data = dplyr::filter(pareto, !pareto), alpha = 0.35) +
    geom_point(aes(color = seed), dplyr::filter(pareto, pareto), size = 2.5) +
    geom_step(
      data = dplyr::filter(pareto, pareto) %>% arrange(KL, km),
      aes(KL, km),
      inherit.aes = FALSE
    ) + theme_minimal(base_size = 16) + theme(legend.position = "") +
    scale_color_manual(values = col8[c(1,2,4,5,8)]) +
    labs(
      x = "Mean wsKL",
      y = "Mean WFD"
    ) + scale_x_continuous(breaks = c(0.08,0.1))
  
  
  g3 <- ggplot(mapping = aes(KL, km, color = seed)) + 
    geom_text_repel(aes(label = "Best-match"), 
                    subset(pareto_sum, Type == "Obs vs Obs"), color = "gray10", size = 5, nudge_x = 0.75, nudge_y = 0.1) +
    geom_text_repel(aes(label = "Baseline"), 
                    subset(pareto_sum, Type == "Obs vs Sim null"), color = "gray10", size = 5, nudge_x = -1, nudge_y = 0.1) +
    geom_point(data = subset(pareto_sum, seed %in% pareto$seed[pareto$pareto])) +
    geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), height = 0) + 
    scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Config", labels = 1:5) +
    geom_point(data = subset(pareto_sum, seed %in% "seed_1-10"), color = "gray10") +
    geom_errorbar(aes(ymin = km - sd_km, ymax = km + sd_km), subset(pareto_sum, seed %in% "seed_1-10"), color = "gray10", width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% "seed_1-10"), color = "gray10", height = 0) +
    theme_minimal(base_size = 16) +
    labs(y = expression("Mean" %+-% "s.d. (log scale)"), x = expression("Mean" %+-% "s.d. (log scale)")) +
    scale_y_continuous(trans = "log10") +
    scale_x_continuous(trans = "log10")
  
  p1 <- (g1 | wrap_elements(full = g2 | g3)) + plot_layout(width = c(1,1.75))
  
  
  
  script_prefix <- "s2_2"
  
  simu_dist <- read.csv(paste0("data/figure/", script_prefix, "_N2_sigma_simulated_at_best_parameter_v2_seed_6.csv"))
  
  g5 <- ggplot(simu_dist, aes(factor(Hz_bin, seq(2.5, 100, 5)), 1 + Power, fill = Type)) + 
    geom_boxplot(outlier.size = 0.1, linewidth = 0.25) +
    theme_minimal(base_size = 16) + ylab(paste0("1 + Power (a.u.; log scale)")) +
    scale_x_discrete(label = c(0,rep("",5),30,rep("",5),60,rep("",5),90,rep("",2)), name = "mHz") +
    scale_y_continuous(trans = "log10") + 
    scale_fill_manual(values = c("orange", "lightblue"), name = "",
                      labels = c("Empirical\n(n = 247; 4,496 SPFs)", "Simulated\n(1,200 SPFs)")) +
    theme(legend.position = c(1,1), legend.justification = c(1,0.5)) +
    theme(plot.title = element_text(size = 12, hjust = 0.5)) +
    ggtitle("SPF power spectra (human N2 vs simulated)\n")
  
  pareto <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto.csv"))
  pareto_sum <- read.csv(paste0("data/figure/", script_prefix, "_KL_km_pareto_summary_with_sim_null.csv"))
  pareto_param <- read.csv(paste0("data/figure/", script_prefix, "_5_pareto_parameters.csv"))
  pareto_param$Parameter <- factor(pareto_param$Parameter, levels = c("prob_peak", "prob_mid", "prob_trough", "slope"))
  
  g6 <- ggplot(mapping = aes(KL, km)) +
    geom_point(data = dplyr::filter(pareto, !pareto), alpha = 0.35) +
    geom_point(aes(color = seed), dplyr::filter(pareto, pareto), size = 2.5) +
    geom_step(
      data = dplyr::filter(pareto, pareto) %>% arrange(KL, km),
      aes(KL, km),
      inherit.aes = FALSE
    ) + theme_minimal(base_size = 16) + theme(legend.position = "") +
    scale_color_manual(values = col8[c(4,5,8,1,2)]) +
    labs(
      x = "Mean wsKL",
      y = "Mean WFD"
    ) + scale_x_continuous(breaks = c(0.012,0.014))
  
  
  g7 <- ggplot(mapping = aes(KL, km, color = seed)) + 
    geom_text_repel(aes(label = "Best-match"), 
                    subset(pareto_sum, Type == "Obs vs Obs"), color = "gray10", size = 5, nudge_x = 0.75, nudge_y = 0.1) +
    geom_text_repel(aes(label = "Baseline"), 
                    subset(pareto_sum, Type == "Obs vs Sim null"), color = "gray10", size = 5, nudge_x = -1, nudge_y = 0.1) +
    geom_point(data = subset(pareto_sum, seed %in% pareto$seed[pareto$pareto])) +
    geom_errorbar(aes(ymin = ifelse(km - sd_km < 0, 0.03, km - sd_km), ymax = km + sd_km), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% pareto$seed[pareto$pareto]), height = 0) + 
    scale_color_manual(values = col8[c(1,2,4,5,8)], name = "Config", labels = 1:5,
                       breaks = c("seed_6", "seed_8", "seed_33", "seed_42", "seed_44")) +
    geom_point(data = subset(pareto_sum, seed %in% "seed_1-10"), color = "gray10") +
    geom_errorbar(aes(ymin = ifelse(km - sd_km < 0.01, 0.01, km - sd_km), ymax = km + sd_km), subset(pareto_sum, seed %in% "seed_1-10"), color = "gray10", width = 0) +
    geom_errorbarh(aes(xmin = KL - sd_KL, xmax = KL + sd_KL), subset(pareto_sum, seed %in% "seed_1-10"), color = "gray10", height = 0) +
    theme_minimal(base_size = 16) +
    labs(y = expression("Mean" %+-% "s.d. (log scale)"), x = expression("Mean" %+-% "s.d. (log scale)")) +
    scale_y_continuous(trans = "log10") +
    scale_x_continuous(trans = "log10")
  
  p2 <- (g5 | wrap_elements(full = g6 | g7)) + plot_layout(width = c(1,1.75))
  
  
  p5 <- (p1 / p2) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = 'bold', size = 20))
  
  
  ggsave(paste0("figure/0s_fig_2_BO_summary_ver2.png"), plot = p5, width = 11, height = 6)
}

