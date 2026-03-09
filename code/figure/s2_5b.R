library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)


setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


out_df_sum <- read.csv(paste0("data/figure/", script_prefix, "_GLMM_summary_simulated_pct_int_with_TFA.csv"))
model_sum <- read.csv(paste0("data/figure/", script_prefix, "_GLMM_summary_observed_with_TFA.csv"))

g1 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Age" & Perturbation == "Trough"), 
             aes(Imp, Trough, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Age"]) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\nage effect",
                       breaks = seq(-0.05,0,0.025), limits = c(-0.05,0)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  scale_x_continuous(breaks = seq(-0.05,0,0.025)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(low)]), y = "\nEstimated age effect on\nTrough dur. (% intercept)")

g2 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Time" & Perturbation == "Trough"), 
             aes(Imp, Trough, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Time_bin"]) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\ntime effect",
                       breaks = seq(-0.05,0,0.025), limits = c(-0.05,0)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  scale_x_continuous(breaks = seq(-0.05,0,0.025)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(low)]), y = "Estimated time effect")

g3 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Interaction" & Perturbation == "Trough"), 
             aes(Imp, Trough, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Time_bin:Age"]) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\nintxn. effect",
                       breaks = seq(0,0.05,0.025), limits = c(0,0.05)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  scale_x_continuous(breaks = seq(0,0.05,0.025)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(low)]), y = "Estimated intxn. effect")


g4 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Age" & Perturbation == "Peak"), 
             aes(Imp, Peak, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Age"]) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\nage effect",
                       breaks = seq(0,0.3,0.15), limits = c(0,0.305)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(high)]), y = "\nEstimated age effect on\nPeak dur. (% intercept)")

g5 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Time" & Perturbation == "Peak"), 
             aes(Imp, Peak, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Time_bin"]) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\ntime effect",
                       breaks = seq(0,0.3,0.15), limits = c(0,0.305)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(high)]), y = "Estimated time effect")


g6 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Interaction" & Perturbation == "Peak"), 
             aes(Imp, Peak, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Time_bin:Age"]) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\nintxn. effect",
                       breaks = seq(-0.3,0,0.15), limits = c(-0.305,0)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(high)]), y = "Estimated intxn. effect")




g7 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Age" & Perturbation == "Trough"), 
             aes(Imp, Peak, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Age"]) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\nage effect",
                       breaks = seq(-0.05,0,0.025), limits = c(-0.05,0)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  scale_x_continuous(breaks = seq(-0.05,0,0.025)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(low)]), y = "\nEstimated age effect on\nPeak dur. (% intercept)")

g8 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Time" & Perturbation == "Trough"), 
             aes(Imp, Peak, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Time_bin"]) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\ntime effect",
                       breaks = seq(-0.05,0,0.025), limits = c(-0.05,0)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  scale_x_continuous(breaks = seq(-0.05,0,0.025)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(low)]), y = "Estimated time effect")

g9 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Interaction" & Perturbation == "Trough"), 
             aes(Imp, Peak, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Time_bin:Age"]) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\nintxn. effect",
                       breaks = seq(0,0.05,0.025), limits = c(0,0.05)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_x_continuous(breaks = seq(0,0.05,0.025)) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(low)]), y = "Estimated intxn. effect")


g10 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Age" & Perturbation == "Peak"), 
             aes(Imp, Trough, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Age"]) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\nage effect",
                       breaks = seq(0,0.3,0.15), limits = c(0,0.305)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(high)]), y = "\nEstimated age effect on\nTrough dur. (% intercept)")

g11 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Time" & Perturbation == "Peak"), 
             aes(Imp, Trough, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Time_bin"]) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\ntime effect",
                       breaks = seq(0,0.3,0.15), limits = c(0,0.305)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(high)]), y = "Estimated time effect")


g12 <- ggplot(subset(out_df_sum, Type != "Diff" & Covariate == "Interaction" & Perturbation == "Peak"), 
             aes(Imp, Trough, color = imp_group, shape = Type)) + geom_point(size = 2) + 
  geom_hline(yintercept = model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Time_bin:Age"]) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\nintxn. effect",
                       breaks = seq(-0.3,0,0.15), limits = c(-0.305,0)) +
  guides(color = guide_colorbar(barheight = unit(2.5, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_shape_discrete(labels = c(expression(italic(M)[plain(sim)]),
                                  expression(italic(M)[plain(ref)])),
                       name = "Data of") +
  theme(legend.spacing.y  = unit(0.2, "lines")) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(high)]), y = "Estimated intxn. effect")



p3 <- wrap_elements(full = (g1 | g2 | g3))
p4 <- wrap_elements(full = (g7 | g8 | g9))
p5 <- wrap_elements(full = (g4 | g5 | g6))
p6 <- wrap_elements(full = (g10 | g11 | g12))
plot1 <- p3/p4/p5/p6 +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_artifact_inspection_raw.png"), plot1, width = 11, height = 9)




g1 <- ggplot(subset(out_df_sum, Type == "Diff" & Covariate == "Age" & Perturbation == "Trough"), 
             aes(Imp, Peak, color = imp_group)) + geom_point() + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = -0.02) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\nage effect", limits = c(-0.05,0)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(low)]), y = "Additive age effect on Peak dur.\n(estimated - true of % intercept)") +
  scale_y_continuous(limits = c(-0.0125, 0.0225), labels = scales::label_percent(accuracy = 1),
                     sec.axis = sec_axis(~ . / abs(model_sum$pct_int[7]), name = "% | observed effect |",
                                         labels = scales::label_percent(accuracy = 0.1),
                                         breaks = seq(-0.01,0.02,0.01) / abs(model_sum$pct_int[7]))) +
  coord_flip()

g2 <- ggplot(subset(out_df_sum, Type == "Diff" & Covariate == "Time" & Perturbation == "Trough"), 
             aes(Imp, Peak, color = imp_group)) + geom_point() + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = -0.02) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\ntime effect", limits = c(-0.05,0)) +
  labs(x = "", y = "Additive time effect on Peak dur.\n(estimated - true of % intercept)") +
  scale_y_continuous(limits = c(-0.0125, 0.0225), labels = scales::label_percent(accuracy = 1),
                     sec.axis = sec_axis(~ . / abs(model_sum$pct_int[6]), name = "% | observed effect |",
                                         labels = scales::label_percent(accuracy = 0.1),
                                         breaks = seq(-0.01,0.02,0.01) / abs(model_sum$pct_int[6]))) +
  coord_flip()

g3 <- ggplot(subset(out_df_sum, Type == "Diff" & Covariate == "Interaction" & Perturbation == "Trough"), 
             aes(Imp, Peak, color = imp_group)) + geom_point() + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = 0.015) +
  geom_errorbar(aes(ymin = Peak - p_sd, ymax = Peak + p_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\nintxn. effect", limits = c(0,0.05)) +
  labs(x = "", y = "Additive intxn. effect on Peak dur.\n(estimated - true of % intercept)") +
  scale_y_continuous(limits = c(-0.003, 0.003), labels = scales::label_percent(accuracy = .01),
                     sec.axis = sec_axis(~ . / abs(model_sum$pct_int[8]), name = "% | observed effect |",
                                         labels = scales::label_percent(accuracy = 0.1),
                                         breaks = seq(-0.002,0.002,0.002) / abs(model_sum$pct_int[8]))) +
  coord_flip()


g4 <- ggplot(subset(out_df_sum, Type == "Diff" & Covariate == "Age" & Perturbation == "Peak"), 
             aes(Imp, Trough, color = imp_group)) + geom_point() + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = 0.3) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\nage effect", limits = c(0,0.305)) +
  labs(x = expression(Imposed~effect~on~italic(p)[plain(high)]), y = "Additive age effect on Trough dur.\n(estimated - true of % intercept)") +
  scale_y_continuous(limits = c(-0.0125, 0.0225), labels = scales::label_percent(accuracy = 1),
                     sec.axis = sec_axis(~ . / abs(model_sum$pct_int[15]), name = "% | observed effect |",
                                         labels = scales::label_percent(accuracy = 0.1),
                                         breaks = seq(-0.01,0.02,0.01) / abs(model_sum$pct_int[15]))) +
  coord_flip()


g5 <- ggplot(subset(out_df_sum, Type == "Diff" & Covariate == "Time" & Perturbation == "Peak"), 
             aes(Imp, Trough, color = imp_group)) + geom_point() + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = 0.15) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "gray80", high = "red", name = "Imposed\ntime effect", limits = c(0,0.305)) +
  labs(x = "", y = "Additive time effect on Trough dur.\n(estimated - true of % intercept)") +
  scale_y_continuous(limits = c(-0.0125, 0.0225), labels = scales::label_percent(accuracy = 1),
                     sec.axis = sec_axis(~ . / abs(model_sum$pct_int[14]), name = "% | observed effect |",
                                         labels = scales::label_percent(accuracy = 0.1),
                                         breaks = seq(-0.01,0.02,0.01) / abs(model_sum$pct_int[14]))) +
  coord_flip()


g6 <- ggplot(subset(out_df_sum, Type == "Diff" & Covariate == "Interaction" & Perturbation == "Peak"), 
             aes(Imp, Trough, color = imp_group)) + geom_point() + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray80") +
  geom_vline(xintercept = -0.2375) +
  geom_errorbar(aes(ymin = Trough - t_sd, ymax = Trough + t_sd), width = 0, color = "gray70") + 
  geom_errorbarh(aes(xmin = Imp - i_sd, xmax = Imp + i_sd), height = 0, color = "gray70") +
  geom_point() + theme_classic(base_size = 12) + 
  scale_color_gradient(low = "blue", high = "gray80", name = "Imposed\nintxn. effect", limits = c(-0.305,0)) +
  labs(x = "", y = "Additive intxn. effect on Trough dur.\n(estimated - true of % intercept)") +
  scale_y_continuous(limits = c(-0.003, 0.003), labels = scales::label_percent(accuracy = .01),
                     sec.axis = sec_axis(~ . / abs(model_sum$pct_int[16]), name = "% | observed effect |",
                                         labels = scales::label_percent(accuracy = 0.1),
                                         breaks = seq(-0.002,0.002,0.002) / abs(model_sum$pct_int[16]))) +
  coord_flip()

p1 <- wrap_elements(full = (g1 | g2 | g3))
p2 <- wrap_elements(full = (g4 | g5 | g6))

plot2 <- (p1 / p2) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_artifact_inspection_summary.png"), plot2, width = 11, height = 6)




sub_low <- rbind(subset(out_df_sum, Type == "Diff" & Perturbation == "Trough" & Covariate == "Age" & imp_group == -0.0225),
                 subset(out_df_sum, Type == "Diff" & Perturbation == "Trough" & Covariate == "Time" & imp_group == -0.0225),
                 subset(out_df_sum, Type == "Diff" & Perturbation == "Trough" & Covariate == "Interaction" & imp_group == 0.0225))
sub_high <- rbind(subset(out_df_sum, Type == "Diff" & Perturbation == "Peak" & Covariate == "Age" & imp_group == 0.285),
                  subset(out_df_sum, Type == "Diff" & Perturbation == "Peak" & Covariate == "Time" & imp_group == 0.165),
                  subset(out_df_sum, Type == "Diff" & Perturbation == "Peak" & Covariate == "Interaction" & imp_group == -0.255))

sub_df <- rbind(sub_low, sub_high)
sub_df$y <- c(sub_df$Peak[1:3], sub_df$Trough[4:6])
sub_df$sd <- c(sub_df$p_sd[1:3], sub_df$t_sd[4:6])
sub_df$pct_real <- sub_df$y / 
  c(model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Age"],
    model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Time_bin"],
    model_sum$pct_int[model_sum$Phase == "Peak" & model_sum$Parameter == "Time_bin:Age"],
    model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Age"],
    model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Time_bin"],
    model_sum$pct_int[model_sum$Phase == "Trough" & model_sum$Parameter == "Time_bin:Age"])
sub_df$Covariate <- factor(sub_df$Covariate, levels = c("Age", "Time", "Interaction"))

sub_df$Perturbation <- ifelse(sub_df$Perturbation == "Peak", "Scenario 1\nEffect on Trough", "Scenario 2\nEffect on Peak")

g1 <- ggplot(sub_df, aes(Covariate, y, color = pct_real, shape = imp_group < 0)) +
  geom_hline(yintercept = 0, color = "gray90") +
  geom_text(aes(label = paste0(round(pct_real * 100), "%")), 
            color = "gray30", size = 3, nudge_x = 0.3) +
  geom_point(size = 4) + 
  geom_errorbar(aes(ymin = y - sd, ymax = y + sd), width = 0, color = "gray20") + 
  facet_wrap(~Perturbation) +
  scale_color_gradient2(low = "blue", mid = "gray80", high = "red", 
                        labels = scales::label_percent(accuracy = 1),
                        name = "% obs. effect") +
  scale_shape_discrete(labels = c("Positive", "Negative"), name = "Imposed effect") +
  guides(color = guide_colorbar(barheight = unit(3, "lines"),
                                barwidth  = unit(0.6, "lines"))) +
  scale_y_continuous(labels = scales::label_percent(accuracy = .1),
                     name = "Additive effect") +
  theme_classic(base_size = 12) +
  theme(legend.spacing.y  = unit(0.1, "lines")) +
  theme(strip.background = element_rect(color = NA),
        axis.title.x = element_blank())


p3 <- wrap_elements(full = (plot_spacer() | g1 | plot_spacer()) + plot_layout(widths = c(1,3,1)))

plot3 <- p3

ggsave(paste0("figure/", script_prefix, "_3_artifact_inspection_summary_of_summary.png"), plot3, width = 11, height = 2.5)

