library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")

col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

df_ori <- read.csv(paste0("data/figure/", script_prefix, "_null_age_effects.csv"))


# Scenario H

g0 <- ggplot() + geom_text(aes(1,1,label="Scenario H"), angle = 90, size = 6) + theme_void()

df <- subset(df_ori, Perturbation == "Peak")
df$Class <- ifelse(abs(df$Age_ipsi) >= 0.25, "Other", ifelse(abs(df$Age_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
g1 <- ggplot(df, aes(Age_ipsi, Age_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_path(aes(2,y),data.frame(y=c(-0.2375,0.2375)), arrow = arrow(length = unit(0.25,"lines"), ends="both")) +
  geom_path(aes(x,1),data.frame(x=c(-0.2375,0.2375)), arrow = arrow(length = unit(0.25,"lines"), ends="both")) +
  theme_minimal(base_size = 12) + 
  geom_text(aes(x,y,label=label), hjust = 0,
            data = data.frame(x=c(2.2,0.45), y=c(0,1), label = c("'\u00B1'*epsilon[~contra]","'\u00B1'*italic(epsilon)[~ipsi]")),parse=T) +
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-2,4.2)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1.5,1.5)) +
  ggtitle("Age effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))



df$Class <- ifelse(abs(df$Time_ipsi) >= 0.25, "Other", ifelse(abs(df$Time_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
g2 <- ggplot(df, aes(Time_ipsi, Time_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)], 
                     labels = c(expression(Estimated~effect~within~both~allowable~errors~italic(epsilon)[~ipsi]~and~italic(epsilon)[~contra]~"   "),
                                expression(Estimated~effect~within~allowable~error~italic(epsilon)[~ipsi]~"   "), "Otherwise")) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-2,4.2)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1.5,1.5)) +
  ggtitle("Time effect") + theme(legend.position = "top", legend.title = element_blank(),
                                 plot.title = element_text(size = 12, hjust = 0.5)) + 
  guides(color = guide_legend(override.aes = list(size = 1.5)))

df$Class <- ifelse(abs(df$Interaction_ipsi) >= 0.25, "Other", ifelse(abs(df$Interaction_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
g3 <- ggplot(df, aes(Interaction_ipsi, Interaction_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-2,4.2)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-1.5,1.5)) +
  ggtitle("Interaction effect") + 
  theme(plot.title = element_text(size = 12, hjust = 0.5), 
        legend.text = element_text(hjust = 0), legend.position = "")


p1 <- (g0 | g1 | g2 | g3) + plot_layout(widths = c(1,5,5,5))
p1 <- wrap_elements(full = p1)




# Scenario L

g0 <- ggplot() + geom_text(aes(1,1,label="Scenario L"), angle = 90, size = 6) + theme_void()

df <- subset(df_ori, Perturbation == "Trough")
df$Class <- ifelse(abs(df$Age_ipsi) >= 0.25, "Other", ifelse(abs(df$Age_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
g4 <- ggplot(df, aes(Age_ipsi, Age_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-2,2)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-3,4)) +
  ggtitle("Age effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))

df$Class <- ifelse(abs(df$Time_ipsi) >= 0.25, "Other", ifelse(abs(df$Time_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
g5 <- ggplot(df, aes(Time_ipsi, Time_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-2,2)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-3,4)) +
  ggtitle("Time effect") + theme(legend.position = "", plot.title = element_text(size = 12, hjust = 0.5))

df$Class <- ifelse(abs(df$Interaction_ipsi) >= 0.25, "Other", ifelse(abs(df$Interaction_contra) < 0.25, "In delta", "Out delta"))
df$Class <- factor(df$Class, levels = c("In delta", "Out delta", "Other"))
g6 <- ggplot(df, aes(Interaction_ipsi, Interaction_contra)) +
  geom_point(aes(color = Class), size = 0.1) +
  geom_hline(yintercept = c(-0.25,0.25), linewidth = 0.5) +
  geom_vline(xintercept = c(-0.25,0.25), linewidth = 0.5) +
  theme_minimal(base_size = 12) + 
  scale_color_manual(values = col8[c(8,4,3)]) +
  scale_x_continuous(name = expression(Delta*italic(E)[ipsi]~'('*Delta*italic(E)[Trough]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-2,2)) + 
  scale_y_continuous(name = expression(Delta*italic(E)[contra]~'('*Delta*italic(E)[Peak]*')'),
                     labels = scales::label_percent(accuracy = 1), limits = c(-3,4)) +
  ggtitle("Interaction effect") + 
  theme(plot.title = element_text(size = 12, hjust = 0.5), 
        legend.text = element_text(hjust = 0), legend.position = "")


p2 <- (g0 | g4 | g5 | g6) + plot_layout(widths = c(1,5,5,5))
p2 <- wrap_elements(full = p2)

p3 <- (p1 / p2) + plot_layout(heights = c(1.2,1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_proportion_and_perturbation_raw.png"), p3, width = 11, height = 7.5)



