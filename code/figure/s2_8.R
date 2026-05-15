library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source("code/figure/s0_fig_functions.R")


sign_mat <- read.csv(paste0("data/figure/", script_prefix, "_true_simu_discrepancy_sign.csv"))
sig_mat <- read.csv(paste0("data/figure/", script_prefix, "_true_simu_discrepancy_significance.csv"))



sign_mat$Coefficient <- factor(sign_mat$Coefficient, levels = c("Age", "Time", "Interaction"))
sign_mat$Phase <- factor(sign_mat$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sign_mat$True_sign <- factor(sign_mat$True_sign, levels = c("Positive", "Negative"))
g1 <- ggplot(subset(sign_mat, Coefficient != "Intercept"), aes(x = True_sign, y = Simu_sign, fill = n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n), size = 3) +
  scale_fill_gradient(low = "grey95", high = "tomato") +
  labs(
    x = "True effect",
    y = "Predicted effect",
    fill = "Count"
  ) +
  theme_minimal(base_size = 12) + 
  facet_grid(Phase ~ Coefficient)

ggsave(paste0("test/figs_for_ozaki_lab_wip_true_predicted_sign.png"), g1, width = 6, height = 6)



sig_mat$Coefficient <- factor(sig_mat$Coefficient, levels = c("Age", "Time", "Interaction"))
sig_mat$Phase <- factor(sig_mat$Phase, levels = c("Rise", "Peak", "Fall", "Trough"))
sig_mat$True_sig <- factor(sig_mat$True_sig, levels = c("p < 0.05", "n.s."))
ggplot(subset(sig_mat, Coefficient != "Intercept"), aes(x = True_sig, y = Simu_sig, fill = n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n),size = 3) +
  scale_fill_gradient(low = "grey95", high = "tomato") +
  labs(
    x = "True p value",
    y = "Predicted p value",
    fill = "Count"
  ) +
  theme_minimal(base_size = 12) + 
  facet_grid(Phase ~ Coefficient)
