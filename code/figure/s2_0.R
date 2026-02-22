library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(plotly)
library(stringr)
library(png)
library(grid)
library(ggrepel)


setwd("~/Projects/Sigma_state_space/")
script_prefix <- strsplit(basename(rstudioapi::getSourceEditorContext()$path), ".R")[[1]][1]
source(paste0("code/figure/s0_fig_functions.R"))

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
col8 <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

summary_list <- readRDS(paste0("data/figure/", script_prefix, "_umap_feature_IFcurve_recall_transition.rds"))

trans_df_all <- summary_list$Number_transition
trans_df <- trans_df_all %>% dplyr::filter(Epoch > 0) %>% group_by(Step, Label, Stage) %>% 
  summarise(Epoch = sum(Epoch), Episode = sum(Episode), n = length(unique(data.ID)))

img <- png::readPNG("figure/0_iharuto_MCRV_fig_F_C.png")

g1 <- ggplot() +
  annotation_raster(
    img,
    xmin = -Inf, xmax = Inf,
    ymin = -Inf, ymax = Inf
  ) +
  theme_void(base_size = 12) + coord_fixed(ratio = dim(img)[1] / dim(img)[2]) +
  ggtitle("Out of 264 subjects,\n7 subjects lack F/C channel data\n1 subject lacks age information") +
  theme(plot.title = element_text(hjust = 0.5, size = 12))


w <- 0.35
ang_scale <- 300000
g2 <- ggplot(trans_df, aes(Step, Epoch)) + geom_bar(aes(fill = factor(Stage, c("R", "N3", "N2", "N1"))), stat = "identity", width = w) + 
  theme_void(base_size = 12) + scale_fill_manual(values = c("pink", "#0000ff", "#9999ff", "#ccccff"), name = "Stage") +
  geom_text(aes(0.75, cumsum(Epoch) - Epoch / 2, 
                label = paste0(ifelse(Stage == "R", "Epoch # = ", ""), scales::comma(Epoch), ifelse(Stage == "R", "\n(Epi. # = ", " ("), scales::comma(Episode), ")")), 
            subset(trans_df, Step == 1), hjust = 1, lineheight = 0.8) +
  geom_text(aes(3.25, cumsum(Epoch) - Epoch / 2, label = paste0(scales::comma(Epoch), " (", scales::comma(Episode), ")")), subset(trans_df, Step == 3), hjust = 0) +
  geom_text(aes(Step, y, label = ifelse(Step == 1 & Stage == "R", paste0("n = ", n), n)),
            trans_df %>% group_by(Step) %>% mutate(y = cumsum(Epoch) - Epoch / 2),
            color = ifelse(trans_df$Stage == "N3", "white", "gray10")) +
  geom_path(aes(Step, y, group = Stage), 
            subset(trans_df, Step != 3) %>% group_by(Step) %>% 
              mutate(y = cumsum(Epoch) - Epoch / 2, Step = Step + ifelse(Step == 1, w * 0.75, - w * 0.75)),
            arrow = arrow(length = unit(0.3, "lines"))) +
  geom_text(aes(Step, y, angle = Ang, label = Pct),
            subset(trans_df, Step != 3) %>% group_by(Step) %>% mutate(y = cumsum(Epoch) - Epoch / 2) %>% group_by(Stage) %>%
              summarise(Pct = paste0(round(diff(Epoch) / max(Epoch) * 100, 1), "%"),
                        Ang = atan2(diff(y) / ang_scale, 1) * 180 / pi, y = mean(y), Step = mean(Step)),
            nudge_y = 30000) +
  geom_path(aes(Step, y, group = Stage), 
            subset(trans_df, Step != 1) %>% group_by(Step) %>% 
              mutate(y = cumsum(Epoch) - Epoch / 2, Step = Step + ifelse(Step == 2, w * 0.75, - w * 0.75)),
            arrow = arrow(length = unit(0.3, "lines"))) +
  geom_text(aes(Step, y, angle = Ang, label = Pct),
            subset(trans_df, Step != 1) %>% group_by(Step) %>% mutate(y = cumsum(Epoch) - Epoch / 2) %>% group_by(Stage) %>%
              summarise(Pct = paste0(round(diff(Epoch) / max(Epoch) * 100, 1), "%"),
                        Ang = atan2(diff(y) / ang_scale, 1) * 180 / pi, y = mean(y), Step = mean(Step)),
            nudge_y = 30000) +
  geom_text(aes(Step,y,label = c("Epi. duration \u2265 100 s", "Detected as a normal epi. via IF")), 
            subset(trans_df, Step != 1) %>% group_by(Step) %>% summarize(y = sum(Epoch)), hjust = 0.3, 
            nudge_y = c(60000, 55000)) +
  geom_point(aes(x,y), data.frame(x=c(-0,3.875),y=1), color = "white")


trans_df_all$Stage <- factor(trans_df_all$Stage, c("N1", "N2", "N3", "R"))

trans_df_sub <- subset(trans_df_all, Step == 3 & Episode > 0) %>% group_by(Stage) %>% 
  mutate(Rank = rank(-abs(Epoch - mean(Epoch))))
trans_df_sub <- trans_df_sub %>% group_by(Stage, Study) %>% mutate(nudge_x = mean(Epoch)) %>%
  group_by(Stage) %>% mutate(nudge_x = abs(4 - as.numeric(factor(rank(nudge_x)))))
set.seed(42)
g3 <- ggplot(trans_df_sub, aes(Stage, Epoch)) + geom_violin(scale = "width") +
  geom_point(aes(as.numeric(Stage) + runif(nrow(trans_df_sub), -0.0015 * Rank, 0) - 0.1, color = Study), size = 0.5, alpha = 0.8) +
  geom_point(aes(as.numeric(Stage) - 0.1 * nudge_x + 0.3, color = Study), stat = "summary", alpha = 0.8, size = 2) +
  geom_errorbar(aes(as.numeric(Stage) - 0.1 * nudge_x + 0.3, color = Study), stat = "summary", width = 0.05, alpha = 0.8) +
  scale_color_manual(values = col8[1:7]) + 
  theme_minimal(base_size = 12) + ylab("# of 10-sec epoch") +
  theme(legend.position = "")

trans_df_sub <- subset(trans_df_all, Step == 3 & Episode > 0) %>% group_by(Stage) %>% 
  mutate(Rank = rank(-abs(Episode - mean(Episode))))
trans_df_sub <- trans_df_sub %>% group_by(Stage, Study) %>% mutate(nudge_x = mean(Episode)) %>%
  group_by(Stage) %>% mutate(nudge_x = abs(4 - as.numeric(factor(rank(nudge_x)))))
set.seed(42)
g4 <- ggplot(trans_df_sub, aes(Stage, Episode)) + geom_violin(scale = "width") +
  geom_point(aes(as.numeric(Stage) + runif(nrow(trans_df_sub), -0.0015 * Rank, 0) - 0.1, color = Study), size = 0.5, alpha = 0.8) +
  geom_point(aes(as.numeric(Stage) - 0.1 * nudge_x + 0.3, color = Study), stat = "summary", alpha = 0.8, size = 2) +
  geom_errorbar(aes(as.numeric(Stage) - 0.1 * nudge_x + 0.3, color = Study), stat = "summary", width = 0.05, alpha = 0.8) +
  scale_color_manual(values = col8[1:7], name = expression("Study (mean " %+-% " sem)")) + theme_minimal(base_size = 12) + 
  guides(color = guide_legend(override.aes = list(size = 1.5), ncol = 2)) + ylab("# of epi.")

g5 <- ggplot(trans_df_sub, aes(Stage, 1, fill = Study)) + geom_bar(stat = "identity", alpha = 0.8) +
  scale_fill_manual(values = col8[1:7]) + theme_classic(base_size = 12) + theme() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), breaks = seq(0, 250, 50), name = "# of subjects")

trans_df_sub <- trans_df_all %>% group_by(data.ID, Study, Sex, Channel) %>% summarise(Age = unique(Age)) %>%
  group_by(Sex) %>% mutate(Rank = rank(-abs(Age - median(Age))))
trans_df_sub <- trans_df_sub %>% group_by(Study) %>% mutate(nudge_x = mean(Age)) %>%
  group_by(Sex) %>% mutate(nudge_x = abs(4 - as.numeric(factor(rank(nudge_x)))))

g6 <- ggplot(trans_df_sub, aes(Sex, Age)) + geom_violin(scale = "width") +
  geom_point(aes(as.numeric(as.factor(Sex)) + runif(nrow(trans_df_sub), -0.0015 * Rank, 0) - 0.1, color = Study, shape = Channel), size = 0.5, alpha = 0.8) +
  geom_point(aes(as.numeric(as.factor(Sex)) - 0.1 * nudge_x + 0.3, color = Study, shape = Channel), stat = "summary", alpha = 0.8, size = 2) +
  geom_errorbar(aes(as.numeric(as.factor(Sex)) - 0.1 * nudge_x + 0.3, color = Study), stat = "summary", width = 0.05, alpha = 0.8) +
  scale_color_manual(values = col8[1:7], name = expression("Study (mean " %+-% " sem)")) + theme_minimal(base_size = 12) + ylab("Age (year)") +
  scale_shape_manual(values = c(20, 21), label = c("F4-C4", "Fpz-Cz")) + 
  guides(color = guide_legend(ncol = 2), shape = guide_legend(ncol = 2))

p <- (((wrap_elements(full = g1) | wrap_elements(full = g2)) + plot_layout(widths = c(1, 2.5))) / 
    (g3 | g4) / (g5 | g6)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_1_removal_scheme.png"), plot = p, width = 11, height = 7)



annotated_df <- summary_list$UMAP
annotated_df$Cluster <- as.factor(annotated_df$Cluster)

set.seed(42)
annotated_df <- annotated_df[sample(nrow(annotated_df)), ]

cluster_sig <- summary_list$Cluster_signal
cluster_spe <- summary_list$Cluster_spectral
cluster_sig$AmplitudeBin <- as.numeric(cluster_sig$AmplitudeBin)
cluster_spe$Hz <- as.numeric(cluster_spe$Hz)
cluster_sig$Cluster <- as.factor(cluster_sig$Cluster)
cluster_spe$Cluster <- as.factor(cluster_spe$Cluster)


g7 <- ggplot(annotated_df, aes(UMAP1, UMAP2, color = Study)) + geom_point(size = 0.25) + facet_grid(. ~ Stage) +
  scale_color_manual(values = col8[1:7]) + theme_void(base_size = 12) + 
  guides(color = guide_legend(override.aes = list(size = 1.5), ncol = 2)) +
  theme(strip.text.x = element_text(size = 15))
g8 <- ggplot(annotated_df, aes(UMAP1, UMAP2, color = Score)) + geom_point(size = 0.25) + 
  scale_color_viridis_c(option = "H", name = "IF score") + facet_grid(. ~ Stage) + theme_void(base_size = 12) +
  theme(strip.text.x = element_blank())
g9 <- ggplot(rbind(subset(annotated_df, is.na(Type)), subset(annotated_df, !is.na(Type))), 
             aes(UMAP1, UMAP2, color = ifelse(is.na(Type), "normal", "anormal"))) + geom_point(size = 0.25) +
  facet_grid(. ~ Stage) + scale_color_manual(values = c("red", "gray80"), name = "Subjectively") + theme_void(base_size = 12) +
  guides(color = guide_legend(override.aes = list(size = 1.5), ncol = 2)) +
  theme(strip.text.x = element_blank())
g10 <- ggplot(annotated_df, aes(UMAP1, UMAP2, color = Cluster)) + geom_point(size = 0.25) + scale_color_viridis_d(option = "H") +
  facet_grid(. ~ Stage) + theme_void(base_size = 12) + 
  geom_label(aes(label = Cluster), annotated_df %>% group_by(Stage, Cluster) %>% summarise(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)),
             color = NA, size = 2, alpha = 0.75) +
  geom_text(aes(label = Cluster), annotated_df %>% group_by(Stage, Cluster) %>% summarise(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)),
             color = "gray10") +
  guides(color = guide_legend(override.aes = list(size = 1.5), ncol = 3)) +
  theme(strip.text.x = element_blank()) +
  geom_path(aes(x,y), data.frame(x=c(-6,-6,-4.5),y=c(-3.5,-5.5,-5.5),Cluster=1,Stage="N1"),color = "black",
            arrow = arrow(length = unit(0.25, "lines"), ends = "both")) +
  geom_text(aes(x,y,label=label), data.frame(x=c(-4,-6),y=c(-5.5,-3),label=c("UMAP1","UMAP2"),Cluster=1,Stage="N1"),
            color = "black", angle = c(0, 90), size = 3, hjust = c(0, 0))
g11 <- ggplot(cluster_sig, aes(AmplitudeBin, MeanLogDensity, color = Cluster, group = Cluster)) +
  geom_line() + scale_color_viridis_d(option = "H") + facet_grid(. ~ Stage) +
  guides(color = guide_legend(override.aes = list(size = 1.5), ncol = 3)) +
  theme_minimal(base_size = 12) + labs(x = "Amplitude bin", y = "Mean log density") +
  theme(strip.text.x = element_blank(), panel.grid.minor = element_blank())

g12_1 <- cluster_spectra_insert(cluster_spe, "N1", insert_x_br = seq(20,30,5), insert_y_br = seq(0,0.003,0.0015),
                                rect_x_mx = 40, rect_x_mn = 8, rect_y_mx = 0.2, rect_y_mn = 0.011, bottom = 0.125, add_y_title = T)
g12_2 <- cluster_spectra_insert(cluster_spe, "N2", insert_x_br = seq(20,30,5), insert_y_br = seq(0,0.003,0.0015),
                                rect_x_mx = 40, rect_x_mn = 8, rect_y_mx = 0.2, rect_y_mn = 0.019, bottom = 0.025)
g12_3 <- cluster_spectra_insert(cluster_spe, "N3", insert_x_br = seq(20,30,5), insert_y_br = seq(0,0.001,0.0005),
                                rect_x_mx = 40, rect_x_mn = 5, rect_y_mx = 0.2, rect_y_mn = 0.011, bottom = 0.05, left = 0.1)
g12_4 <- cluster_spectra_insert(cluster_spe, "R", insert_x_br = seq(20,30,5), insert_y_br = seq(0,0.003,0.0015),
                                rect_x_mx = 40, rect_x_mn = 8, rect_y_mx = 0.2, rect_y_mn = 0.015, bottom = 0.1, left = 0.1)
g12 <- (g12_1 | g12_2 | g12_3 | g12_4 | plot_spacer()) + plot_layout(widths = c(1,1,1,1,1.25))


p <- (g7 / g8 / g9 / g10 / g11 / wrap_elements(full = g12)) +
  plot_layout(heights = c(1,1,1,1,0.8,1), guides = "collect") + 
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_2_UMAP.png"), plot = p, width = 10, height = 10)



recall_df <- summary_list$Recall
if_curve <- summary_list$IF_curve
recall_df$Rank <- if_curve$Rank[match(paste0(recall_df$Threshold, "_", recall_df$Stage),
                                      paste0(if_curve$Score, "_", if_curve$Stage))]
recall_df$Pct <- if_curve %>% group_by(Stage) %>% summarise(Pct = max(Rank)) %>% .$Pct
recall_df$Pct <- paste0(round(recall_df$Rank / recall_df$Pct * 100, 1), "th")
conf_mat <- annotated_df %>% group_by(Stage, Pred, subj) %>% summarise(n = length(data.ID)) %>%
  group_by(Stage) %>% mutate(ratio = n / sum(n))
conf_mat$subj <- factor(conf_mat$subj, c("Normal", "Anormal"))

g13 <- ggplot(if_curve, aes(Rank, Score)) + geom_line() + facet_grid(. ~ Stage, scales = "free_x") +
  geom_text_repel(aes(Rank, Threshold, label = Pct), recall_df, box.padding = 2) +
  geom_point(aes(Rank, Threshold), recall_df, color = "red") + ylab("IF score") +
  theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank())

g14 <- ggplot(conf_mat, aes(subj, Pred, fill = ratio)) + geom_tile() + facet_grid(. ~ Stage) +
  geom_text(aes(color = -ratio, label = n)) + 
  theme_minimal(base_size = 12) + theme(legend.position = "") +
  labs(y = "Estimated via IF", x = "Subjectively determined")

g15 <- ggplot(recall_df, aes(Stage, Recall)) + geom_bar(stat = "identity") + theme_minimal(base_size = 12)

p <- (g13 / ((g14 | g15) + plot_layout(widths = c(3,1)))) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave(paste0("figure/", script_prefix, "_3_recall.png"), plot = p, width = 10, height = 5)
