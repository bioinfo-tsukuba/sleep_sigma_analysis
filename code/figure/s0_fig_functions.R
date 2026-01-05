

cluster_spectra_insert <- function(cluster_spe, stage,
                                   insert_x_br,
                                   insert_y_br,
                                   rect_x_mx,
                                   rect_x_mn,
                                   rect_y_mx,
                                   rect_y_mn,
                                   left = 0.15, bottom = 0.2, right = 1, top = 0.98,
                                   add_legend = F, add_y_title = F, col_legend = 3) {
  
  insert_x_lm <- c(min(insert_x_br), max(insert_x_br))
  insert_y_lm <- c(min(insert_y_br), max(insert_y_br))
  
  col <- ggplot(cluster_spe, aes(Cluster, MeanAmplitude, fill = Cluster)) +
    geom_violin() + scale_fill_viridis_d(option = "H")
  col <- ggplot_build(col)
  col <- col$data[[1]] %>% group_by(x) %>% summarise(color = unique(fill))
  
  p_main <- ggplot(
    subset(cluster_spe, Stage == stage),
    aes(Hz, MeanAmplitude, color = Cluster, group = Cluster)
  ) +
    geom_line() +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1), name = "\nMean amp. density") +
    scale_color_manual(values = col$color[1 : length(unique(subset(cluster_spe, Stage == stage)$Cluster))]) +
    theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank()) +
    guides(color = guide_legend(ncol = col_legend))
  
  if (!add_legend) p_main <- p_main + theme(legend.position = "")
  if (!add_y_title) p_main <- p_main + theme(axis.title.y = element_blank())
  
  p_zoom <- ggplot(
    subset(cluster_spe, Stage == stage),
    aes(Hz, MeanAmplitude, color = Cluster, group = Cluster)
  ) +
    geom_line() +
    scale_color_viridis_d(option = "H") +
    scale_y_continuous(breaks = insert_y_br, name = "",
                       labels = scales::label_percent(accuracy = 0.01)) +
    scale_x_continuous(breaks = insert_x_br, name = "") +
    coord_cartesian(xlim = insert_x_lm, ylim = insert_y_lm) +
    theme_minimal() +
    theme(
      legend.position = "none", panel.grid.minor = element_blank(),
      axis.text = element_text(size = 6)
    )
  
  p_main +
    annotation_custom(
      grob = rectGrob(
        gp = gpar(fill = "white", col = NA)
      ),
      xmin = rect_x_mn, xmax = rect_x_mx,
      ymin = rect_y_mn, ymax = rect_y_mx
    ) +
    inset_element(
      p_zoom,
      left = left, bottom = bottom, right = right, top = top
    )
}


