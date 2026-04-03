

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



.quad_bezier <- function(x0, y0, x1, y1, xc, yc, n = 200) {
  t <- seq(0, 1, length.out = n)
  x <- (1 - t)^2 * x0 + 2 * (1 - t) * t * xc + t^2 * x1
  y <- (1 - t)^2 * y0 + 2 * (1 - t) * t * yc + t^2 * y1
  data.frame(x = x, y = y)
}

.ctrl_point <- function(x0, y0, x1, y1, curvature = -0.3) {
  mx <- (x0 + x1) / 2
  my <- (y0 + y1) / 2
  vx <- x1 - x0
  vy <- y1 - y0
  L  <- sqrt(vx^2 + vy^2)
  if (L == 0) return(c(mx, my))
  
  nx <- -vy / L
  ny <-  vx / L
  
  shift <- L * curvature * 0.5
  c(mx + nx * shift, my + ny * shift)
}

# 1本の阻害カーブ（-|）を path + bar に分解して返す
.make_inhibit_geom_data <- function(x, y, xend, yend,
                                    curvature = -0.3,
                                    bar_len = 0.06,
                                    n = 200,
                                    k = 8,
                                    back = 0) {
  # 1) まず元の終点で曲線を作って、終端方向(接線)を推定
  ctrl0 <- .ctrl_point(x, y, xend, yend, curvature = curvature)
  path0 <- .quad_bezier(x, y, xend, yend, ctrl0[1], ctrl0[2], n = n)
  
  if (k >= n) k <- n - 1
  dx <- path0$x[n] - path0$x[n - k]
  dy <- path0$y[n] - path0$y[n - k]
  L  <- sqrt(dx^2 + dy^2)
  if (L == 0) {
    dx <- xend - x
    dy <- yend - y
    L  <- sqrt(dx^2 + dy^2)
  }
  ux <- dx / L
  uy <- dy / L
  
  # 2) back 分だけ終点を戻した「新しい終点」
  x1 <- xend
  y1 <- yend
  
  # 3) その新しい終点に向けて、曲線を作り直す（←ここがポイント）
  ctrl <- .ctrl_point(x, y, x1, y1, curvature = curvature)
  path <- .quad_bezier(x, y, x1, y1, ctrl[1], ctrl[2], n = n)
  
  # 4) 作り直した曲線の終端接線で bar の向きを決める
  dx <- path$x[n] - path$x[n - k]
  dy <- path$y[n] - path$y[n - k]
  L  <- sqrt(dx^2 + dy^2)
  if (L == 0) {
    dx <- x1 - x
    dy <- y1 - y
    L  <- sqrt(dx^2 + dy^2)
  }
  ux <- dx / L
  uy <- dy / L
  
  px <- -uy
  py <-  ux
  
  bar <- data.frame(
    x    = x1 - px * bar_len,
    y    = y1 - py * bar_len,
    xend = x1 + px * bar_len,
    yend = y1 + py * bar_len
  )
  
  list(path = path, bar = bar)
}



# ---- 複数エッジ対応：符号で切替 ----
geom_signed_curve <- function(edge_df,
                              curvature = -0.3,
                              arrow_len = unit(0.25, "lines"),
                              bar_len = 0.06,
                              n = 200,
                              k = 4,
                              back = 0.03,
                              linewidth_curve = 0.7,
                              linewidth_bar = 0.9,
                              linetype_col = NULL,
                              color_col = NULL,      # <- 追加: 例 "color" や "Time_bin"
                              ...) {
  
  stopifnot(all(c("x","y","xend","yend","effect") %in% names(edge_df)))
  
  map_linetype <- !is.null(linetype_col) && (linetype_col %in% names(edge_df))
  map_color    <- !is.null(color_col)    && (color_col    %in% names(edge_df))
  
  pos_df <- edge_df[edge_df$effect >= 0, , drop = FALSE]
  neg_df <- edge_df[edge_df$effect < 0, , drop = FALSE]
  
  layers <- list()
  
  # ---- 正：普通の矢印（破線でも矢頭は潰さない） ----
  if (nrow(pos_df) > 0) {
    
    # 1) シャフト（矢印なし）
    aes_shaft <- aes(x = x, y = y, xend = xend, yend = yend)
    if (map_linetype) aes_shaft <- modifyList(aes_shaft, aes(linetype = .data[[linetype_col]]))
    if (map_color)    aes_shaft <- modifyList(aes_shaft, aes(color    = .data[[color_col]]))
    
    layers <- c(layers, list(
      geom_curve(
        data = pos_df,
        mapping = aes_shaft,
        curvature = curvature,
        arrow = NULL,
        linewidth = linewidth_curve,
        ...
      )
    ))
    
    # 2) 矢頭だけ（常に solid だが色は合わせる）
    arrow_back <- back
    pos_arrow <- within(pos_df, {
      dx <- xend - x
      dy <- yend - y
      L  <- sqrt(dx^2 + dy^2)
      ux <- ifelse(L == 0, 0, dx / L)
      uy <- ifelse(L == 0, 0, dy / L)
      x_start <- xend - ux * arrow_back
      y_start <- yend - uy * arrow_back
    })
    
    aes_head <- aes(x = x_start, y = y_start, xend = xend, yend = yend)
    if (map_color) aes_head <- modifyList(aes_head, aes(color = .data[[color_col]]))
    
    layers <- c(layers, list(
      geom_segment(
        data = pos_arrow,
        mapping = aes_head,
        linetype = "solid",
        linewidth = linewidth_curve,
        arrow = arrow(length = arrow_len, type = "closed"),
        ...
      )
    ))
  }
  
  # ---- 負：阻害 -|（path + bar） ----
  if (nrow(neg_df) > 0) {
    
    inhibit_list <- lapply(seq_len(nrow(neg_df)), function(i) {
      row <- neg_df[i, ]
      .make_inhibit_geom_data(
        x = row$x, y = row$y, xend = row$xend, yend = row$yend,
        curvature = curvature,
        bar_len = bar_len,
        n = n, k = k, back = back
      )
    })
    
    # path
    path_df <- do.call(rbind, lapply(seq_along(inhibit_list), function(i) {
      df <- inhibit_list[[i]]$path
      df$edge_id <- i
      if (map_linetype) df[[linetype_col]] <- neg_df[[linetype_col]][i]
      if (map_color)    df[[color_col]]    <- neg_df[[color_col]][i]
      df
    }))
    
    # bar（色は合わせる・線種は solid 固定）
    bar_df <- do.call(rbind, lapply(seq_along(inhibit_list), function(i) {
      df <- inhibit_list[[i]]$bar
      df$edge_id <- i
      if (map_color) df[[color_col]] <- neg_df[[color_col]][i]
      df
    }))
    
    aes_path <- aes(x = x, y = y, group = edge_id)
    if (map_linetype) aes_path <- modifyList(aes_path, aes(linetype = .data[[linetype_col]]))
    if (map_color)    aes_path <- modifyList(aes_path, aes(color    = .data[[color_col]]))
    
    aes_bar <- aes(x = x, y = y, xend = xend, yend = yend)
    if (map_color) aes_bar <- modifyList(aes_bar, aes(color = .data[[color_col]]))
    
    layers <- c(layers, list(
      geom_path(
        data = path_df,
        mapping = aes_path,
        linewidth = linewidth_curve,
        ...
      ),
      geom_segment(
        data = bar_df,
        mapping = aes_bar,
        linewidth = linewidth_bar,
        linetype = "solid",
        ...
      )
    ))
  }
  
  layers
}


plot_time_bin_ma <- function(ma_df, obj) {
  f <- scales::col_bin(
    palette = viridisLite::viridis(7, option = "H"),
    domain  = 1:7,
    bins    = 7
  )
  
  max_n <- round(max(nchar(obj), nchar("Trough")) * 1.5)
  node_df <- data.frame(x = c(-1, 0, 1), y = c(0, 1, 0), label = c("  Age  ", paste0("Peak\n", obj), paste0("Trough\n", obj)))
  node_df_dummy <- data.frame(x = c(-1, 0, 1), y = c(0, 1, 0), label = paste(rep(paste(rep(" ", max_n), collapse = ""), 2), collapse = "\n"))
  
  b_df <- ma_df[1, ]
  edge_b <- data.frame(x=0.3, xend=1.2, y=1.1, yend=0.3, effect=b_df$b[1], p=b_df$b_p[1])
  edge_b$linetype <- ifelse(edge_b$p < 0.05, "solid", "dashed")
  
  a_df <- ma_df[, 1:3]
  edge_a <- transform(
    a_df, x = -0.8 - Time_bin * 0.05, y = 0.2,
    xend = -0.25 - Time_bin * 0.02, yend = 0.9 + (Time_bin - mean(Time_bin)) * 0.04,
    effect = a, p = a_p_adj
  )
  edge_a$linetype <- ifelse(edge_a$p < 0.05, "solid", "dashed")
  edge_a$color <- f(edge_a$Time_bin)
  
  de_df <- ma_df[, c("Time_bin", "ADE", "ADE_p_adj")]
  edge_de <- transform(
    de_df, x = -0.6, y = (mean(Time_bin) - Time_bin) * 0.04,
    xend = 0.7 - Time_bin * 0.02, yend = (mean(Time_bin) - Time_bin) * 0.04,
    effect = ADE, p = ADE_p_adj
  )
  edge_de$linetype <- ifelse(edge_de$p < 0.05, "solid", "dashed")
  edge_de$color <- f(edge_de$Time_bin)
  
  me_df <- ma_df[, c("Time_bin", "ACME", "ACME_p_adj")]
  edge_me <- transform(
    me_df, x = 0.3, y = 0.9 + (Time_bin - mean(Time_bin)) * 0.04,
    xend = 0.75 + Time_bin * 0.05, yend = 0.3,
    effect = ACME, p = ACME_p_adj
  )
  edge_me$linetype <- ifelse(edge_me$p < 0.05, "solid", "dashed")
  edge_me$color <- f(edge_me$Time_bin)
  
  ggplot() +
    geom_signed_curve(edge_de, curvature = 0, bar_len = 0.025, linetype_col = "linetype", color_col="color",
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.25, "lines")) +
    geom_signed_curve(edge_me, curvature = 0, bar_len = 0.025, linetype_col = "linetype", color_col="color",
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.25, "lines")) +
    geom_signed_curve(edge_a, curvature = 0, bar_len = 0.025, linetype_col = "linetype", color_col="color",
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.25, "lines")) +
    geom_signed_curve(edge_b, curvature = -0.25, bar_len = 0.03, linetype_col = "linetype",
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.25, "lines")) +
    geom_label(aes(x,y,label = label), node_df_dummy) + 
    geom_text(aes(x,y,label = label), node_df) + 
    ylim(-0.2, 1.2) + xlim(-1.4, 1.4) + scale_linetype_identity() + scale_color_identity() +
    theme_void()
}



plot_single_time_bin_ma <- function(ma_df, obj, bin, scale = 1.5) {
  ma_df <- subset(ma_df, Time_bin == bin)
  
  max_n <- round(max(nchar(obj), nchar("Trough")) * scale)
  node_df <- data.frame(x = c(-1, 0, 1), y = c(0, 1, 0), label = c("  Age  ", paste0("Peak\n", obj), paste0("Trough\n", obj)))
  node_df_dummy <- data.frame(x = c(-1, 0, 1), y = c(0, 1, 0), label = paste(rep(paste(rep(" ", max_n), collapse = ""), 2), collapse = "\n"))
  
  b_df <- ma_df[1, ]
  edge_b <- data.frame(x=0.4, xend=1, y=1, yend=0.3, effect=b_df$b[1], p=b_df$b_p[1])
  edge_b$label <- paste0(round(edge_b$effect, 3), ifelse(edge_b$p < 0.05, "*", ""))
  
  a_df <- ma_df[, 1:3]
  edge_a <- transform(
    a_df, x = -1, y = 0.3,
    xend = -0.4, yend = 1,
    effect = a, p = a_p_adj,
    label = paste0(round(a, 3), ifelse(a_p_adj < 0.05, "*", ""))
  )
  
  de_df <- ma_df[, c("Time_bin", "ADE", "ADE_p_adj", "Total", "Total_p_adj")]
  edge_de <- transform(
    de_df, x = -0.6, y = 0,
    xend = 0.6, yend = 0,
    effect = ADE, p = ADE_p_adj,
    label = paste0(round(Total, 3), ifelse(Total_p_adj < 0.05, "*  -->  ", "  -->  "), round(ADE, 3), ifelse(ADE_p_adj < 0.05, "*", ""))
  )
  
  ggplot() +
    geom_signed_curve(edge_de, curvature = 0, bar_len = 0.05, 
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.25, "lines")) +
    geom_text(aes(0, 0.15, label = label), edge_de, size = 3) +
    geom_signed_curve(edge_a, curvature = 0, bar_len = 0.05, 
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.25, "lines")) +
    geom_text(aes(-0.5, 0.5, label = label), edge_a, size = 3) +
    geom_signed_curve(edge_b, curvature = 0, bar_len = 0.05, 
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.25, "lines")) +
    geom_text(aes(0.5, 0.5, label = label), edge_b, size = 3) +
    geom_label(aes(x,y,label = label), node_df_dummy) + 
    geom_text(aes(x,y,label = label), node_df) + 
    ylim(-0.2, 1.2) + xlim(-1.4, 1.4) + scale_linetype_identity() + scale_color_identity() +
    theme_void()
}


plot_double_time_bin_ma <- function(ma_df, obj, bins, scale = 1.5) {
  if (length(bins) != 2) {
    stop("Bin # should be 2")
  }
  ma_df <- subset(ma_df, Time_bin %in% bins)
  
  max_n <- round(max(nchar(obj), nchar("Trough")) * scale)
  node_df <- data.frame(x = c(-1, 0, 1), y = c(0, 1, 0), label = c("  Age  ", paste0("Peak\n", obj), paste0("Trough\n", obj)))
  node_df_dummy <- data.frame(x = c(-1, 0, 1), y = c(0, 1, 0), label = paste(rep(paste(rep(" ", max_n), collapse = ""), 2), collapse = "\n"))
  
  b_df <- ma_df[1, ]
  edge_b <- data.frame(x=0.4, xend=1, y=1, yend=0.3, effect=b_df$b[1], p=b_df$b_p[1])
  edge_b$label <- paste0(round(edge_b$effect, 3), ifelse(edge_b$p < 0.05, "*", ""))
  
  a_df <- ma_df[, 1:3]
  edge_a <- transform(
    a_df, x = c(-0.95, -1.05), y = 0.3,
    xend = -0.4, yend = c(0.95, 1.05),
    effect = a, p = a_p_adj,
    label = paste0(round(a, 3), ifelse(a_p_adj < 0.05, "*", "")),
    linetype = ifelse(Time_bin == min(Time_bin), "solid", "dashed")
  )
  
  de_df <- ma_df[, c("Time_bin", "ADE", "ADE_p_adj", "Total", "Total_p_adj")]
  edge_de <- transform(
    de_df, x = -0.6, y = c(0.05, -0.05),
    xend = 0.6, yend = c(0.05, -0.05),
    effect = ADE, p = ADE_p_adj,
    label = paste0(round(Total, 3), ifelse(Total_p_adj < 0.05, "*  -->  ", "  -->  "), round(ADE, 3), ifelse(ADE_p_adj < 0.05, "*", "")),
    linetype = ifelse(Time_bin == min(Time_bin), "solid", "dashed")
  )
  
  ggplot() +
    geom_signed_curve(edge_de, curvature = 0, bar_len = 0.035, linetype_col = "linetype",
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.3, "lines")) +
    geom_text(aes(0, c(0.15, -0.15), label = label), edge_de, size = 3) +
    geom_signed_curve(edge_a, curvature = 0, bar_len = 0.035, linetype_col = "linetype",
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.3, "lines")) +
    geom_text(aes(c(-0.5, -0.9), c(0.5, 0.8), label = label), edge_a, size = 3) +
    geom_signed_curve(edge_b, curvature = 0, bar_len = 0.035, 
                      linewidth_curve = 0.5, linewidth_bar = 0.5, arrow_len = unit(0.3, "lines")) +
    geom_text(aes(0.9, 0.8, label = paste0("b path\n", label)), edge_b, size = 3) +
    geom_label(aes(x,y,label = label), node_df_dummy) + 
    geom_text(aes(x,y,label = label), node_df) + 
    ylim(-0.2, 1.2) + xlim(-1.4, 1.4) + scale_linetype_identity() + scale_color_identity() +
    theme_void() + ggtitle(paste0("Solid: time bin ", edge_de$Time_bin[1], "; dash: time bin ", edge_de$Time_bin[2])) + 
    theme(plot.title = element_text(size = 10, hjust = 0.5))
}



plot_peak_trough_blend <- function(df, model_row, base,
                                   qcap = 0.99,
                                   invert_trough = FALSE,
                                   pt_size = 0.5,
                                   orange_green_weight = 0.5) {
  xcol <- paste0("Peak_", base)
  ycol <- paste0("Trough_", base)
  pcol <- paste0("Original_", base, "_peak")
  tcol <- paste0("Original_", base, "_trough")
  
  # raw signed values (geometry)
  p_raw <- df[[pcol]]
  t_raw <- df[[tcol]]
  if (invert_trough) t_raw <- -t_raw
  
  # magnitude for color = distance from zero
  p_mag <- abs(p_raw)
  t_mag <- abs(t_raw)
  
  # outlier cap + rescale
  p_cap <- stats::quantile(p_mag, qcap, na.rm = TRUE)
  t_cap <- stats::quantile(t_mag, qcap, na.rm = TRUE)
  
  p <- scales::rescale(pmin(p_mag, p_cap), to = c(0, 1))
  t <- scales::rescale(pmin(t_mag, t_cap), to = c(0, 1))
  
  # color blend
  df$blend_col <- rgb(
    red   = t,
    green = t * orange_green_weight,
    blue  = p
  )
  
  g <- ggplot(df, aes(.data[[xcol]], .data[[ycol]])) +
    geom_point(color = df$blend_col, size = pt_size) +
    geom_point(
      data = model_row,
      aes(.data[[xcol]], .data[[ycol]]),
      alpha = 0.5,
      size = 5, shape = 21,
      fill = "white", color = "black", stroke = 1
    ) +
    theme_minimal(base_size = 12) +
    labs(subtitle = "red: trough; blue: peak",
         x = xcol,
         y = ycol) +
    theme(plot.subtitle = element_text(hjust = 0.5, size = 10))
  
  g
}



plot_duration_effect_size <- function(model_sum, 
                                      t_range = seq(-0.75, 0.2, 0.25),
                                      non_t_range = seq(-0.1, 0.2, 0.1),
                                      non_t_limit = c(-0.175, 0.225),
                                      sec_axis_title = F) {
  
  
  g1 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Rise"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Rise dur.") +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), plot.title = element_text(size = 10, hjust = 0.5)) +
    scale_y_continuous(breaks = non_t_range, limits = non_t_limit, 
                       sec.axis = sec_axis(~ . / model_sum$Estimate[1], name = "% intercept",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = non_t_range / model_sum$Estimate[1])) +
    ggtitle("Effect size (sec) on")
  
  g2 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Peak"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Peak dur.") +
    scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank()) +
    scale_y_continuous(breaks = non_t_range, limits = non_t_limit,
                       sec.axis = sec_axis(~ . / model_sum$Estimate[5], name = "% intercept",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = non_t_range / model_sum$Estimate[5]))
  
  
  g3 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Fall"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Fall dur.") +
    scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank()) +
    scale_y_continuous(breaks = non_t_range,  limits = non_t_limit,
                       sec.axis = sec_axis(~ . / model_sum$Estimate[9], name = "% intercept",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = non_t_range / model_sum$Estimate[9]))
  
  
  g4 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Trough"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Trough dur.") +
    scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
    theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_y_continuous(breaks = t_range, 
                       sec.axis = sec_axis(~ . / model_sum$Estimate[13], name = "% intercept",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = t_range / model_sum$Estimate[13]))
  
  if (!sec_axis_title) {
    g1 <- g1 + theme(axis.title.y.right = element_blank())
    g2 <- g2 + theme(axis.title.y.right = element_blank())
    g3 <- g3 + theme(axis.title.y.right = element_blank())
    g4 <- g4 + theme(axis.title.y.right = element_blank())
  }
  
  
  g1 / g2 / g3 / g4
  
  
}



plot_count_effect_size <- function(model_sum, 
                                   t_range = seq(-0.05, 0.1, 0.05),
                                   non_t_range = seq(-0.05, 0.1, 0.05),
                                   y_limit = c(-0.065, 0.12)) {
  
  
  g1 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Rise"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Rise cnt.") +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), plot.title = element_text(size = 10, hjust = 0.5)) +
    scale_y_continuous(breaks = non_t_range, limits = y_limit, 
                       sec.axis = sec_axis(~ . / model_sum$Estimate[1], name = "% inter.",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = non_t_range / model_sum$Estimate[1])) +
    ggtitle("Effect size (#/min) on")
  
  g2 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Peak"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Peak cnt.") +
    scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank()) +
    scale_y_continuous(breaks = non_t_range, limits = y_limit,
                       sec.axis = sec_axis(~ . / model_sum$Estimate[5], name = "% inter.",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = non_t_range / model_sum$Estimate[5]))
  
  
  g3 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Fall"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Fall cnt.") +
    scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank()) +
    scale_y_continuous(breaks = non_t_range,  limits = y_limit,
                       sec.axis = sec_axis(~ . / model_sum$Estimate[9], name = "% inter.",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = non_t_range / model_sum$Estimate[9]))
  
  
  g4 <- ggplot(subset(model_sum, !grepl("Intercept", Parameter) & Phase == "Trough"), 
               aes(Parameter, Estimate, ymin = ci.low, ymax = ci.high)) + 
    geom_hline(yintercept = 0, color = "gray80", linetype = "dashed") +
    geom_text(aes(label = sig.lvl), position = position_nudge(x = 0.3)) +
    geom_point() + geom_errorbar(width = 0.05) + 
    theme_minimal(base_size = 12) + ylab("Trough cnt.") +
    scale_x_discrete(labels = c("Age (10 years)", "Time bin (1)", "Age : Time bin")) +
    theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
    scale_y_continuous(breaks = t_range, limits = y_limit,
                       sec.axis = sec_axis(~ . / model_sum$Estimate[13], name = "% inter.",
                                           labels = scales::label_percent(accuracy = 0.1),
                                           breaks = t_range / model_sum$Estimate[13]))
  
  
  g1 / g2 / g3 / g4
  
  
}
