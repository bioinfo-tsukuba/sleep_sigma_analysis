
FFT <- function(x) {
  x <- x - mean(x)
  f <- fft(x)
  f <- Mod(f) ^ 2
  f <- f[1 : round(length(f)/2)]
  return(f) 
}

logit <- function(p) log(p/(1-p))
inv_logit <- function(z) 1/(1+exp(-z))

kl_divergence <- function(p, q, eps = 1e-12) {
  p <- pmax(p, eps); q <- pmax(q, eps)
  p <- p / sum(p);   q <- q / sum(q)
  sum(p * log(p / q))
}
kl_from_hist <- function(x, y, n_bins = 30, pseudocount = 1e-6) {
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  
  rng <- range(c(x, y), finite = TRUE)
  if (!is.finite(diff(rng)) || diff(rng) == 0) {
    rng <- c(rng[1] - 0.5, rng[2] + 0.5)
  }
  
  breaks <- seq(rng[1], rng[2], length.out = n_bins + 1)
  
  hx <- hist(x, breaks = breaks, plot = FALSE)$counts
  hy <- hist(y, breaks = breaks, plot = FALSE)$counts
  
  px <- hx + pseudocount
  qy <- hy + pseudocount
  
  kl_divergence(px / sum(px), qy / sum(qy))
}
compute_kl_by_bin <- function(ref_df, df, n_bins = 30, pseudocount = 1e-6) {
  ref_df <- ref_df %>% mutate(Hz_bin = suppressWarnings(as.numeric(Hz_bin)))
  df     <- df     %>% mutate(Hz_bin = suppressWarnings(as.numeric(Hz_bin)))
  
  common_bins <- intersect(unique(ref_df$Hz_bin), unique(df$Hz_bin))
  
  map_dfr(common_bins, function(b) {
    x <- ref_df$Power[ref_df$Hz_bin == b]
    y <- df$Power[df$Hz_bin == b]
    tibble(
      Hz_bin = b,
      n_ref  = length(x),
      n_df   = length(y),
      KL_PQ  = kl_from_hist(x, y, n_bins = n_bins, pseudocount = pseudocount)
    )
  }) %>%
    arrange(Hz_bin)
}


label.modification <- function(label) {
  
  # episode ID for labels
  lab.num <- rep(0, length(label))
  for (i in 2:length(label)) {
    if (label[i - 1] != label[i]) {
      lab.num[i] <- lab.num[i - 1] + 1
    } else {
      lab.num[i] <- lab.num[i - 1]
    }
  }
  
  # 0 to 1 episode time scaling
  lab.df <- lapply(split(label, lab.num), function(x){
    if (length(x) > 1) {
      y <- data.frame(label = x, num = seq(0, 1, len = length(x)))
    } else {
      y <- data.frame(label = x, num = 0.5)
    }
    return(y)
  })
  
  lab.df <- do.call(rbind.data.frame, lab.df)
  lab.df$epoch <- 1:nrow(lab.df)
  
  # label with initial episode epochs and last episode epochs
  lab.df$initial <- 1
  lab.df$episode <- 1
  
  for (i in 2:nrow(lab.df)) {
    if (lab.df$label[i] == lab.df$label[i - 1]) {
      lab.df$initial[i] <- lab.df$initial[i - 1] + 1
      lab.df$episode[i] <- lab.df$episode[i - 1]
    } else {
      lab.df$episode[i] <- lab.df$epoch[i]
    }
  }
  
  lab <- lab.df
  
  # episode duration
  lab <- lab %>%
    group_by(episode) %>%
    mutate(duration = max(initial), last = max(initial):1)
  
  # following state
  lab$next.state <- "Unknown"
  lab$previous.state <- "Unknown"
  
  for (i in 2 : length(unique(lab$episode))) {
    ep1 <- unique(lab$episode)[i - 1]
    ep2 <- unique(lab$episode)[i]
    
    lab$next.state[lab$episode == ep1] <- lab$label[lab$episode == ep2][1]
    lab$previous.state[lab$episode == ep2] <- lab$label[lab$episode == ep1][1]
  }
  
  lab$scaled.time <- seq(0, 1, length.out = length(label))
  
  return(lab)
}

get_time_series_spectra <- function(data.ID, target_range, target_stage,
                                    basepath = "data/original/",
                                    do.loess = F,
                                    scale = F, ncol = 10, overlap = 0) {
  out_df <- data.frame()
  
  for (idx in seq_len(length(data.ID))) {
    d <- readRDS(paste0(basepath, data.ID[idx], ".rds"))
    eeg_matrix <- d$EEG
    
    label <- d$Label
    label_df <- label.modification(label)
    label_df <- subset(label_df, label == target_stage & duration >= 10)
    
    target_eeg_matrix <- eeg_matrix[label_df$epoch, ]
    
    target_range_power_list <- lapply(
      split(as.data.frame(target_eeg_matrix), label_df$episode), function(sub_eeg) {
        fs <- ncol(sub_eeg) / 10
        duration <- nrow(sub_eeg)
        sub_eeg <- as.numeric(matrix(t(sub_eeg), ncol = 1))
        target_range_power <- sapply(1 : (duration * 10), function(one_sec) {
          mean(FFT(sub_eeg[((one_sec - 1) * fs + 1) : (one_sec * fs)])[target_range])
        })
        if (scale) {
          target_range_power <- scale(target_range_power)[,1]
        }
        if (do.loess) {
          t <- 1 : length(target_range_power)
          l <- loess(target_range_power ~ t, span = 30 / length(target_range_power))
          target_range_power <- predict(l, t)
        }
        if (overlap == 0) {
          target_range_power_mat <- matrix(target_range_power, ncol = ncol, byrow = T)
          colnames(target_range_power_mat) <- 1:ncol
        } else {
          target_range_power_mat <- t(sapply(1 : ((length(target_range_power) - ncol) / (ncol - overlap) + 1), function(row_idx) {
            target_range_power[((row_idx - 1) * (ncol - overlap) + 1) : (row_idx * (ncol - overlap) + overlap)]
          }))
          colnames(target_range_power_mat) <- 1:ncol
        }
        target_range_power_mat
      })
    
    target_range_power_df <- as.data.frame(do.call(rbind, target_range_power_list))
    
    if (overlap == 0 & ncol(target_range_power_df) == 10) {
      target_range_power_df <- cbind(target_range_power_df, label_df)
    } else {
      episodes <- as.numeric(names(target_range_power_list))
      rep_each <- as.numeric(unlist(lapply(target_range_power_list, nrow)))
      target_range_power_df$episode <- rep(episodes, times = rep_each)
    }
    
    target_range_power_df$data.ID <- data.ID[idx]
    out_df <- rbind(out_df, target_range_power_df)
  }
  
  return(out_df)
}


reconstruct_from_events <- function(events) {
  stopifnot(all(c("time", "label") %in% names(events)))
  
  # 時間順にソート
  ev <- events[order(events$time), ]
  time <- ev$time
  lab  <- as.character(ev$label)
  
  labs <- c("Rise", "Peak", "Fall", "Trough")
  stopifnot(all(unique(lab) %in% labs))
  
  runs   <- rle(lab)
  ends   <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  mid_idx <- floor((starts + ends) / 2)      # 各 run の中央
  t_knot  <- time[mid_idx]                   # 節点の time
  lab_knot <- lab[mid_idx]                   # そのときのラベル
  
  ## 2. ラベル → 位相（1周期: [-π, π/2]）
  base_phase <- c(Trough = -pi, Rise = -pi/2, Peak = 0, Fall = pi/2)
  phi <- unname(base_phase[lab_knot])
  
  k <- 0L
  for (i in seq_along(phi)) {
    if (i > 1 && lab_knot[i-1] == "Fall" && lab_knot[i] == "Trough") {
      k <- k + 1L
    }
    phi[i] <- phi[i] + 2*pi*k
  }
  
  theta_fun <- splinefun(x = t_knot, y = phi, method = "monoH.FC")
  
  t_out <- time
  theta_out <- theta_fun(t_out)
  x_out <- cos(theta_out)
  
  list(t_out = t_out, x_out = x_out, theta_out = theta_out)
}


simulate_power_fluctuation <- function(prob_peak, prob_mid, prob_trough, Tim, slope, offset) {
  
  seed <- sample(100000, 1)
  set.seed(seed)
  prob_mat <- matrix(c(prob_mid, 1 - prob_mid,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_mid, 1 - prob_mid,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  states <- c("Trough")
  
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat[states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  
  mu <- 1 + (res_df$y_true + 1) / 2   # [-1,1] -> [1,2]
  sdlog <- offset + slope * (res_df$y_true + 1) / 2
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  res_df$y_true_scaled <- (mu - mean(obs)) / sd(obs)
  res_df$y_obs <- (obs - mean(obs)) / sd(obs)
  res_df$seed <- seed
  res_df$Event <- states
  
  res_df
}


explore_parameter_field <- function(reference_frequency,
                                    offset = 1,
                                    prob_peak = 0.9,
                                    prob_mid = 0.9,
                                    prob_trough = 0.9,
                                    slope = 1,
                                    Tim_seq = seq(100, 450, 70),
                                    return_wave = F) {
  
  simu_list <- list()
  
  comb <- data.frame(
    Tim = Tim_seq,
    seed = 1:length(Tim_seq)
  )
  
  if (!return_wave) {
    for (i in 1 : nrow(comb)) {
      Tim <- comb$Tim[i]
      seed <- comb$seed[i]
      set.seed(seed)
      res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                           prob_mid = prob_mid,
                                           prob_trough = prob_trough,
                                           slope = slope,
                                           offset = offset,
                                           Tim = Tim)
      # FFT
      f <- FFT(res_df$y_obs) / nrow(res_df)
      Hz <- seq(0.5, length(f), 1) / diff(range(res_df$Time))
      keep <- Hz < 0.1
      
      simu_list[[i]] <- data.frame(Tim = Tim, seed = seed, Hz = Hz[keep], Power = f[keep])
    }
    
    # KL divergence for frequency_df
    frequency_df <- do.call(rbind, simu_list)
    frequency_df <- frequency_df[, c("Hz", "Power")]
    frequency_df$Hz_bin <- seq(2.5, 100, 5)[cut(frequency_df$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)]
    
    kl_pq <- compute_kl_by_bin(reference_frequency, frequency_df, n_bins = 30, pseudocount = 1e-6)
    kl_qp <- compute_kl_by_bin(frequency_df, reference_frequency, n_bins = 30, pseudocount = 1e-6)
    kl_pq$KL_QP <- kl_qp$KL_PQ
    kl_pq$sKL <- (kl_pq$KL_PQ + kl_pq$KL_QP) / 2
    
    return(kl_pq)
  } else {
    for (i in 1 : nrow(comb)) {
      Tim <- comb$Tim[i]
      seed <- comb$seed[i]
      set.seed(seed)
      res_df <- simulate_power_fluctuation(prob_peak = prob_peak,
                                           prob_mid = prob_mid,
                                           prob_trough = prob_trough, 
                                           Tim = Tim, 
                                           slope = slope,
                                           offset = offset)
      osci_mat <- t(sapply(1 : ((Tim / 10) - 9), function(k) res_df$y_obs[((k-1)*10+1):(k*10+90)]))
      
      simu_list[[i]] <- osci_mat
    }
    
    res_df <- do.call(rbind, simu_list)
    return(res_df)
  }
}



BO_oscillation_spectra <- function(Stage = "NR", total_n, max_dur = NULL,
                                   prob_peak_delta = c(0.001, 0.799),
                                   prob_mid_delta = c(0.001, 0.799),
                                   prob_trough = c(0.8, 0.999),
                                   slope = c(0.001, 2),
                                   n_iter = 30, n_seed = 50, verbose = 0) {
  
  if (Stage == "NR") {
    stage_label <- "NREM"
  } else if (Stage == "W") {
    stage_label <- "Wake"
  } else if (Stage == "R") {
    stage_label <- "REM"
  } else if (Stage == "N2") {
    stage_label <- "N2"
  }
  
  target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_", Stage, "_sigma_frequency.csv"))
  Time_seq <- as.numeric(table(paste0(target_range_oscillation$data.ID, "_", target_range_oscillation$episode)))
  duration_df <- data.frame(Stage = stage_label, Type = "Observed", Duration = Time_seq * 10)
  
  if (!is.null(max_dur)) {
    Time_seq <- Time_seq[Time_seq <= max_dur]
  }
  
  set.seed(42)
  if (total_n > length(Time_seq)) {
    Time_seq <- c(Time_seq, sample(Time_seq, total_n - length(Time_seq))) * 10
  } else if (total_n == length(Time_seq)) {
  } else {
    Time_seq <- sample(Time_seq, total_n) * 10
  }
  duration_df <- rbind(duration_df, data.frame(Stage = stage_label, Type = "Simulated", Duration = Time_seq))
  write.csv(duration_df, paste0("data/figure/", script_prefix, "_", stage_label, "_duration_distribution.csv"))
  
  reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
  reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
  kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
  Weight <- kl_weight$Weight / sum(kl_weight$Weight)
  write.csv(data.frame(mHz = seq(2.5, 100, 5), Weight = Weight), paste0("data/figure/", script_prefix, "_", stage_label, "_KL_weight.csv"))
  
  
  offset <- 0.2 # quantile(rlnorm(10000, meanlog = 0, sdlog = 0.2), probs = 0.975): 1.474471; i.e., trough state (1) can overlap until 1.5 (middle)
  
  objective_fun <- function(prob_peak_delta, prob_mid_delta, prob_trough, slope) {
    
    prob_peak <- inv_logit(prob_trough) - inv_logit(prob_peak_delta)
    prob_mid <- inv_logit(prob_trough) - inv_logit(prob_mid_delta)
    
    res <- explore_parameter_field(
      reference_frequency,
      offset = offset, 
      prob_peak = prob_peak,
      prob_mid = prob_mid,
      prob_trough = inv_logit(prob_trough),
      slope = slope,
      Tim_seq = Time_seq
    )
    score <- sum(res$sKL * Weight)
    
    list(Score = -score, Pred = score)
  }
  B <- list(
    prob_peak_delta = logit(prob_peak_delta),
    prob_mid_delta = logit(prob_mid_delta),
    prob_trough = logit(prob_trough),
    slope = slope
  )
  BO_res_list <- list()
  for (seed in 1 : n_seed) {
    print(seed)
    set.seed(seed)
    init_grid <- data.frame(
      prob_peak_delta = logit(runif(20, prob_peak_delta[1], prob_peak_delta[2])),
      prob_mid_delta = logit(runif(20, prob_mid_delta[1], prob_mid_delta[2])),
      prob_trough = logit(runif(20, prob_trough[1], prob_trough[2])),
      slope  = runif(20, slope[1], slope[2])
    )
    set.seed(seed)
    BO_res <- BayesianOptimization(
      FUN = objective_fun, 
      bounds = B, 
      init_grid_dt = init_grid, 
      n_iter = n_iter,
      acq = "ucb", 
      kappa = 0.5, 
      verbose = verbose
    )
    BO_res_list[[paste0("seed_", seed)]] <- BO_res
  }
  
  return(BO_res_list)
}


BO_oscillation_spectra_v2 <- function(Stage = "NR", total_n, max_dur = NULL,
                                      prob_peak_delta = c(0.001, 0.799),
                                      prob_mid_delta = c(0.001, 0.799),
                                      prob_trough = c(0.8, 0.999),
                                      slope = c(0.001, 2),
                                      n_iter = 30, n_seed = 50, verbose = 0) {
  
  if (Stage == "NR") {
    stage_label <- "NREM"
  } else if (Stage == "W") {
    stage_label <- "Wake"
  } else if (Stage == "R") {
    stage_label <- "R"
  } else if (Stage == "N2") {
    stage_label <- "N2"
  }
  
  target_range_oscillation <- read.csv(paste0("data/processed/", script_prefix, "_", Stage, "_sigma_frequency.csv"))
  Time_seq <- as.numeric(table(paste0(target_range_oscillation$data.ID, "_", target_range_oscillation$episode)))
  duration_df <- data.frame(Stage = stage_label, Type = "Observed", Duration = Time_seq * 10)
  
  if (!is.null(max_dur)) {
    Time_seq <- Time_seq[Time_seq <= max_dur]
  }
  
  set.seed(42)
  if (total_n > length(Time_seq)) {
    Time_seq <- c(Time_seq, sample(Time_seq, total_n - length(Time_seq))) * 10
  } else if (total_n == length(Time_seq)) {
  } else {
    Time_seq <- sample(Time_seq, total_n) * 10
  }
  duration_df <- rbind(duration_df, data.frame(Stage = stage_label, Type = "Simulated", Duration = Time_seq))
  write.csv(duration_df, paste0("data/figure/", script_prefix, "_", stage_label, "_duration_distribution_v2.csv"))
  
  reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
  reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
  kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
  Weight <- kl_weight$Weight / sum(kl_weight$Weight)
  Weight[1] <- 1e-6
  Weight <- Weight / sum(Weight)
  write.csv(data.frame(Stage = stage_label, mHz = seq(2.5, 100, 5), Weight = Weight), paste0("data/figure/", script_prefix, "_", stage_label, "_KL_weight_v2.csv"))
  
  
  offset <- 0.2 # quantile(rlnorm(10000, meanlog = 0, sdlog = 0.2), probs = 0.975): 1.474471; i.e., trough state (1) can overlap until 1.5 (middle)
  
  objective_fun <- function(prob_peak_delta, prob_mid_delta, prob_trough, slope) {
    
    prob_peak <- inv_logit(prob_trough) - inv_logit(prob_peak_delta)
    prob_mid <- inv_logit(prob_trough) - inv_logit(prob_mid_delta)
    
    res <- explore_parameter_field(
      reference_frequency,
      offset = offset, 
      prob_peak = prob_peak,
      prob_mid = prob_mid,
      prob_trough = inv_logit(prob_trough),
      slope = slope,
      Tim_seq = Time_seq
    )
    score <- sum(res$sKL * Weight)
    
    list(Score = -score, Pred = score)
  }
  B <- list(
    prob_peak_delta = logit(prob_peak_delta),
    prob_mid_delta = logit(prob_mid_delta),
    prob_trough = logit(prob_trough),
    slope = slope
  )
  BO_res_list <- list()
  for (seed in 1 : n_seed) {
    print(seed)
    set.seed(seed)
    init_grid <- data.frame(
      prob_peak_delta = logit(runif(20, prob_peak_delta[1], prob_peak_delta[2])),
      prob_mid_delta = logit(runif(20, prob_mid_delta[1], prob_mid_delta[2])),
      prob_trough = logit(runif(20, prob_trough[1], prob_trough[2])),
      slope  = runif(20, slope[1], slope[2])
    )
    set.seed(seed)
    BO_res <- BayesianOptimization(
      FUN = objective_fun, 
      bounds = B, 
      init_grid_dt = init_grid, 
      n_iter = n_iter,
      acq = "ucb", 
      kappa = 0.5, 
      verbose = verbose
    )
    BO_res_list[[paste0("seed_", seed)]] <- BO_res
  }
  
  return(BO_res_list)
}



my_ma <- function(x, mw = 9) {
  gap <- floor(mw / 2)
  y <- sapply(1 : length(x), function(i) mean(x[max(1, (i - mw + gap + 1)) : min((i + gap), length(x))]))
  y
}
my_iFFT <- function(x, low = 0.01, high = 0.04, dt = 1) {
  n <- length(x)
  fs <- 1/dt
  freq <- (0:(n-1)) * fs / n
  X <- fft(x)
  mask <- (freq >= low & freq <= high) |
    (freq >= (fs - high) & freq <= (fs - low))  # 負周波数側
  Xf <- X * mask
  y <- Re(fft(Xf, inverse=TRUE)) / n
  y
}
my_loess <- function(x, span_sec = 30) {
  Time <- 1 : length(x)
  l <- loess(x ~ Time, span = span_sec / length(x))
  p <- predict(l, Time)
  p
}
my_sg <- function(x, p = 3, n = 21) {
  y <- signal::sgolayfilt(x, p = p, n = n)
  y
}
my_butter <- function(x, low, high, Fs=1, order = 4) {
  W <- c(low, high) / (Fs/2)
  bf <- signal::butter(order, W, type = "pass")
  y <- signal::filtfilt(bf, x)
  y
}
my_gaussian <- function(x, mw = 9, sd_scale = 1) {
  sd <- mw / sd_scale
  if (mw < 1) stop("mw must be >= 1")
  if (mw %% 2 == 0) stop("mw must be odd")
  n   <- length(x)
  gap <- floor(mw / 2)
  y <- sapply(1:n, function(i) {
    j_min <- max(1, i - gap)
    j_max <- min(n, i + gap)
    js    <- j_min:j_max
    offs <- js - i
    w <- dnorm(offs, mean = 0, sd = sd)
    w <- w / sum(w)
    sum(x[js] * w)
  })
  as.numeric(y)
}
my_kalman <- function(x,
                      process_sd,
                      obs_sd,
                      P0 = 1e6) {
  x0 = x[1]
  
  n <- length(x)
  q <- process_sd^2
  r <- obs_sd^2
  
  x_pred  <- numeric(n)  # x_{t|t-1}
  P_pred  <- numeric(n)
  x_filt  <- numeric(n)  # x_{t|t}
  P_filt  <- numeric(n)
  
  x_pred[1] <- x0
  P_pred[1] <- P0 + q
  
  K1 <- P_pred[1] / (P_pred[1] + r)  # カルマンゲイン
  x_filt[1] <- x_pred[1] + K1 * (x[1] - x_pred[1])
  P_filt[1] <- (1 - K1) * P_pred[1]
  
  for (t in 2:n) {
    x_pred[t] <- x_filt[t - 1]       # x_t|t-1 = x_{t-1|t-1}
    P_pred[t] <- P_filt[t - 1] + q   # P_t|t-1 = P_{t-1|t-1} + q
    
    Kt <- P_pred[t] / (P_pred[t] + r)
    x_filt[t] <- x_pred[t] + Kt * (x[t] - x_pred[t])
    P_filt[t] <- (1 - Kt) * P_pred[t]
  }
  
  x_smooth <- numeric(n)
  P_smooth <- numeric(n)
  
  x_smooth[n] <- x_filt[n]
  P_smooth[n] <- P_filt[n]
  
  for (t in (n - 1):1) {
    At <- P_filt[t] / P_pred[t + 1]
    
    x_smooth[t] <- x_filt[t] + At * (x_smooth[t + 1] - x_pred[t + 1])
    P_smooth[t] <- P_filt[t] + At^2 * (P_smooth[t + 1] - P_pred[t + 1])
  }
  
  as.numeric(x_smooth)
}

my_hmm <- function(x, nstates = 4, maxit = 1000, verbose = FALSE,
                   max_try = 5, seed_start = 42) {
  
  n <- length(x)
  
  dx <- c(NA, diff(x))
  dx[1] <- dx[2]
  
  dat <- data.frame(x = x, dx = dx)
  
  mod <- depmix(list(x ~ 1, dx ~ 1),
                data    = dat,
                nstates = nstates,
                family  = list(gaussian(), gaussian()))
  
  fm <- NULL
  
  for (i in seq_len(max_try)) {
    set.seed(seed_start + i - 1)
    
    fm <- tryCatch(
      {
        fit(mod,
            verbose = verbose,
            emcontrol = em.control(maxit = maxit))
      },
      error = function(e) NULL
    )
    
    if (!is.null(fm)) break
  }
  
  # ---- 全失敗 ----
  if (is.null(fm)) {
    return(rep(NA_character_, n))
  }
  
  # posterior も安全に
  post <- tryCatch(
    posterior(fm, type = "viterbi"),
    error = function(e) NULL
  )
  
  if (is.null(post)) {
    return(rep(NA_character_, n))
  }
  
  z <- post$state
  
  state_stats <- aggregate(dat, by = list(state = z), FUN = mean)
  
  rise_state <- state_stats$state[which.max(state_stats$dx)]
  fall_state <- state_stats$state[which.min(state_stats$dx)]
  
  remaining  <- setdiff(state_stats$state, c(rise_state, fall_state))
  rem_stats  <- state_stats[state_stats$state %in% remaining, ]
  
  peak_state   <- rem_stats$state[which.max(rem_stats$x)]
  trough_state <- rem_stats$state[which.min(rem_stats$x)]
  
  state_label <- character(n)
  state_label[z == rise_state]   <- "Rise"
  state_label[z == fall_state]   <- "Fall"
  state_label[z == peak_state]   <- "Peak"
  state_label[z == trough_state] <- "Trough"
  
  state_label
}

hilbert_phase_custom <- function(x, return.phi = F) {
  N <- length(x)
  X <- fft(x)
  h <- rep(0, N)
  if (N %% 2 == 0) {
    h[1] <- 1
    h[N/2 + 1] <- 1
    h[2:(N/2)] <- 2
  } else {
    h[1] <- 1
    h[2:((N + 1)/2)] <- 2
  }
  phi <- Arg(fft(X * h, inverse = TRUE) / N)
  
  if (return.phi) {
    return(phi)
  } else {
    phase <- sapply(phi, function(p) {
      if (abs(p) <= pi/4) {
        "Peak"
      } else if (abs(p) >= 3*pi/4) {
        "Trough"
      } else if (p > 0) {
        "Fall"
      } else {
        "Rise"
      }
    })
    phase
  }
}

get_metrics <- function(smooth_simu_df) {
  tab <- smooth_simu_df %>%
    count(Event_true, Event_pred) %>%
    group_by(Event_true) %>%
    mutate(prop = n / sum(n))
  
  cm <- tab %>%
    dplyr::select(Event_true, Event_pred, n) %>%
    pivot_wider(names_from = Event_pred, values_from = n, values_fill = 0) %>%
    column_to_rownames("Event_true") %>%
    as.matrix()
  
  tp <- diag(cm)
  fp <- colSums(cm) - tp
  fn <- rowSums(cm) - tp
  
  safe_div <- function(num, den) ifelse(den == 0, NA_real_, num / den)
  
  precision <- safe_div(tp, tp + fp)
  recall    <- safe_div(tp, tp + fn)
  f1        <- safe_div(2 * precision * recall, precision + recall)
  macro_f1    <- mean(f1, na.rm = TRUE)
  accuracy    <- sum(tp) / sum(cm)
  
  return(c(mean(precision), mean(recall), macro_f1, accuracy))
}


pareto_front_min <- function(df, x = KL, y = km) {
  x <- rlang::enquo(x); y <- rlang::enquo(y)
  
  df2 <- df %>%
    mutate(.x = !!x, .y = !!y) %>%
    arrange(.x, .y) %>%
    mutate(
      # x昇順に見たとき、これまでの最小yより小さければ非支配
      .best_y_so_far = cummin(.y),
      pareto = (.y == .best_y_so_far)
    ) %>%
    dplyr::select(-.best_y_so_far)
  
  df2
}


count_transitions <- function(phase, all_phases) {
  x <- strsplit(phase, "")[[1]]
  x <- factor(x, levels = all_phases)
  
  from <- x[-length(x)]
  to   <- x[-1]
  trans_mat <- table(from, to)
  
  trans_df <- as.data.frame(trans_mat) %>% 
    rename(From = from, To = to, Transitions = Freq) %>%
    tidyr::complete(
      From = all_phases,
      To   = all_phases,
      fill = list(Transitions = 0)
    )
}

time_diff_in_seconds <- function(t1, t2) {
  time1 <- as.POSIXct(t1, format="%H:%M:%S", tz="UTC")
  time2 <- as.POSIXct(t2, format="%H:%M:%S", tz="UTC")
  
  diff <- as.numeric(difftime(time1, time2, units="secs"))
  
  diff[diff < 0] <- diff[diff < 0] + 24 * 60 * 60
  
  return(diff)
}


edf_to_rds <- function(metadata, edf_directory, output_dir) {
  
  pb <- txtProgressBar(min = 0, max = nrow(metadata), style = 3)
  
  for (idx in 1 : nrow(metadata)) {
    setTxtProgressBar(pb, idx)
    
    EEG_file <- paste0(edf_directory, metadata$Datasets_ID[idx], "_", metadata$Author[idx], "/", metadata$Original_name[idx], "_eeg.edf")
    edf.file      <- file(EEG_file, "rb")
    header.global <- edf:::parse.edf.global.header(readBin(edf.file, "raw", size = 1, n = 256, signed = FALSE, endian = "little"))
    header.signal <- edf:::parse.edf.signal.header(readBin(edf.file, "raw", size = 1, n = header.global$n.signals*256, signed = FALSE, endian = "little"), header.global = header.global)
    
    use_channel <- metadata$Used_channels[idx]
    channels <- unique(unlist(strsplit(use_channel, ";")))
    n.channels <- length(channels)
    # signal.sample.count <- 1 + numeric(length = header.global$n.signals) # original producing 1 1 1 ...
    signal.sample.count <- 1 + numeric(length = header.global$n.signals)
    signal <- vector(mode = "list", length = n.channels)
    
    for (i in 1 : n.channels) {
      signal[[i]]       <- list()
      signal[[i]]$data  <- vector(mode = "numeric", length = header.signal[[i]]$n.samples * header.global$n.data.records)
      signal[[i]]$t     <- (0:(length(signal[[i]]$data)-1)) / header.signal[[i]]$samplingrate
      names(signal)[i]  <- channels[i]
    }
    
    all_channels <- unlist(lapply(header.signal, function(x) x$label))
    which_channels <- which(all_channels %in% channels)
    
    samples.max.1   <- length(signal[[1]]$data)
    signal.seq      <- seq.int(header.global$n.signals)
    
    while (signal.sample.count[1] <= samples.max.1) {
      for (i in signal.seq) {
        if (i %in% which_channels) {
          signal[[all_channels[i]]]$data[signal.sample.count[i]:(signal.sample.count[i] + header.signal[[i]]$n.samples - 1)] <- 
            readBin(edf.file, integer(), size = 2, n = header.signal[[i]]$n.samples, signed = TRUE, endian = "little")
        } else {
          # skip signals which is no need
          seek(
            edf.file,
            where  = header.signal[[i]]$n.samples * 2, # bytes for skipping
            origin = "current"
          )
        }
        signal.sample.count[i] <- signal.sample.count[i] + header.signal[[i]]$n.samples
      }
    }
    
    close(edf.file)
    
    for (i in names(signal)) {
      signal[[i]]$data  <- (signal[[i]]$data  - header.signal[[i]]$digital.minimum ) * header.signal[[i]]$gain + header.signal[[i]]$physical.minimum
    }
    events <- read.csv(paste0(edf_directory, metadata$Datasets_ID[idx], "_", metadata$Author[idx], "/", metadata$Original_name[idx], "_events_modified.csv"))
    edf_sub <- list("header.global" = header.global, "header.signal" = header.signal[channels], "signal" = signal, "events" = events)
    
    eeg_event_list <- create_EEG_event_list(edf_sub)
    
    saveRDS(eeg_event_list, paste0(output_dir, metadata$Data_ID[idx], ".rds"))
  }
  close(pb)
}


create_EEG_event_list <- function(edf_sub, epoch.sec = 10) {
  
  sampling_rate <- edf_sub$header.signal[[1]]$samplingrate
  time_metadata <- edf_sub$events
  
  label <- time_metadata$Label
  
  signal_df <- data.frame(Start = time_metadata$Start_relative_time * sampling_rate + 1, End = time_metadata$End_relative_time * sampling_rate)
  signal_df$End <- signal_df$Start + floor((signal_df$End - signal_df$Start + 1) / (sampling_rate * epoch.sec)) * sampling_rate * epoch.sec
  
  n <- which(signal_df$Start == signal_df$End)
  
  if (length(n) > 0) {
    signal_df <- signal_df[-n, ]
    rownames(signal_df) <- 1:nrow(signal_df)
    label <- label[-n]
  }
  signal_df$End <- signal_df$End - 1
  
  # if label time is provided
  if (!(NA %in% time_metadata$Start_absolute_time)) {
    start.EEG <- as.numeric(unlist(strsplit(edf_sub[["header.global"]][["starttime"]], "\\.")))
    start.EEG <- paste(sprintf("%02d", start.EEG), collapse = ":")
    diff_sec <- time_diff_in_seconds(time_metadata$Start_absolute_time[1], start.EEG)
    diff_signal <- diff_sec * sampling_rate
    signal_df <- signal_df + diff_signal
  }
  signal_length <- length(edf_sub$signal[[1]]$data)
  
  n <- which(signal_df$End > signal_length)
  if (length(n) > 0) {
    n <- n[1]
    diff <- floor((signal_length - signal_df$Start[n]) / sampling_rate / epoch.sec)
    signal_df <- signal_df[1 : n, ]
    label <- label[1:n]
    if (diff > 0) {
      signal_df$End[n] <- signal_df$Start[n] + diff * sampling_rate * epoch.sec - 1
    } else {
      signal_df <- signal_df[-n, ]
      label <- label[-n]
    }
  }
  
  label <- rep(label, floor((signal_df$End - signal_df$Start + 1) / epoch.sec / sampling_rate))
  
  sleep_onset <- min(which(label %in% c("N1", "N2", "N3", "R")))
  sleep_offset <- max(which(label %in% c("N1", "N2", "N3", "R")))
  
  output_list <- list()
  channels <- names(edf_sub$signal)
  
  sampling_range <- unlist(apply(signal_df, 1, function(x) x[1] : x[2]))[
    ((sleep_onset - 1) * sampling_rate * epoch.sec + 1) : (sleep_offset * sampling_rate * epoch.sec)
  ]
  for (channel_name in channels) {
    output_list[[channel_name]] <- matrix(edf_sub[["signal"]][[channel_name]][["data"]][sampling_range], ncol = sampling_rate * epoch.sec, byrow = T)
  }
  output_list$Label <- label[sleep_onset : sleep_offset]
  
  return(output_list)
}


qc_human_eeg <- function(metadata, input_dir, out_fig_dir, out_data_dir_sig, out_data_dir_spe) {
  
  pb <- txtProgressBar(min = 0, max = nrow(metadata), style = 3)
  
  for (idx in 1 : nrow(metadata)) {
    setTxtProgressBar(pb, idx)
    
    EEG_list <- readRDS(paste0(input_dir, metadata$Data_ID[idx], ".rds"))
    channels <- names(EEG_list)[names(EEG_list) != "Label"]
    
    if (metadata$Operation[idx] == "-") {
      signal <- EEG_list[[channels[1]]] - EEG_list[[channels[2]]]
    } else {
      signal <- EEG_list[[channels[1]]]
    }
    
    label_df <- label.modification(EEG_list$Label)
    label_df <- subset(label_df, (label %in% c("N1", "N2", "N3", "R")) & (duration >= 10))
    
    lapply(split(label_df, label_df$episode), function(x) {
      epoch <- x$epoch
      signal_vec <- as.numeric(matrix(t(signal[epoch, ]), ncol = 1))
      signal_vec <- signal_vec - mean(signal_vec)
      signal_vec <- my_butter(signal_vec, 0.5, 30, Fs = ncol(signal) / 10)
      signal_vec <- scale(signal_vec)[,1]
      
      f <- apply(apply(matrix(signal_vec, ncol = ncol(signal), byrow = T), 1, FFT), 1, mean)
      
      epoch_of_interest <- as.numeric(floor(quantile(epoch, c(0.25, 0.5, 0.75))))
      frame_of_interest <- rep((epoch_of_interest - epoch[1] + 1) * ncol(signal), each = 250) + rep(round(seq(1, (ncol(signal)/2), length.out = 250)), 3)
      sub.s <- matrix(signal_vec[frame_of_interest], nrow = 3, byrow = T)
      
      breaks <- seq(-10, 10, length.out = 101)  # 100個のビン = 101個の境界
      signal_vec_clipped <- pmin(pmax(signal_vec, -10), 10)
      h <- hist(signal_vec_clipped, breaks = breaks, plot = FALSE)
      
      data_id <- metadata$Data_ID[idx]
      stage <- unique(x$label)
      episode <- unique(x$episode)
      
      df1 <- data.frame(Amplitude = h$mids, Density = h$density / sum(h$density), data.ID = data_id, Stage = stage, episode = episode)
      df2 <- data.frame(Amplitude = matrix(t(sub.s), ncol = 1), sec = rep(seq(0,5, length.out = 250), 3), epoch = rep(epoch_of_interest, each = 250))
      df3 <- data.frame(Power = f[1:300], Hz = (1:300) / 10, Amplitude = sqrt(f[1:300]), data.ID = data_id, Stage = stage, episode = episode)
      
      write.csv(df1, paste0(out_data_dir_sig, stage, "/", data_id, "_", episode, ".csv"), row.names = F)
      write.csv(df3, paste0(out_data_dir_spe, stage, "/", data_id, "_", episode, ".csv"), row.names = F)
      
      sc <- max(df3$Power) / max(df3$Amplitude) * 1.1
      df3$Amplitude <- df3$Amplitude * sc
      
      title <- paste0(gsub("_healthy_", "; subj: ", data_id), "; ", stage, "; epi: ", episode)
      
      df1$Density_log <- log10(df1$Density + 1e-12)
      df1$Density_log <- (df1$Density_log - log10(0.00005)) / (log10(0.5) - log10(0.00005)) * 0.2
      
      g1 <- ggplot(df1, aes(Amplitude)) + theme_minimal() + 
        geom_line(aes(y = Density), linewidth = 0.5) +
        geom_line(aes(y = Density_log), linewidth = 0.5, color = "red") +
        scale_y_continuous(
          breaks = seq(0, 0.2, 0.05),
          labels = scales::label_percent(accuracy = 1),
          sec.axis = sec_axis(
            ~ .,
            breaks = seq(0, 0.2, 0.05),
            labels = c("0.005%", "0.05%", "0.5%", "5%", "50%"),
            name = "log scale"
          )
        ) +
        coord_cartesian(ylim = c(0, 0.2)) + ggtitle(title) + 
        theme(plot.title = element_text(size = 7), panel.grid.minor.y = element_blank(), 
              axis.text = element_text(size = 6), axis.title = element_text(size = 8),
              axis.title.y.right = element_text(color = "red"))
      g2 <- ggplot(df2, aes(sec, Amplitude)) + geom_line(linewidth = 0.15) + theme_minimal() + facet_wrap(~epoch, ncol = 1, strip.position = "left") +
        scale_y_continuous(breaks = c(-5, 0, 5)) + coord_cartesian(ylim = c(-5, 5)) +
        theme(legend.position = "none", strip.placement = "outside", axis.text = element_text(size = 6),
              axis.title.x = element_text(size = 8), strip.text = element_text(size = 6), axis.title.y = element_blank())
      p <- ggplot(df3, aes(Hz)) + 
        geom_line(aes(y = Power), linewidth = 0.5)
      pb <- ggplot_build(p)
      br <- pb$layout$panel_params[[1]]$y$breaks
      g3 <- ggplot(df3, aes(Hz)) + 
        geom_line(aes(y = Power), linewidth = 0.5) + 
        geom_line(aes(y = Amplitude), linewidth = 0.5, color = "red") + theme_minimal() + 
        scale_y_continuous(sec.axis = sec_axis(
          ~ . / sc, breaks = round(br / sc), name = "Amplitude"
        )) +
        theme(plot.title = element_text(size = 7), panel.grid.minor.y = element_blank(), 
              axis.text = element_text(size = 6), axis.title = element_text(size = 8),
              axis.title.y.right = element_text(color = "red"))
      g4 <- ggplot(df2, aes(sec, Amplitude)) + geom_line(linewidth = 0.15) + theme_minimal() + facet_wrap(~epoch, ncol = 1, strip.position = "left") +
        scale_y_continuous(breaks = seq(-2, 2, 1)) + coord_cartesian(ylim = c(-2, 2)) +
        theme(legend.position = "none", strip.placement = "outside", axis.text = element_text(size = 6), panel.grid.minor.y = element_blank(),
              axis.title.x = element_text(size = 8), strip.text = element_text(size = 6), axis.title.y = element_blank())
      ((g1 / g2) + plot_layout(heights = c(1, 4))) | ((g3 / g4) + plot_layout(heights = c(1, 4)))
      
      ggsave(paste0(out_fig_dir, stage, "/", data_id, "_", episode, ".png"), width=5.2,height=4,dpi=150)
    })
  }
  close(pb)
}


seurat_umap_clustering <- function(X) {
  seuX <- CreateSeuratObject(t(X))
  seuX <- ScaleData(seuX, layer = "counts", verbose = FALSE)
  seuX <- RunPCA(seuX, npcs = 50, verbose = FALSE, features = rownames(seuX))
  dims_use <- 1:50
  seuX <- FindNeighbors(seuX, dims = dims_use, verbose = FALSE)
  seuX <- FindClusters(seuX, resolution = 1, verbose = FALSE)
  seuX <- RunUMAP(seuX, dims = dims_use, verbose = FALSE)
  
  df <- data.frame(UMAP1 = seuX@reductions$umap@cell.embeddings[,1], 
                   UMAP2 = seuX@reductions$umap@cell.embeddings[,2], 
                   Cluster = seuX$seurat_clusters)
  
  return(df)
}

isolation_forrest_score <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  bad <- !is.finite(X)
  if (any(bad)) X[bad] <- NA_real_
  X <- na.omit(X)   # simplest option; alternatives below
  
  for (i in 1 : 100) {
    set.seed(i)
    iso <- isolation.forest(
      X,
      ntrees = 500,          # 200–1000 typical
      sample_size = 256,     # common default-ish; can set min(256, nrow(X))
      ndim = 1               # 1 = classic iForest; >1 sometimes helps
    )
    if (i == 1) {
      score <- predict(iso, X, type = "score")
    } else {
      score <- score + predict(iso, X, type = "score")
    }
  }
  score <- score / 100
  
  return(score)
}



my_kneedle <- function(score) {
  score <- sort(score)
  n <- length(score)
  x <- seq_len(n)
  
  x_norm <- (x - min(x)) / (max(x) - min(x))
  y_min <- min(score); y_max <- max(score)
  y_norm <- (score - y_min) / (y_max - y_min)
  
  diff <- x_norm - y_norm
  idx <- which.max(diff)
  thr <- score[idx]
  return(thr)
}


mediation_analysis <- function(df_wide) {
  # interaction model
  m_mod <- lmer(Peak ~ Age * Time_bin + (1|data.ID), data = df_wide)
  y_mod <- lmer(Trough ~ Peak + Age * Time_bin + (1|data.ID), data = df_wide)
  time_grid <- sort(unique(df_wide$Time_bin))
  tmp <- as.data.frame(emtrends(
    m_mod,
    specs = ~ Time_bin,
    var = "Age",
    at = list(Time_bin = time_grid)
  ))
  a_table <- tmp %>%
    transmute(
      Time_bin,
      a = Age.trend,
      a_se = SE,
      a_z = a / a_se,
      a_p = 2 * (1 - pnorm(abs(a_z))),
      a_LCL = lower.CL,
      a_UCL = upper.CL
    )
  
  set.seed(42)
  med_table <- map_dfr(time_grid, function(tb){
    print(tb)
    med_tb <- mediate(
      m_mod, y_mod,
      treat = "Age",
      mediator = "Peak",
      covariates = list(Time_bin = tb),
      boot = FALSE,
      sims = 2000
    )
    
    s <- summary(med_tb)
    
    tibble(
      Time_bin = tb,
      ACME = s$d.avg, ACME_p = s$d.avg.p, ACME_p_adj = pmin(1, s$d.avg.p * length(unique(df_wide$Time_bin))),
      ADE  = s$z.avg, ADE_p  = s$z.avg.p, ADE_p_adj = pmin(1, s$z.avg.p * length(unique(df_wide$Time_bin))),
      Total = s$tau.coef, Total_p = s$tau.p, Total_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$tau.p),
      Prop_med = s$n.avg, Prop_med_p = s$n.avg.p, Prop_med_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$n.avg.p)
    )
  })
  res_by_time_interaction <- left_join(a_table, med_table, by = "Time_bin") %>%
    mutate(
      direct_dominance = abs(ADE) / (abs(ADE) + abs(ACME))
    )
  res_by_time_interaction$a_p_adj <- pmin(1, length(unique(df_wide$Time_bin)) * res_by_time_interaction$a_p)
  
  b_sum <- summary(glmmTMB(Trough ~ Peak + Age * Time_bin + (1|data.ID), data = df_wide))
  res_by_time_interaction$b <- coefficients(b_sum)$cond["Peak", "Estimate"]
  res_by_time_interaction$b_p <- coefficients(b_sum)$cond["Peak", "Pr(>|z|)"]
  
  res_by_time_interaction
}


mediation_analysis_study_fix <- function(df_wide) {
  # interaction model
  m_mod <- lmer(Peak ~ Age * Time_bin + Study + (1|data.ID), data = df_wide)
  y_mod <- lmer(Trough ~ Peak + Age * Time_bin + Study + (1|data.ID), data = df_wide)
  time_grid <- sort(unique(df_wide$Time_bin))
  tmp <- as.data.frame(emtrends(
    m_mod,
    specs = ~ Time_bin,
    var = "Age",
    at = list(Time_bin = time_grid)
  ))
  a_table <- tmp %>%
    transmute(
      Time_bin,
      a = Age.trend,
      a_se = SE,
      a_z = a / a_se,
      a_p = 2 * (1 - pnorm(abs(a_z))),
      a_LCL = lower.CL,
      a_UCL = upper.CL
    )
  
  set.seed(42)
  med_table <- map_dfr(time_grid, function(tb){
    print(tb)
    med_tb <- mediate(
      m_mod, y_mod,
      treat = "Age",
      mediator = "Peak",
      covariates = list(Time_bin = tb),
      boot = FALSE,
      sims = 2000
    )
    
    s <- summary(med_tb)
    
    tibble(
      Time_bin = tb,
      ACME = s$d.avg, ACME_p = s$d.avg.p, ACME_p_adj = pmin(1, s$d.avg.p * length(unique(df_wide$Time_bin))),
      ADE  = s$z.avg, ADE_p  = s$z.avg.p, ADE_p_adj = pmin(1, s$z.avg.p * length(unique(df_wide$Time_bin))),
      Total = s$tau.coef, Total_p = s$tau.p, Total_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$tau.p),
      Prop_med = s$n.avg, Prop_med_p = s$n.avg.p, Prop_med_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$n.avg.p)
    )
  })
  res_by_time_interaction <- left_join(a_table, med_table, by = "Time_bin") %>%
    mutate(
      direct_dominance = abs(ADE) / (abs(ADE) + abs(ACME))
    )
  res_by_time_interaction$a_p_adj <- pmin(1, length(unique(df_wide$Time_bin)) * res_by_time_interaction$a_p)
  
  b_sum <- summary(glmmTMB(Trough ~ Peak + Age * Time_bin + Study + (1|data.ID), data = df_wide))
  res_by_time_interaction$b <- coefficients(b_sum)$cond["Peak", "Estimate"]
  res_by_time_interaction$b_p <- coefficients(b_sum)$cond["Peak", "Pr(>|z|)"]
  
  res_by_time_interaction
}



mediation_analysis_duration_study_fix <- function(df_wide) {
  # interaction model
  m_mod <- lmer(Duration ~ Age * Time_bin + Study + (1|data.ID), data = df_wide)
  y_mod <- lmer(Duration ~ L + Age * Time_bin + Study + (1|data.ID), data = df_wide)
  time_grid <- sort(unique(df_wide$Time_bin))
  tmp <- as.data.frame(emtrends(
    m_mod,
    specs = ~ Time_bin,
    var = "Age",
    at = list(Time_bin = time_grid)
  ))
  a_table <- tmp %>%
    transmute(
      Time_bin,
      a = Age.trend,
      a_se = SE,
      a_z = a / a_se,
      a_p = 2 * (1 - pnorm(abs(a_z))),
      a_LCL = lower.CL,
      a_UCL = upper.CL
    )
  
  set.seed(42)
  med_table <- map_dfr(time_grid, function(tb){
    print(tb)
    med_tb <- mediate(
      m_mod, y_mod,
      treat = "Age",
      mediator = "L",
      covariates = list(Time_bin = tb),
      boot = FALSE,
      sims = 2000
    )
    
    s <- summary(med_tb)
    
    tibble(
      Time_bin = tb,
      ACME = s$d.avg, ACME_p = s$d.avg.p, ACME_p_adj = pmin(1, s$d.avg.p * length(unique(df_wide$Time_bin))),
      ADE  = s$z.avg, ADE_p  = s$z.avg.p, ADE_p_adj = pmin(1, s$z.avg.p * length(unique(df_wide$Time_bin))),
      Total = s$tau.coef, Total_p = s$tau.p, Total_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$tau.p),
      Prop_med = s$n.avg, Prop_med_p = s$n.avg.p, Prop_med_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$n.avg.p)
    )
  })
  res_by_time_interaction <- left_join(a_table, med_table, by = "Time_bin") %>%
    mutate(
      direct_dominance = abs(ADE) / (abs(ADE) + abs(ACME))
    )
  res_by_time_interaction$a_p_adj <- pmin(1, length(unique(df_wide$Time_bin)) * res_by_time_interaction$a_p)
  
  b_sum <- summary(glmmTMB(Duration ~ L + Age * Time_bin + Study + (1|data.ID), data = df_wide))
  res_by_time_interaction$b <- coefficients(b_sum)$cond["L", "Estimate"]
  res_by_time_interaction$b_p <- coefficients(b_sum)$cond["L", "Pr(>|z|)"]
  
  res_by_time_interaction
}




simulate_time_age_power_fluctuation <- function(prob_rise = 0.75, prob_peak = 0.5, prob_fall = 0.75, prob_trough = 0.9, 
                                                slope = 0.5, offset = 0.2, comb_row, fill_trough = F,
                                                phase = "Peak", intercept = 0.2, time_e = 0.001, age_e = 0.001, mix_e = 0.001) {
  
  Tim <- comb_row$Tim
  age <- comb_row$Age
  seed <- comb_row$seed
  
  prob_mat <- matrix(c(prob_rise, 1 - prob_rise,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_fall, 1 - prob_fall,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat <- matrix(c(1,-1,0,0,
                       0,1,-1,0,
                       0,0,1,-1,
                       -1, 0,0,1), 
                     byrow = T, ncol = 4)
  rownames(effe_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat[rownames(effe_mat) != phase, ] <- 0
  prob_mat_list <- lapply(1:Tim, function(tim){
    p <- prob_mat + effe_mat * (intercept + time_e * (tim / Tim * 2 - 1) + age_e * age + mix_e * (tim / Tim * 2 - 1) * age)
    p[p < 0] <- 0.0001
    p[p > 1] <- 0.9999
    p
  })
  
  states <- c("Trough")
  
  set.seed(seed)
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat_list[[i]][states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  
  mu <- 1 + (res_df$y_true + 1) / 2   # [-1,1] -> [1,2]
  sdlog <- offset + slope * (res_df$y_true + 1) / 2
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  smooth <- suppressWarnings({
    my_loess(scale(obs)[,1], span_sec = 10)
  })
  phase <- hilbert_phase_custom(smooth)
  if (fill_trough) {
    tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_len(length(phase)), Event_pred = phase))
    phase <- tmp$Event_pred
  }
  phase_num <- as.numeric(factor(phase, c("Rise", "Peak", "Fall", "Trough")))
  r <- rle(phase_num)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  df <- data.frame(Duration = l, Phase = r$values, Time = time)
  df$Time_bin <- cut(df$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
  
  df <- df %>% group_by(Phase, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop") %>%
    group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Duration = 0))
  
  df$seed <- comb_row$seed
  df$L <- comb_row$Tim
  df$Age <- comb_row$Age
  df$data.ID <- comb_row$data.ID
  df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(df$Phase, 1:4)]
  
  df
}




simulate_time_age_power_fluctuation_two_phases <- function(prob_rise = 0.75, prob_peak = 0.5, prob_fall = 0.75, prob_trough = 0.9, 
                                                           slope = 0.5, offset = 0.2, comb_row, fill_trough = F,
                                                           phase_1 = "Peak", intercept_1 = 0.2, time_e_1 = 0.001, age_e_1 = 0.001, mix_e_1 = 0.001,
                                                           phase_2 = "Trough", intercept_2 = 0.2, time_e_2 = 0.001, age_e_2 = 0.001, mix_e_2 = 0.001) {
  
  Tim <- comb_row$Tim
  age <- comb_row$Age
  seed <- comb_row$seed
  
  prob_mat <- matrix(c(prob_rise, 1 - prob_rise,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_fall, 1 - prob_fall,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat <- matrix(c(1,-1,0,0,
                       0,1,-1,0,
                       0,0,1,-1,
                       -1, 0,0,1), 
                     byrow = T, ncol = 4)
  rownames(effe_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat_1 <- effe_mat
  effe_mat_1[rownames(effe_mat_1) != phase_1, ] <- 0
  prob_mat_list <- lapply(1:Tim, function(tim){
    p <- prob_mat + effe_mat_1 * (intercept_1 + time_e_1 * (tim / Tim * 2 - 1) + age_e_1 * age + mix_e_1 * (tim / Tim * 2 - 1) * age)
    p[p < 0] <- 0.0001
    p[p > 1] <- 0.9999
    p
  })
  effe_mat_2 <- effe_mat
  effe_mat_2[rownames(effe_mat_2) != phase_2, ] <- 0
  prob_mat_list <- lapply(1:Tim, function(tim){
    p <- prob_mat_list[[tim]] + effe_mat_2 * (intercept_2 + time_e_2 * (tim / Tim * 2 - 1) + age_e_2 * age + mix_e_2 * (tim / Tim * 2 - 1) * age)
    p[p < 0] <- 0.0001
    p[p > 1] <- 0.9999
    p
  })
  
  states <- c("Trough")
  
  set.seed(seed)
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat_list[[i]][states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  
  mu <- 1 + (res_df$y_true + 1) / 2   # [-1,1] -> [1,2]
  sdlog <- offset + slope * (res_df$y_true + 1) / 2
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  smooth <- suppressWarnings({
    my_loess(scale(obs)[,1], span_sec = 10)
  })
  phase <- hilbert_phase_custom(smooth)
  if (fill_trough) {
    tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_len(length(phase)), Event_pred = phase))
    phase <- tmp$Event_pred
  }
  phase_num <- as.numeric(factor(phase, c("Rise", "Peak", "Fall", "Trough")))
  r <- rle(phase_num)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  df <- data.frame(Duration = l, Phase = r$values, Time = time)
  df$Time_bin <- cut(df$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
  
  df <- df %>% group_by(Phase, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop") %>%
    group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Duration = 0))
  
  df$seed <- comb_row$seed
  df$L <- comb_row$Tim
  df$Age <- comb_row$Age
  df$data.ID <- comb_row$data.ID
  df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(df$Phase, 1:4)]
  
  df
}



mediation_analysis_simu <- function(df_wide) {
  # interaction model
  m_mod <- lm(Peak ~ Age * Time_bin, data = df_wide)
  y_mod <- lm(Trough ~ Peak + Age * Time_bin, data = df_wide)
  time_grid <- sort(unique(df_wide$Time_bin))
  tmp <- as.data.frame(emtrends(
    m_mod,
    specs = ~ Time_bin,
    var = "Age",
    at = list(Time_bin = time_grid)
  ))
  a_table <- tmp %>%
    transmute(
      Time_bin,
      a = Age.trend,
      a_se = SE,
      a_z = a / a_se,
      a_p = 2 * (1 - pnorm(abs(a_z))),
      a_LCL = lower.CL,
      a_UCL = upper.CL
    )
  
  set.seed(42)
  med_table <- map_dfr(time_grid, function(tb){
    print(tb)
    med_tb <- mediate(
      m_mod, y_mod,
      treat = "Age",
      mediator = "Peak",
      covariates = list(Time_bin = tb),
      boot = TRUE,
      sims = 2000
    )
    
    s <- summary(med_tb)
    
    tibble(
      Time_bin = tb,
      ACME = s$d.avg, ACME_p = s$d.avg.p, ACME_p_adj = pmin(1, s$d.avg.p * length(unique(df_wide$Time_bin))),
      ADE  = s$z.avg, ADE_p  = s$z.avg.p, ADE_p_adj = pmin(1, s$z.avg.p * length(unique(df_wide$Time_bin))),
      Total = s$tau.coef, Total_p = s$tau.p, Total_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$tau.p),
      Prop_med = s$n.avg, Prop_med_p = s$n.avg.p, Prop_med_p_adj = pmin(1, length(unique(df_wide$Time_bin)) * s$n.avg.p)
    )
  })
  res_by_time_interaction <- left_join(a_table, med_table, by = "Time_bin") %>%
    mutate(
      direct_dominance = abs(ADE) / (abs(ADE) + abs(ACME))
    )
  res_by_time_interaction$a_p_adj <- pmin(1, length(unique(df_wide$Time_bin)) * res_by_time_interaction$a_p)
  
  b_sum <- summary(y_mod)
  res_by_time_interaction$b <- coefficients(b_sum)$cond["Peak", "Estimate"]
  res_by_time_interaction$b_p <- coefficients(b_sum)$cond["Peak", "Pr(>|z|)"]
  
  res_by_time_interaction
}

fill_with_trough <- function(smooth_simu_df) {
  process_tail <- FALSE
  dt <- as.data.table(smooth_simu_df)
  setorder(dt, Group, Time)
  map <- c(Rise = 1L, Peak = 2L, Fall = 3L, Trough = 4L)
  dt[, event_code := map[as.character(Event_pred)]]
  dt[, after_first_trough := cumsum(event_code == 4L) > 0L, by = Group]
  dt[, trough_block := cumsum(event_code == 4L), by = Group]
  dt[, closed_block := trough_block < max(trough_block), by = Group]
  if (process_tail) {
    dt[, closed_block := TRUE]  # 末尾も処理対象にする
  }
  dt[after_first_trough == TRUE & closed_block == TRUE,
     complete_cycle := (any(event_code == 1L) &&
                          any(event_code == 2L) &&
                          any(event_code == 3L)),
     by = .(Group, trough_block)]
  dt[after_first_trough == TRUE & closed_block == TRUE & complete_cycle == FALSE,
     event_code := 4L]
  revmap <- c("Rise", "Peak", "Fall", "Trough")
  dt[, Event_pred := revmap[event_code]]
  dt[, c("event_code", "after_first_trough", "trough_block", "closed_block", "complete_cycle") := NULL]
  dt
}



simulate_power_fluctuation_v2 <- function(prob_peak, prob_mid, prob_trough, Tim, slope, offset) {
  
  seed <- sample(100000, 1)
  set.seed(seed)
  prob_mat <- matrix(c(prob_mid, 1 - prob_mid,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_mid, 1 - prob_mid,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  states <- sample(c("Rise", "Peak", "Fall", "Trough"),1,
                   prob = c(1/(1-prob_mid), 1/(1-prob_peak), 1/(1-prob_mid), 1/(1-prob_trough)))
  
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat[states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  
  mu <- 1 + (res_df$y_true + 1) / 2   # [-1,1] -> [1,2]
  sdlog <- offset + slope * (res_df$y_true + 1) / 2
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  res_df$y_true_scaled <- (mu - mean(obs)) / sd(obs)
  res_df$y_obs <- (obs - mean(obs)) / sd(obs)
  res_df$seed <- seed
  res_df$Event <- states
  
  res_df
}





simulate_time_age_power_fluctuation_v2 <- function(prob_rise = 0.75, prob_peak = 0.5, prob_fall = 0.75, prob_trough = 0.9, 
                                                   slope = 0.5, offset = 0.2, comb_row, fill_trough = F,
                                                   phase = "Peak", intercept = 0.2, time_e = 0.001, age_e = 0.001, mix_e = 0.001) {
  
  Tim <- comb_row$Tim
  age <- comb_row$Age
  seed <- comb_row$seed
  
  prob_mat <- matrix(c(prob_rise, 1 - prob_rise,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_fall, 1 - prob_fall,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat <- matrix(c(1,-1,0,0,
                       0,1,-1,0,
                       0,0,1,-1,
                       -1, 0,0,1), 
                     byrow = T, ncol = 4)
  rownames(effe_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat[rownames(effe_mat) != phase, ] <- 0
  prob_mat_list <- lapply(1:Tim, function(tim){
    p <- prob_mat + effe_mat * (intercept + time_e * (tim / Tim * 2 - 1) + age_e * age + mix_e * (tim / Tim * 2 - 1) * age)
    p[p < 0] <- 0.0001
    p[p > 1] <- 0.9999
    p
  })
  
  states <- c("Trough")
  
  set.seed(seed)
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat_list[[i]][states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  
  mu <- 1 + (res_df$y_true + 1) / 2   # [-1,1] -> [1,2]
  sdlog <- offset + slope * (res_df$y_true + 1) / 2
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  sigma_ref <- (mu - mean(obs)) / sd(obs)
  phase_true <- hilbert_phase_custom(sigma_ref)
  
  if (fill_trough) {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 8)
    })
    phase <- hilbert_phase_custom(smooth)
    
    tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_len(length(phase)), Event_pred = phase))
    phase <- tmp$Event_pred
  } else {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 10)
    })
    phase <- hilbert_phase_custom(smooth)
  }
  phase_num <- as.numeric(factor(phase, c("Rise", "Peak", "Fall", "Trough")))
  r <- rle(phase_num)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  df <- data.frame(Duration = l, Phase = r$values, Time = time)
  df$Time_bin <- cut(df$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
  
  # df <- df %>% group_by(Phase, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop") %>%
  #   group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Duration = NA))
  df <- df %>% group_by(Phase, Time_bin) %>% summarise(Ratio = sum(Duration), .groups = "drop") %>%
    group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>%
    group_by(Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
  
  df$seed <- comb_row$seed
  df$L <- comb_row$Tim
  df$Age <- comb_row$Age
  df$data.ID <- comb_row$data.ID
  df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(df$Phase, 1:4)]
  df$Type <- "Estimated"
  df1 <- df
  
  phase <- phase_true
  phase_num <- as.numeric(factor(phase, c("Rise", "Peak", "Fall", "Trough")))
  r <- rle(phase_num)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  df <- data.frame(Duration = l, Phase = r$values, Time = time)
  df$Time_bin <- cut(df$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
  
  # df <- df %>% group_by(Phase, Time_bin) %>% summarise(Duration = mean(Duration), .groups = "drop") %>%
  #   group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Duration = NA))
  df <- df %>% group_by(Phase, Time_bin) %>% summarise(Ratio = sum(Duration), .groups = "drop") %>%
    group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>%
    group_by(Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
  
  df$seed <- comb_row$seed
  df$L <- comb_row$Tim
  df$Age <- comb_row$Age
  df$data.ID <- comb_row$data.ID
  df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(df$Phase, 1:4)]
  df$Type <- "True"
  df2 <- df
  df <- rbind(df1, df2)
  
  df
}




simulate_time_age_power_fluctuation_two_phases_v2 <- function(prob_rise = 0.75, prob_peak = 0.5, prob_fall = 0.75, prob_trough = 0.9, 
                                                              slope = 0.5, offset = 0.2, comb_row, fill_trough = F,
                                                              phase_1 = "Peak", intercept_1 = 0.2, time_e_1 = 0.001, age_e_1 = 0.001, mix_e_1 = 0.001,
                                                              phase_2 = "Trough", intercept_2 = 0.2, time_e_2 = 0.001, age_e_2 = 0.001, mix_e_2 = 0.001) {
  
  Tim <- comb_row$Tim
  age <- comb_row$Age
  seed <- comb_row$seed
  
  prob_mat <- matrix(c(prob_rise, 1 - prob_rise,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_fall, 1 - prob_fall,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat <- matrix(c(1,-1,0,0,
                       0,1,-1,0,
                       0,0,1,-1,
                       -1, 0,0,1), 
                     byrow = T, ncol = 4)
  rownames(effe_mat) <- c("Rise", "Peak", "Fall", "Trough")
  effe_mat_1 <- effe_mat
  effe_mat_1[rownames(effe_mat_1) != phase_1, ] <- 0
  prob_mat_list <- lapply(1:Tim, function(tim){
    p <- prob_mat + effe_mat_1 * (intercept_1 + time_e_1 * (tim / Tim * 2 - 1) + age_e_1 * age + mix_e_1 * (tim / Tim * 2 - 1) * age)
    p[p < 0] <- 0.0001
    p[p > 1] <- 0.9999
    p
  })
  effe_mat_2 <- effe_mat
  effe_mat_2[rownames(effe_mat_2) != phase_2, ] <- 0
  prob_mat_list <- lapply(1:Tim, function(tim){
    p <- prob_mat_list[[tim]] + effe_mat_2 * (intercept_2 + time_e_2 * (tim / Tim * 2 - 1) + age_e_2 * age + mix_e_2 * (tim / Tim * 2 - 1) * age)
    p[p < 0] <- 0.0001
    p[p > 1] <- 0.9999
    p
  })
  
  states <- c("Trough")
  
  set.seed(seed)
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat_list[[i]][states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  
  mu <- 1 + (res_df$y_true + 1) / 2   # [-1,1] -> [1,2]
  sdlog <- offset + slope * (res_df$y_true + 1) / 2
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  if (fill_trough) {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 8)
    })
    phase <- hilbert_phase_custom(smooth)
    
    tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_len(length(phase)), Event_pred = phase))
    phase <- tmp$Event_pred
  } else {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 10)
    })
    phase <- hilbert_phase_custom(smooth)
  }
  phase_num <- as.numeric(factor(phase, c("Rise", "Peak", "Fall", "Trough")))
  r <- rle(phase_num)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  df <- data.frame(Duration = l, Phase = r$values, Time = time)
  df$Time_bin <- cut(df$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
  
  df <- df %>% group_by(Phase, Time_bin) %>% summarise(Ratio = sum(Duration), .groups = "drop") %>%
    group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>%
    group_by(Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
  
  df$seed <- comb_row$seed
  df$L <- comb_row$Tim
  df$Age <- comb_row$Age
  df$data.ID <- comb_row$data.ID
  df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(df$Phase, 1:4)]
  df$Type <- "Estimated"
  
  df
}




single_perturbation_exp <- function(prob_trough,prob_peak,prob_mid,slope,offset, prob_of = "Trough", fill_trough = T) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:2000
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(1000000, 1200),
      data.ID = rep(1:120, each = 10),
      Age = rep(seq(-3, 5, length.out = 10), each = 120)
    )
    
    if (prob_of == "Trough") {
      intercept <- runif(1, -0.15, -0.1)
      time_e    <- runif(1, -0.05, 0)
      age_e     <- runif(1, -0.05, 0) / 4
      mix_e     <- runif(1, 0, 0.05) / 4
    }
    if (prob_of == "Peak") {
      intercept <- runif(1, -0.15, -0.1)
      time_e    <- runif(1, 0, 0.3)
      age_e     <- runif(1, -0.1, 0.1) / 4
      mix_e     <- runif(1, -0.3, 0) / 4
    }
    
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, phase = prob_of, fill_trough = fill_trough,
        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
      )
    }))
    
    # res_sum <- res %>%
    #   group_by(Type, Phase, data.ID, Time_bin, Age) %>%
    #   summarise(Duration = mean(Duration, na.rm = T), .groups = "drop")
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated", Phase = prob_of,
      Original_intercept = intercept, Original_time = time_e, Original_age = age_e, Original_mix = mix_e,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "True")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "True")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df2 <- data.frame(
      Seed = seed, Type = "True", Phase = prob_of,
      Original_intercept = intercept, Original_time = time_e, Original_age = age_e, Original_mix = mix_e,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    df <- rbind(df1, df2)
    
    df
  }
  
  parallel::stopCluster(cl)
  
  
  return(out_df)
}



single_perturbation_exp_v2 <- function(prob_trough,prob_peak,prob_mid,slope,offset, prob_of = "Trough", fill_trough = T) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:100
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(1000000, 1200),
      data.ID = rep(1:120, each = 10),
      Age = rep(seq(-1, 1, length.out = 10), each = 120)
    )
    
    if (prob_of == "Trough") {
      intercept <- -0.125
      time_e    <- -0.025
      age_e     <- -0.02
      mix_e     <- 0.025
    }
    if (prob_of == "Peak") {
      intercept <- -0.125
      time_e    <- 0.27
      age_e     <- 0.06
      mix_e     <- -0.24
    }
    
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, phase = prob_of, fill_trough = fill_trough,
        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
      )
    }))
    
    # res_sum <- res %>%
    #   group_by(Type, Phase, data.ID, Time_bin, Age) %>%
    #   summarise(Duration = mean(Duration, na.rm = T), .groups = "drop")
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated", Phase = prob_of,
      Original_intercept = intercept, Original_time = time_e, Original_age = age_e, Original_mix = mix_e,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "True")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "True")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df2 <- data.frame(
      Seed = seed, Type = "True", Phase = prob_of,
      Original_intercept = intercept, Original_time = time_e, Original_age = age_e, Original_mix = mix_e,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    df <- rbind(df1, df2)
    
    df
  }
  
  parallel::stopCluster(cl)
  
  
  return(out_df)
}


dual_perturbation_exp <- function(prob_trough,prob_peak,prob_mid,slope,offset, fill_trough = T) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:1000
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    
    # 進捗表示（並列だとログが混ざるので最低限）
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728,
      seed = sample(1000000, 1200),
      data.ID = rep(1:120, each = 10),
      Age = rep(seq(-1, 1, length.out = 10), each = 120)
    )
    
    intercept_1 <- runif(1, -0.15, -0.1)
    time_e_1    <- runif(1, -0.05, 0)
    age_e_1     <- runif(1, -0.05, 0)
    mix_e_1     <- runif(1, 0, 0.05)
    intercept_2 <- runif(1, -0.15, 0)
    time_e_2    <- runif(1, 0, 0.3)
    age_e_2     <- runif(1, 0, 0.3)
    mix_e_2     <- runif(1, -0.3, 0)
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = fill_trough,
        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Duration = mean(Duration, na.rm = T), .groups = "drop")
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated",
      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "True")
    mp  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "True")
    mt  <- glmmTMB(Duration ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df2 <- data.frame(
      Seed = seed, Type = "True",
      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    df <- rbind(df1, df2)
    
    df
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}


dual_perturbation_exp_v2 <- function(prob_trough,prob_peak,prob_mid,slope,offset, fill_trough = T) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:100
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    
    # 進捗表示（並列だとログが混ざるので最低限）
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728,
      seed = sample(1000000, 1200),
      data.ID = rep(1:120, each = 10),
      Age = rep(seq(-1, 1, length.out = 10), each = 120)
    )
    
    intercept_1 <- -0.125
    time_e_1    <- -0.025
    age_e_1     <- -0.02
    mix_e_1     <- 0.025
    intercept_2 <- -0.125
    time_e_2    <- 0.27
    age_e_2     <- 0.04
    mix_e_2     <- -0.24
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = fill_trough,
        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated",
      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "True")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "True")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df2 <- data.frame(
      Seed = seed, Type = "True",
      Original_intercept_trough = intercept_1, Original_time_trough = time_e_1, Original_age_trough = age_e_1, Original_mix_trough = mix_e_1,
      Original_intercept_peak = intercept_2, Original_time_peak = time_e_2, Original_age_peak = age_e_2, Original_mix_peak = mix_e_2,
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Peak_intercept_p_adj = s_p[1,4] * 4, Peak_time_p_adj = s_p[2,4] * 4, Peak_age_p_adj = s_p[3,4] * 4, Peak_mix_p_adj = s_p[4,4] * 4,
      
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1],
      Trough_intercept_p_adj = s_t[1,4] * 4, Trough_time_p_adj = s_t[2,4] * 4, Trough_age_p_adj = s_t[3,4] * 4, Trough_mix_p_adj = s_t[4,4] * 4
    )
    df <- rbind(df1, df2)
    
    df
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}


tost_onesample <- function(x, delta = 0.25, alpha = 0.05) {
  x <- x[is.finite(x)]
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  se <- s / sqrt(n)
  df <- n - 1
  
  if (n < 2 || is.na(s) || s == 0) {
    return(data.frame(
      n = n,
      mean = m,
      sd = s,
      se = se,
      delta = delta,
      t_lower = NA,
      p_lower = NA,
      t_upper = NA,
      p_upper = NA,
      p_tost = NA,
      ci90_low = NA,
      ci90_high = NA,
      ci95_low = NA,
      ci95_high = NA,
      equivalent = NA
    ))
  }
  
  # H01: mu <= -delta  vs H11: mu > -delta
  t_lower <- (m - (-delta)) / se
  p_lower <- 1 - pt(t_lower, df = df)
  
  # H02: mu >=  delta  vs H12: mu <  delta
  t_upper <- (m - delta) / se
  p_upper <- pt(t_upper, df = df)
  
  # TOST は両方通る必要があるので大きい方を代表 p とする
  p_tost <- max(p_lower, p_upper)
  
  # 等価性判定には90%CIが便利
  tcrit90 <- qt(1 - alpha, df = df)      # alpha=0.05 -> 90%CI
  ci90_low  <- m - tcrit90 * se
  ci90_high <- m + tcrit90 * se
  
  tcrit95 <- qt(0.975, df = df)
  ci95_low  <- m - tcrit95 * se
  ci95_high <- m + tcrit95 * se
  
  equivalent <- (p_lower < alpha) & (p_upper < alpha)
  
  data.frame(
    n = n,
    mean = m,
    sd = s,
    se = se,
    delta = delta,
    t_lower = t_lower,
    p_lower = p_lower,
    t_upper = t_upper,
    p_upper = p_upper,
    p_tost = p_tost,
    ci90_low = ci90_low,
    ci90_high = ci90_high,
    ci95_low = ci95_low,
    ci95_high = ci95_high,
    equivalent = equivalent
  )
}


get_summary_single_perturbation <- function(prob_trough,prob_peak,prob_mid,slope,offset,weights=NULL,prob_of="Trough",
                                            ori_points_mean = ori_points_mean, ori_points_sd = ori_points_sd, ori_points_z = ori_points_z) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:200
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(10000000, nrow(ori_points_z) * 5),
      data.ID = rep(ori_points_z$data.ID, each = 5),
      Age = rep(ori_points_z$Age, each = 5)
    )
    
    if (is.null(weights)) {
      intercept_1 <- 0
      time_e_1    <- 0
      age_e_1     <- 0
      mix_e_1     <- 0
      intercept_2 <- 0
      time_e_2    <- 0
      age_e_2     <- 0
      mix_e_2     <- 0
      prob_of <- "Baseline"
    } else {
      intercept_1 <- as.numeric(weights["intercept_t"])
      time_e_1    <- ifelse(prob_of == "Trough", as.numeric(weights["time_e"]), 0)
      age_e_1     <- ifelse(prob_of == "Trough", as.numeric(weights["age_e"]), 0)
      mix_e_1     <- ifelse(prob_of == "Trough", as.numeric(weights["mix_e"]), 0)
      
      # Peak
      intercept_2 <- as.numeric(weights["intercept_p"])
      time_e_2    <- ifelse(prob_of == "Peak", as.numeric(weights["time_e"]), 0)
      age_e_2     <- ifelse(prob_of == "Peak", as.numeric(weights["age_e"]), 0)
      mix_e_2     <- ifelse(prob_of == "Peak", as.numeric(weights["mix_e"]), 0)
    }
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop") %>% dplyr::filter(Phase %in% c("Peak", "Trough"), Type == "Estimated")
    
    res_sum$Dim <- paste0(res_sum$Phase, "_", res_sum$Time_bin)
    res_sum <- res_sum %>% pivot_wider(id_cols = c(data.ID, Age), names_from = Dim, values_from = Ratio)
    res_sum <- res_sum[match(ori_points_z$data.ID, res_sum$data.ID), ]
    
    col_names <- paste0(rep(c("Peak_","Trough_"),each=7),rep(1:7,2))
    obs <- ori_points_z[, col_names]
    sim <- res_sum[, col_names]
    sim <- (sim - rep(ori_points_mean, each = 7 * nrow(sim))) / rep(ori_points_sd, each = 7 * nrow(sim))
    
    ori_mat <- as.matrix(obs)
    hat_mat <- as.matrix(sim)
    
    score <- sqrt(sum((hat_mat - ori_mat)^2, na.rm = T) / (nrow(hat_mat) * 14 - sum(is.nan(hat_mat))))
    data.frame(RMSE = score, Seed = seed, Perturbation = prob_of)
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}



get_summary_dual_perturbation <- function(prob_trough,prob_peak,prob_mid,slope,offset,n_seed=1000,
                                          weight_t, weight_p,
                                          time_e_t,age_e_t,mix_e_t,
                                          time_e_p,age_e_p,mix_e_p) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:n_seed
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(1000000, 1200),
      data.ID = rep(1:120, each = 10),
      Age = rep(seq(-3, 5, length.out = 10), each = 120)
    )
    
    # Trough
    intercept_1 <- as.numeric(weight_t["intercept_t"])
    time_e_1    <- time_e_t
    age_e_1     <- age_e_t
    mix_e_1     <- mix_e_t
    
    # Peak
    intercept_2 <- as.numeric(weight_p["intercept_p"])
    time_e_2    <- time_e_p
    age_e_2     <- age_e_p
    mix_e_2     <- mix_e_p
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated", Phase = "both", # 1:3
      Original_intercept_p = as.numeric(weight_p["intercept_p"]), 
      Original_intercept_t = as.numeric(weight_t["intercept_t"]), # 4:5
      time_e_p = time_e_p, age_e_p = age_e_p, mix_e_p = mix_e_p, # 6:8
      time_e_t = time_e_t, age_e_t = age_e_t, mix_e_t = mix_e_t, # 9:11
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1]
    )
    
    df1
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}


get_predicted_covariate_weights <- function(out_df_peak, col_names = c("time_e", "age_e", "mix_e", "intercept"), n = 10) {
  df <- data.frame()
  for (i in 1 : n) {
    y <- out_df_peak[[i]]$History$Value
    X <- as.matrix(as.data.frame(out_df_peak[[i]]$History)[,col_names])
    X_scaled <- apply(X, 2, function(col) {
      (col - min(col)) / (max(col) - min(col))
    })
    gp_model <- GP_fit(X_scaled, y)
    pred <- predict(gp_model, newdata = X_scaled)
    mu <- pred$Y_hat
    df <- rbind(df, cbind(X, data.frame(mu = mu, run = i, Rank = rank(-mu))))
  }
  df[order(df$Rank),]
}


get_predicted_covariate_weights_for_both <- function(out_df_peak, col_names = c("Peak_time_norm","Peak_age_norm","Peak_mix_norm","Trough_time_norm","Trough_age_norm","Trough_mix_norm")) {
  dat <- subset(out_df_peak, Type == "Estimated")
  Y <- apply(dat[, col_names], 1, function(z) mean(abs(z)))
  fit <- gam(Y ~ te(Original_age, Original_time, Original_mix), data = dat)
  
  # 範囲設定
  age_seq  <- seq(min(dat$Original_age),  max(dat$Original_age),  length = 100)
  time_seq <- seq(min(dat$Original_time), max(dat$Original_time), length = 100)
  mix_seq  <- seq(min(dat$Original_mix),  max(dat$Original_mix),  length = 100)
  
  grid <- expand.grid(
    Original_age = age_seq,
    Original_time = time_seq,
    Original_mix = mix_seq
  )
  
  grid$pred <- predict(fit, newdata = grid)
  min_row <- grid[which.min(grid$pred), ]
  min_row
}




get_sim_logscore <- function(obs, sim, bw = "nrd0", n = 2048, eps = 1e-12) {
  d <- density(sim, bw = bw, n = n)
  sim_dens_at_obs <- approx(d$x, d$y, xout = obs, rule = 2)$y
  sim_dens_at_obs <- pmax(sim_dens_at_obs, eps)
  
  data.frame(MD = mean(sim_dens_at_obs), MLD = mean(log(sim_dens_at_obs))) # mean density and mean log density
}


get_sim_logscore_mvnorm <- function(obs_df, sim_df, eps = 1e-8) {
  stopifnot(all(colnames(obs_df) == colnames(sim_df)))
  
  obs_mat <- as.matrix(obs_df)
  sim_mat <- as.matrix(sim_df)
  
  # sim 側から平均ベクトルと共分散行列を推定
  mu <- colMeans(sim_mat, na.rm = TRUE)
  Sigma <- cov(sim_mat, use = "complete.obs")
  
  # 数値安定化
  Sigma <- Sigma + diag(eps, ncol(Sigma))
  
  # 各観測ベクトルにおける同時対数密度
  log_dens <- mvtnorm::dmvnorm(
    x = obs_mat,
    mean = mu,
    sigma = Sigma,
    log = TRUE
  )
  
  dens <- exp(log_dens)
  
  data.frame(
    MD = mean(dens),
    MLD = mean(log_dens)
  )
}



get_summary_single_perturbation_for_BO <- function(prob_trough,prob_peak,prob_mid,slope,offset,ori_points,
                                                   time_e,age_e,mix_e,intercept) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seed_offset <- sample(10000000,1)
  seeds <- 1 : nrow(ori_points)
  
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed + seed_offset)
    
    comb <- data.frame(
      Tim = 1000,
      seed = sample(1000000, 5),
      data.ID = seed,
      Age = ori_points$Age[seed]
    )
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v3(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    res_sum
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}


BO_hypothesis <- function(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="both",
                          ori_points, model_sum,
                          time_e,age_e,mix_e,intercept,
                          n_iter = 30, n_run = 10, verbose = 1) {
  
  objective_fun <- function(time_e, age_e, mix_e, intercept) {
    
    
    # time_e = 0.3222201;	age_e = 0.2220872;	mix_e = -0.0573977;	intercept = -0.560987
    # time_e = 0.6651289;	age_e = 1;	mix_e = -0.2445482;	intercept = 0.6383164
    # time_e = 0.18886600;	age_e = 0.28644958;	mix_e = -0.06476300;	intercept = -0.9089149
    
    out_df <- get_summary_single_perturbation_for_BO(
      
      prob_trough,prob_peak,prob_mid,slope,offset,ori_points = ori_points,
      time_e = time_e,age_e = age_e,mix_e = mix_e,intercept = intercept
    
    )
    
    tb <- 2:6
    sim <- subset(out_df, Time_bin %in% tb & Phase == prob_of)
    model <- glmmTMB(Ratio ~ Time_bin * Age, data = sim)
    y <- as.data.frame(coefficients(summary(model))$cond)
    emp <- model_sum %>% dplyr::filter(Phase == prob_of)
    sim$Class <- paste0(sim$Phase, "_", sim$Time_bin)
    # (ori_points[,c("Age",col_names[grepl(prob_of, col_names)])] %>% pivot_longer(!Age, names_to = "Class", values_to = "Ratio") %>% ggplot(aes(Age, Ratio)) + geom_point() + geom_point(data = sim, color = "red") + facet_grid(~Class))
    
    score <- sqrt(sum(((y$Estimate - emp$mean) / emp$sd)^2))
    
    list(Score = -score, Pred = c(time_e,age_e,mix_e,intercept,score))
  }
  B <- list(
    time_e = time_e,
    age_e = age_e,
    mix_e = mix_e,
    intercept = intercept
  )
  BO_res_list <- list()
  for (seed in 1 : n_run) {
    print(paste0(seed, " / ", n_run))
    set.seed(seed)
    init_grid <- data.frame(
      time_e = runif(20, time_e[1], time_e[2]),
      age_e = runif(20, age_e[1], age_e[2]),
      mix_e = runif(20, mix_e[1], mix_e[2]),
      intercept = runif(20, intercept[1], intercept[2])
    )
    set.seed(seed)
    BO_res <- BayesianOptimization(
      FUN = objective_fun, 
      bounds = B, 
      init_grid_dt = init_grid, 
      n_iter = n_iter,
      acq = "ucb", 
      kappa = 0.5,
      verbose = verbose
    )
    BO_res_list[[paste0("seed_", seed)]] <- BO_res
  }
  
  return(BO_res_list)
}


get_summary_dual_perturbation_for_BO <- function(prob_trough,prob_peak,prob_mid,slope,offset,n_seed=25,
                                                 weight_t,weight_p,
                                                 time_e_t,age_e_t,mix_e_t,
                                                 time_e_p,age_e_p,mix_e_p) {
  
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:n_seed + sample(100000,1)
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(1000000, 200),
      data.ID = rep(1:40, each = 5),
      Age = rep(seq(-3, 5, length.out = 10), each = 20)
    )
    
    # Trough
    intercept_1 <- as.numeric(weight_t["intercept_t"])
    time_e_1    <- time_e_t
    age_e_1     <- age_e_t
    mix_e_1     <- mix_e_t
    
    # Peak
    intercept_2 <- as.numeric(weight_p["intercept_p"])
    time_e_2    <- time_e_p
    age_e_2     <- age_e_p
    mix_e_2     <- mix_e_p
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v2(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
        phase_1 = "Trough", intercept_1 = intercept_1, time_e_1 = time_e_1, age_e_1 = age_e_1, mix_e_1 = mix_e_1,
        phase_2 = "Peak", intercept_2 = intercept_2, time_e_2 = time_e_2, age_e_2 = age_e_2, mix_e_2 = mix_e_2
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    
    # Peak
    dfp <- res_sum %>% filter(Phase == "Peak", Type == "Estimated")
    mp  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dfp, family = gaussian())
    s_p <- as.data.frame(coefficients(summary(mp))$cond)
    
    # Trough
    dft <- res_sum %>% filter(Phase == "Trough", Type == "Estimated")
    mt  <- glmmTMB(Ratio ~ Time_bin * Age + (1|data.ID), data = dft, family = gaussian())
    s_t <- as.data.frame(coefficients(summary(mt))$cond)
    
    df1 <- data.frame(
      Seed = seed, Type = "Estimated", Phase = "both", # 1:3
      Original_intercept_p = as.numeric(weight_p["intercept_p"]), 
      Original_intercept_t = as.numeric(weight_t["intercept_t"]), # 4:5
      time_e_p = time_e_p, age_e_p = age_e_p, mix_e_p = mix_e_p, # 6:8
      time_e_t = time_e_t, age_e_t = age_e_t, mix_e_t = mix_e_t, # 9:11
      
      Peak_intercept = s_p[1,1], Peak_time = s_p[2,1], Peak_age = s_p[3,1], Peak_mix = s_p[4,1],
      Trough_intercept = s_t[1,1], Trough_time = s_t[2,1], Trough_age = s_t[3,1], Trough_mix = s_t[4,1]
    )
    
    df1
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}



BO_hypothesis_both <- function(prob_trough,prob_peak,prob_mid,slope,offset,
                               ref_df_mean,ref_df_sd,density_df_z,
                               weight_t,weight_p,
                               time_e_t,age_e_t,mix_e_t,
                               time_e_p,age_e_p,mix_e_p,
                               n_iter = 30, n_run = 5, verbose = 1) {
  
  objective_fun <- function(time_e_t,age_e_t,mix_e_t,time_e_p,age_e_p,mix_e_p) {
    
    out_df <- get_summary_dual_perturbation_for_BO(
      prob_trough,prob_peak,prob_mid,slope,offset,n_seed=25,
      weight_t,weight_p,
      time_e_t,age_e_t,mix_e_t,
      time_e_p,age_e_p,mix_e_p
    )
    col_names <- c("Peak_intercept", "Peak_time", "Peak_age", "Peak_mix", "Trough_intercept", "Trough_time", "Trough_age", "Trough_mix")
    obs <- density_df_z[, col_names]
    sim <- out_df[, col_names]
    sim <- (sim - ref_df_mean[rep(1,nrow(sim)), ]) / ref_df_sd[rep(1,nrow(sim)), ]
    
    score <- as.numeric(get_sim_logscore_mvnorm(obs, sim)[2])
    
    list(Score = score, Pred = c(time_e_t,age_e_t,mix_e_t,time_e_p,age_e_p,mix_e_p,score))
  }
  B <- list(
    time_e_t = time_e_t,
    age_e_t = age_e_t,
    mix_e_t = mix_e_t,
    time_e_p = time_e_p,
    age_e_p = age_e_p,
    mix_e_p = mix_e_p
  )
  BO_res_list <- list()
  for (seed in 1 : n_run) {
    print(paste0(seed, " / ", n_run))
    set.seed(seed)
    init_grid <- data.frame(
      time_e_t = runif(20, time_e_t[1], time_e_t[2]),
      age_e_t = runif(20, age_e_t[1], age_e_t[2]),
      mix_e_t = runif(20, mix_e_t[1], mix_e_t[2]),
      time_e_p = runif(20, time_e_p[1], time_e_p[2]),
      age_e_p = runif(20, age_e_p[1], age_e_p[2]),
      mix_e_p = runif(20, mix_e_p[1], mix_e_p[2])
    )
    set.seed(seed)
    BO_res <- BayesianOptimization(
      FUN = objective_fun, 
      bounds = B, 
      init_grid_dt = init_grid, 
      n_iter = n_iter,
      acq = "ucb", 
      kappa = 0.5, 
      verbose = verbose
    )
    BO_res_list[[paste0("seed_", seed)]] <- BO_res
  }
  
  return(BO_res_list)
}


simulate_time_age_power_fluctuation_two_phases_v3 <- function(prob_rise = 0.75, prob_peak = 0.5, prob_fall = 0.75, prob_trough = 0.9, 
                                                              slope = 0.5, offset = 0.2, comb_row, fill_trough = T,
                                                              intercept = 0.2, time_e = 0.5, age_e = 0.1, mix_e = 0.1) {
  
  Tim <- comb_row$Tim
  age <- comb_row$Age
  seed <- comb_row$seed
  
  prob_mat <- matrix(c(prob_rise, 1 - prob_rise,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_fall, 1 - prob_fall,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  
  states <- c("Trough")
  
  set.seed(seed)
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat[states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  # intercept = 0; age_e     = 0.4; time_e    = 0.5; mix_e     = -0.1
  e_mu <- intercept + age_e * age + time_e * (1:Tim - 0.5) / Tim * 7 + mix_e * age * (1:Tim - 0.5) / Tim * 7
  mu <- 1 + (res_df$y_true + 1) / 2 * inv_logit(e_mu)
  # plot(mu, type = "l")
  sdlog <- offset + slope * (mu - 1)
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  if (fill_trough) {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 8)
    })
    phase <- hilbert_phase_custom(smooth)
    
    tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_len(length(phase)), Event_pred = phase))
    phase <- tmp$Event_pred
  } else {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 10)
    })
    phase <- hilbert_phase_custom(smooth)
  }
  phase_num <- as.numeric(factor(phase, c("Rise", "Peak", "Fall", "Trough")))
  r <- rle(phase_num)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  df <- data.frame(Duration = l, Phase = r$values, Time = time)
  df$Time_bin <- cut(df$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
  
  df <- df %>% group_by(Phase, Time_bin) %>% summarise(Ratio = sum(Duration), .groups = "drop") %>%
    group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>%
    group_by(Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
  
  df$seed <- comb_row$seed
  df$L <- comb_row$Tim
  df$Age <- comb_row$Age
  df$data.ID <- comb_row$data.ID
  df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(df$Phase, 1:4)]
  df$Type <- "Estimated"
  
  df
}


get_summary_single_perturbation_v2 <- function(prob_trough,prob_peak,prob_mid,slope,offset,weights=NULL,ori_points = ori_points) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:100
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed_config = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed_config), file = logfile, append = TRUE)
    set.seed(seed_config)
    
    comb <- data.frame(
      Tim = 1000, # mean duration of N2 sleep
      seed = sample(10000000, nrow(ori_points) * 5),
      data.ID = rep(ori_points$data.ID, each = 5),
      Age = rep(ori_points$Age, each = 5)
    )
    
    if (is.null(weights)) {
      intercept <- 5
      time_e    <- 0
      age_e     <- 0
      mix_e     <- 0
    } else {
      intercept <- as.numeric(weights["intercept"])
      time_e    <- as.numeric(weights["time_e"])
      age_e     <- as.numeric(weights["age_e"])
      mix_e     <- as.numeric(weights["mix_e"])
    }
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v3(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
      )
    }))
    
    res_sum <- res %>% group_by(Type, Phase, data.ID, Time_bin, Age) %>% summarise(Ratio = mean(Ratio), Run = seed_config, .groups = "drop")
    
    res_sum
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}








BO_hypothesis_v2 <- function(prob_trough,prob_peak,prob_mid,slope,offset,prob_of="both",
                          ori_points, model_sum,
                          time_e,age_e,mix_e,intercept,
                          n_iter = 30, n_run = 25, verbose = 1) {
  
  objective_fun <- function(time_e, age_e, mix_e, intercept) {
    
    
    # time_e = 0.3222201;	age_e = 0.2220872;	mix_e = -0.0573977;	intercept = -0.560987
    # time_e = 0.6651289;	age_e = 1;	mix_e = -0.2445482;	intercept = 0.6383164
    # time_e = 0.18886600;	age_e = 0.28644958;	mix_e = -0.06476300;	intercept = -0.9089149
    
    out_df <- get_summary_single_perturbation_for_BO_v2(
      
      prob_trough,prob_peak,prob_mid,slope,offset,ori_points = ori_points,
      time_e = time_e,age_e = age_e,mix_e = mix_e,intercept = intercept
      
    )
    
    tb <- 2:6
    sim <- subset(out_df, Time_bin %in% tb & Phase == prob_of)
    model <- glmmTMB(Ratio ~ Time_bin * Age, data = sim)
    y <- as.data.frame(coefficients(summary(model))$cond)
    emp <- model_sum %>% dplyr::filter(Phase == prob_of)
    sim$Class <- paste0(sim$Phase, "_", sim$Time_bin)
    # (ori_points[,c("Age",col_names[grepl(prob_of, col_names)])] %>% pivot_longer(!Age, names_to = "Class", values_to = "Ratio") %>% ggplot(aes(Age, Ratio)) + geom_point() + geom_point(data = sim, color = "red") + facet_grid(~Class))
    
    score <- sqrt(sum(((y$Estimate - emp$mean) / emp$sd)^2))
    
    list(Score = -score, Pred = c(time_e,age_e,mix_e,intercept,score))
  }
  B <- list(
    time_e = time_e,
    age_e = age_e,
    mix_e = mix_e,
    intercept = intercept
  )
  BO_res_list <- list()
  for (seed in 1 : n_run) {
    print(paste0(seed, " / ", n_run))
    set.seed(seed)
    init_grid <- data.frame(
      time_e = runif(20, time_e[1], time_e[2]),
      age_e = runif(20, age_e[1], age_e[2]),
      mix_e = runif(20, mix_e[1], mix_e[2]),
      intercept = runif(20, intercept[1], intercept[2])
    )
    set.seed(seed)
    BO_res <- BayesianOptimization(
      FUN = objective_fun, 
      bounds = B, 
      init_grid_dt = init_grid, 
      n_iter = n_iter,
      acq = "ucb", 
      kappa = 0.5,
      verbose = verbose
    )
    BO_res_list[[paste0("seed_", seed)]] <- BO_res
  }
  
  return(BO_res_list)
}


get_summary_single_perturbation_for_BO_v2 <- function(prob_trough,prob_peak,prob_mid,slope,offset,ori_points,
                                                   time_e,age_e,mix_e,intercept) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seed_offset <- sample(10000000,1)
  seeds <- 1 : nrow(ori_points)
  
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed), file = logfile, append = TRUE)
    set.seed(seed + seed_offset)
    
    comb <- data.frame(
      Tim = 728,
      seed = sample(1000000, 5),
      data.ID = seed,
      Age = ori_points$Age[seed]
    )
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v4(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
      )
    }))
    
    res_sum <- res %>%
      group_by(Type, Phase, data.ID, Time_bin, Age) %>%
      summarise(Ratio = mean(Ratio), .groups = "drop")
    
    res_sum
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}



simulate_time_age_power_fluctuation_two_phases_v4 <- function(prob_rise = 0.75, prob_peak = 0.5, prob_fall = 0.75, prob_trough = 0.9, 
                                                              slope = 0.5, offset = 0.2, comb_row, fill_trough = T,
                                                              intercept = 0.2, time_e = 0.5, age_e = 0.1, mix_e = 0.1) {
  
  Tim <- comb_row$Tim
  age <- comb_row$Age
  seed <- comb_row$seed
  
  prob_mat <- matrix(c(prob_rise, 1 - prob_rise,0,0,
                       0,prob_peak, 1 - prob_peak,0,
                       0,0,prob_fall, 1 - prob_fall,
                       1 - prob_trough, 0,0, prob_trough), 
                     byrow = T, ncol = 4)
  rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
  
  states <- c("Trough")
  
  set.seed(seed)
  for (i in 1 : (Tim - 1)) {
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4,1,prob = prob_mat[states[i],])])
  }
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  # intercept = 0; age_e     = 0.4; time_e    = 0.5; mix_e     = -0.1
  e_mu <- intercept + age_e * age + time_e * ((1:Tim) / Tim - 0.5) * 7 + mix_e * age * ((1:Tim) / Tim - 0.5) * 7
  mu <- 1 + (res_df$y_true + 1) / 2 * inv_logit(e_mu)
  # plot(mu, type = "l")
  sdlog <- offset + slope * (mu - 1)
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  if (fill_trough) {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 8)
    })
    phase <- hilbert_phase_custom(smooth)
    
    tmp <- fill_with_trough(data.frame(Group = 1, Time = seq_len(length(phase)), Event_pred = phase))
    phase <- tmp$Event_pred
  } else {
    smooth <- suppressWarnings({
      my_loess(scale(obs)[,1], span_sec = 10)
    })
    phase <- hilbert_phase_custom(smooth)
  }
  phase_num <- as.numeric(factor(phase, c("Rise", "Peak", "Fall", "Trough")))
  r <- rle(phase_num)
  l <- r$lengths
  time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
  
  df <- data.frame(Duration = l, Phase = r$values, Time = time)
  df$Time_bin <- cut(df$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
  
  df <- df %>% group_by(Phase, Time_bin) %>% summarise(Ratio = sum(Duration), .groups = "drop") %>%
    group_by(Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>%
    group_by(Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
  
  df$seed <- comb_row$seed
  df$L <- comb_row$Tim
  df$Age <- comb_row$Age
  df$data.ID <- comb_row$data.ID
  df$Phase <- c("Rise", "Peak", "Fall", "Trough")[match(df$Phase, 1:4)]
  df$Type <- "Estimated"
  
  df
}



get_summary_single_perturbation_v3 <- function(prob_trough,prob_peak,prob_mid,slope,offset,weights=NULL,ori_points = ori_points) {
  # ---- parallel backend ----
  ncore <- 25
  cl <- parallel::makeCluster(ncore)
  doParallel::registerDoParallel(cl)
  
  parallel::clusterEvalQ(cl, {
    library(dplyr)
    library(tidyr)
    library(glmmTMB)
    library(data.table)
    NULL
  })
  parallel::clusterEvalQ(cl, {
    source("code/analysis/s0_functions.R")
    NULL
  })
  
  # ループ回数（例: 1000サンプリング）
  seeds <- 1:100
  logfile <- paste0("data/processed/", script_prefix, "_progress_log.txt")
  if (file.exists(logfile)) file.remove(logfile)
  
  out_df <- foreach::foreach(seed_config = seeds, .combine = rbind) %dopar% {
    cat(sprintf("[%s] seed=%d start\n", Sys.time(), seed_config), file = logfile, append = TRUE)
    set.seed(seed_config)
    
    comb <- data.frame(
      Tim = 728, # mean duration of N2 sleep
      seed = sample(10000000, nrow(ori_points) * 5),
      data.ID = rep(ori_points$data.ID, each = 5),
      Age = rep(ori_points$Age, each = 5)
    )
    
    if (is.null(weights)) {
      intercept <- 5
      time_e    <- 0
      age_e     <- 0
      mix_e     <- 0
    } else {
      intercept <- as.numeric(weights["intercept"])
      time_e    <- as.numeric(weights["time_e"])
      age_e     <- as.numeric(weights["age_e"])
      mix_e     <- as.numeric(weights["mix_e"])
    }
    
    res <- do.call(rbind, lapply(split(comb, comb$seed), function(comb_row) {
      simulate_time_age_power_fluctuation_two_phases_v4(
        prob_rise = prob_mid, prob_peak = prob_peak, prob_fall = prob_mid, prob_trough = prob_trough,
        slope = slope, offset = offset, comb_row = comb_row, fill_trough = T,
        intercept = intercept, time_e = time_e, age_e = age_e, mix_e = mix_e
      )
    }))
    
    res_sum <- res %>% group_by(Type, Phase, data.ID, Time_bin, Age) %>% summarise(Ratio = mean(Ratio), Run = seed_config, .groups = "drop")
    
    res_sum
  }
  
  parallel::stopCluster(cl)
  
  return(out_df)
}



simulate_power_fluctuation_v3 <- function(prob_peak, prob_mid, prob_trough, Tim, slope, offset, 
                                          late_peak, late_mid, d_t_p, d_t_m,
                                          scales = T, init_low = T) {
  
  seed <- sample(100000, 1)
  set.seed(seed)
  
  states <- c("Trough")
  
  if (!init_low) {
    states <- sample(c("Rise", "Peak", "Fall", "Trough"),1,
                     prob = c(1/(1-prob_mid), 1/(1-prob_peak), 1/(1-prob_mid), 1/(1-prob_trough)))
  }
  
  for (i in 1:(Tim - 1)) {
    t <- i / Tim
    w_p <- 1 / (1 + exp(-50 * (t - d_t_p)))
    w_m <- 1 / (1 + exp(-50 * (t - d_t_m)))
    
    prob_peak_i <- (1 - w_p) * prob_peak + late_peak * w_p
    prob_fall_i <- (1 - w_m) * prob_mid  + late_mid * w_m
    
    prob_mat <- matrix(c(
      prob_mid,        1 - prob_mid,        0,                0,
      0,               prob_peak_i,         1 - prob_peak_i,  0,
      0,               0,                   prob_fall_i,      1 - prob_fall_i,
      1 - prob_trough, 0,                   0,                prob_trough
    ), byrow = TRUE, ncol = 4)
    
    rownames(prob_mat) <- c("Rise", "Peak", "Fall", "Trough")
    
    states <- c(states, c("Rise", "Peak", "Fall", "Trough")[sample(4, 1, prob = prob_mat[states[i], ])])
  }
  
  
  events <- data.frame(time = 1:Tim, label = states)
  if (length(unique(states)) == 1) {
    res_df <- data.frame(Time = 1 : Tim, y_true = c(1, -1)[match(states, c("Peak", "Trough"))])
  } else {
    res <- reconstruct_from_events(events)
    res_df <- data.frame(Time = res$t_out, y_true = res$x_out)
  }
  
  mu <- 1 + (res_df$y_true + 1) / 2   # [-1,1] -> [1,2]
  sdlog <- offset + slope * (res_df$y_true + 1) / 2
  obs <- rlnorm(length(mu), meanlog = log(mu), sdlog = sdlog)
  
  res_df$y_true_scaled <- (mu - mean(obs)) / sd(obs)
  res_df$y_obs <- (obs - mean(obs)) / sd(obs)
  
  if (!scales) {
    res_df$y_obs <- obs
  }
  
  res_df$seed <- seed
  res_df$Event <- states
  
  res_df
}



BO_mimic_temporal_trend <- function(prob_peak, prob_mid, prob_trough, slope,
                                    late_peak = c(0.93,0.99), late_mid = c(0.93,0.99), d_t_p = c(0.5,0.99), d_t_m = c(0.5,0.99),
                                    n_iter = 30, n_seed = 10, verbose = 1, sigma_duration_ratio) {
  
  
  
  objective_fun <- function(late_peak, late_mid, d_t_p, d_t_m) {
    
    simu_list <- list()
    for (i in 1 : nrow(comb)) {
      Tim <- comb$Tim[i]
      seed <- comb$seed[i]
      set.seed(seed)
      res_df <- simulate_power_fluctuation_v3(prob_peak = prob_peak,
                                              prob_mid = prob_mid,
                                              prob_trough = prob_trough,
                                              slope = slope,
                                              offset = 0.2, Tim = Tim, 
                                              late_peak, late_mid, d_t_p, d_t_m)
      res_df$Group <- i
      res_df$Event_true <- hilbert_phase_custom(res_df$y_true)
      res_df$Group <- i
      res_df$Smooth <- my_loess(res_df$y_obs, span_sec = 34)
      res_df$Event_pred <- hilbert_phase_custom(res_df$Smooth)
      simu_list[[i]] <- res_df
    }
    
    simu_sigma <- do.call(rbind, simu_list)
    
    simu_sigma$Phase <- as.numeric(factor(simu_sigma$Event_pred, levels = c("Rise", "Peak", "Fall", "Trough")))
    simu_sigma <- simu_sigma %>% group_by(Group) %>% summarise(Phase = paste(Phase, collapse = ""))
    
    simu_sigma_ratio <- do.call(rbind, apply(simu_sigma, 1, function(x) {
      r <- rle(strsplit(x["Phase"], "")[[1]])
      l <- r$lengths
      time <- (cumsum(l) + cumsum(c(0, l[-length(l)]))) / 2 / sum(l)
      
      data.frame(Duration = l, Ratio = l / sum(l), L = sum(l),
                 Phase = r$values, Time = time, 
                 data.ID = ceiling(as.numeric(x["Group"]) / 120), episode = as.numeric(x["Group"]))
    }))
    
    simu_sigma_ratio$Time_bin <- cut(simu_sigma_ratio$Time, breaks = seq(0, 1, length.out = 8), include.lowest = T, labels = F)
    
    df_simu <- simu_sigma_ratio %>% group_by(Phase, data.ID, episode, Time_bin) %>% summarise(Ratio = sum(Ratio), .groups = "drop")
    df_simu_ratio <- df_simu %>% group_by(data.ID, episode, Phase) %>% complete(Time_bin = 1:7, fill = list(Ratio = 0)) %>% ungroup() %>%
      group_by(Phase, data.ID, Time_bin) %>% summarise(Ratio = mean(Ratio), .groups = "drop")
    df_simu_ratio <- df_simu_ratio %>% group_by(data.ID, Time_bin) %>% mutate(Ratio = Ratio / sum(Ratio))
    df_simu_ratio$Type <- "Simulated"
    df_simu_ratio$data.ID <- as.character(df_simu_ratio$data.ID)
    df_simu_ratio$Phase <- as.numeric(df_simu_ratio$Phase)
    
    sigma_phase_ratio <- df_simu_ratio %>%
      group_by(Type, data.ID, Phase) %>%
      mutate(
        baseline = mean(Ratio, na.rm = TRUE),
        Ratio = Ratio / baseline
      ) %>%
      ungroup() %>% group_by(Phase, Type, Time_bin) %>% summarise(sd = sd(Ratio * baseline), Ratio = mean(Ratio * baseline), .groups = "drop")
    
    score <- mean((sigma_phase_ratio$Ratio - sigma_duration_ratio$Ratio) ^ 2)
    
    
    list(Score = -score, Pred = score)
  }
  B <- list(
    late_peak = late_peak,
    late_mid = late_mid,
    d_t_p = d_t_p,
    d_t_m = d_t_m
  )
  BO_res_list <- list()
  for (seed in 1 : n_seed) {
    print(seed)
    set.seed(seed)
    init_grid <- data.frame(
      late_peak = runif(20, late_peak[1], late_peak[2]),
      late_mid = runif(20, late_mid[1], late_mid[2]),
      d_t_p = runif(20, d_t_p[1], d_t_p[2]),
      d_t_m = runif(20, d_t_m[1], d_t_m[2])
    )
    set.seed(seed)
    BO_res <- BayesianOptimization(
      FUN = objective_fun, 
      bounds = B, 
      init_grid_dt = init_grid, 
      n_iter = n_iter,
      acq = "ucb", 
      kappa = 0.5, 
      verbose = verbose
    )
    BO_res_list[[paste0("seed_", seed)]] <- BO_res
  }
  
  return(BO_res_list)
}

