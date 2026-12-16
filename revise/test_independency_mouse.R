library(dplyr)
library(purrr)
library(tibble)
detach("package:signal", unload = TRUE)

# install.packages("rBayesianOptimization") # ver 1.2.1
library(rBayesianOptimization)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


mice <- c("M24355", "M24356", "M24349", "M24408", "M24410", "M27901", "M27902", "M27903", "M27904")
# frequency range, e.g., 10 ~ 11 Hz, 11 ~ 12 Hz, ..., 14 ~ 15 Hz → 11:15

bo_fun <- function(sub_mice, total_n, max_dur = NULL,
                   prob_peak_delta = c(0.001, 0.799),
                   prob_mid_delta = c(0.001, 0.799),
                   prob_trough = c(0.8, 0.999),
                   slope = c(0.001, 2),
                   n_iter = 30, n_seed = 10, verbose = 0) {
  
  Stage <- "NR"
  stage_label <- "NREM"
  target_range_oscillation <- read.csv(paste0("data/processed/s1_3_", Stage, "_sigma_frequency.csv"))
  target_range_oscillation <- subset(target_range_oscillation, data.ID %in% sub_mice)
  
  set.seed(137)
  episode_keys <- target_range_oscillation %>%
    distinct(data.ID, episode)
  bootstrap_keys <- episode_keys %>%
    slice_sample(n = total_n, replace = TRUE) %>%
    mutate(boot_episode = row_number())
  target_range_oscillation <- bootstrap_keys %>%
    left_join(
      target_range_oscillation,
      by = c("data.ID", "episode"),
      relationship = "many-to-many"
    )
  target_range_oscillation$episode <- target_range_oscillation$boot_episode
  Time_seq <- as.numeric(table(paste0(target_range_oscillation$data.ID, "_", target_range_oscillation$episode))) * 10
  
  reference_frequency <- target_range_oscillation %>% dplyr::select("Hz", "Power", "Hz_bin")
  reference_frequency$Hz_bin <- seq(2.5, 100, 5)[cut(reference_frequency$Hz, breaks = seq(0, 0.1, 0.005), include.lowest = TRUE, labels = FALSE)] # mHz unit
  kl_weight <- reference_frequency %>% group_by(Hz_bin) %>% summarise(Weight = median(Power))
  Weight <- kl_weight$Weight / sum(kl_weight$Weight)

  offset <- 0.2
  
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


# for NREM sleep
# exploration of good parameters to replicate original

set.seed(42)
num <- rep(1:3,3)[sample(9)]

out_list <- list()

for (i in 1:3) {
  print(i)
  BO_res_list1 <- bo_fun(mice[which(num != i)], total_n = 1000, 
                        prob_peak_delta = c(0.001, 0.799),
                        prob_mid_delta = c(0.001, 0.799),
                        prob_trough = c(0.8, 0.999),
                        slope = c(0.001, 2), n_seed = 10, verbose = 0)
  BO_res_list2 <- bo_fun(mice[which(num == i)], total_n = 1000, 
                         prob_peak_delta = c(0.001, 0.799),
                         prob_mid_delta = c(0.001, 0.799),
                         prob_trough = c(0.8, 0.999),
                         slope = c(0.001, 2), n_seed = 10, verbose = 0)
  ls <- list(BO_res_list1, BO_res_list2)
  names(ls) <- c(paste(mice[which(num != i)], collapse = "_"), paste(mice[which(num == i)], collapse = "_"))
  out_list[[i]] <- ls
}
saveRDS(out_list, paste0("revise/mouse_BO_NR_sigma.rds"))




# prepare simulation dataset

library(dplyr)
library(purrr)
library(tidyr)
library(tibble)

# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------

out_list <- readRDS("revise/mouse_BO_NR_sigma.rds")

NR_sigma <- read.csv("data/processed/s1_3_NR_sigma.csv")


NR_sigma %>% group_by(data.ID, episode) %>% summarise(duration = unique(duration), .groups = "drop") %>%
  summarise(sum = sum(duration),
            min = quantile(duration, 0.025),
            med = quantile(duration, 0.5),
            max = quantile(duration, 0.975))



target_range_oscillation_all <- read.csv(
  "data/processed/s1_3_NR_sigma_frequency.csv"
)


# ------------------------------------------------------------
# Helper 1:
# Observed sigmaから100-s windowを作る
# ------------------------------------------------------------

make_sigma_100 <- function(sigma_df) {
  
  out <- lapply(
    split(
      sigma_df,
      interaction(
        sigma_df$data.ID,
        sigma_df$episode,
        drop = TRUE
      )
    ),
    function(x) {
      
      # 10 epochs未満では100-s windowを作れない
      if (nrow(x) < 10) {
        return(NULL)
      }
      
      # 各行に10点のsigmaデータが入っている前提
      signal <- as.numeric(t(as.matrix(x[, 1:10])))
      
      signal_sd <- sd(signal, na.rm = TRUE)
      
      if (!is.finite(signal_sd) || signal_sd == 0) {
        return(NULL)
      }
      
      signal <- as.numeric(scale(signal))
      
      n_window <- nrow(x) - 10 + 1
      
      window_mat <- t(
        vapply(
          seq_len(n_window),
          function(i) {
            start <- (i - 1) * 10 + 1
            signal[start:(start + 99)]
          },
          numeric(100)
        )
      )
      
      signal_df <- as.data.frame(window_mat)
      
      signal_df$data.ID <- unique(x$data.ID)
      signal_df$episode <- unique(x$episode)
      
      signal_df
    }
  )
  
  out <- compact(out)
  
  if (length(out) == 0) {
    stop("No valid 100-s windows were generated.")
  }
  
  bind_rows(out) %>%
    mutate(Type = "Observed")
}


# ------------------------------------------------------------
# Helper 2:
# simulation結果から100-s windowを作る
# ------------------------------------------------------------

make_simulated_sigma_100 <- function(simu_df) {
  
  out <- lapply(
    split(simu_df, simu_df$Group),
    function(x) {
      
      # 100秒未満は除外
      if (nrow(x) < 100) {
        return(NULL)
      }
      
      signal_sd <- sd(x$y_obs, na.rm = TRUE)
      
      if (!is.finite(signal_sd) || signal_sd == 0) {
        return(NULL)
      }
      
      signal <- as.numeric(scale(x$y_obs))
      
      # 10-s stride、100-s window
      n_window <- floor(nrow(x) / 10) - 10 + 1
      
      if (n_window < 1) {
        return(NULL)
      }
      
      window_mat <- t(
        vapply(
          seq_len(n_window),
          function(i) {
            start <- (i - 1) * 10 + 1
            signal[start:(start + 99)]
          },
          numeric(100)
        )
      )
      
      signal_df <- as.data.frame(window_mat)
      
      signal_df$data.ID <- NA_character_
      signal_df$episode <- unique(x$Group)
      
      signal_df
    }
  )
  
  out <- compact(out)
  
  if (length(out) == 0) {
    stop("No valid simulated 100-s windows were generated.")
  }
  
  bind_rows(out) %>%
    mutate(Type = "Simulated")
}


# ------------------------------------------------------------
# Helper 3:
# 1つのbest parameterを1回評価する
# ------------------------------------------------------------

evaluate_best_param <- function(
    param,
    sub_mice,
    simulation_iteration,
    NR_sigma,
    target_range_oscillation_all,
    total_n = 1000,
    offset = 0.2,
    n_clusters = 20
) {
  
  # ==========================================================
  # 1. ネスト内マウスのobserved sigma
  # ==========================================================
  
  NR_sigma_sub <- NR_sigma %>%
    filter(data.ID %in% sub_mice)
  
  if (nrow(NR_sigma_sub) == 0) {
    stop("No NR_sigma data were found for: ",
         paste(sub_mice, collapse = ", "))
  }
  
  NR_sigma_100_sub <- make_sigma_100(NR_sigma_sub)
  
  
  # ==========================================================
  # 2. ネスト内マウスのepisode duration
  #
  # NR_sigmaの1行 = 10秒としてepisode durationを計算
  # ==========================================================
  
  duration_sub <- NR_sigma_sub %>%
    count(data.ID, episode, name = "n_epoch") %>%
    mutate(Duration = n_epoch * 10) %>%
    filter(Duration >= 100)
  
  if (nrow(duration_sub) == 0) {
    stop("No episodes >= 100 s were found.")
  }
  
  
  # ==========================================================
  # 3. ネスト内マウスのreference frequencyとKL weight
  # ==========================================================
  
  reference_frequency <- target_range_oscillation_all %>%
    filter(data.ID %in% sub_mice) %>%
    transmute(
      Hz,
      Power,
      Hz_bin = seq(2.5, 100, 5)[
        cut(
          Hz,
          breaks = seq(0, 0.1, 0.005),
          include.lowest = TRUE,
          labels = FALSE
        )
      ]
    ) %>%
    filter(
      !is.na(Hz_bin),
      is.finite(Power)
    )
  
  if (nrow(reference_frequency) == 0) {
    stop("No reference frequency data were found.")
  }
  
  kl_weight <- reference_frequency %>%
    group_by(Hz_bin) %>%
    summarise(
      Weight_raw = median(Power, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Weight = Weight_raw / sum(Weight_raw, na.rm = TRUE)
    )
  
  
  # ==========================================================
  # 4. BO parameterを元のprobability scaleに戻す
  # ==========================================================
  
  prob_trough <- inv_logit(param[["prob_trough"]])
  
  prob_peak <- prob_trough -
    inv_logit(param[["prob_peak_delta"]])
  
  prob_mid <- prob_trough -
    inv_logit(param[["prob_mid_delta"]])
  
  slope <- param[["slope"]]
  
  
  # ==========================================================
  # 5. ネスト内マウスのdurationから1000 episodeを生成
  # ==========================================================
  
  # 同一iterationなら、異なるbest paramでも同じdurationとseedを使用
  set.seed(100000 + simulation_iteration)
  
  comb <- tibble(
    Tim = sample(
      duration_sub$Duration,
      size = total_n,
      replace = TRUE
    ),
    seed = seq_len(total_n) +
      total_n * (simulation_iteration - 1)
  )
  
  
  simu_list <- vector("list", total_n)
  fft_list <- vector("list", total_n)
  
  for (episode_i in seq_len(total_n)) {
    
    Tim <- comb$Tim[episode_i]
    sim_seed <- comb$seed[episode_i]
    
    set.seed(sim_seed)
    
    res_df <- simulate_power_fluctuation(
      prob_peak = prob_peak,
      prob_mid = prob_mid,
      prob_trough = prob_trough,
      slope = slope,
      offset = offset,
      Tim = Tim
    )
    
    f <- FFT(res_df$y_obs) / nrow(res_df)
    
    Hz <- seq(0.5, length(f), 1) /
      diff(range(res_df$Time))
    
    keep <- Hz < 0.1
    
    fft_list[[episode_i]] <- tibble(
      Tim = Tim,
      seed = sim_seed,
      Hz = Hz[keep],
      Power = f[keep]
    )
    
    res_df$Group <- episode_i
    simu_list[[episode_i]] <- res_df
  }
  
  
  # ==========================================================
  # 6. KL score
  # ==========================================================
  
  frequency_df <- bind_rows(fft_list) %>%
    transmute(
      Hz,
      Power,
      Hz_bin = seq(2.5, 100, 5)[
        cut(
          Hz,
          breaks = seq(0, 0.1, 0.005),
          include.lowest = TRUE,
          labels = FALSE
        )
      ]
    ) %>%
    filter(!is.na(Hz_bin))
  
  kl_pq <- compute_kl_by_bin(
    reference_frequency,
    frequency_df,
    n_bins = 30,
    pseudocount = 1e-6
  )
  
  kl_qp <- compute_kl_by_bin(
    frequency_df,
    reference_frequency,
    n_bins = 30,
    pseudocount = 1e-6
  )
  
  kl_result <- kl_pq %>%
    mutate(
      KL_QP = kl_qp$KL_PQ,
      sKL = (KL_PQ + KL_QP) / 2
    )
  
  # Hz_binを使ってWeightを対応させる
  if ("Hz_bin" %in% colnames(kl_result)) {
    
    kl_result <- kl_result %>%
      left_join(
        kl_weight %>% select(Hz_bin, Weight),
        by = "Hz_bin"
      )
    
  } else {
    
    # compute_kl_by_bin()がHz_binを返さない場合の保険
    if (nrow(kl_result) != nrow(kl_weight)) {
      stop(
        "The number of KL bins differs from the number of weight bins."
      )
    }
    
    kl_result$Weight <- kl_weight$Weight
  }
  
  KL_score <- sum(
    kl_result$sKL * kl_result$Weight,
    na.rm = TRUE
  )
  
  
  # ==========================================================
  # 7. k-means score
  # ==========================================================
  
  simu_df <- bind_rows(simu_list)
  
  simu_sigma_100 <- make_simulated_sigma_100(simu_df)
  
  feature_names <- paste0("V", seq_len(100))
  
  df <- bind_rows(
    NR_sigma_100_sub,
    simu_sigma_100
  )
  
  set.seed(42)
  
  k <- kmeans(
    x = df %>% select(all_of(feature_names)),
    centers = n_clusters,
    iter.max = 100
  )
  
  df$Cluster <- k$cluster
  
  ratio_theory <-
    (sum(df$Type == "Observed") + 1e-12) /
    (sum(df$Type == "Simulated") + 1e-12)
  
  df_ratio <- df %>%
    count(Cluster, Type) %>%
    pivot_wider(
      names_from = Type,
      values_from = n,
      values_fill = 0
    ) %>%
    mutate(
      ratio = (Observed + 1e-12) /
        (Simulated + 1e-12)
    )
  
  km_score <- mean(
    abs(
      log2(df_ratio$ratio) -
        log2(ratio_theory)
    )
  )
  
  
  # ==========================================================
  # Return
  # ==========================================================
  
  tibble(
    KL = KL_score,
    km = km_score,
    n_mice = length(sub_mice),
    n_observed_episode = nrow(duration_sub),
    n_observed_window = sum(
      NR_sigma_100_sub$Type == "Observed"
    ),
    n_simulated_window = sum(
      simu_sigma_100$Type == "Simulated"
    )
  )
}


score_list <- list()
result_i <- 1

for (fold_i in seq_len(3)) {
  
  message("Fold: ", fold_i)
  
  # out_list作成時と同じマウス集合
  mouse_sets <- list(
    train = mice[num != fold_i],
    test  = mice[num == fold_i]
  )
  
  # out_list[[fold_i]][[1]] = num != fold_i
  # out_list[[fold_i]][[2]] = num == fold_i
  for (set_i in seq_len(2)) {
    
    set_label <- names(mouse_sets)[set_i]
    sub_mice <- mouse_sets[[set_i]]
    
    BO_set <- out_list[[fold_i]][[set_i]]
    
    message(
      "  Mouse set: ", set_label,
      " [", paste(sub_mice, collapse = ", "), "]"
    )
    
    for (bo_seed_name in names(BO_set)) {
      
      message("    BO seed: ", bo_seed_name)
      
      best_param <- BO_set[[bo_seed_name]][["Best_Par"]]
      best_value <- BO_set[[bo_seed_name]][["Best_Value"]]
      
      for (simulation_iteration in seq_len(10)) {
        
        score_i <- evaluate_best_param(
          param = best_param,
          sub_mice = sub_mice,
          simulation_iteration = simulation_iteration,
          NR_sigma = NR_sigma,
          target_range_oscillation_all =
            target_range_oscillation_all,
          total_n = 1000
        )
        
        score_list[[result_i]] <- score_i %>%
          mutate(
            fold = fold_i,
            mouse_set = set_label,
            mouse_set_name = paste(
              sub_mice,
              collapse = "_"
            ),
            bo_seed = bo_seed_name,
            BO_best_value = best_value,
            simulation_iteration =
              simulation_iteration,
            prob_peak_delta =
              best_param[["prob_peak_delta"]],
            prob_mid_delta =
              best_param[["prob_mid_delta"]],
            prob_trough =
              best_param[["prob_trough"]],
            slope =
              best_param[["slope"]],
            .before = 1
          )
        
        result_i <- result_i + 1
      }
    }
  }
}

out_df <- bind_rows(score_list)

write.csv(
  out_df,
  "revise/mouse_BO_NR_sigma_nested_scores.csv",
  row.names = FALSE
)

score_summary <- out_df %>%
  group_by(
    fold,
    mouse_set,
    mouse_set_name,
    bo_seed
  ) %>%
  summarise(
    BO_best_value = first(BO_best_value),
    
    KL_mean = mean(KL),
    KL_sd = sd(KL),
    KL_median = median(KL),
    
    km_mean = mean(km),
    km_sd = sd(km),
    km_median = median(km),
    
    n_iteration = n(),
    
    .groups = "drop"
  )

write.csv(
  score_summary,
  "revise/mouse_BO_NR_sigma_nested_scores_summary.csv",
  row.names = FALSE
)


pareto <- function(df, x, y) {
  x <- rlang::enquo(x)
  y <- rlang::enquo(y)
  
  df %>%
    mutate(
      .x = !!x,
      .y = !!y
    ) %>%
    arrange(.x, .y, .by_group = TRUE) %>%
    mutate(
      .previous_best_y = lag(cummin(.y), default = Inf),
      pareto = .y < .previous_best_y
    ) %>%
    select(-.previous_best_y)
}

score_summary_pareto <- score_summary %>%
  group_by(fold, mouse_set) %>%
  pareto(KL_mean, km_mean) %>%
  ungroup()



selected <- data.frame(
  fold = rep(1:3, each = 2),
  type = rep(c("test", "train"), 3),
  seed = c(8, 6, 4, 9, 9, 8)
)

selected_params <- purrr::pmap_dfr(
  selected,
  function(fold, type, seed) {
    
    set_index <- ifelse(type == "train", 1, 2)
    seed_name <- paste0("seed_", seed)
    
    param <- out_list[[fold]][[set_index]][[seed_name]][["Best_Par"]]
    
    tibble(
      fold = fold,
      type = type,
      seed = seed,
      prob_peak_delta_logit = param[["prob_peak_delta"]],
      prob_mid_delta_logit = param[["prob_mid_delta"]],
      prob_trough_logit = param[["prob_trough"]],
      slope = param[["slope"]]
    )
  }
)

write.csv(
  selected_params,
  "revise/mouse_BO_NR_sigma_selected_param.csv",
  row.names = FALSE
)


# test generalization

selected_params <- read.csv("revise/mouse_BO_NR_sigma_selected_param.csv")

selected_params_actual <- selected_params %>%
  mutate(
    prob_trough = inv_logit(prob_trough_logit),
    
    prob_peak =
      prob_trough -
      inv_logit(prob_peak_delta_logit),
    
    prob_mid =
      prob_trough -
      inv_logit(prob_mid_delta_logit),
    
    dataset_id = paste0("fold", fold, "_", type)
  )

selected_params_actual
# fold  type seed prob_peak_delta_logit prob_mid_delta_logit prob_trough_logit     slope prob_trough prob_peak  prob_mid  dataset_id
# 1    1  test    8             -4.516935            -3.173551          2.581776 0.7174393   0.9296795 0.9188751 0.8895062  fold1_test
# 2    1 train    6             -1.859246            -4.856469          2.492205 0.7207283   0.9235935 0.7888026 0.9158757 fold1_train
# 3    2  test    4             -4.451019            -2.830424          2.668003 0.5883774   0.9351120 0.9235798 0.8794099  fold2_test
# 4    2 train    9             -1.714466            -6.906755          2.608987 0.7253494   0.9314377 0.7788524 0.9304377 fold2_train
# 5    3  test    9             -2.144603            -6.770504          2.597883 0.6449269   0.9307252 0.8258886 0.9295794  fold3_test
# 6    3 train    8             -5.553333            -3.077633          2.636630 0.5877184   0.9331821 0.9293226 0.8891428 fold3_train


duration_df <- read.csv(
  "data/figure/s1_3_NREM_duration_distribution.csv"
)

sim_duration <- duration_df$Duration[
  duration_df$Type == "Simulated"
]

stopifnot(length(sim_duration) %% 10 == 0)

comb_common <- tibble(
  Tim = sim_duration,
  seed = seq_along(sim_duration),
  Seed_group = rep(
    seq_len(10),
    each = length(sim_duration) / 10
  )
)


candidate_grid <- bind_rows(
  
  tibble(
    Method = "loess",
    span = seq(20, 50, 1)
  ),
  
  tibble(
    Method = "moving_average",
    mw = seq(5, 25, 2)
  ),
  
  crossing(
    Method = "gaussian",
    mw = seq(5, 25, 2),
    sd_scale = 1:6
  ),
  
  crossing(
    Method = "iFFT",
    low = seq(0.01, 0.095, 0.005),
    high = seq(0.015, 0.1, 0.005)
  ) %>%
    filter(high > low),
  
  crossing(
    Method = "butter",
    low = seq(0.01, 0.095, 0.005),
    high = seq(0.015, 0.1, 0.005)
  ) %>%
    filter(high > low),
  
  crossing(
    Method = "savitzky_golay",
    p = 2:5,
    n = seq(11, 35, 2)
  ),
  
  crossing(
    Method = "kalman",
    obs_sd = seq(0.1, 3, 0.1),
    process_sd = seq(0.1, 1, 0.05)
  )
) %>%
  mutate(
    candidate_id = row_number(),
    .before = 1
  )


simulate_dataset <- function(
    prob_peak,
    prob_mid,
    prob_trough,
    slope,
    comb,
    offset = 0.2
) {
  
  lapply(seq_len(nrow(comb)), function(i) {
    
    set.seed(comb$seed[i])
    
    res <- simulate_power_fluctuation(
      prob_peak = prob_peak,
      prob_mid = prob_mid,
      prob_trough = prob_trough,
      slope = slope,
      offset = offset,
      Tim = comb$Tim[i]
    )
    
    list(
      y_obs = res$y_obs,
      Event_true = hilbert_phase_custom(res$y_true),
      Seed_group = comb$Seed_group[i]
    )
  })
}

apply_smoothing <- function(y, candidate) {
  
  method <- candidate$Method[[1]]
  
  switch(
    method,
    
    loess = my_loess(
      y,
      span_sec = candidate$span[[1]]
    ),
    
    moving_average = my_ma(
      y,
      mw = candidate$mw[[1]]
    ),
    
    gaussian = my_gaussian(
      y,
      mw = candidate$mw[[1]],
      sd_scale = candidate$sd_scale[[1]]
    ),
    
    iFFT = my_iFFT(
      y,
      low = candidate$low[[1]],
      high = candidate$high[[1]]
    ),
    
    butter = my_butter(
      y,
      low = candidate$low[[1]],
      high = candidate$high[[1]]
    ),
    
    savitzky_golay = my_sg(
      y,
      n = candidate$n[[1]],
      p = candidate$p[[1]]
    ),
    
    kalman = my_kalman(
      y,
      obs_sd = candidate$obs_sd[[1]],
      process_sd = candidate$process_sd[[1]]
    ),
    
    stop("Unknown method: ", method)
  )
}


evaluate_candidate <- function(
    simulation_list,
    candidate,
    class_levels
) {
  
  if (length(class_levels) != 4) {
    stop("class_levels must contain exactly four class labels.")
  }
  
  count_list <- lapply(
    simulation_list,
    function(x) {
      
      smooth <- apply_smoothing(
        x$y_obs,
        candidate
      )
      
      pred <- as.character(
        hilbert_phase_custom(smooth)
      )
      
      truth <- as.character(x$Event_true)
      
      keep <- !is.na(pred) & !is.na(truth)
      
      pred <- pred[keep]
      truth <- truth[keep]
      
      if (length(truth) == 0) {
        return(NULL)
      }
      
      unknown_labels <- union(
        setdiff(unique(pred), class_levels),
        setdiff(unique(truth), class_levels)
      )
      
      if (length(unknown_labels) > 0) {
        stop(
          "Unknown class labels: ",
          paste(unknown_labels, collapse = ", ")
        )
      }
      
      cm <- table(
        truth = factor(
          truth,
          levels = class_levels
        ),
        pred = factor(
          pred,
          levels = class_levels
        )
      )
      
      tibble(
        Seed_group = x$Seed_group,
        Truth = rep(
          class_levels,
          each = length(class_levels)
        ),
        Pred = rep(
          class_levels,
          times = length(class_levels)
        ),
        N = as.vector(t(cm))
      )
    }
  )
  
  count_df <- bind_rows(count_list)
  
  if (nrow(count_df) == 0) {
    stop("No valid predictions were available.")
  }
  
  count_by_seed <- count_df %>%
    group_by(
      Seed_group,
      Truth,
      Pred
    ) %>%
    summarise(
      N = sum(N),
      .groups = "drop"
    )
  
  metrics_by_seed <- lapply(
    split(
      count_by_seed,
      count_by_seed$Seed_group
    ),
    function(x) {
      
      cm <- xtabs(
        N ~ Truth + Pred,
        data = x
      )
      
      tp <- diag(cm)
      fp <- colSums(cm) - tp
      fn <- rowSums(cm) - tp
      
      precision <- tp / (tp + fp)
      recall <- tp / (tp + fn)
      f1 <- 2 * tp / (2 * tp + fp + fn)
      
      precision[!is.finite(precision)] <- 0
      recall[!is.finite(recall)] <- 0
      f1[!is.finite(f1)] <- 0
      
      tibble(
        Seed_group = unique(x$Seed_group),
        
        Precision = mean(precision),
        Recall = mean(recall),
        F1 = mean(f1),
        
        Accuracy = sum(tp) / sum(cm)
      )
    }
  ) %>%
    bind_rows()
  
  bind_cols(
    candidate,
    metrics_by_seed %>%
      summarise(
        Precision_mean = mean(Precision),
        Precision_sd = sd(Precision),
        
        Recall_mean = mean(Recall),
        Recall_sd = sd(Recall),
        
        F1_mean = mean(F1),
        F1_sd = sd(F1),
        
        Accuracy_mean = mean(Accuracy),
        Accuracy_sd = sd(Accuracy)
      )
  )
}


evaluate_candidate_grid <- function(
    simulation_list,
    candidate_grid,
    class_levels,
    workers = 20
) {
  
  result <- parallel::mclapply(
    seq_len(nrow(candidate_grid)),
    function(candidate_i) {
      
      candidate <- candidate_grid[
        candidate_i,
        ,
        drop = FALSE
      ]
      
      tryCatch(
        evaluate_candidate(
          simulation_list = simulation_list,
          candidate = candidate,
          class_levels = class_levels
        ),
        error = function(e) {
          
          warning(
            "Candidate ",
            candidate$candidate_id,
            " failed: ",
            conditionMessage(e)
          )
          
          candidate %>%
            mutate(
              Precision_mean = NA_real_,
              Precision_sd = NA_real_,
              Recall_mean = NA_real_,
              Recall_sd = NA_real_,
              F1_mean = NA_real_,
              F1_sd = NA_real_,
              Accuracy_mean = NA_real_,
              Accuracy_sd = NA_real_
            )
        }
      )
    },
    mc.cores = workers,
    mc.preschedule = TRUE
  )
  
  bind_rows(result)
}


class_levels <- c(
  "Rise",
  "Peak",
  "Fall",
  "Trough"
)

all_score_list <- vector(
  "list",
  nrow(selected_params_actual)
)

for (dataset_i in seq_len(nrow(selected_params_actual))) {
  
  param_i <- selected_params_actual[dataset_i, ]
  
  message(
    "Evaluating: ",
    param_i$dataset_id
  )
  
  simulation_i <- simulate_dataset(
    prob_peak = param_i$prob_peak,
    prob_mid = param_i$prob_mid,
    prob_trough = param_i$prob_trough,
    slope = param_i$slope,
    comb = comb_common
  )
  
  score_i <- evaluate_candidate_grid(
    simulation_list = simulation_i,
    candidate_grid = candidate_grid,
    class_levels = class_levels,
    workers = 20
  )
  
  all_score_list[[dataset_i]] <- score_i %>%
    mutate(
      fold = param_i$fold,
      type = param_i$type,
      simulation_seed = param_i$seed,
      dataset_id = param_i$dataset_id,
      .before = 1
    )
  
  rm(simulation_i, score_i)
  gc()
}

method_scores <- bind_rows(all_score_list)

write.csv(
  method_scores,
  "revise/mouse_nested_method_F1_scores.csv",
  row.names = FALSE
)


best_methods <- method_scores %>%
  filter(is.finite(F1_mean)) %>%
  group_by(fold, type, dataset_id) %>%
  arrange(
    desc(F1_mean),
    F1_sd,
    candidate_id,
    .by_group = TRUE
  ) %>%
  slice(1) %>%
  ungroup()

best_methods %>%
  select(
    fold,
    type,
    Method,
    candidate_id,
    span,
    mw,
    sd_scale,
    low,
    high,
    p,
    n,
    obs_sd,
    process_sd,
    F1_mean,
    F1_sd
  )
# # A tibble: 6 × 15
# fold type  Method candidate_id  span    mw sd_scale   low  high     p     n obs_sd process_sd F1_mean   F1_sd
# <int> <chr> <chr>         <int> <dbl> <dbl>    <int> <dbl> <dbl> <int> <dbl>  <dbl>      <dbl>   <dbl>   <dbl>
#   1     1 test  loess            13    32    NA       NA    NA    NA    NA    NA     NA         NA   0.712 0.00743
# 2     1 train loess             9    28    NA       NA    NA    NA    NA    NA     NA         NA   0.709 0.00409
# 3     2 test  loess            13    32    NA       NA    NA    NA    NA    NA     NA         NA   0.728 0.00882
# 4     2 train loess            13    32    NA       NA    NA    NA    NA    NA     NA         NA   0.724 0.00707
# 5     3 test  loess            13    32    NA       NA    NA    NA    NA    NA     NA         NA   0.737 0.00763
# 6     3 train loess            15    34    NA       NA    NA    NA    NA    NA     NA         NA   0.726 0.00729

train_selected_on_test <- best_methods %>%
  filter(type == "train") %>%
  select(
    fold,
    train_candidate_id = candidate_id,
    train_method = Method,
    train_span = span
  ) %>%
  left_join(
    method_scores %>%
      filter(type == "test") %>%
      select(
        fold,
        candidate_id,
        F1_train_selected_on_test = F1_mean
      ),
    by = c(
      "fold",
      "train_candidate_id" = "candidate_id"
    )
  ) %>%
  left_join(
    best_methods %>%
      filter(type == "test") %>%
      select(
        fold,
        test_candidate_id = candidate_id,
        test_method = Method,
        test_span = span,
        F1_test_oracle = F1_mean
      ),
    by = "fold"
  ) %>%
  mutate(
    generalization_regret =
      F1_test_oracle - F1_train_selected_on_test,
    
    relative_regret =
      generalization_regret / F1_test_oracle,
    
    span_difference =
      abs(train_span - test_span)
  )

train_selected_on_test

train_selected_on_test %>%
  summarise(
    mean_test_oracle_F1 =
      mean(F1_test_oracle),
    
    mean_train_selected_test_F1 =
      mean(F1_train_selected_on_test),
    
    mean_generalization_regret =
      mean(generalization_regret),
    
    max_generalization_regret =
      max(generalization_regret),
    
    mean_relative_regret =
      mean(relative_regret),
    
    mean_span_difference =
      mean(span_difference)
  )

# # A tibble: 1 × 6
# mean_test_oracle_F1 mean_train_selected_test_F1 mean_generalization_regret max_generalization_regret mean_relative_regret mean_span_difference
# <dbl>                       <dbl>                      <dbl>                     <dbl>                <dbl>                <dbl>
#   1               0.726                       0.725                   0.000886                   0.00219              0.00124                    2