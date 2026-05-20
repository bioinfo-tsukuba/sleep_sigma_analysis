library(dplyr)
library(purrr)
library(tibble)

setwd("~/Projects/Sigma_state_space/")
source(paste0("code/analysis/s0_functions.R"))
script_prefix <- paste(strsplit(basename(rstudioapi::getSourceEditorContext()$path), "_")[[1]][c(1,3)], collapse = "_")


NR_sigma <- read.csv("data/processed/s1_3_NR_sigma.csv")
NR_sigma <- do.call(rbind, 
                    lapply(split(NR_sigma, paste0(NR_sigma$data.ID, "_", NR_sigma$episode)),
                           function(x) {
                             signal <- scale(as.numeric(matrix(t(x[, 1:10]), ncol = 1)))[, 1]
                             cbind(matrix(signal, ncol = 10, byrow = T), x[, -1:-10])
                           }))
NR_sigma_smooth <- do.call(rbind, 
                           lapply(split(NR_sigma, paste0(NR_sigma$data.ID, "_", NR_sigma$episode)),
                                  function(x) {
                                    signal <- as.numeric(matrix(t(x[, 1:10]), ncol = 1))
                                    smooth <- my_butter(signal, low = 0.01, high = 0.03)
                                    phase <- hilbert_phase_custom(signal)
                                    phase_num <- match(phase, c("Rise", "Peak", "Fall", "Trough"))
                                    x$Phase <- sapply(1:nrow(x), function(i) paste(phase_num[((i-1)*10+1):(i*10)], collapse = ""))
                                    cbind(matrix(signal, ncol = 10, byrow = T), x[, -1:-10])
                                  }))
NR_sigma$Phase <- NR_sigma_smooth$Phase
write.csv(NR_sigma_smooth, paste0("data/processed/", script_prefix, "_smooth_sigma_and_predicted_phase.csv"))
