setwd("~/Projects/Sigma_state_space/")


sampling.rate <- 128
epoch.length <- 1

for (mouse in c("M24408", "M24355", "M24356", "M24410", "M24349")) {
  
  d <- read.csv(paste0("data/original/eegloc_", mouse, ".csv"))
  eeg <- d$uV
  eeg.matrix <- matrix(eeg, ncol = sampling.rate * 10, byrow = T)
  
  a <- read.table(paste0("data/original/label_", mouse, ".txt"), sep =",")
  label <- unlist(a[seq(4, length(a), 7)])
  names(label) <- NULL
  
  out_lsit <- list(EEG = eeg.matrix, Label = label)
  
  saveRDS(out_lsit, paste0("data/original/", mouse, ".rds"))
}


d <- read.csv("data/original/M27901_to_4.csv")

for (mouse in c("M27901", "M27902", "M27903", "M27904")) {
  
  eeg <- d[[mouse]]
  eeg.matrix <- matrix(eeg, ncol = sampling.rate * 10, byrow = T)
  
  label <- read.table(paste0("data/original/", mouse, "_cFFT.txt"), sep =",", colClasses = c("NULL", NA), header = T)[[1]]
  
  out_lsit <- list(EEG = eeg.matrix, Label = label)
  
  saveRDS(out_lsit, paste0("data/original/", mouse, ".rds"))
}


