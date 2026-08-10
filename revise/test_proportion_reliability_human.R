d_c <- read.csv("data/figure/s1_6_mean_count_within_epoch.csv")
g1 <- ggplot(subset(d_c, Type == "Observed"), aes(Time_bin, Ratio * Baseline_mean)) +
  geom_line() + facet_grid(~Phase)

d_d <- read.csv("data/figure/s1_6_mean_duration_within_epoch.csv")
g2 <- ggplot(subset(d_d, Type == "Observed"), aes(Time_bin, Ratio * Baseline_mean)) +
  geom_line() + facet_grid(~Phase)

g1 / g2

g1 <- ggplot(d_c, aes(Time_bin, Ratio * Baseline_mean, color = Type)) +
  geom_line() + facet_grid(~Phase)

d_d <- read.csv("data/figure/s1_6_mean_duration_within_epoch.csv")
g2 <- ggplot(d_d, aes(Time_bin, Ratio * Baseline_mean, color = Type)) +
  geom_line() + facet_grid(~Phase)

g1 / g2
