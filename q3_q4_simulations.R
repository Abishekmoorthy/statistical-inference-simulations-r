# MS6051 Statistical Inference - Questions 3 and 4 (Eswaramoorthy Abishek)
# Each question resets the seed, so the results match the report.

SEEDNUMBER <- 48691094
R <- 1000                           # number of simulation replicates
dir.create("figures", showWarnings = FALSE)   # plots are saved here


########################## Question 3 ##########################

# (i) choose xmax
set.seed(SEEDNUMBER)
xmax <- sample(2:15, size = 1)
xmax

# log-likelihood for f(x) = theta * x^(theta - 1) / xmax^theta
loglik <- function(theta, x) {
  n <- length(x)
  n * log(theta) - n * theta * log(xmax) + (theta - 1) * sum(log(x))
}

# (iii) simulate by inversion: F(x) = (x / xmax)^theta, so X = xmax * U^(1/theta)
# one plot per value of theta, saved separately
for (theta in c(0.5, 1, 2, 5)) {
  set.seed(SEEDNUMBER)
  x <- xmax * runif(5000)^(1 / theta)
  png(paste0("figures/hist_plot_theta_", theta, ".png"), width = 900, height = 700, res = 150)
  par(family = "serif", las = 1)
  hist(x, breaks = 30, col = "lightblue", main = "", xlab = "x", ylab = "Frequency")
  abline(v = theta * xmax / (theta + 1), col = "red", lwd = 2)   # E(X)
  dev.off()
}

# (iv) one sample of size 100 with theta = 1
set.seed(SEEDNUMBER)
x100 <- xmax * runif(100)^(1 / 1)
100 / sum(log(xmax / x100))              # MLE
mean(x100) / (xmax - mean(x100))         # MoM

# (v) two more samples
set.seed(SEEDNUMBER)
x10 <- xmax * runif(10)^(1 / 1)
set.seed(SEEDNUMBER)
x1000 <- xmax * runif(1000)^(1 / 1)

# minus the log-likelihood, for nlm
negloglik <- function(theta, x) {
  if (theta <= 0) return(1e10)
  -loglik(theta, x)
}

# (v), (vi) and (vii) for each sample: plot, Wilks interval, nlm and Wald interval
samples <- list(x10, x100, x1000)
xlimits <- list(c(0.2, 3), c(0.6, 1.5), c(0.88, 1.13))
d <- qchisq(0.95, df = 1)

png("figures/q3-loglik.png", width = 1600, height = 560, res = 150)
par(mfrow = c(1, 3))
for (k in 1:3) {
  x <- samples[[k]]
  n <- length(x)
  mle <- n / sum(log(xmax / x))
  mom <- mean(x) / (xmax - mean(x))

  theta_grid <- seq(xlimits[[k]][1], xlimits[[k]][2], length.out = 500)
  top <- loglik(mle, x)
  plot(theta_grid, loglik(theta_grid, x), type = "l", lwd = 2,
       ylim = c(top - 4, top + 0.3), xlab = "theta", ylab = "log-likelihood",
       main = paste("n =", n))
  abline(v = mle, col = "red")
  abline(v = mom, col = "blue", lty = 3, lwd = 2)
  abline(v = 1, col = "grey")

  # Wilks interval: where the log-likelihood is d/2 below its maximum
  cutoff <- top - d / 2
  abline(h = cutoff, col = "darkgreen")
  g <- function(t) loglik(t, x) - cutoff
  wilks_lower <- uniroot(g, c(0.001, mle), tol = 1e-8)$root
  wilks_upper <- uniroot(g, c(mle, 10), tol = 1e-8)$root
  segments(c(wilks_lower, wilks_upper), top - 10, c(wilks_lower, wilks_upper),
           cutoff, col = "darkgreen", lty = 2)
  legend("bottom", c("MLE", "MoM", "true theta", "Wilks"), bty = "n",
         col = c("red", "blue", "grey", "darkgreen"), lty = c(1, 3, 1, 2))

  # Wald interval using nlm (the hessian is the observed information)
  fit <- nlm(negloglik, p = mom, x = x, hessian = TRUE)
  se <- 1 / sqrt(fit$hessian[1, 1])
  cat("n =", n, " MLE =", mle, " nlm =", fit$estimate, " MoM =", mom, "\n")
  cat("   Wilks: (", wilks_lower, ",", wilks_upper, ")",
      "  Wald: (", fit$estimate - 1.96 * se, ",", fit$estimate + 1.96 * se, ")\n")
}
dev.off()

# (viii) repeat 1000 times at each sample size
q3_cover <- c()
png("figures/q3-boxplots.png", width = 1600, height = 560, res = 150)
par(mfrow = c(1, 3))
for (n in c(10, 100, 1000)) {
  mle_sim <- numeric(R)
  mom_sim <- numeric(R)
  covered <- 0
  width <- numeric(R)

  set.seed(SEEDNUMBER)
  for (i in 1:R) {
    x <- xmax * runif(n)^(1 / 1)
    fit <- nlm(negloglik, p = mean(x) / (xmax - mean(x)), x = x, hessian = TRUE)
    se <- 1 / sqrt(fit$hessian[1, 1])
    lower <- fit$estimate - 1.96 * se
    upper <- fit$estimate + 1.96 * se
    mle_sim[i] <- fit$estimate
    mom_sim[i] <- mean(x) / (xmax - mean(x))
    if (lower <= 1 & upper >= 1) covered <- covered + 1
    width[i] <- upper - lower
  }

  cat("n =", n, "\n")
  cat("   MLE: bias =", mean(mle_sim) - 1, " var =", var(mle_sim),
      " MSE =", mean((mle_sim - 1)^2), "\n")
  cat("   MoM: bias =", mean(mom_sim) - 1, " var =", var(mom_sim),
      " MSE =", mean((mom_sim - 1)^2), "\n")
  cat("   Wald coverage =", covered / R, " mean width =", mean(width), "\n")
  q3_cover <- c(q3_cover, covered / R)

  boxplot(mle_sim, mom_sim, names = c("MLE", "MoM"), main = paste("n =", n))
  abline(h = 1, col = "red", lwd = 2)
}
dev.off()


########################## Question 4 ##########################

B <- 1000

# (ii) one sample, bootstrap the median 1000 times
set.seed(SEEDNUMBER)
x <- rexp(100, rate = 1)
boot_medians <- numeric(B)
for (b in 1:B) {
  boot_medians[b] <- median(sample(x, size = 100, replace = TRUE))
}
median(x)
quantile(boot_medians, c(0.025, 0.975))

# (iii), (iv) and (v) check both intervals over 1000 samples
true_median <- log(2)     # lambda = 1
q4_cover <- c()

for (n in c(10, 50, 100)) {
  boot_cover <- 0; boot_width <- numeric(R); boot_low <- 0; boot_high <- 0
  wald_cover <- 0; wald_width <- numeric(R); wald_low <- 0; wald_high <- 0

  set.seed(SEEDNUMBER)
  for (i in 1:R) {
    x <- rexp(n, rate = 1)

    # bootstrap interval
    boot_medians <- numeric(B)
    for (b in 1:B) {
      boot_medians[b] <- median(sample(x, size = n, replace = TRUE))
    }
    ci <- quantile(boot_medians, c(0.025, 0.975))
    if (ci[1] <= true_median & ci[2] >= true_median) boot_cover <- boot_cover + 1
    if (ci[2] < true_median) boot_low <- boot_low + 1
    if (ci[1] > true_median) boot_high <- boot_high + 1
    boot_width[i] <- ci[2] - ci[1]

    # Wald interval for lambda, then turned into an interval for the median
    lambda_hat <- 1 / mean(x)
    lambda_lower <- lambda_hat - 1.96 * lambda_hat / sqrt(n)
    lambda_upper <- lambda_hat + 1.96 * lambda_hat / sqrt(n)
    m_lower <- log(2) / lambda_upper
    m_upper <- log(2) / lambda_lower
    if (m_lower <= true_median & m_upper >= true_median) wald_cover <- wald_cover + 1
    if (m_upper < true_median) wald_low <- wald_low + 1
    if (m_lower > true_median) wald_high <- wald_high + 1
    wald_width[i] <- m_upper - m_lower
  }

  cat("n =", n, "\n")
  cat("   Bootstrap: coverage =", boot_cover / R, " mean width =", mean(boot_width),
      " too low =", boot_low / R, " too high =", boot_high / R, "\n")
  cat("   Wald:      coverage =", wald_cover / R, " mean width =", mean(wald_width),
      " too low =", wald_low / R, " too high =", wald_high / R, "\n")
  q4_cover <- c(q4_cover, wald_cover / R)
}


########################## Further investigation ##########################

# Extra 1: exact coverage of the Wald interval, for Q3 and Q4 together.
# In Q3, log(xmax / X) has an Exponential(theta) distribution, and in Q4 the
# data are Exponential(lambda). So in both questions the estimate is n / G,
# where G has a Gamma(n) distribution, and the Wald interval is
# estimate * (1 -/+ 1.96 / sqrt(n)). It contains the true value exactly when
# n * (1 - 1.96 / sqrt(n)) <= G <= n * (1 + 1.96 / sqrt(n)), with G ~ Gamma(n, 1).
n_grid <- 5:1000
k <- 1.96 / sqrt(n_grid)
exact_cover <- pgamma(n_grid * (1 + k), shape = n_grid) -
               pgamma(n_grid * (1 - k), shape = n_grid)
exact_cover[n_grid %in% c(10, 50, 100, 1000)]

png("figures/q3q4-coverage.png", width = 1300, height = 750, res = 150)
par(mfrow = c(1, 1))
plot(n_grid, exact_cover, type = "l", log = "x", lwd = 2, ylim = c(0.93, 0.97),
     xlab = "Sample size n", ylab = "Coverage",
     main = "Coverage of the 95% Wald interval")
abline(h = 0.95, lty = 2)
mc_se <- sqrt(0.95 * 0.05 / R)                  # Monte Carlo standard error
abline(h = 0.95 + c(-2, 2) * mc_se, lty = 3, col = "grey")
points(c(10, 100, 1000), q3_cover, pch = 19, col = "red")
points(c(10, 50, 100), q4_cover, pch = 17, col = "blue")
legend("topright", c("Exact (Gamma)", "Q3 simulation", "Q4 simulation",
                     "+/- 2 Monte Carlo s.e."), bty = "n",
       lty = c(1, NA, NA, 3), pch = c(NA, 19, 17, NA),
       col = c("black", "red", "blue", "grey"))
dev.off()

# Extra 2: the first 50 intervals for the median at n = 10.
# Same seed as the Q4 loop, so these are the first 50 of its 1000 samples.
boot_l <- numeric(50); boot_u <- numeric(50)
wald_l <- numeric(50); wald_u <- numeric(50)
boot_medians <- numeric(B)
set.seed(SEEDNUMBER)
for (i in 1:50) {
  x <- rexp(10, rate = 1)
  for (b in 1:B) {
    boot_medians[b] <- median(sample(x, size = 10, replace = TRUE))
  }
  ci <- quantile(boot_medians, c(0.025, 0.975))
  boot_l[i] <- ci[1]
  boot_u[i] <- ci[2]
  lambda_hat <- 1 / mean(x)
  wald_l[i] <- log(2) / (lambda_hat * (1 + 1.96 / sqrt(10)))
  wald_u[i] <- log(2) / (lambda_hat * (1 - 1.96 / sqrt(10)))
}

png("figures/q4-ladder.png", width = 1600, height = 750, res = 150)
par(mfrow = c(1, 2))
xr <- range(boot_l, boot_u, wald_l, wald_u)
boot_miss <- boot_l > log(2) | boot_u < log(2)
plot(NA, xlim = xr, ylim = c(1, 50), xlab = "Interval for the median",
     ylab = "Sample", main = "Bootstrap, n = 10")
segments(boot_l, 1:50, boot_u, 1:50, lwd = 2,
         col = ifelse(boot_miss, "red", "grey40"))
abline(v = log(2), col = "blue", lwd = 2)

wald_miss <- wald_l > log(2) | wald_u < log(2)
plot(NA, xlim = xr, ylim = c(1, 50), xlab = "Interval for the median",
     ylab = "Sample", main = "Wald, n = 10")
segments(wald_l, 1:50, wald_u, 1:50, lwd = 2,
         col = ifelse(wald_miss, "red", "grey40"))
abline(v = log(2), col = "blue", lwd = 2)
dev.off()
sum(boot_miss)
sum(wald_miss)
