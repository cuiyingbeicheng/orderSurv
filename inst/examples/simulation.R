# One validation sample per study, with 100 subjects and 30% target censoring.
# Run after installation with
# source(system.file("examples", "simulation.R", package = "orderSurv"))
# These examples illustrate the design. Model rankings and censoring
# fractions in a single sample may differ from the simulation averages.

library(survival)
library(orderSurv)

# Freeze all fits using continuous predictors in the full PBC cohort.
# The simulations use four predictors. The PBC application also uses edema.
training <- survival::pbc
training$death <- as.integer(training$status == 2L)
training$protime[is.na(training$protime)] <- median(training$protime, na.rm = TRUE)
m3 <- Surv(time, death) ~ age + log(albumin) + log(bili) + log(protime)
cox_models <- list(
  M1 = coxph(Surv(time, death) ~ age, data = training, model = TRUE),
  M2 = coxph(Surv(time, death) ~ age + albumin + bili + protime,
             data = training, model = TRUE),
  M3 = coxph(m3, data = training, model = TRUE)
)
# The scale argument in survreg is the reciprocal of the Weibull shape.
fit1 <- survreg(m3, data = training, dist = "exponential")
fit05 <- survreg(m3, data = training, dist = "weibull", scale = 2)
fit2 <- survreg(m3, data = training, dist = "weibull", scale = 0.5)

# Draw correlated normal profiles. Resample the whole row whenever a
# laboratory value is nonpositive, so all log transforms are defined.
draw_profiles <- function(n) {
  mu <- c(age = 50.76, albumin = 3.50, bili = 3.20, protime = 10.73)
  sigma <- matrix(c(109.61, -0.82,  0.13,  1.22,
                     -0.82,  0.18, -0.58, -0.09,
                      0.13, -0.58, 19.24,  1.41,
                      1.22, -0.09,  1.41,  1.04), 4, 4, byrow = TRUE)
  L <- chol(sigma)
  x <- matrix(NA_real_, n, 4, dimnames = list(NULL, names(mu)))
  rows <- seq_len(n)
  while (length(rows)) {
    z <- matrix(rnorm(length(rows) * 4), ncol = 4)
    x[rows, ] <- sweep(z %*% L, 2, mu, "+")
    rows <- which(x[, 2] <= 0 | x[, 3] <= 0 | x[, 4] <= 0)
  }
  as.data.frame(x)
}

draw_outcomes <- function(x, censor_rate, tau) {
  rate <- with(x, exp(-15.59 + 0.04 * age - 2.24 * log(albumin) +
                        0.75 * log(bili) + 3.10 * log(protime)))
  event <- rexp(nrow(x), rate)
  censor <- pmin(rexp(nrow(x), censor_rate), tau)
  x$time <- pmin(event, censor)
  x$death <- as.integer(event <= censor)
  x
}

n <- 100L
tau <- 4000
set.seed(20261215)

# S1. Keep the exponential model's fitted mean for three Weibull shapes.
# For the other two predictions, use the mean from each separate fit.
rate1 <- 7.65e-6
s1 <- draw_outcomes(draw_profiles(n), rate1, tau)
fitted_mean <- function(fit, x) {
  scale_days <- exp(predict(fit, newdata = x, type = "lp"))
  scale_days * gamma(1 + fit$scale)
}
mu <- fitted_mean(fit1, s1)
s1_scores <- list(
  W0.5 = weibull_scores(mu, 0.5, rate1, tau),
  W1 = weibull_scores(mu, 1, rate1, tau),
  W2 = weibull_scores(mu, 2, rate1, tau),
  W0.5_fit = weibull_scores(fitted_mean(fit05, s1), 0.5, rate1, tau),
  W2_fit = weibull_scores(fitted_mean(fit2, s1), 2, rate1, tau)
)
s1_results <- pair_bootstrap(s1_scores, s1$time, s1$death, B = 500, seed = 101,
                             tau = tau)
print(s1_results$summary)

# S2. Use two levels per predictor. The cutoffs and within-group medians
# came from an independent calibration sample of two million profiles.
# The censoring rate was calibrated for these binary predictors at day 4000.
bins <- rbind(
  age     = c(50.7576339512402, 43.6919132772419, 57.8103384180176),
  albumin = c(3.44821763699808, 3.16790084686487, 3.72735961764461),
  bili    = c(4.49915660372010, 2.37094613991462, 7.02316379335042),
  protime = c(10.8561093570144, 10.1855888237972, 11.5290675896735)
)
colnames(bins) <- c("cut", "low", "high")
rate2 <- 4.97283686002866e-5
set.seed(20261216)
x <- draw_profiles(n)
for (v in rownames(bins)) {
  x[[v]] <- ifelse(x[[v]] <= bins[v, "cut"], bins[v, "low"], bins[v, "high"])
}
# Use the same discretized values to generate outcomes and predict them.
s2 <- draw_outcomes(x, rate2, tau)
G <- function(t) exp(-rate2 * t)
s2_scores <- lapply(cox_models, cox_scores, newdata = s2, censoring = G, tau = tau)
s2_results <- pair_bootstrap(s2_scores, s2$time, s2$death, B = 500, seed = 102,
                             tau = tau)
print(s2_results$summary)
print(s2_results$contrasts)
