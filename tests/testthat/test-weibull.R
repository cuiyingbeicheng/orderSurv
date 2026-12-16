test_that("uncensored scores use the event of the column subject first", {
  mu <- c(long = 4, short = 1)
  s <- weibull_scores(mu)
  expect_identical(dimnames(s), list(names(mu), names(mu)))
  expect_identical(unname(diag(s)), c(NA_real_, NA_real_))
  expect_equal(s["long", "short"], 0.8)
  expect_equal(s["short", "long"], 0.2)
  for (k in c(0.5, 1.3, 2)) {
    z <- weibull_scores(c(4, 1), shape = k)
    expect_null(dimnames(z))
    expect_equal(z[1, 2], 4^k / (4^k + 1))
    expect_equal(z[1, 2] + z[2, 1], 1)
  }
})

test_that("administrative follow-up and both censoring hazards are included", {
  mu <- c(1.5, 4)
  rate <- 0.2
  total <- sum(1 / mu) + 2 * rate
  for (tau in c(1e-12, 3, Inf)) {
    z <- weibull_scores(mu, censor_rate = rate, tau = tau)
    truth <- (-expm1(-tau * total)) / (total * mu[2])
    expect_equal(z[1, 2] / truth, 1, tolerance = 1e-12)
  }
  for (k in c(0.5, 1, 2)) {
    z <- weibull_scores(mu, shape = k, tau = 2.5)
    scales <- mu / gamma(1 + 1 / k)
    survival <- stats::pweibull(2.5, k, scales, lower.tail = FALSE)
    expect_equal(z[1, 2] + z[2, 1], 1 - prod(survival))
  }
})

test_that("quadrature agrees with direct integration in event time", {
  mu <- c(1.2, 3.1, 2.8)
  rate <- 0.13
  for (k in c(0.5, 0.77, 1, 1.42, 2, 3.1)) {
    scale <- mu / gamma(1 + 1 / k)
    for (tau in c(4, Inf)) {
      z <- weibull_scores(mu, k, rate, tau)
      direct <- function(i, j) {
        integrand <- function(t) {
          stats::pweibull(t, k, scale[i], lower.tail = FALSE) *
            exp(-2 * rate * t) * stats::dweibull(t, k, scale[j])
        }
        stats::integrate(integrand, 0, tau, rel.tol = 1e-11)$value
      }
      expect_equal(z[1, 2], direct(1, 2), tolerance = 1e-9)
      expect_equal(z[3, 1], direct(3, 1), tolerance = 1e-9)
    }
  }
})

test_that("equal means give exact score ties and reordering preserves scores", {
  mu <- c(a = 100, b = 100, c = 1000, d = 20)
  perm <- c(3, 4, 2, 1)
  for (k in c(0.5, 1, 2, 3.5)) {
    z <- weibull_scores(mu, k, 0.000307, 4000)
    expect_identical(z[1, 2], z[2, 1])
    expect_identical(z[1, 3], z[2, 3])
    expect_identical(z[3, 1], z[3, 2])
    expect_identical(weibull_scores(mu[perm], k, 0.000307, 4000), z[perm, perm])
    expect_true(all(z + t(z) < 1, na.rm = TRUE))
  }
})

test_that("Weibull inputs are checked before scoring", {
  mu <- c(2, 3)
  for (x in list(2, c(1, NA), c(Inf, 1), c(0, 1), c(-1, 3), "2", matrix(mu))) {
    expect_error(weibull_scores(x), "mean_time")
  }
  for (x in list(-1, NA_real_, c(1, 2), "2", NULL, NaN)) {
    expect_error(weibull_scores(mu, shape = x), "shape")
    expect_error(weibull_scores(mu, censor_rate = x), "censor_rate")
    expect_error(weibull_scores(mu, tau = x), "tau")
  }
  expect_error(weibull_scores(mu, shape = 0), "shape")
  expect_error(weibull_scores(mu, shape = Inf), "shape")
  expect_error(weibull_scores(mu, censor_rate = Inf), "censor_rate")
  expect_error(weibull_scores(mu, tau = 0), "tau")
})
