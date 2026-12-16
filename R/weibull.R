#' Pairwise ordering probabilities for Weibull predictions
#'
#' Compute the probability that subject \eqn{j} has an observed event before
#' subject \eqn{i} leaves follow-up, using fitted mean event times and a
#' common Weibull shape.
#'
#' @param mean_time Numeric vector of at least two finite positive fitted
#'   means, one per subject, in the order of the evaluation data.
#' @param shape Positive finite common Weibull shape. The default of 1 gives
#'   exponential event times.
#' @param censor_rate Nonnegative finite rate of independent exponential
#'   censoring for each subject, in reciprocal time units. Zero disables
#'   random censoring.
#' @param tau Positive administrative follow-up limit in the same units as
#'   \code{mean_time}. Only events strictly before this limit count.
#'   Use \code{Inf} for unlimited follow-up.
#'
#' @details For mean \eqn{\mu_i} and shape \eqn{k}, the Weibull scale is
#'   \eqn{\mu_i / \Gamma(1 + 1/k)}. For a Weibull fit from
#'   \code{\link[survival]{survreg}}, use \code{k <- 1 / fit$scale} and
#'   multiply the predicted response by \code{gamma(1 + 1/k)} to obtain
#'   the fitted mean. Holding the means fixed and changing the shape
#'   preserves the ranking by mean survival time.
#'   With censoring rate \eqn{c}, entry \eqn{(i,j)} is
#'   \deqn{S_{ij} = \int_0^\tau (1-F_i(t)) \exp(-2ct) \, dF_j(t).}
#'   Both subjects must remain uncensored until the event. Thus
#'   \eqn{S_{ij} + S_{ji}} can be less than one under censoring.
#'   The computation uses closed forms for exponential events or zero
#'   random censoring and Gauss-Legendre quadrature otherwise.
#'
#' @return A square numeric matrix with \code{NA} on the diagonal. Names of
#'   \code{mean_time}, when present, label both dimensions.
#' @seealso \code{\link{pair_metrics}}, \code{\link{pair_bootstrap}},
#'   \code{\link{cox_scores}}
#' @examples
#' mu <- c(A = 1000, B = 2000, C = 1500)
#' weibull_scores(mu)
#' weibull_scores(mu, shape = 2, censor_rate = 0.0003, tau = 4000)
#' @export
weibull_scores <- function(mean_time, shape = 1, censor_rate = 0, tau = Inf) {
  if (!is.numeric(mean_time) || !is.null(dim(mean_time)) ||
      length(mean_time) < 2L || any(!is.finite(mean_time)) || any(mean_time <= 0)) {
    stop("mean_time must be a vector of at least two finite positive numbers.",
         call. = FALSE)
  }
  scalar <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) == 1L
  if (!scalar(shape) || !is.finite(shape) || shape <= 0) {
    stop("shape must be a finite positive number.", call. = FALSE)
  }
  if (!scalar(censor_rate) || !is.finite(censor_rate) || censor_rate < 0) {
    stop("censor_rate must be a finite nonnegative number.", call. = FALSE)
  }
  if (!scalar(tau) || is.na(tau) || tau <= 0) {
    stop("tau must be a positive number or Inf.", call. = FALSE)
  }

  n <- length(mean_time)
  ids <- names(mean_time)
  score <- matrix(NA_real_, n, n)
  if (!is.null(ids)) dimnames(score) <- list(ids, ids)
  ij <- which(lower.tri(score), arr.ind = TRUE)
  log_mu <- log(as.numeric(mean_time))
  left <- log_mu[ij[, 1L]]
  right <- log_mu[ij[, 2L]]

  # Write the cumulative event hazard as a_i t^k. Among first events,
  # j's share is a_j / (a_i + a_j), independent of the first event time.
  log_ratio <- shape * (left - right)
  log_A <- shape * (lgamma(1 + 1 / shape) - pmin(left, right)) +
    log1p(exp(-abs(log_ratio)))
  if (any(!is.finite(log_A))) {
    stop("shape or mean_time exceeds numeric range.", call. = FALSE)
  }
  first <- .weibull_first_event(log_A, shape, censor_rate, tau)
  score[ij] <- stats::plogis(log_ratio) * first
  score[ij[, 2:1, drop = FALSE]] <- stats::plogis(-log_ratio) * first
  score
}

# Probability of an event before either subject is censored.
# A = a_i + a_j and B = 2 * censor_rate.
.weibull_first_event <- function(log_A, k, censor_rate, tau) {
  if (censor_rate == 0) {
    return(-expm1(-exp(log_A + k * log(tau))))
  }
  log_B <- log(2) + log(censor_rate)
  if (k == 1) {
    log_total <- pmax(log_A, log_B) + log1p(exp(-abs(log_A - log_B)))
    return(stats::plogis(log_A - log_B) * -expm1(-exp(log_total + log(tau))))
  }

  # Stop at u when either cumulative hazard reaches 40, or at tau.
  # This discards probability at most exp(-40). Set a = A u^k, b = B u
  # and x = (t/u)^k to integrate a exp(-a x - b x^(1/k)) on [0, 1].
  limit <- log(40)
  log_u <- pmin(log(tau), (limit - log_A) / k, limit - log_B)
  a <- exp(pmin(limit, log_A + k * pmin(log(tau), limit - log_B)))
  b <- exp(pmin(limit, log_B + log_u))
  if (k == 0.5 || k == 2) {
    # x = y^p gives a quadratic exponent for both study shapes.
    rule <- .weibull_quadrature$short
    p <- max(1, k)
    x <- rule$node^p
    x_root <- rule$node^(p / k)
    w <- rule$weight * p * rule$node^(p - 1)
    remainder <- 0
  } else {
    # x = exp(-s y) resolves the endpoint for other shapes. For y > 1,
    # x or x^(1/k) is negligible, so integrate the event term alone.
    rule <- .weibull_quadrature$long
    s <- 40 * min(1, k)
    x <- exp(-s * rule$node)
    x_root <- exp(-(s / k) * rule$node)
    w <- rule$weight * s * x
    remainder <- -expm1(-a * exp(-s))
  }
  total <- numeric(length(a))
  for (r in seq_along(x)) {
    total <- total + w[r] * exp(-a * x[r] - b * x_root[r])
  }
  pmin(1, a * total + remainder)
}

# Gauss-Legendre nodes and weights on [0, 1] via the Jacobi matrix.
.weibull_quadrature <- local({
  rule <- function(n) {
    i <- seq_len(n - 1L)
    J <- matrix(0, n, n)
    J[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
    e <- eigen(J + t(J), symmetric = TRUE)
    list(node = (e$values + 1) / 2, weight = e$vectors[1L, ]^2)
  }
  list(short = rule(32L), long = rule(96L))
})
