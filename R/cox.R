#' Estimate the censoring survival function
#'
#' Fit a reverse Kaplan-Meier curve on training observations. The returned
#' function can be passed directly to \code{\link{cox_scores}}.
#'
#' @param time Nonnegative, finite observed follow-up times.
#' @param status Event indicators, with 1 for an observed event and 0 for
#'   censoring. Logical values are also accepted.
#'
#' @details The reverse Kaplan-Meier estimator treats censoring as the event.
#'   At each distinct time the risk set includes all subjects still under
#'   observation immediately before that time. The estimated probability
#'   \eqn{G_C(t) = P(C > t)} includes the drop at \eqn{t}. This common curve
#'   assumes independent censoring with the same distribution across subjects.
#'   As with any Kaplan-Meier curve, the last value is carried forward beyond
#'   the final observation. Restrict evaluation to a supported follow-up window.
#'
#' @return A right-continuous step function accepting a numeric vector of times.
#' @examples
#' G <- km_censoring(c(1, 2, 3, 4), c(1, 0, 1, 0))
#' G(c(0, 1, 2, 3, 4))
#' @export
km_censoring <- function(time, status) {
  status <- .check_time(time, status)
  if (any(time < 0)) {
    stop("Censoring estimation requires nonnegative times.", call. = FALSE)
  }
  grid <- sort(unique(time))
  index <- match(time, grid)
  at_risk <- rev(cumsum(rev(tabulate(index, nbins = length(grid)))))
  censored <- tabulate(index[status == 0], nbins = length(grid))
  stats::stepfun(grid, c(1, cumprod(1 - censored / at_risk)))
}

#' Compute pairwise ordering probabilities from survival curves
#'
#' Convert subject-specific event-time survival probabilities on a common
#' grid of jump times into scores for ordered pairs.
#'
#' @param survival Numeric matrix with one row per subject and one column per
#'   strictly increasing grid time. Entries give \eqn{P(Y_i > t)} after the
#'   jump at each time. Rows must be nonincreasing and lie in \eqn{[0, 1]}.
#' @param censoring Optional censoring survival probabilities on the same grid.
#'   Supply a common vector of length \code{ncol(survival)} or a matrix with
#'   one curve per subject, in the same order as \code{survival}. The default
#'   assumes no censoring during the supplied time window.
#'
#' @details Write \eqn{U_i(t)} and \eqn{G_i(t)} for event and censoring
#'   survival probabilities. The score in row \eqn{i}, column \eqn{j} is
#'   \deqn{\sum_h U_i(t_h) [U_j(t_{h-1}) - U_j(t_h)] G_i(t_h) G_j(t_h),}
#'   with initial survival one. This is a strict ordering with subject
#'   \eqn{j} failing first. The censoring factors assume conditional independent
#'   censoring and no coincident event and censoring masses. The calculation
#'   leaves out equal event times and any remaining mass after the final
#'   grid time, so reverse scores need not sum to one.
#'
#'   Include all jumps before the desired horizon. For continuous curves,
#'   the calculation is a step-function approximation that depends on the
#'   grid resolution.
#'
#' @return A square score matrix with subject names on both axes when supplied.
#'   Self-comparisons on the diagonal are \code{NA}.
#' @examples
#' U <- rbind(A = c(0.9, 0.5), B = c(0.6, 0.2), C = c(0.9, 0.5))
#' survival_scores(U)
#' survival_scores(U, censoring = c(1, 0.8))
#' @export
survival_scores <- function(survival, censoring = NULL) {
  if (!is.matrix(survival) || nrow(survival) < 2L || ncol(survival) < 1L) {
    stop("Supply a survival matrix with at least two rows and one column.",
         call. = FALSE)
  }
  .check_curves(survival, "survival")
  mass <- cbind(1, survival[, -ncol(survival), drop = FALSE]) - survival
  .step_scores(survival, mass, censoring)
}

#' Compute pairwise ordering probabilities from a fitted Cox model
#'
#' Use the fitted baseline cumulative hazard and each subject's linear
#' predictor to compute the ordered-pair scores in \code{\link{survival_scores}}.
#'
#' @param fit An unstratified, right-censored \code{\link[survival]{coxph}}
#'   fit with fixed covariates. Fit with \code{model = TRUE} to retain the
#'   training data needed to reconstruct the baseline hazard. Offsets,
#'   penalized terms and time-dependent effects are unsupported.
#' @param newdata A data frame with at least two subjects and the covariates
#'   required by \code{fit}. Each row represents one subject.
#' @param censoring Either \code{NULL} for no censoring before \code{tau}, or a
#'   function accepting the increasing vector of baseline jump times before
#'   \code{tau}. It must return a common vector of survival probabilities
#'   (as from \code{\link{km_censoring}}) or a matrix with one row per subject
#'   in \code{newdata} order and one column per jump time.
#' @param tau Positive follow-up horizon, possibly infinite. Only event times
#'   strictly below \code{tau} contribute.
#'
#' @details The fitted survival curve is
#'   \eqn{U_i(t) = \exp[-H_0(t) \exp(\eta_i)]}, where the baseline cumulative
#'   hazard and linear predictor both use the training sample as reference.
#'   With an estimated censoring curve the resulting scores depend jointly on
#'   the event-time model and the censoring estimate. Use independent training
#'   data for both when inference treats the scores as fixed.
#'
#' @return A square score matrix in \code{newdata} order with \code{NA} on
#'   the diagonal. Entry \eqn{(i,j)} scores the event that subject \eqn{j}
#'   has an observed failure before subject \eqn{i}'s follow-up ends and
#'   before \code{tau}.
#' @examples
#' train <- survival::pbc[1:300, ]
#' test <- survival::pbc[301:305, ]
#' fit <- survival::coxph(survival::Surv(time, status == 2) ~ age + log(bili),
#'                        data = train, model = TRUE)
#' G <- km_censoring(train$time, train$status == 2)
#' cox_scores(fit, test, censoring = G, tau = 4000)
#' @export
cox_scores <- function(fit, newdata, censoring = NULL, tau = Inf) {
  if (!inherits(fit, "coxph") || inherits(fit, c("coxphms", "coxph.penal")) ||
      length(fit$strata) || length(attr(fit$terms, "offset")) ||
      length(unlist(attr(fit$terms, "specials"))) > 0L) {
    stop("Use an unstratified coxph model with fixed covariates and no offset.",
         call. = FALSE)
  }
  response <- fit$y
  if (is.null(response)) {
    response <- stats::model.response(stats::model.frame(fit))
  }
  if (!identical(attr(response, "type"), "right")) {
    stop("Only right-censored Cox models are supported.", call. = FALSE)
  }
  if (any(!is.finite(stats::coef(fit)))) {
    stop("All fitted Cox coefficients must be finite.", call. = FALSE)
  }
  if (!is.data.frame(newdata) || nrow(newdata) < 2L) {
    stop("newdata must be a data frame with at least two rows.", call. = FALSE)
  }
  if (!is.numeric(tau) || !is.null(dim(tau)) || length(tau) != 1L ||
      is.na(tau) || tau <= 0) {
    stop("tau must be a positive number or Inf.", call. = FALSE)
  }
  if (!is.null(censoring) && !is.function(censoring)) {
    stop("censoring must be NULL or a function of time.", call. = FALSE)
  }
  lp <- stats::predict(fit, newdata = newdata, type = "lp",
                       reference = "sample", na.action = stats::na.pass)
  if (length(lp) != nrow(newdata) || any(!is.finite(lp))) {
    stop("Each row of newdata must yield a finite linear predictor.",
         call. = FALSE)
  }
  baseline <- survival::basehaz(fit, centered = TRUE)
  jumps <- diff(c(0, baseline$hazard))
  if (any(!is.finite(jumps)) || any(jumps < 0)) {
    stop("The fitted cumulative hazard must be finite and nondecreasing.",
         call. = FALSE)
  }
  keep <- jumps > 0 & baseline$time < tau
  id <- rownames(newdata)
  if (!any(keep)) {
    scores <- matrix(0, length(id), length(id), dimnames = list(id, id))
    diag(scores) <- NA_real_
    return(scores)
  }
  G <- NULL
  if (!is.null(censoring)) {
    G <- censoring(baseline$time[keep])
    if (is.null(G)) {
      stop("censoring must return survival probabilities.", call. = FALSE)
    }
  }

  # With common censoring, score each distinct predictor only once. Expansion
  # before removing self-comparisons keeps identical profiles exactly tied.
  index <- NULL
  if (is.null(dim(G)) && anyDuplicated(lp)) {
    index <- match(lp, unique(lp))
    lp <- unique(lp)
  }

  # Working on the log scale avoids multiplying a zero hazard by Inf.
  # Using expm1 preserves small jumps that a difference of curves can lose.
  cumulative <- baseline$hazard[keep]
  previous <- c(0, cumulative[-length(cumulative)])
  hazard <- function(h) exp(outer(as.numeric(lp), log(h), "+"))
  U <- exp(-hazard(cumulative))
  if (is.null(index)) rownames(U) <- id
  mass <- exp(-hazard(previous)) * (-expm1(-hazard(jumps[keep])))
  .step_scores(U, mass, G, index, id)
}

.check_curves <- function(x, label) {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0 | x > 1) ||
      (ncol(x) > 1L && any(x[, -1L] > x[, -ncol(x)]))) {
    stop(label, " must contain nonincreasing survival probabilities in [0, 1].",
         call. = FALSE)
  }
}

.step_scores <- function(U, mass, G, index = NULL, id = rownames(U)) {
  if (!is.null(G)) {
    if (is.numeric(G) && is.null(dim(G)) && length(G) == ncol(U)) {
      G <- matrix(G, nrow(U), ncol(U), byrow = TRUE)
    }
    if (!is.matrix(G) || !identical(dim(G), dim(U))) {
      stop("Supply one censoring probability per time or per subject and time.",
           call. = FALSE)
    }
    if ((!is.null(rownames(G)) && !is.null(rownames(U)) &&
         !identical(rownames(G), rownames(U))) ||
        (!is.null(colnames(G)) && !is.null(colnames(U)) &&
         !identical(colnames(G), colnames(U)))) {
      stop("Censoring rows and columns must match the survival grid.",
           call. = FALSE)
    }
    .check_curves(G, "censoring")
    U <- U * G
    mass <- mass * G
  }
  scores <- tcrossprod(U, mass)
  if (!is.null(index)) scores <- scores[index, index, drop = FALSE]
  if (!is.null(id)) dimnames(scores) <- list(id, id)
  scores[scores > 1] <- 1
  diag(scores) <- NA_real_
  scores
}
