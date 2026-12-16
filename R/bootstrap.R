#' Bootstrap pairwise metrics and paired differences
#'
#' Draw one independent exponential weight with mean one per evaluation
#' subject per draw. The ordered pair (i,j) receives the product of its
#' two subject weights. Models and metrics share these weights, preserving
#' their dependence in paired comparisons.
#'
#' @param scores One score matrix as in [pair_metrics()] or a named list
#'   of such matrices for the same evaluation subjects in the same order.
#' @inheritParams pair_metrics
#' @param B Integer number of draws, at least two.
#' @param conf.level Confidence level strictly between zero and one.
#' @param seed Optional nonnegative integer seed. Supplying a seed leaves
#'   the caller's random number stream unchanged.
#' @param interval Use \code{"normal"} for normal approximations or
#'   \code{"percentile"} for equal-tailed empirical bootstrap quantiles.
#' @details
#' The bootstrap conditions on fixed scores, including any fitted censoring
#' model. Use an independent evaluation sample. Training uncertainty is
#' outside the scope of these intervals. Each draw re-estimates the reference
#' probability used for pseudo-R-squared.
#'
#' Standard errors are sample standard deviations of bootstrap draws.
#' By default, the AUROC and Brier intervals use a normal approximation on
#' the logit scale with a delta-method standard error. At a boundary of
#' zero or one their limits are missing. Intervals for pseudo-R-squared
#' and for paired differences use the original scale. Inference requires
#' a nondegenerate sampling distribution. Intervals with a zero standard
#' error are uninformative. With no positive outcomes, AUROC and
#' pseudo-R-squared are undefined.
#'
#' With \code{interval = "percentile"}, the interval uses the lower and
#' upper empirical quantiles of each metric or paired difference.
#'
#' @return An object of class \code{orderSurv_bootstrap} with
#'   \item{summary}{One row per model and metric, with the estimate,
#'     bootstrap standard error (\code{se}) and interval limits.}
#'   \item{contrasts}{Paired differences for each pair of models, later
#'     minus earlier in list order. Empty for a single model.}
#'   \item{estimates}{Point estimates from [pair_metrics()] by model.}
#'   \item{draws}{Numeric array with dimensions draw, metric and model.}
#'   \item{conf.level}{The confidence level used for intervals.}
#'   \item{disjoint}{Whether AUROC comparisons require distinct subjects.}
#'   \item{tau}{The administrative cutoff.}
#'   \item{interval}{The interval method.}
#' @examples
#' mu <- c(2, 4, 3, 5, 6, 5)
#' s <- list(exp = weibull_scores(mu), alt = weibull_scores(mu, shape = 2))
#' # Small B for illustration. Use more draws for inference.
#' result <- pair_bootstrap(s, c(1, 4, 2, 6, 3, 5), B = 25, seed = 14)
#' result$contrasts
#' @export
pair_bootstrap <- function(scores, time, status = NULL, B = 500,
                           conf.level = 0.95, seed = NULL, disjoint = FALSE,
                           tau = Inf, interval = c("normal", "percentile")) {
    interval <- match.arg(interval)
    idx <- .pair_index(time, status, disjoint, tau)
    if (is.matrix(scores)) scores <- list(model = scores)
    labs <- names(scores)
    if (!is.list(scores) || is.data.frame(scores) || !length(scores) ||
        is.null(labs) || anyNA(labs) || any(!nzchar(trimws(labs))) ||
        anyDuplicated(labs)) {
        stop("Supply a matrix or a list of matrices with unique model names.",
             call. = FALSE)
    }
    scalar <- function(x) is.numeric(x) && length(x) == 1L &&
        is.null(dim(x)) && is.finite(x)
    integer_ok <- function(x) scalar(x) && x == trunc(x) && x >= 0 &&
        x <= .Machine$integer.max
    if (!integer_ok(B) || B < 2) {
        stop("B must be an integer of at least 2.", call. = FALSE)
    }
    if (!scalar(conf.level) || conf.level <= 0 || conf.level >= 1) {
        stop("conf.level must be between 0 and 1.", call. = FALSE)
    }
    if (!is.null(seed) && !integer_ok(seed)) {
        stop("seed must be a nonnegative integer.", call. = FALSE)
    }
    # If time is unnamed, still catch conflicting model orders.
    for (s in scores) {
        if (is.null(idx$id) && is.matrix(s)) {
            idx$id <- if (!is.null(rownames(s))) rownames(s) else colnames(s)
        }
    }
    plans <- lapply(scores, .plan, idx = idx)
    estimates <- do.call(rbind, lapply(plans, .estimate, idx = idx))
    metrics <- c("auroc", "brier", "pr2")
    draws <- array(NA_real_, c(B, length(metrics), length(scores)),
                   dimnames = list(NULL, metrics, labs))
    draw_weights <- function() matrix(stats::rexp(as.double(B) * idx$n), nrow = idx$n)
    W <- if (is.null(seed)) draw_weights() else withr::with_seed(seed, draw_weights())
    p <- plans[[1L]]$p
    for (b in seq_len(B)) {
        w <- W[idx$i, b] * W[idx$j, b]
        total <- sum(w)
        p0 <- sum(w[p]) / total
        for (m in seq_along(plans)) {
            z <- plans[[m]]
            bs <- sum(w * z$loss) / total
            pr <- if (p0 > 0) 1 - bs / (p0 * (1 - p0)) else NA_real_
            draws[b, , m] <- c(.auc(z, w), bs, pr)
        }
    }

    critical <- stats::qnorm((1 - conf.level) / 2, lower.tail = FALSE)
    summarize <- function(id, est, sims, contrast = FALSE) {
        se <- apply(sims, 2L, stats::sd)
        limits <- cbind(est - critical * se, est + critical * se)
        if (interval == "percentile") {
            alpha <- (1 - conf.level) / 2
            limits <- t(apply(sims, 2L, function(v) {
                if (anyNA(v)) return(c(NA_real_, NA_real_))
                stats::quantile(v, c(alpha, 1 - alpha), names = FALSE)
            }))
        } else if (!contrast) {
            for (j in 1:2) {
                x <- est[j]
                limits[j, ] <- if (is.finite(x) && x > 0 && x < 1) {
                    stats::plogis(stats::qlogis(x) + c(-1, 1) *
                                      critical * se[j] / (x * (1 - x)))
                } else NA_real_
            }
        }
        data.frame(model = id, metric = metrics, estimate = est, se = se,
                   lower = limits[, 1L], upper = limits[, 2L], row.names = NULL)
    }
    tab <- do.call(rbind, lapply(seq_along(plans), function(m) {
        summarize(labs[m], estimates[m, metrics], draws[, , m])
    }))
    contrasts <- tab[0, ]
    for (m in seq_along(plans)) {
        for (j in seq_len(m - 1L)) {
            delta <- summarize(paste(labs[m], "-", labs[j]),
                               estimates[m, metrics] - estimates[j, metrics],
                               draws[, , m] - draws[, , j], contrast = TRUE)
            contrasts <- rbind(contrasts, delta)
        }
    }
    structure(list(summary = tab, contrasts = contrasts, estimates = estimates,
                   draws = draws, conf.level = conf.level, disjoint = disjoint,
                   tau = tau, interval = interval),
              class = "orderSurv_bootstrap")
}

#' @export
print.orderSurv_bootstrap <- function(x, ...) {
    cat("Subject-level bootstrap with", dim(x$draws)[1L], "draws and",
        paste0(100 * x$conf.level, "%"), x$interval, "confidence intervals\n")
    print(x$summary, ...)
    if (nrow(x$contrasts)) {
        cat("\nPaired differences\n")
        print(x$contrasts, ...)
    }
    invisible(x)
}
