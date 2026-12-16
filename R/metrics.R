#' Observed pairwise outcomes
#'
#' The entry in row i, column j is one if subject j has an observed event
#' strictly before the end of follow-up of subject i. It is zero otherwise.
#' Pairs tied in follow-up time contribute two zeros, even at a common
#' administrative cutoff. Censoring of j also gives a zero.
#'
#' @param time Numeric vector of observed times in evaluation sample order.
#' @param status Logical or numeric event indicators (one for an observed
#'   event, zero for censoring). Omit for fully observed outcomes.
#' @param tau Positive administrative cutoff in the same units as \code{time}.
#'   Times at or after the cutoff are tied there. Use the same cutoff as in
#'   the prediction step. The default keeps the supplied follow-up unchanged.
#' @return A square integer matrix with an NA diagonal. Both dimensions
#'   follow the order of the supplied subjects.
#' @examples
#' pair_labels(c(3, 2, 3), c(0, 1, 0))
#' @export
pair_labels <- function(time, status = NULL, tau = Inf) {
    status <- .check_time(time, status)
    if (!is.numeric(tau) || !is.null(dim(tau)) || length(tau) != 1L ||
        is.na(tau) || tau <= 0) {
        stop("tau must be a positive number or Inf.", call. = FALSE)
    }
    if (is.finite(tau)) time <- pmin(time, tau)
    y <- outer(as.numeric(time), as.numeric(time), ">") *
        rep(as.integer(status), each = length(time))
    diag(y) <- NA_integer_
    if (!is.null(names(time))) dimnames(y) <- list(names(time), names(time))
    y
}

.check_time <- function(time, status = NULL) {
    n <- length(time)
    if (!is.numeric(time) || !is.null(dim(time)) || n < 2L ||
        any(!is.finite(time))) {
        stop("Provide at least two finite numeric times.", call. = FALSE)
    }
    if (is.null(status)) return(rep.int(1L, n))
    if (!(is.numeric(status) || is.logical(status)) || !is.null(dim(status)) ||
        length(status) != n || !all(status %in% 0:1)) {
        stop("Supply one status per time, coded 0 or 1.", call. = FALSE)
    }
    if (!is.null(names(time)) && !is.null(names(status)) &&
        !identical(names(time), names(status))) {
        stop("Named time and status vectors must have the same order.", call. = FALSE)
    }
    as.integer(status)
}

#' Evaluate pairwise ordering probabilities
#'
#' Calculates AUROC with half credit for equal scores, the Brier score and a
#' Brier-based pseudo-R-squared. Each evaluates the probability of the binary
#' outcome in [pair_labels()]. Different predictive distributions can induce
#' the same probabilities.
#'
#' @param scores Numeric square matrix. Element \eqn{S_{ij}} predicts that j
#'   has an observed event before i's follow-up ends. Off-diagonal entries
#'   must be finite probabilities. The diagonal is ignored. Both dimensions
#'   must follow the order of \code{time}.
#' @inheritParams pair_labels
#' @param disjoint If \code{TRUE}, require four distinct subjects in each
#'   AUROC comparison. The default allows the two ordered pairs to share
#'   subjects, as in the numerical studies. Within each pair the subjects
#'   are always distinct. The Brier score uses every ordered pair either way.
#' @details
#' Larger scores always favor label 1. With \eqn{p_0} the observed positive
#' fraction among the \eqn{n(n-1)} ordered pairs, pseudo-R-squared is
#' \eqn{1-\mathrm{BS}/[p_0(1-p_0)]}. It is negative for a worse Brier
#' score than the constant prediction \eqn{p_0}. The analytical Brier
#' standard error uses the first projection of the symmetrized loss.
#' The fitted models are treated as fixed.
#'
#' @return A named numeric vector containing \code{auroc}, \code{brier},
#'   \code{pr2}, \code{p0}, \code{tie_fraction} (the proportion of tied
#'   positive-negative score comparisons) and \code{brier_se} (analytical
#'   standard error). With no positive labels, AUROC, pseudo-R-squared and
#'   the tie fraction are \code{NA}. The projection standard error is
#'   \code{NA} with fewer than three subjects.
#' @seealso [cox_scores()], [weibull_scores()], [survival_scores()],
#'   [pair_bootstrap()]
#' @examples
#' s <- weibull_scores(c(2, 4, 6, 8), shape = 1)
#' pair_metrics(s, c(1, 3, 4, 7))
#' pair_metrics(s, c(1, 3, 4, 7), disjoint = TRUE)
#' @export
pair_metrics <- function(scores, time, status = NULL, disjoint = FALSE, tau = Inf) {
    idx <- .pair_index(time, status, disjoint, tau)
    .estimate(.plan(scores, idx), idx)
}

.pair_index <- function(time, status, disjoint, tau) {
    y <- pair_labels(time, status, tau)
    n <- length(time)
    if (!is.logical(disjoint) || length(disjoint) != 1L || is.na(disjoint)) {
        stop("disjoint must be TRUE or FALSE.", call. = FALSE)
    }
    if (disjoint && n < 4L) {
        stop("Disjoint AUROC requires at least four subjects.", call. = FALSE)
    }
    pos <- which(!is.na(y))
    list(n = n, at = pos, y = y[pos], id = names(time),
         i = (pos - 1L) %% n + 1L, j = (pos - 1L) %/% n + 1L,
         disjoint = disjoint)
}

# Cache the positions just before and just after each positive's tie block.
# Only the mass accumulated at these positions changes across bootstrap draws.
.plan <- function(scores, idx) {
    n <- idx$n
    if (!is.matrix(scores) || !is.numeric(scores) ||
        nrow(scores) != n || ncol(scores) != n) {
        stop("Each score matrix must have one row and column per subject.",
             call. = FALSE)
    }
    ids <- Filter(Negate(is.null), list(rownames(scores), colnames(scores), idx$id))
    if (length(ids) > 1L && !all(vapply(ids, identical, logical(1), ids[[1L]]))) {
        stop("Subject names on the scores and outcomes must agree in order.",
             call. = FALSE)
    }
    s <- scores[idx$at]
    if (any(!is.finite(s)) || any(s < 0 | s > 1)) {
        stop("Off-diagonal scores must be finite probabilities in [0, 1].",
             call. = FALSE)
    }
    p <- which(idx$y == 1L)
    q <- which(idx$y == 0L)
    q <- q[order(s[q], method = "radix")]
    sp <- s[p]
    sq <- s[q]
    z <- list(loss = (idx$y - s)^2, p = p, q = q,
              lo = 1L + findInterval(sp, sq, left.open = TRUE),
              hi = 1L + findInterval(sp, sq))
    if (!idx$disjoint || !length(p)) return(z)

    # In each comparison with a positive (i,j), remove negatives involving
    # i or j. The reverse (j,i) is negative and must be added back once.
    # Split the sorted negative list by subject, keeping the within-list order.
    a <- idx$i[p]
    b <- idx$j[p]
    rev <- scores[cbind(b, a)]
    z$reverse_credit <- (sp > rev) + 0.5 * (sp == rev)
    z$reverse_tie <- as.numeric(sp == rev)
    who <- seq_len(n)
    ends <- as.vector(rbind(idx$i[q], idx$j[q]))
    neg <- split(rep(q, each = 2L), factor(ends, levels = who))
    at <- split(seq_len(2L * length(p)), factor(c(a, b), levels = who))
    z$inc <- unlist(neg, use.names = FALSE)
    z$first <- z$last <- z$left <- z$right <- integer(2L * length(p))
    offset <- 1L
    target <- c(sp, sp)
    for (u in who) {
        k <- at[[u]]
        ref <- s[neg[[u]]]
        z$first[k] <- offset
        z$last[k] <- offset + length(ref)
        z$left[k] <- offset + findInterval(target[k], ref, left.open = TRUE)
        z$right[k] <- offset + findInterval(target[k], ref)
        offset <- offset + length(ref)
    }
    z
}

.combine_ends <- function(x) {
    k <- seq_len(length(x) %/% 2L)
    x[k] + x[k + length(k)]
}

.auc <- function(z, w, ties = FALSE) {
    if (!length(z$p)) return(NA_real_)
    pw <- w[z$p]
    cw <- c(0, cumsum(w[z$q]))
    total <- cw[length(cw)]
    credit <- if (ties) cw[z$hi] - cw[z$lo] else (cw[z$hi] + cw[z$lo]) / 2
    if (!is.null(z$inc)) {
        v <- c(0, cumsum(w[z$inc]))
        total <- total - .combine_ends(v[z$last] - v[z$first]) + pw
        removed <- if (ties) v[z$right] - v[z$left] else
            (v[z$left] + v[z$right]) / 2 - v[z$first]
        rev <- if (ties) z$reverse_tie else z$reverse_credit
        credit <- credit - .combine_ends(removed) + pw * rev
    }
    den <- if (length(total) == 1L) sum(pw) * total else sum(pw * total)
    if (den <= 0) return(NA_real_)
    min(1, max(0, sum(pw * credit) / den))
}

.estimate <- function(z, idx) {
    n <- idx$n
    w <- rep.int(1, length(idx$y))
    bs <- mean(z$loss)
    p0 <- mean(idx$y)
    loss <- matrix(0, n, n)
    loss[idx$at] <- z$loss
    proj <- (rowSums(loss) + colSums(loss)) / (2 * (n - 1)) - bs
    c(auroc = .auc(z, w), brier = bs,
      pr2 = if (p0 > 0) 1 - bs / (p0 * (1 - p0)) else NA_real_,
      p0 = p0, tie_fraction = .auc(z, w, ties = TRUE),
      brier_se = if (n > 2L) 2 * sqrt(sum(proj^2)) / n else NA_real_)
}
