test_that("product-weight bootstrap agrees with explicit comparisons", {
    time <- c(4, 3, 1, 2, 4, 4, 2)
    status <- c(0, 1, 1, 0, 0, 1, 1)
    n <- length(time)
    B <- 19L
    scores <- list(A = weibull_scores(c(4, 2, 1, 2, 2, 6, 2), 1, .1, 4),
                   B = matrix(((1:49) %% 5) / 4, n))
    set.seed(190)
    w <- matrix(rexp(B * n), n)
    for (mode in c(FALSE, TRUE)) {
        out <- pair_bootstrap(scores, time, status, B = B, seed = 190,
                              disjoint = mode, conf.level = .90)
        expect_identical(dim(out$draws), c(B, 3L, 2L))
        expect_equal(out$disjoint, mode)
        for (m in names(scores)) {
            ref <- t(vapply(seq_len(B), function(b) {
                enumerate(scores[[m]], time, status, w[, b], mode)[1:3]
            }, numeric(3)))
            estim <- pair_metrics(scores[[m]], time, status, mode)
            expect_equal(out$draws[, , m], ref, tolerance = 1e-11)
            expect_equal(out$estimates[m, ], estim)
            rows <- subset(out$summary, model == m)
            expect_equal(rows$se, unname(apply(ref, 2, sd)), tolerance = 1e-11)
            i <- 1:2
            x <- rows$estimate[i]
            width <- qnorm(.95) * rows$se[i] / (x * (1 - x))
            expect_equal(rows$lower[i], plogis(qlogis(x) - width))
            expect_equal(rows$upper[i], plogis(qlogis(x) + width))
            expect_equal(rows$lower[3], rows$estimate[3] - qnorm(.95) * rows$se[3])
        }
        diffs <- out$draws[, , 2] - out$draws[, , 1]
        expect_equal(out$contrasts$model, rep("B - A", 3))
        expect_equal(out$contrasts$se, unname(apply(diffs, 2, sd)))
        expect_equal(out$contrasts$estimate, unname(out$estimates[2, 1:3] -
                                                     out$estimates[1, 1:3]))
        expect_equal(out$contrasts$upper, out$contrasts$estimate +
                         qnorm(.95) * out$contrasts$se)
    }
})

test_that("shared weights cancel for identical models and seeds stay local", {
    s <- weibull_scores(1:7)
    set.seed(20)
    u <- runif(3)
    set.seed(20)
    out <- pair_bootstrap(list(a = s, b = s, c = s), 7:1, seed = 90, B = 15)
    expect_equal(runif(3), u)
    expect_equal(out$contrasts$se, numeric(9))
    expect_equal(out$contrasts$estimate, numeric(9))
    expect_output(print(out), "Paired differences")
    one <- pair_bootstrap(s, 7:1, seed = 90, B = 15)
    expect_equal(one$draws[, , 1], out$draws[, , 1])
    expect_equal(nrow(one$contrasts), 0L)
    expect_true(all(is.na(one$summary[1, c("lower", "upper")])))
    expect_equal(one$summary$estimate[1], 0)
    empty <- pair_bootstrap(s, 7:1, rep(0, 7), B = 7)
    expect_true(all(is.na(empty$draws[, c("auroc", "pr2"), ])))
    expect_true(all(is.finite(empty$draws[, "brier", ])))
})

test_that("invalid options and mixed evaluation sets fail early", {
    s <- weibull_scores(1:4)
    expect_error(pair_bootstrap(list(s), 1:4), "unique")
    expect_error(pair_bootstrap(list(x = s, x = s), 1:4), "unique")
    expect_error(pair_bootstrap(s, 1:4, B = 1.5), "integer")
    expect_error(pair_bootstrap(s, 1:4, conf.level = 1), "conf.level")
    expect_error(pair_bootstrap(s, 1:4, seed = -10), "seed")
    s2 <- s
    dimnames(s) <- list(letters[1:4], letters[1:4])
    dimnames(s2) <- list(letters[4:1], letters[4:1])
    expect_error(pair_bootstrap(list(a = s, b = s2), 1:4), "order")
})

test_that("percentile intervals use matched bootstrap differences", {
    a <- weibull_scores(1:6, tau = 4)
    b <- weibull_scores(1:6, shape = 2, tau = 4)
    x <- c(1, 3, 2, 4, 6, 7)
    models <- list(a = a, b = b)
    z <- pair_bootstrap(models, x, tau = 4, B = 23, seed = 12,
                        interval = "percentile")
    expect_equal(pair_labels(x, tau = 4), pair_labels(pmin(x, 4)))
    expect_equal(pair_metrics(a, x, tau = 4), z$estimates["a", ])
    expect_equal(z$summary$upper[1], unname(quantile(z$draws[, 1, 1], .975)))
    d <- z$draws[, , 2] - z$draws[, , 1]
    expect_equal(z$contrasts$lower, unname(apply(d, 2, quantile, .025)))
    expect_equal(z$contrasts$upper, unname(apply(d, 2, quantile, .975)))
    z <- pair_bootstrap(a, x, tau = .1, B = 4, seed = 12,
                        interval = "percentile")
    expect_true(is.na(z$summary$lower[1]))
    expect_error(pair_labels(x, tau = -1), "tau")
    expect_error(pair_metrics(a, x, tau = NA_real_), "tau")
})
