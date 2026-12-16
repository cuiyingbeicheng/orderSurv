test_that("the second subject must have the earlier observed event", {
    t <- c(A = 2, B = 2, C = 1, D = 4)
    d <- c(1, 0, 1, 0)
    expected <- rbind(c(NA, 0, 1, 0), c(0, NA, 1, 0), c(0, 0, NA, 0),
                      c(1, 0, 1, NA))
    dimnames(expected) <- list(names(t), names(t))
    expect_equal(pair_labels(t, d), expected)
    expect_equal(pair_labels(t, as.logical(d)), expected)
    expect_equal(pair_labels(1:2), rbind(c(NA, 0), c(1, NA)))
    expect_equal(pair_metrics(expected, t, d)[["p0"]], 4/12)
})

test_that("AUROC uses a fixed direction with half credit for ties", {
    time <- 1:6
    y <- pair_labels(time)
    for (mode in c(FALSE, TRUE)) {
        s <- pair_metrics(matrix(0.5, 6, 6), time, disjoint = mode)
        expect_equal(unname(s), c(.5, .25, 0, .5, 1, 0))
        expect_equal(unname(pair_metrics(y, time, disjoint = mode)),
                     c(1, 0, 1, .5, 0, 0))
        expect_equal(unname(pair_metrics(1 - y, time, disjoint = mode)),
                     c(0, 1, -3, .5, 0, 0))
    }
})

test_that("both AUROC estimators agree with enumerating ordered pairs", {
    set.seed(435)
    for (n in 4:9) {
        time <- c(1, n, sample(1:n, n - 2, replace = TRUE))
        d <- c(1, sample(0:1, n - 1, replace = TRUE))
        s <- matrix(sample(0:4, n*n, replace = TRUE) / 4, n)
        diag(s) <- -10
        for (mode in c(FALSE, TRUE)) {
            ref <- enumerate(s, time, d, rep(1, n), mode)
            got <- pair_metrics(s, time, d, disjoint = mode)
            expect_equal(got[names(ref)], ref, tolerance = 1e-12)
            L <- (pair_labels(time, d) - s)^2
            h <- rowMeans((L + t(L))/2, na.rm = TRUE)
            expect_equal(got[["brier_se"]], 2 * sqrt(sum((h - mean(h))^2))/n)
        }
    }
})

test_that("ties at an administrative horizon and empty classes are explicit", {
    s <- matrix(.2, 4, 4)
    for (d in list(rep(0, 4), rep(1, 4))) {
        z <- pair_metrics(s, rep(4, 4), d, disjoint = TRUE)
        expect_equal(unname(z), c(NA, .04, NA, 0, NA, 0), tolerance = 1e-12)
    }
    expect_true(is.na(pair_metrics(s[1:2, 1:2], 1:2)[["brier_se"]]))
    expect_error(pair_metrics(s[1:3, 1:3], 1:3, disjoint = TRUE), "four")
})

test_that("malformed data and misaligned subjects are rejected", {
    expect_error(pair_labels(1), "two")
    expect_error(pair_labels(c(1, Inf)), "finite")
    expect_error(pair_labels(1:3, c(0, 2, 1)), "status")
    expect_error(pair_labels(1:3, c(0, NA, 1)), "status")
    expect_error(pair_labels(c(a = 1, b = 2), c(b = 0, a = 1)), "order")
    s <- matrix(.1, 3, 3)
    expect_error(pair_metrics(s, 1:2), "matrix")
    expect_error(pair_metrics(s, 1:3, disjoint = 1), "disjoint")
    s[2, 1] <- NA_real_
    expect_error(pair_metrics(s, 1:3), "finite")
    s[2, 1] <- 1.1
    expect_error(pair_metrics(s, 1:3), "probabilities")
    s[2, 1] <- .4
    colnames(s) <- letters[1:3]
    rownames(s) <- letters[3:1]
    expect_error(pair_metrics(s, 1:3), "order")
})
