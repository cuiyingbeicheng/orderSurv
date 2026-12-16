test_that("step scores use survival after the jump and mass from the initial one", {
    U <- rbind(A = c(.9, .5), B = c(.6, .2), C = c(.9, .5))
    scores <- survival_scores(U)
    expect_identical(dimnames(scores), list(LETTERS[1:3], LETTERS[1:3]))
    expect_true(all(is.na(diag(scores))))
    expect_equal(scores["A", "B"], .9 * .4 + .5 * .4)
    expect_equal(scores["B", "A"], .6 * .1 + .2 * .4)
    expect_identical(scores["A", "B"], scores["C", "B"])
    expect_identical(scores["B", "A"], scores["B", "C"])

    # All mass at one common event time contributes no strict orderings.
    expect_equal(survival_scores(matrix(0, 2, 1)), matrix(c(NA, 0, 0, NA), 2))
    expect_equal(survival_scores(matrix(c(1, 0), 2)), matrix(c(NA, 0, 1, NA), 2))
})

test_that("the two censoring factors follow the ordered subjects and grid", {
    U <- rbind(A = c(.9, .5), B = c(.6, .2), C = c(.9, .5))
    G <- rbind(A = c(.9, .6), B = c(.8, .4), C = c(1, .9))
    expect_equal(survival_scores(U, c(1, .8))["A", "B"],
                 .9 * .4 + .5 * .4 * .8^2)
    expect_equal(survival_scores(U, G)["A", "B"],
                 .9 * .4 * .9 * .8 + .5 * .4 * .6 * .4)
    expect_equal(survival_scores(U, G)["B", "C"],
                 .6 * .1 * .8 * 1 + .2 * .4 * .4 * .9)
    expect_error(survival_scores(U, G[3:1, ]), "match")
    expect_error(survival_scores(U, c(.5, .9)), "nonincreasing")
    expect_error(survival_scores(U, .8), "per time")
    expect_error(survival_scores(U, t(G)), "per time")
    expect_error(survival_scores(U[, 2:1]), "nonincreasing")
    expect_error(survival_scores(U * 2), "probabilities")
    expect_error(survival_scores(U * NA_real_), "probabilities")
    expect_error(survival_scores(c(.5, .3)), "matrix")
})

test_that("the reverse KM curve is right-continuous with tied follow-up", {
    time <- c(4, 2, 1, 5, 2, 3)
    event <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
    G <- km_censoring(time, event)
    expect_equal(G(c(0, 1, 2, 2.5, 3, 4, 5, 6)),
                 c(1, 1, 4/5, 4/5, 8/15, 8/15, 0, 0))
    fit <- survival::survfit(survival::Surv(time, !event) ~ 1)
    expect_equal(G(fit$time), fit$surv)
    expect_equal(km_censoring(1:3, rep(1, 3))(1:4), rep(1, 4))
    expect_error(km_censoring(c(-1, 1), c(0, 1)), "nonnegative")
    expect_error(km_censoring(c(1, 2), c(0, 2)), "status")
})

test_that("PBC Cox scores match the direct survival-curve calculation", {
    train <- survival::pbc
    train$protime[is.na(train$protime)] <- stats::median(train$protime, na.rm = TRUE)
    # Duplicate profiles test the exact ties required by the discrete study.
    test <- train[c(1:6, 1, 6), ]
    models <- list(
        survival::Surv(time, status == 2) ~ age,
        survival::Surv(time, status == 2) ~ age + albumin + bili + protime,
        survival::Surv(time, status == 2) ~ age + log(albumin) + log(bili) + log(protime)
    )
    for (formula in models) {
        fit <- survival::coxph(formula, data = train, model = TRUE)
        pred <- survival::survfit(fit, newdata = test, se.fit = FALSE)
        before <- pred$time < 4000
        curves <- pred$surv[before, , drop = FALSE]
        mass <- -diff(rbind(1, curves))
        for (rate in c(7.65e-6, 3.07e-4)) {
            expected <- crossprod(curves, mass * exp(-2 * rate * pred$time[before]))
            diag(expected) <- NA_real_
            actual <- cox_scores(fit, test, function(t) exp(-rate * t), tau = 4000)
            expect_equal(unname(actual), unname(expected), tolerance = 1e-12)
            expect_identical(rownames(actual), rownames(test))
            expect_identical(colnames(actual), rownames(test))
            expect_identical(actual[1, 2:6], actual[7, 2:6])
            expect_identical(actual[2:6, 1], actual[2:6, 7])
        }
    }
})

test_that("Cox scores exclude jumps at the horizon and allow conditional censoring", {
    train <- survival::pbc
    fit <- survival::coxph(survival::Surv(time, status == 2) ~ age,
                           data = train, model = TRUE)
    test <- train[1:3, ]
    h <- survival::coxph.detail(fit)
    early <- cox_scores(fit, test, tau = h$time[1])
    expect_true(all(early[row(early) != col(early)] == 0))
    risk <- exp(stats::predict(fit, newdata = test, type = "lp", reference = "sample"))
    U <- exp(-h$hazard[1] * risk)
    G <- function(t) outer(c(.9, .8, .7), t / h$time[1], "^")
    expected <- outer(U, 1 - U) * outer(c(.9, .8, .7), c(.9, .8, .7))
    diag(expected) <- NA_real_
    expect_equal(cox_scores(fit, test, G, tau = h$time[2]), expected,
                 tolerance = 1e-12)
    expect_equal(cox_scores(fit, test), cox_scores(fit, test, function(t) rep(1, length(t))))
    # A single profile still allows comparisons between distinct subjects.
    same <- train[rep(1, 4), ]
    common <- cox_scores(fit, same, km_censoring(train$time, train$status == 2))
    off <- common[row(common) != col(common)]
    expect_true(all(off > 0))
    expect_length(unique(off), 1L)
    conditional <- cox_scores(fit, same, function(t) outer(1:4, t, function(i, t) exp(-i * t / 1000)))
    expect_gt(conditional[1, 2], conditional[1, 3])
    extreme <- cox_scores(fit, data.frame(age = c(1e300, -1e300, 0)))
    expect_true(all(is.finite(extreme[row(extreme) != col(extreme)])))
    expect_error(cox_scores(fit, test, 1), "function")
    expect_error(cox_scores(fit, test, function(t) NULL), "return")
    expect_error(cox_scores(fit, test, tau = NA_real_), "tau")
    test$age[1] <- NA_real_
    expect_error(cox_scores(fit, test), "finite")
})

test_that("unsupported Cox fits are rejected", {
    train <- survival::pbc
    test <- train[1:3, ]
    expect_error(cox_scores(NULL, test), "coxph")
    counting <- survival::coxph(
        survival::Surv(time * 0, time, status == 2) ~ age, data = train
    )
    expect_error(cox_scores(counting, test), "right-censored")
    offset_fit <- survival::coxph(
        survival::Surv(time, status == 2) ~ age + offset(log(bili)), data = train
    )
    expect_error(cox_scores(offset_fit, test), "offset")
    strata <- survival::strata
    stratified <- survival::coxph(
        survival::Surv(time, status == 2) ~ age + strata(sex), data = train
    )
    expect_error(cox_scores(stratified, test), "unstratified")
})
