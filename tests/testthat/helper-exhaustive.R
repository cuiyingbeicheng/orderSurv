# Independent, literal enumeration for tiny datasets. The production
# implementation never creates all combinations of two ordered pairs.
enumerate <- function(score, time, status, w, disjoint) {
    n <- length(time)
    pairs <- expand.grid(i = seq_len(n), j = seq_len(n))
    pairs <- pairs[pairs$i != pairs$j, ]
    i <- pairs$i
    j <- pairs$j
    y <- (time[i] > time[j]) * status[j]
    s <- score[cbind(i, j)]
    mass <- w[i] * w[j]
    brier <- weighted.mean((s - y)^2, mass)
    p0 <- weighted.mean(y, mass)
    a <- expand.grid(p = which(y == 1), q = which(y == 0))
    if (disjoint) {
        a <- subset(a, i[p] != i[q] & i[p] != j[q] & j[p] != i[q] & j[p] != j[q])
    }
    w4 <- mass[a$p] * mass[a$q]
    ties <- s[a$p] == s[a$q]
    credit <- (s[a$p] > s[a$q]) + 0.5 * ties
    c(auroc = weighted.mean(credit, w4), brier = brier,
      pr2 = 1 - brier / (p0 * (1 - p0)), p0 = p0,
      tie_fraction = weighted.mean(ties, w4))
}
