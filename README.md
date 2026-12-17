# orderSurv

**orderSurv** evaluates survival predictions through the pairwise ordering probabilities they imply. It handles fully observed and right-censored outcomes. Use it to measure discrimination, assess probability accuracy and compare models on the same evaluation subjects.

## Installation

The package requires R 4.1 or later.

```r
install.packages("remotes")
remotes::install_github("cuiyingbeicheng/orderSurv")
```

For a local installation, open R in the directory containing the package's `DESCRIPTION` file and run `remotes::install_local(".", upgrade = "never")`.

## A first comparison

Suppose an exponential model has already predicted a mean survival time for each of six subjects. What changes if a Weibull prediction keeps each fitted mean and changes the dispersion? The following small example uses fully observed outcomes.

```r
library(orderSurv)

time <- c(2, 5, 3, 7, 4, 8)
mu <- c(3, 4, 3, 5, 6, 8)
scores <- list(
  exponential = weibull_scores(mu, shape = 1),
  weibull = weibull_scores(mu, shape = 2)
)

round(pair_metrics(scores$exponential, time), 4)
round(pair_metrics(scores$weibull, time), 4)
```

With no censoring or time limit, changing the common Weibull shape applies a strictly increasing transformation to the pairwise probabilities. The AUROC stays the same. The Brier score can change because it uses the probabilities themselves.

## Right-censored data

This short example uses two models and a 4,000-day cutoff. To reproduce the three-model analysis in the paper, see [Reproduce the PBC tables](#reproduce-the-pbc-tables).

Fit the event and censoring models on training data. Use the same subject order for all evaluation data, score matrices and outcome vectors. Code an event as 1 and censoring as 0.

```r
library(survival)
library(orderSurv)

d <- survival::pbc
d$event <- as.integer(d$status == 2)
train <- d[d$trt %in% 1L, ]
test <- d[!(d$trt %in% 1L), ]

fits <- list(
  age = coxph(Surv(time, event) ~ age, data = train, model = TRUE),
  age_bili = coxph(Surv(time, event) ~ age + log(bili),
                   data = train, model = TRUE)
)
G <- km_censoring(train$time, train$event)
tau <- 4000
S <- lapply(fits, cox_scores, newdata = test, censoring = G, tau = tau)

out <- pair_bootstrap(S, test$time, test$event, tau = tau,
                      B = 500, seed = 42, interval = "percentile")
out$summary
out$contrasts
```

The contrast `age_bili - age` uses the same subject weights for both models. A positive AUROC difference favors the second model. A negative Brier difference favors the second model. Use `out$estimates` for the estimated reference probability, tied fraction and analytical Brier standard error.

## What is being evaluated?

Entry $S_{ij}$ in **row $i$, column $j$** predicts whether subject $j$ has an observed event before subject $i$ leaves follow-up. For observed times $X$ and event indicators $\delta$, the label is

$$
\widetilde Y_{ij}=\delta_j I\{\min(X_i,\tau)>X_j\}.
$$

Self-comparisons are excluded. Equal observed times give zero in both directions. The default $\tau=\infty$ uses all supplied follow-up. For a finite horizon, supply the same `tau` when calculating scores and evaluating them.

| Function | Purpose |
| --- | --- |
| `pair_labels()` | Construct the matrix of binary outcomes. |
| `cox_scores()` | Convert a fitted, unstratified Cox model into pairwise probabilities. |
| `km_censoring()` | Estimate a common censoring survival curve by reverse Kaplan–Meier. |
| `survival_scores()` | Use subject-specific survival curves on a common time grid. |
| `weibull_scores()` | Use fitted means and a common shape, with optional independent exponential censoring. |
| `pair_metrics()` | Calculate AUROC, Brier score, pseudo-$R^2$, the positive fraction, the tied fraction and the analytical Brier standard error. |
| `pair_bootstrap()` | Estimate standard errors and confidence intervals for individual models and paired differences. |

**AUROC** gives one point when a positive pair has a higher score than a negative pair, and half a point for equal scores. Larger scores always favor a positive label. The default allows shared subjects across the two pairs, as in the simulations. Set `disjoint = TRUE` in `pair_metrics()` or `pair_bootstrap()` to require four distinct subjects. Both versions exclude within-pair self-comparisons. The reported `tie_fraction` is a proportion of the eligible positive–negative comparisons.

**Brier score** is the mean squared error across all $n(n-1)$ ordered pairs. Smaller values indicate better probability predictions. The reference rule assigns the positive fraction $p_0$ to every pair. The relative improvement $1-\mathrm{BS}/[p_0(1-p_0)]$ can be negative. When there are no positive labels, AUROC, the tied fraction and pseudo-$R^2$ are undefined.

**Scope.** Different predictive distributions can induce identical pairwise probabilities. The measures assess those probabilities and cannot establish full distributional calibration. With right censoring, performance refers to observable orderings and can depend on the censoring mechanism. The package implements this censoring-dependent evaluation.

## Inference and assumptions

- The evaluation subjects are independent. Inference conditions on the training fits, including the censoring estimate. Each bootstrap draw assigns an independent mean-one exponential weight to each subject. A pair receives the product of its two subject weights.
- A common censoring curve assumes censoring is independent of event time and covariates. For conditionally independent censoring, supply a matrix of subject-specific censoring survival curves to `survival_scores()`, or a function returning that matrix to `cox_scores()`. Rows are subjects and columns are increasing jump times. The censoring factors assume no common event and random censoring masses.
- By default, AUROC and Brier intervals use a normal approximation on the logit scale. Pseudo-$R^2$ and paired differences use the original scale. Choose `interval = "percentile"` for empirical bootstrap quantiles. Small or degenerate samples can give unstable or undefined intervals.
- Score matrices require memory proportional to $n^2$ per model. The AUROC implementation sorts the negative scores once and reuses their order for all bootstrap draws.

## Reproduce the PBC tables

After installing the package, run the [PBC analysis](inst/examples/pbc.R) in R.

```r
source(system.file("examples", "pbc.R", package = "orderSurv"))
```

The script fits three Cox models and a reverse Kaplan–Meier censoring curve using 158 treated participants. It evaluates the models using all available follow-up for 260 other participants. The AUROC calculation allows the two ordered pairs to share subjects and gives half credit for tied scores.

The script prints model estimates and paired differences with 95% percentile intervals from 500 subject-level bootstrap draws (seed 20261215). The results are stored in `pbc_results$summary` and `pbc_results$contrasts`. The point estimates rounded to three decimals are shown below.

| Model | AUROC | Brier score | Pseudo-R² |
| --- | ---: | ---: | ---: |
| M1 | 0.630 | 0.178 | 0.038 |
| M2 | 0.834 | 0.129 | 0.303 |
| M3 | 0.863 | 0.120 | 0.354 |

## Simulation example

The [simulation example](inst/examples/simulation.R) generates one validation sample each for the Weibull and discrete-predictor studies. Each analysis uses 500 bootstrap draws. The script illustrates the designs without rerunning the full simulation grid.

```r
source(system.file("examples", "simulation.R", package = "orderSurv"))
```

## Reference

Ying Cui, Emma Li, Hajime Uno and Lu Tian. *A New Framework for Assessing Predictive Distributions with Censored Outcome*. Manuscript.

Run `citation("orderSurv")` in R for the manuscript and software citations. See [LICENSE](LICENSE) for terms.
