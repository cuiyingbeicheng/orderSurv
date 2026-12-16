# Worked PBC example with separate training and evaluation cohorts.
# Run after installation with
# source(system.file("examples", "pbc.R", package = "orderSurv"))

library(survival)
library(orderSurv)

# Death is the event. Transplant and last contact are censoring times.
patients <- survival::pbc
patients$death <- as.integer(patients$status == 2L)
# The study used the cohort median (10.6) for two missing prothrombin times.
patients$protime[is.na(patients$protime)] <- 10.6

# Train on treated participants. The evaluation cohort includes both
# placebo recipients and patients who did not enroll in the trial.
treated <- patients$trt %in% 1L
train <- patients[treated, ]
test <- patients[!treated, ]
stopifnot(nrow(train) == 158L, nrow(test) == 260L)

# Keep edema on its numeric scale (0, 0.5, 1).
models <- list(
  M1 = coxph(Surv(time, death) ~ age, data = train, model = TRUE),
  M2 = coxph(Surv(time, death) ~ age + albumin + bili + protime + edema,
             data = train, model = TRUE),
  M3 = coxph(Surv(time, death) ~ age + log(albumin) + log(bili) +
               log(protime) + edema, data = train, model = TRUE)
)

# Estimate the censoring survival function by reverse Kaplan-Meier.
# This assumes that the training censoring law applies to the test cohort.
G <- km_censoring(train$time, train$death)
scores <- lapply(models, cox_scores, newdata = test, censoring = G)

# A single bootstrap call shares the subject weights across all three models.
# The intervals condition on the fitted models and the estimated G.
pbc_results <- pair_bootstrap(scores, test$time, test$death, B = 500,
                              seed = 20261215, interval = "percentile")
print(pbc_results$summary)
print(pbc_results$contrasts)
