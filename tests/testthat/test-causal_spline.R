library(testthat)
library(CausalSpline)

# ── simulate_dose_response ───────────────────────────────────────────────────

test_that("simulate_dose_response returns correct structure", {
  dat <- simulate_dose_response(n = 200, dgp = "threshold", seed = 1)
  expect_s3_class(dat, "data.frame")
  expect_equal(nrow(dat), 200)
  expect_named(dat, c("Y", "T", "X1", "X2", "X3", "true_effect"))
  expect_true(all(dat$T >= 0 & dat$T <= 10))
})

test_that("all DGPs run without error", {
  dgps <- c("threshold", "diminishing", "nonmonotone", "linear", "sinusoidal")
  for (d in dgps) {
    expect_no_error(simulate_dose_response(100, dgp = d, seed = 1))
  }
})

# ── gps_model ────────────────────────────────────────────────────────────────

test_that("gps_model returns list with model, family, r_squared", {
  dat <- simulate_dose_response(300, seed = 2)
  X   <- as.matrix(dat[, c("X1", "X2", "X3")])
  res <- gps_model(dat$T, X, family = "gaussian")
  expect_type(res, "list")
  expect_named(res, c("model", "family", "r_squared"))
  expect_true(res$r_squared >= 0 && res$r_squared <= 1)
})

# ── trim_weights ─────────────────────────────────────────────────────────────

test_that("trim_weights clips extreme values", {
  w <- c(0.001, 1, 2, 3, 100)
  wt <- trim_weights(w, c(0.01, 0.99))
  expect_true(max(wt) < 100)
  expect_true(min(wt) > 0.001 || min(wt) == min(w))
})

# ── causal_spline: IPW ────────────────────────────────────────────────────────

test_that("causal_spline IPW returns correct class and curve", {
  dat <- simulate_dose_response(300, dgp = "linear", seed = 3)
  fit <- causal_spline(Y ~ T | X1 + X2 + X3, data = dat,
                       method = "ipw", df_exposure = 3, eval_grid = 50)
  expect_s3_class(fit, "causal_spline")
  expect_equal(nrow(fit$curve), 50)
  expect_named(fit$curve, c("t", "estimate", "se", "lower", "upper"))
  expect_true(all(fit$curve$lower <= fit$curve$estimate))
  expect_true(all(fit$curve$upper >= fit$curve$estimate))
})

# ── causal_spline: G-computation ─────────────────────────────────────────────

test_that("causal_spline gcomp runs and produces sensible estimates", {
  dat <- simulate_dose_response(300, dgp = "diminishing", seed = 4)
  fit <- causal_spline(Y ~ T | X1 + X2 + X3, data = dat,
                       method = "gcomp", df_exposure = 4, eval_grid = 40)
  expect_s3_class(fit, "causal_spline")
  expect_equal(nrow(fit$curve), 40)
  # Diminishing returns: curve should be broadly increasing over [0,10]
  coarse <- fit$curve[c(1, nrow(fit$curve)), "estimate"]
  expect_true(coarse[2] > coarse[1])
})

# ── predict.causal_spline ─────────────────────────────────────────────────────

test_that("predict.causal_spline returns data frame with correct rows", {
  dat  <- simulate_dose_response(300, seed = 5)
  fit  <- causal_spline(Y ~ T | X1 + X2 + X3, data = dat,
                        method = "gcomp", df_exposure = 3)
  preds <- predict(fit, newt = c(3, 4, 5, 6, 7))
  expect_s3_class(preds, "data.frame")
  expect_equal(nrow(preds), 5)
  expect_named(preds, c("t", "estimate", "extrapolated"))
})

# ── dose_response_curve ───────────────────────────────────────────────────────

test_that("dose_response_curve returns the curve data frame", {
  dat <- simulate_dose_response(200, seed = 6)
  fit <- causal_spline(Y ~ T | X1 + X2 + X3, data = dat,
                       method = "ipw", eval_grid = 30)
  cr  <- dose_response_curve(fit)
  expect_s3_class(cr, "data.frame")
  expect_equal(nrow(cr), 30)
})

# ── Formula parsing error ─────────────────────────────────────────────────────

test_that("causal_spline errors with missing | in formula", {
  dat <- simulate_dose_response(100, seed = 7)
  expect_error(
    causal_spline(Y ~ T + X1 + X2, data = dat),
    "\\|"
  )
})

# ── Regression tests for 0.2.0 ───────────────────────────────────────────────

fm <- Y ~ T | X1 + X2 + X3

test_that("predict reproduces the fitted curve for every method", {
  dat <- simulate_dose_response(300, dgp = "nonmonotone", seed = 8)
  dat$X1 <- dat$X1 + 10
  for (m in c("ipw", "gcomp", "dr")) {
    fit <- causal_spline(fm, data = dat, method = m, eval_grid = 20)
    p   <- predict(fit, fit$curve$t, se_fit = TRUE)
    expect_equal(p$estimate, fit$curve$estimate)
    expect_equal(p$se, fit$curve$se)
  }
})

test_that("dr is not the average of ipw and gcomp, and has its own fragility", {
  dat <- simulate_dose_response(400, dgp = "nonmonotone", seed = 9)
  f <- lapply(c(ipw = "ipw", gcomp = "gcomp", dr = "dr"),
              function(m) causal_spline(fm, data = dat, method = m))
  avg <- (f$ipw$curve$estimate + f$gcomp$curve$estimate) / 2
  expect_gt(max(abs(f$dr$curve$estimate - avg)), 1e-6)
  expect_false(isTRUE(all.equal(fragility_curve(f$dr)$fragility,
                                fragility_curve(f$gcomp)$fragility)))
})

test_that("dr corrects a wrong outcome model when the GPS model is right", {
  set.seed(10)
  n <- 20000; X1 <- rnorm(n); Z <- X1^2
  Tr <- 5 + 0.4 * Z + rnorm(n); Y <- 0.8 * Tr + Z + rnorm(n)
  dat <- data.frame(Y, T = Tr, X1)
  # Outcome model is linear in X1 (wrong); GPS uses a spline of X1.
  sl <- function(m) diff(causal_spline(Y ~ T | X1, data = dat, method = m,
                                       eval_points = c(4.5, 6))$curve$estimate)
  expect_gt(abs(sl("gcomp") - 1.2), 0.2)
  expect_lt(abs(sl("dr") - 1.2), 0.12)
})

test_that("missing covariates and long formulas are handled", {
  dat <- simulate_dose_response(300, seed = 11)
  dat$X2[1:5] <- NA
  dat$unused  <- NA
  expect_message(fit <- causal_spline(fm, data = dat), "5 row")
  expect_equal(fit$data_summary$n, 295)
  nm <- paste0("a_long_covariate_name_", 1:6)
  dat <- simulate_dose_response(300, seed = 12)
  for (k in nm) dat[[k]] <- rnorm(300)
  f <- stats::as.formula(paste("Y ~ T |", paste(nm, collapse = " + ")))
  fit <- causal_spline(f, data = dat, method = "gcomp")
  expect_length(stats::coef(fit$outcome_fit), 5 + 6)
})

test_that("degrees of freedom are respected", {
  dat <- simulate_dose_response(300, seed = 13)
  for (s in c("ns", "bs"))
    expect_length(causal_spline(fm, data = dat, spline_type = s,
                                df_exposure = 4)$curve_coef, 5)
  a <- causal_spline(fm, data = dat, df_gps = NULL)$curve$estimate
  b <- causal_spline(fm, data = dat, df_gps = 6)$curve$estimate
  expect_false(isTRUE(all.equal(a, b)))
})

test_that("bootstrap and all GPS families run", {
  dat <- simulate_dose_response(300, seed = 14)
  set.seed(1)
  b <- causal_spline(fm, data = dat, method = "dr", se_method = "bootstrap",
                     boot_reps = 50, eval_points = c(4, 5, 6))
  expect_true(all(b$curve$se > 0))
  for (g in c("gaussian", "gamma", "beta")) {
    w <- causal_spline(fm, data = dat, gps_family = g)$weights
    expect_true(all(is.finite(w)))
    expect_gt(sum(w)^2 / sum(w^2), 100)
  }
})

test_that("cutoffs and normalize take effect", {
  dat <- simulate_dose_response(300, dgp = "linear", seed = 15)
  fit <- causal_spline(fm, data = dat, method = "gcomp")
  expect_false(any(fragility_curve(fit, cutoffs = c(1e6, 2e6))$high_fragility))
  expect_error(fragility_curve(fit, cutoffs = c(2, 1)), "increasing")
  a <- region_fragility(fit, 4, 6)
  b <- region_fragility(fit, 4, 6, normalize = FALSE)
  expect_equal(a$value, a$average_fragility)
  expect_equal(b$value, b$integral_fragility)
  expect_true(all(gradient_curve(fit)$derivative_se > 0))
})

test_that("warning scores follow their definitions", {
  dat <- simulate_dose_response(300, dgp = "nonmonotone", seed = 16)
  fc  <- fragility_curve(causal_spline(fm, data = dat), t_obs = dat$T)
  expect_equal(fc$fragility_unc, fc$fragility * fc$derivative_se)
  q <- fc$support_density / max(stats::density(dat$T)$y)
  expect_equal(fc$fragility_support, fc$fragility / (q + 0.05))
  expect_error(fragility_curve(causal_spline(fm, data = dat), eta = 0), "eta")
})
