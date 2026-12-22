#' Nonlinear causal dose-response estimation via splines
#'
#' @description
#' Estimates the causal dose-response function \eqn{E[Y(t)]} for a continuous
#' treatment \eqn{T} under unconfoundedness, using either Inverse Probability
#' Weighting (IPW) with the generalised propensity score (GPS) or
#' G-computation (outcome regression). The exposure-response curve is modelled
#' as a natural cubic spline or B-spline, allowing thresholds, diminishing
#' returns, and other nonlinear patterns to be recovered without parametric
#' assumptions on the functional form.
#'
#' @param formula A two-sided formula of the form \code{outcome ~ treatment | covariate1 + covariate2 + ...}.
#'   The vertical bar \code{|} separates the treatment variable from the
#'   confounders. Example: \code{Y ~ T | X1 + X2 + X3}.
#' @param data A data frame containing all variables in \code{formula}.
#' @param method Character string. Estimation method: \code{"ipw"} (inverse
#'   probability weighting via GPS), \code{"gcomp"} (g-computation / outcome
#'   regression), or \code{"dr"} (augmented doubly-robust estimator; see
#'   Details). Default \code{"ipw"}.
#' @param spline_type Character string. Type of spline basis for \eqn{f(T)}:
#'   \code{"ns"} (natural cubic spline, default) or \code{"bs"} (B-spline).
#' @param df_exposure Integer. Degrees of freedom for the treatment spline
#'   \eqn{f(T)}. Default \code{4}.
#' @param knots_exposure Numeric vector of interior knot positions for the
#'   treatment spline. If \code{NULL} (default), knots are placed at quantiles
#'   of the treatment distribution.
#' @param df_gps Integer or \code{NULL}. Degrees of freedom for the spline of
#'   each continuous covariate in the GPS model (\code{"ipw"} and
#'   \code{"dr"}). Default \code{4}. Use \code{NULL} for linear covariates.
#' @param gps_family Character string. Family for the GPS model:
#'   \code{"gaussian"} (default) for a linear GPS, \code{"gamma"}, or
#'   \code{"beta"} for positive / bounded treatments.
#' @param trim_quantiles Numeric vector of length 2 giving lower and upper
#'   quantiles for weight trimming. Default \code{c(0.01, 0.99)}. Set to
#'   \code{NULL} to skip trimming.
#' @param eval_grid Integer. Number of equally-spaced treatment values at
#'   which to evaluate \eqn{E[Y(t)]}. Default \code{100}.
#' @param eval_points Numeric vector of specific treatment values at which to
#'   evaluate the curve. Overrides \code{eval_grid} if supplied.
#' @param se_method Character string. Method for standard errors:
#'   \code{"sandwich"} (default, fast; treats the estimated GPS as known) or
#'   \code{"bootstrap"} (refits every step, including the GPS model).
#' @param boot_reps Integer. Number of bootstrap replications when
#'   \code{se_method = "bootstrap"}. Default \code{500}.
#' @param conf_level Numeric. Confidence level for intervals. Default
#'   \code{0.95}.
#' @param verbose Logical. Print progress messages. Default \code{FALSE}.
#'
#' @return An object of class \code{"causal_spline"} with elements:
#' \describe{
#'   \item{\code{curve}}{A data frame with columns \code{t} (treatment grid),
#'     \code{estimate} (E[Y(t)]), \code{se}, \code{lower}, \code{upper}.}
#'   \item{\code{ate}}{Mean of the estimated curve over the evaluation grid.
#'     This is an average outcome level, not a treatment contrast. The name is
#'     kept for compatibility.}
#'   \item{\code{weights}}{Numeric vector of final (trimmed, normalised)
#'     IPW weights (only for \code{method = "ipw"} or \code{"dr"}).}
#'   \item{\code{gps_fit}}{The fitted GPS model object.}
#'   \item{\code{outcome_fit}}{The fitted outcome model object.}
#'   \item{\code{curve_coef}, \code{curve_vcov}}{Coefficients of the curve on
#'     the basis (1, spline(t)) and their covariance matrix.}
#'   \item{\code{call}}{The matched call.}
#'   \item{\code{method}}{The estimation method used.}
#'   \item{\code{spline_type}}{Spline type used.}
#'   \item{\code{df_exposure}}{Degrees of freedom for the exposure spline.}
#'   \item{\code{data_summary}}{Summary statistics of the treatment variable.}
#' }
#'
#' @details
#' With \code{method = "dr"} the function forms the pseudo-outcome
#' \deqn{\xi = w \{Y - \hat m(T, X)\} + n^{-1} \sum_j \hat m(T, X_j),}
#' where \eqn{w} is the stabilised GPS weight and \eqn{\hat m} is the outcome
#' regression, and regresses \eqn{\xi} on the treatment spline (Kennedy et al.,
#' 2017). The curve is consistent, up to spline approximation error and weight
#' trimming, if either the GPS model or the outcome model is correct. The
#' default standard errors assume both are correct; use
#' \code{se_method = "bootstrap"} when that is in doubt.
#'
#' Rows with a missing value in any model variable are removed.
#'
#' @references
#' Kennedy, E. H., Ma, Z., McHugh, M. D., & Small, D. S. (2017).
#' Non-parametric methods for doubly robust estimation of continuous treatment
#' effects. \emph{Journal of the Royal Statistical Society: Series B}, 79(4),
#' 1229-1245. \doi{10.1111/rssb.12212}
#'
#' Hirano, K., & Imbens, G. W. (2004). The propensity score with continuous
#' treatments. \emph{Applied Bayesian Modeling and Causal Inference from
#' Incomplete-Data Perspectives}, 226164, 73-84.
#' \doi{10.1002/0470090456.ch7}
#'
#' Flores, C. A., Flores-Lagunes, A., Gonzalez, A., & Neumann, T. C. (2012).
#' Estimating the effects of length of exposure to instruction in a training
#' program: the case of job corps. \emph{Review of Economics and Statistics},
#' 94(1), 153-171. \doi{10.1162/REST_a_00177}
#'
#' Imbens, G. W. (2000). The role of the propensity score in estimating
#' dose-response functions. \emph{Biometrika}, 87(3), 706-710.
#' \doi{10.1093/biomet/87.3.706}
#'
#' @examples
#' # Simulate nonlinear dose-response data
#' set.seed(42)
#' dat <- simulate_dose_response(n = 200, dgp = "threshold")
#'
#' # Fit with IPW
#' fit <- causal_spline(Y ~ T | X1 + X2 + X3, data = dat, method = "ipw",
#'                      df_exposure = 5)
#' summary(fit)
#' plot(fit)
#'
#' # Fit with G-computation
#' fit_gc <- causal_spline(Y ~ T | X1 + X2 + X3, data = dat,
#'                         method = "gcomp", df_exposure = 5)
#' plot(fit_gc, truth = dat)
#'
#' @export
causal_spline <- function(formula,
                          data,
                          method         = c("ipw", "gcomp", "dr"),
                          spline_type    = c("ns", "bs"),
                          df_exposure    = 4L,
                          knots_exposure = NULL,
                          df_gps         = 4L,
                          gps_family     = c("gaussian", "gamma", "beta"),
                          trim_quantiles = c(0.01, 0.99),
                          eval_grid      = 100L,
                          eval_points    = NULL,
                          se_method      = c("sandwich", "bootstrap"),
                          boot_reps      = 500L,
                          conf_level     = 0.95,
                          verbose        = FALSE) {

  cl          <- match.call()
  method      <- match.arg(method)
  spline_type <- match.arg(spline_type)
  gps_family  <- match.arg(gps_family)
  se_method   <- match.arg(se_method)

  # ── 1. Parse formula ────────────────────────────────────────────────────────
  parsed <- .parse_causal_formula(formula, data)
  Y  <- parsed$Y
  Tr <- parsed$T
  X  <- parsed$X
  n  <- length(Y)

  if (verbose) message("[CausalSpline] n = ", n, " | method = ", method)

  # ── 2. Build treatment evaluation grid ──────────────────────────────────────
  t_range <- range(Tr, na.rm = TRUE)
  t_grid  <- if (!is.null(eval_points)) {
    sort(eval_points)
  } else {
    seq(t_range[1], t_range[2], length.out = eval_grid)
  }

  # ── 3. Build spline basis for treatment ─────────────────────────────────────
  # A cubic B-spline without intercept has (interior knots + 3) columns; a
  # natural spline has (interior knots + 1).
  n_knots <- if (spline_type == "ns") df_exposure - 1L else df_exposure - 3L
  if (is.null(knots_exposure)) {
    if (n_knots < 0)
      stop("`df_exposure` must be at least ",
           if (spline_type == "ns") 1 else 3,
           " for spline_type = \"", spline_type, "\".")
    if (n_knots > 0) {
      knot_probs     <- seq(0, 1, length.out = n_knots + 2)
      knot_probs     <- knot_probs[-c(1, n_knots + 2)]
      knots_exposure <- stats::quantile(Tr, probs = knot_probs, na.rm = TRUE)
    }
  }
  B      <- .spline_design(Tr, spline_type, knots_exposure, t_range)
  B_grid <- .spline_design(t_grid, spline_type, knots_exposure, t_range)

  # ── 4. Point estimate ───────────────────────────────────────────────────────
  est <- .estimate_beta(Y, Tr, X, B, method, spline_type, df_gps, gps_family,
                        trim_quantiles, verbose)
  if (anyNA(est$beta))
    stop("The model matrix is rank deficient. Reduce `df_exposure` or remove ",
         "collinear covariates.")

  # ── 5. Covariance matrix of the curve coefficients ──────────────────────────
  if (se_method == "sandwich") {
    V <- .sandwich_beta(Y, X, B, est, method)
  } else {
    # Every step, including the GPS model and the weights, is refitted.
    draws <- matrix(NA_real_, boot_reps, length(est$beta))
    for (r in seq_len(boot_reps)) {
      id <- sample.int(n, n, replace = TRUE)
      draws[r, ] <- tryCatch(
        .estimate_beta(Y[id], Tr[id], X[id, , drop = FALSE],
                       B[id, , drop = FALSE], method, spline_type, df_gps,
                       gps_family, trim_quantiles, FALSE)$beta,
        error = function(e) rep(NA_real_, length(est$beta)))
    }
    ok <- stats::complete.cases(draws)
    if (sum(ok) < 2) stop("Too few successful bootstrap replications.")
    if (any(!ok)) warning(sum(!ok), " bootstrap replications failed.",
                          call. = FALSE)
    V <- stats::var(draws[ok, , drop = FALSE])
  }

  pred  <- as.numeric(B_grid %*% est$beta)
  se_g  <- sqrt(pmax(rowSums((B_grid %*% V) * B_grid), 0))
  z     <- stats::qnorm(1 - (1 - conf_level) / 2)
  curve <- data.frame(t = t_grid, estimate = pred, se = se_g,
                      lower = pred - z * se_g, upper = pred + z * se_g)

  # ── 6. Assemble output ───────────────────────────────────────────────────────
  structure(
    list(
      curve        = curve,
      ate          = mean(curve$estimate),
      weights      = est$weights,
      gps_fit      = est$gps_fit,
      outcome_fit  = est$outcome_fit,
      curve_coef   = est$beta,
      curve_vcov   = V,
      call         = cl,
      method       = method,
      spline_type  = spline_type,
      df_exposure  = df_exposure,
      knots        = knots_exposure,
      t_range      = t_range,
      conf_level   = conf_level,
      data_summary = list(
        n       = n,
        t_mean  = mean(Tr),
        t_sd    = stats::sd(Tr),
        t_range = t_range,
        y_mean  = mean(Y)
      )
    ),
    class = "causal_spline"
  )
}


# ── Internal helpers ──────────────────────────────────────────────────────────

#' @keywords internal
.parse_causal_formula <- function(formula, data) {
  f_char <- paste(deparse(formula, width.cutoff = 500L), collapse = " ")
  if (!grepl("\\|", f_char))
    stop("Formula must use '|' to separate treatment from covariates.\n",
         "  Example: Y ~ T | X1 + X2")

  parts           <- strsplit(f_char, "\\|")[[1]]
  lhs_rhs         <- trimws(parts[1])
  confounders_str <- trimws(parts[2])

  env   <- environment(formula)
  if (is.null(env)) env <- parent.frame()
  f_yt  <- stats::as.formula(lhs_rhs, env = env)
  f_x   <- stats::as.formula(paste("~", confounders_str), env = env)

  # Drop a row only if a variable used in the model is missing, and drop the
  # same rows from Y, T and X.
  mf_yt <- stats::model.frame(f_yt, data = data, na.action = stats::na.pass)
  mf_x  <- stats::model.frame(f_x,  data = data, na.action = stats::na.pass)
  if (ncol(mf_yt) != 2)
    stop("Exactly one treatment variable is required before '|'.")
  keep  <- stats::complete.cases(mf_yt) & stats::complete.cases(mf_x)
  if (any(!keep))
    message("[CausalSpline] ", sum(!keep),
            " row(s) with missing values removed.")
  mf_x  <- droplevels(mf_x[keep, , drop = FALSE])
  X_mat <- stats::model.matrix(f_x, data = mf_x)
  X_mat <- X_mat[, colnames(X_mat) != "(Intercept)", drop = FALSE]

  list(Y = as.numeric(mf_yt[keep, 1]), T = as.numeric(mf_yt[keep, 2]),
       X = X_mat)
}


# Design matrix (1, spline(t)) for the dose-response curve
#' @keywords internal
.spline_design <- function(t, spline_type, knots, t_range) {
  fn <- if (spline_type == "ns") splines::ns else splines::bs
  # Values outside the range trigger a basis warning; predict() has its own.
  b  <- suppressWarnings(fn(t, knots = knots, Boundary.knots = t_range,
                            intercept = FALSE))
  cbind(1, matrix(as.numeric(b), nrow = length(t)))
}


# Stabilised GPS weights f(T) / f(T | X)
#' @keywords internal
.compute_ipw_weights <- function(Tr, gps_fit, family) {
  mu <- stats::fitted(gps_fit$model)

  if (family == "gaussian") {
    sigma <- stats::sd(stats::residuals(gps_fit$model))
    num   <- stats::dnorm(Tr, mean(Tr), stats::sd(Tr))
    den   <- stats::dnorm(Tr, mu, sigma)

  } else if (family == "gamma") {
    # Var(T | X) = dispersion * mu^2, so shape = 1 / dispersion
    shape <- 1 / summary(gps_fit$model)$dispersion
    num   <- stats::dgamma(Tr, shape = mean(Tr)^2 / stats::var(Tr),
                           rate = mean(Tr) / stats::var(Tr))
    den   <- stats::dgamma(Tr, shape = shape, rate = shape / mu)

  } else {
    # The model is fitted to T rescaled to (0, 1); mu is on that scale.
    # Var = mu (1 - mu) / (1 + phi) = dispersion * mu (1 - mu)
    y    <- (Tr - min(Tr) + 1e-6) / (max(Tr) - min(Tr) + 2e-6)
    phi  <- max(1 / summary(gps_fit$model)$dispersion - 1, 1e-3)
    m0   <- mean(y)
    phi0 <- max(m0 * (1 - m0) / stats::var(y) - 1, 1e-3)
    num  <- stats::dbeta(y, m0 * phi0, (1 - m0) * phi0)
    den  <- stats::dbeta(y, mu * phi, (1 - mu) * phi)
  }

  num / pmax(den, 1e-10)
}


# Coefficients beta of E[Y(t)] = (1, spline(t))' beta
#
# ipw   : weighted regression of Y on the treatment spline.
# gcomp : outcome regression on spline(T) + X, averaged over X.
# dr    : regression on the spline of the pseudo-outcome
#         w (Y - m(T, X)) + mbar(T)   (Kennedy et al., 2017).
#' @keywords internal
.estimate_beta <- function(Y, Tr, X, B, method, spline_type, df_gps,
                           gps_family, trim_quantiles, verbose) {
  w <- NULL; gps_fit <- NULL; out_fit <- NULL; pseudo <- NULL

  if (method %in% c("ipw", "dr")) {
    gps_fit <- gps_model(Tr, X, spline_type = spline_type, df = df_gps,
                         family = gps_family, verbose = verbose)
    w <- .compute_ipw_weights(Tr, gps_fit, gps_family)
    if (!is.null(trim_quantiles)) w <- trim_weights(w, trim_quantiles)
    w <- w / mean(w)
    if (verbose) message("[CausalSpline] ESS = ",
                         round(sum(w)^2 / sum(w^2)))
  }

  k  <- ncol(B)
  Bs <- B[, -1, drop = FALSE]
  colnames(Bs) <- paste0("s", seq_len(k - 1))

  if (method == "ipw") {
    d       <- data.frame(Y = Y, Bs)
    d$.w    <- w
    out_fit <- stats::lm(Y ~ . - .w, data = d, weights = .w)
    beta    <- unname(stats::coef(out_fit))
  } else {
    out_fit <- stats::lm(Y ~ ., data = data.frame(Y = Y, Bs, X))
    cf      <- unname(stats::coef(out_fit))
    beta    <- cf[seq_len(k)]
    if (ncol(X) > 0) beta[1] <- beta[1] + sum(colMeans(X) * cf[-seq_len(k)])
    if (method == "dr") {
      pseudo <- w * stats::residuals(out_fit) + as.numeric(B %*% beta)
      beta   <- unname(stats::coef(stats::lm.fit(B, pseudo)))
    }
  }

  list(beta = beta, weights = w, gps_fit = gps_fit, outcome_fit = out_fit,
       pseudo = pseudo)
}


# Large-sample covariance of beta. The estimated GPS is treated as known.
#' @keywords internal
.sandwich_beta <- function(Y, X, B, est, method) {
  k <- ncol(B); n <- nrow(B)
  if (method == "ipw")
    return(unname(sandwich::vcovHC(est$outcome_fit, type = "HC3")))

  cf  <- unname(stats::coef(est$outcome_fit))
  g   <- cf[-seq_len(k)]
  Xc  <- sweep(X, 2, colMeans(X))
  xg  <- as.numeric(Xc %*% g)

  if (method == "gcomp") {
    V <- unname(sandwich::vcovHC(est$outcome_fit, type = "HC3"))
    L <- cbind(diag(k), matrix(0, k, ncol(X)))
    L[1, -seq_len(k)] <- colMeans(X)
    V <- L %*% V %*% t(L)
    V[1, 1] <- V[1, 1] + stats::var(xg) / n   # averaging over sampled X
    return(V)
  }

  # Doubly robust: influence function of the projected curve
  Qi  <- solve(crossprod(B))
  lev <- rowSums((B %*% Qi) * B)
  r   <- (est$pseudo - as.numeric(B %*% est$beta)) / (1 - lev)
  psi <- B * r + outer(xg, colMeans(B))
  Qi %*% crossprod(psi) %*% Qi
}
