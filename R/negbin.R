#' @title Negative Binomial Dispersion Estimation
#'
#' @description Per-feature NB dispersion MLE and DESeq2-style parametric
#'   mean-dispersion trend (the trend is stored for diagnostics only).


#' Fit mean-dispersion trend (DESeq2-style parametric)
#'
#' Fits alpha(mu) = a1/mu + a0 where alpha = 1/phi (dispersion).
#'
#' @param mu Per-feature mean estimates (positive values)
#' @param phi_mle Per-feature phi MLE values
#' @return Named list with phi_trend (per-feature) and fit object
fit_dispersion_trend <- function(mu, phi_mle) {
  alpha_mle <- 1 / phi_mle
  valid <- mu > 1e-10 & alpha_mle > 0 & is.finite(alpha_mle) & is.finite(mu)

  if (sum(valid) < 20) {
    warning("Too few valid features for trend fitting; using median dispersion.")
    phi_trend <- rep(1 / median(alpha_mle[valid], na.rm = TRUE), length(mu))
    return(list(phi_trend = phi_trend, fit = NULL))
  }

  fit_df <- data.frame(alpha = alpha_mle[valid], mu = mu[valid])

  # Initial guesses from data
  a0_init <- max(quantile(fit_df$alpha, 0.1), 1e-6)
  a1_init <- max(median(fit_df$alpha * fit_df$mu), 1e-6)

  fit <- tryCatch({
    nls(alpha ~ a0 + a1 / mu, data = fit_df,
        start = list(a0 = a0_init, a1 = a1_init),
        control = nls.control(maxiter = 50, warnOnly = TRUE),
        lower = c(1e-10, 1e-10), algorithm = "port")
  }, error = function(e) {
    # Fallback: log-linear fit
    tryCatch({
      lfit <- lm(log(alpha) ~ log(mu), data = fit_df)
      lfit
    }, error = function(e2) NULL)
  })

  if (is.null(fit)) {
    warning("Trend fitting failed; using median dispersion as flat trend.")
    alpha_trend <- rep(median(alpha_mle[valid]), length(mu))
  } else if (inherits(fit, "nls")) {
    alpha_trend <- predict(fit, newdata = data.frame(mu = pmax(mu, 1e-10)))
  } else {
    # log-linear fallback
    alpha_trend <- exp(predict(fit, newdata = data.frame(mu = pmax(mu, 1e-10))))
  }

  alpha_trend <- pmax(alpha_trend, 1e-10)
  phi_trend <- 1 / alpha_trend

  list(phi_trend = phi_trend, fit = fit)
}


#' Run NB dispersion estimation pipeline
#'
#' Given IRLS outputs and count matrices, estimates per-feature NB dispersion
#' by MLE and fits a mean-dispersion trend (stored for diagnostics only).
#'
#' @param X_sp Sparse n x p count matrix (dgCMatrix)
#' @param seq_depth Length-n sequencing depth vector
#' @param irls_res IRLS result list for this modality (mu, sigma_sq)
#' @param feat_names Feature names
#' @param verbose Print progress
#' @return Named list with phi_mle, phi_trend, log_phi_info, trend_fit
estimate_nb_dispersions <- function(X_sp, seq_depth, irls_res,
                                     feat_names, verbose = FALSE) {
  bsm <- matrix(1L, nrow = nrow(X_sp), ncol = 1L)
  mu_mat <- matrix(as.numeric(irls_res$mu[feat_names]), ncol = 1L)
  mu_for_trend <- as.numeric(irls_res$mu[feat_names])
  sigma_sq <- as.numeric(irls_res$sigma_sq[feat_names])

  if (verbose) message("  Running NB dispersion MLE...")
  nb_res <- nb_dispersion_mle_cpp(X_sp, seq_depth, mu_mat, bsm,
                                    sigma_sq, verbose = verbose)

  phi_mle <- as.numeric(nb_res$phi_mle)
  log_phi_info <- as.numeric(nb_res$log_phi_info)
  names(phi_mle) <- names(log_phi_info) <- feat_names

  if (verbose) message("  Fitting mean-dispersion trend...")
  trend_res <- fit_dispersion_trend(mu_for_trend, phi_mle)

  list(
    phi_mle = phi_mle,
    phi_trend = trend_res$phi_trend,
    log_phi_info = log_phi_info,
    trend_fit = trend_res$fit
  )
}
