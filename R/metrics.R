# Métricas por réplica y resumen Monte Carlo

metric_cols <- c("method", "beta1_hat", "se", "cover", "width", "power0",
                 "lvl_mse", "lvl_bias", "test_mse", "singular", "fail")

rep_metrics <- function(nm, fit, dat, cfg) {
  crit <- if (is.finite(fit$df)) qt(1 - cfg$alpha / 2, fit$df) else qnorm(1 - cfg$alpha / 2)
  data.frame(
    method    = nm,
    beta1_hat = fit$beta,
    se        = fit$se,
    cover     = as.numeric(abs(fit$beta - cfg$beta1) <= crit * fit$se),
    width     = 2 * crit * fit$se,
    power0    = as.numeric(abs(fit$beta / fit$se) > crit),   # H0: beta1 = 0
    lvl_mse   = mean((fit$level_hat - dat$alpha)^2),
    lvl_bias  = mean(fit$level_hat - dat$alpha),
    test_mse  = mean((dat$test$y - fit$pred_test)^2),
    singular  = as.numeric(fit$singular),
    fail      = FALSE,
    stringsAsFactors = FALSE
  )
}

fail_row <- function(nm) {
  data.frame(method = nm, beta1_hat = NA_real_, se = NA_real_, cover = NA_real_,
             width = NA_real_, power0 = NA_real_, lvl_mse = NA_real_, lvl_bias = NA_real_,
             test_mse = NA_real_, singular = NA_real_, fail = TRUE,
             stringsAsFactors = FALSE)
}

load_raw <- function(dir) {
  files <- list.files(dir, pattern = "^scenario_\\d+\\.rds$", full.names = TRUE)
  stopifnot(length(files) > 0)
  do.call(rbind, lapply(files, readRDS))
}

summarise_results <- function(raw, cfg = config) {
  raw |>
    group_by(scenario_id, K, nk, N, tau2_ratio, rho, balance, method) |>
    summarise(
      n_ok         = sum(!fail),
      fail_rate    = mean(fail),
      bias         = mean(beta1_hat[!fail]) - cfg$beta1,
      emp_sd       = sd(beta1_hat[!fail]),
      rmse         = sqrt(mean((beta1_hat[!fail] - cfg$beta1)^2)),
      mean_se      = mean(se[!fail]),
      se_ratio     = mean_se / emp_sd,
      coverage     = mean(cover[!fail]),
      mcse_cov     = sqrt(coverage * (1 - coverage) / n_ok),
      width        = mean(width[!fail]),
      type1        = 1 - coverage,
      power0       = mean(power0[!fail]),
      lvl_mse      = mean(lvl_mse[!fail]),
      lvl_bias     = mean(lvl_bias[!fail]),
      test_mse     = mean(test_mse[!fail]),
      test_excess  = test_mse - cfg$sigma2,
      singular_rate = mean(singular[!fail], na.rm = TRUE),
      .groups = "drop"
    )
}
