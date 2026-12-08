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
      mcse_bias    = sd(beta1_hat[!fail]) / sqrt(n_ok),
      emp_sd       = sd(beta1_hat[!fail]),
      mcse_emp_sd  = emp_sd / sqrt(2 * (n_ok - 1)),
      mse          = mean((beta1_hat[!fail] - cfg$beta1)^2),
      mcse_mse     = sqrt(sum(((beta1_hat[!fail] - cfg$beta1)^2 - mse)^2) / (n_ok * (n_ok - 1))),
      rmse         = sqrt(mse),
      # Morris et al. (2019): ModSE = sqrt(mean(SE^2)); se_ratio = ModSE / EmpSE
      mod_se       = sqrt(mean(se[!fail]^2)),
      se_ratio     = mod_se / emp_sd,
      coverage     = mean(cover[!fail]),
      mcse_cov     = sqrt(coverage * (1 - coverage) / n_ok),
      # cobertura libre de sesgo: centra los IC en la media de las estimaciones
      cover_be     = mean(abs(beta1_hat[!fail] - mean(beta1_hat[!fail])) <= width[!fail] / 2),
      width        = mean(width[!fail]),
      mcse_width   = sd(width[!fail]) / sqrt(n_ok),
      type1        = 1 - coverage,           # dualidad: H0 en el valor verdadero
      power0       = mean(power0[!fail]),    # con beta1 = 0 (corrida nula) es el error tipo I
      lvl_mse      = mean(lvl_mse[!fail]),
      lvl_bias     = mean(lvl_bias[!fail]),
      test_mse     = mean(test_mse[!fail]),
      test_excess  = test_mse - cfg$sigma2,
      singular_rate = mean(singular[!fail], na.rm = TRUE),
      .groups = "drop"
    )
}
