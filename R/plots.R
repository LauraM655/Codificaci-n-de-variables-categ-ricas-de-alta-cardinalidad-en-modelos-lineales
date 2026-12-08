# Gráficos de resumen: una métrica vs N/K, por método, facetas por (tau2_ratio, rho) x (K, balance)
plot_metric <- function(s, metric, ylab = metric, hline = NULL) {
  p <- ggplot(s, aes(x = factor(nk), y = .data[[metric]], colour = method, group = method)) +
    geom_line() + geom_point(size = 1.4) +
    facet_grid(rows = vars(tau2_ratio, rho), cols = vars(K, balance), labeller = label_both) +
    labs(x = "N/K", y = ylab, colour = "Método") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = 2, colour = "grey40")
  p
}

# Zip plot (Morris et al. 2019): IC de cada réplica ordenados por el percentil fraccional de |z|.
# `raw` = salida de load_raw(); permite ver si la subcobertura viene de sesgo (IC corridos)
# o de SE subestimado (IC angostos).
plot_zip <- function(raw, scenario, methods, cfg) {
  d <- raw[raw$scenario_id == scenario & raw$method %in% methods & !raw$fail, ]
  d$z  <- abs(d$beta1_hat - cfg$beta1) / d$se
  d$lo <- d$beta1_hat - d$width / 2
  d$hi <- d$beta1_hat + d$width / 2
  d <- d |> group_by(method) |> mutate(pct = 100 * rank(z, ties.method = "first") / n()) |> ungroup()
  ggplot(d, aes(y = pct)) +
    geom_segment(aes(x = lo, xend = hi, yend = pct, colour = factor(cover)), linewidth = 0.25) +
    geom_vline(xintercept = cfg$beta1, linetype = 2) +
    facet_wrap(vars(method)) +
    scale_colour_manual(values = c(`0` = "firebrick", `1` = "grey65"),
                        labels = c("no cubre", "cubre"), name = NULL) +
    labs(x = "IC 95% de beta1", y = "Percentil fraccional de |z|") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
}
