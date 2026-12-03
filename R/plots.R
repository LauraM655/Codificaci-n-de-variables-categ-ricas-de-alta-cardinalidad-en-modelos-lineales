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
