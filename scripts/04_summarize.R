# Resumen Monte Carlo y figuras.  Rscript scripts/04_summarize.R [carpeta_raw]
source("R/load_all.R")
args <- commandArgs(trailingOnly = TRUE)
dir_raw <- if (length(args) >= 1) args[1] else "results/raw"

raw <- load_raw(dir_raw)
s <- summarise_results(raw, config)
dir.create("results/summary", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
write.csv(s, "results/summary/summary.csv", row.names = FALSE)

figs <- list(
  list("bias",        "Sesgo de beta1",              0),
  list("rmse",        "RMSE de beta1",               NULL),
  list("coverage",    "Cobertura IC 95%",            0.95),
  list("se_ratio",    "SE medio / SD empírica",      1),
  list("power0",      "Potencia (H0: beta1 = 0)",    NULL),
  list("lvl_mse",     "MSE de efectos de nivel",     NULL),
  list("test_excess", "Exceso de MSE en prueba",     0)
)
for (f in figs) {
  p <- plot_metric(s, f[[1]], f[[2]], f[[3]])
  ggsave(file.path("results/figures", paste0(f[[1]], ".png")), p,
         width = 11, height = 8, dpi = 200)
}
cat("Resumen en results/summary/summary.csv; figuras en results/figures/\n")
