# Resumen Monte Carlo y figuras.
# Rscript scripts/04_summarize.R [carpeta_raw] [etiqueta]
#   Principal: Rscript scripts/04_summarize.R results/raw main
#   Nula:      Rscript scripts/04_summarize.R results/raw_null null
source("R/load_all.R")
args <- commandArgs(trailingOnly = TRUE)
dir_raw <- if (length(args) >= 1) args[1] else "results/raw"
tag     <- if (length(args) >= 2) args[2] else "main"

cfg_file <- file.path(dir_raw, "config.rds")
cfg <- if (file.exists(cfg_file)) readRDS(cfg_file) else config   # usa el beta1 con que se simuló

raw <- load_raw(dir_raw)
s <- summarise_results(raw, cfg)
fig_dir <- if (tag == "main") "results/figures" else file.path("results/figures", tag)
dir.create("results/summary", recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(s, if (tag == "main") "results/summary/summary.csv"
             else sprintf("results/summary/summary_%s.csv", tag), row.names = FALSE)

figs <- list(
  list("bias",        "Sesgo de beta1",                  0),
  list("rmse",        "RMSE de beta1",                   NULL),
  list("coverage",    "Cobertura IC 95%",                0.95),
  list("cover_be",    "Cobertura libre de sesgo",        0.95),
  list("se_ratio",    "ModSE / EmpSE",                   1),
  list("power0",      "Rechazo de H0: beta1 = 0",        if (cfg$beta1 == 0) 0.05 else NULL),
  list("lvl_mse",     "MSE de efectos de nivel",         NULL),
  list("test_excess", "Exceso de MSE en prueba",         0)
)
for (f in figs) {
  p <- plot_metric(s, f[[1]], f[[2]], f[[3]])
  ggsave(file.path(fig_dir, paste0(f[[1]], ".png")), p, width = 11, height = 8, dpi = 200)
}
cat("Resumen y figuras generados (", tag, ").\n")
