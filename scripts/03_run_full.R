# Simulación completa: 72 escenarios x R = 500. Reanudable (si se interrumpe, volver a correr).
# Rscript scripts/03_run_full.R [ncores] [overwrite]
#   overwrite = "overwrite" recalcula escenarios ya existentes (necesario tras añadir métodos).
source("R/load_all.R")
args <- commandArgs(trailingOnly = TRUE)
cfg <- config
if (length(args) >= 1) cfg$ncores <- as.integer(args[1])
overwrite <- length(args) >= 2 && args[2] == "overwrite"

out_dir <- "results/raw"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
saveRDS(cfg, file.path(out_dir, "config.rds"))

grid <- make_grid(cfg)
cat("Escenarios:", nrow(grid), "| R =", cfg$R, "| beta1 =", cfg$beta1,
    "| núcleos =", cfg$ncores, "| métodos:", length(methods_registry), "\n")
invisible(run_grid(grid, cfg, out_dir, overwrite = overwrite, root = getwd()))
cat("Terminado. Ejecutar: Rscript scripts/04_summarize.R results/raw main\n")
