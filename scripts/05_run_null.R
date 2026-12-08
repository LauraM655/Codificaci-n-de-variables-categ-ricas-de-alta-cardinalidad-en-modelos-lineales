# Corrida NULA (beta1 = 0): mismos 72 escenarios y MISMAS semillas que la corrida principal.
# Aquí power0 = tasa de rechazo de H0: beta1 = 0 bajo H0 verdadera => error tipo I empírico
# (Morris et al. 2019). Rscript scripts/05_run_null.R [ncores] [overwrite]
source("R/load_all.R")
args <- commandArgs(trailingOnly = TRUE)
cfg <- config
cfg$beta1 <- 0
if (length(args) >= 1) cfg$ncores <- as.integer(args[1])
overwrite <- length(args) >= 2 && args[2] == "overwrite"

out_dir <- "results/raw_null"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
saveRDS(cfg, file.path(out_dir, "config.rds"))

grid <- make_grid(cfg)
cat("CORRIDA NULA | Escenarios:", nrow(grid), "| R =", cfg$R, "| beta1 =", cfg$beta1, "\n")
invisible(run_grid(grid, cfg, out_dir, overwrite = overwrite, root = getwd()))
cat("Terminado. Ejecutar: Rscript scripts/04_summarize.R results/raw_null null\n")
