# Piloto: R = 50 en un subconjunto de la malla. Sirve para medir tiempos y detectar fallas.
# Rscript scripts/02_pilot.R
source("R/load_all.R")
cfg <- config
cfg$R <- 50L
cfg$K_vals  <- c(20L, 100L)
cfg$nk_vals <- c(2L, 20L)

grid <- make_grid(cfg)
out_dir <- "results/pilot"
res <- run_grid(grid, cfg, out_dir, root = getwd())
s <- summarise_results(res, cfg)
write.csv(s, file.path(out_dir, "pilot_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))

tm <- read.csv(file.path(out_dir, "timing.csv"))
cat("\nTiempo medio por escenario (R=50):", round(mean(tm$seconds), 1), "s\n")
cat("Fallas por método:\n"); print(aggregate(fail_rate ~ method, s, mean))
cat("Cobertura media por método:\n"); print(aggregate(coverage ~ method, s, mean))
