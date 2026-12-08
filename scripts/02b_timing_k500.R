# Mide el tiempo de los escenarios más pesados (K = 500, N/K = 20) con TODOS los métodos
# (incluye te_glmm_cv, que ajusta 6 lmer por réplica) y estima la duración de la corrida completa.
# Rscript scripts/02b_timing_k500.R [ncores]
source("R/load_all.R")
args <- commandArgs(trailingOnly = TRUE)
cfg <- config
cfg$R <- 10L
cfg$K_vals <- 500L
cfg$nk_vals <- 20L
if (length(args) >= 1) cfg$ncores <- as.integer(args[1])

out_dir <- "results/pilot/k500_timing"
unlink(out_dir, recursive = TRUE)                 # siempre recalcula
invisible(run_grid(make_grid(cfg), cfg, out_dir, root = getwd()))
tm <- read.csv(file.path(out_dir, "timing.csv"))
heavy <- mean(tm$seconds)                         # segundos por escenario con R = 10
cat(sprintf("\nEscenario pesado, R=10: %.1f s  ->  R=500: %.1f s\n", heavy, heavy * 50))
cat(sprintf("Cota superior de la corrida completa (72 escenarios pesados): %.0f min\n",
            72 * heavy * 50 / 60))
cat(sprintf("Estimación realista (≈ 40%% de la cota, pues la mayoría son más livianos): %.0f min\n",
            0.4 * 72 * heavy * 50 / 60))
