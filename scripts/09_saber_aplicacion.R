# Aplicación a Saber 11: submuestreos con distinto K y N/K, 10 métodos.
# Rscript scripts/09_saber_aplicacion.R [ncores] [B]      (por defecto B = 200 réplicas por celda)
# Requiere haber corrido scripts/08_saber_exploracion.R. Reanudable (un .rds por celda).
source("R/load_all.R")
args <- commandArgs(trailingOnly = TRUE)
cfg <- config
cfg$base_seed <- config$base_seed + 1000L      # flujos distintos a los de la simulación
cfg$n_test <- 20L                              # estudiantes de prueba por colegio
if (length(args) >= 1) cfg$ncores <- as.integer(args[1])
B <- if (length(args) >= 2) as.integer(args[2]) else 200L

out <- "results/saber"; raw_dir <- file.path(out, "raw"); fig_dir <- file.path(out, "figures")
for (d in c(raw_dir, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

clean <- readRDS("data/processed/saber_clean.rds")
app_pop <- app_pop_build(clean, min_students = 40L)
cat(sprintf("Población de muestreo: %d colegios, %d estudiantes (colegios con >= 40)\n",
            app_pop$K, app_pop$n_students))

# ---- referencia con todos los estudiantes
ref_file <- file.path(out, "reference.csv")
if (file.exists(ref_file)) {
  ref <- read.csv(ref_file)
} else {
  cat("Ajustando referencia con todos los estudiantes (puede tardar varios minutos)...\n")
  ref <- app_reference(app_pop, cfg)
  write.csv(ref, ref_file, row.names = FALSE)
}
print(ref)
beta_ols <- ref$beta_ref[ref$method == "ols_dummy"]

# ---- submuestreos
cells <- expand.grid(K = c(100L, 500L), nk = c(2L, 5L, 20L))
cells$cell_id <- seq_len(nrow(cells))
stopifnot(app_pop$K >= max(cells$K))

cl <- make_pool(cfg$ncores, getwd())
if (!is.null(cl)) {
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, "app_pop")
}
res <- vector("list", nrow(cells))
for (i in seq_len(nrow(cells))) {
  cell <- cells[i, , drop = FALSE]
  f <- file.path(raw_dir, sprintf("cell_%02d_B%d.rds", cell$cell_id, B))
  if (file.exists(f)) { res[[i]] <- readRDS(f); next }
  t0 <- Sys.time()
  streams <- make_streams(cfg, cell$cell_id, B)
  r <- if (is.null(cl)) lapply(streams, app_one_rep, cell = cell, cfg = cfg)
       else parallel::parLapplyLB(cl, streams, app_one_rep, cell = cell, cfg = cfg)
  r <- do.call(rbind, lapply(seq_along(r), function(j) cbind(r[[j]], rep = j)))
  saveRDS(r, f); res[[i]] <- r
  message(sprintf("[%d/%d] K=%d, N/K=%d: %.0f s", i, nrow(cells), cell$K, cell$nk,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
raw <- do.call(rbind, res)

# ---- resumen: estabilidad, discrepancia con la referencia, ancho y predicción
s <- raw |>
  left_join(ref[, c("method", "beta_ref")], by = "method") |>
  group_by(K, nk, method) |>
  summarise(
    n_ok         = sum(!fail),
    fail_rate    = mean(fail),
    mean_beta    = mean(beta[!fail]),
    sd_beta      = sd(beta[!fail]),                                  # estabilidad entre submuestras
    dev_ols      = mean_beta - beta_ols,                             # discrepancia con OLS-dummy completo
    rmse_ols     = sqrt(mean((beta[!fail] - beta_ols)^2)),
    dev_own      = mean_beta - beta_ref[1],                          # discrepancia con su propio ajuste completo
    rmse_own     = sqrt(mean((beta[!fail] - beta_ref[1])^2)),
    mean_width   = mean(width[!fail]),
    test_mse     = mean(test_mse[!fail]),
    singular_rate = mean(singular[!fail], na.rm = TRUE),
    .groups = "drop")
write.csv(s, file.path(out, "app_summary.csv"), row.names = FALSE)

p1 <- ggplot(s, aes(x = factor(nk), y = mean_beta, colour = method, group = method)) +
  geom_pointrange(aes(ymin = mean_beta - sd_beta, ymax = mean_beta + sd_beta),
                  position = position_dodge(width = 0.7), size = 0.3) +
  geom_hline(yintercept = beta_ols, linetype = 2) +
  facet_wrap(vars(K), labeller = label_both) +
  labs(x = "N/K (estudiantes por colegio)", y = "beta (puntos por 1 DE de estrato): media ± DE",
       colour = "Método", caption = "Línea: OLS-dummy con todos los estudiantes") +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "app_beta.png"), p1, width = 10, height = 5, dpi = 200)

p2 <- ggplot(s, aes(x = factor(nk), y = test_mse, colour = method, group = method)) +
  geom_line() + geom_point(size = 1.3) + facet_wrap(vars(K), labeller = label_both) +
  labs(x = "N/K", y = "MSE de prueba (estudiantes no vistos de los mismos colegios)", colour = "Método") +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "app_test_mse.png"), p2, width = 10, height = 5, dpi = 200)
cat("Listo: results/saber/app_summary.csv y results/saber/figures/\n")
