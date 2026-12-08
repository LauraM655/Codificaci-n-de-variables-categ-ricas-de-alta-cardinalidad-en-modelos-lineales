# Ejecución reproducible: un stream L'Ecuyer-CMRG por escenario, un sub-stream por réplica.
# Los resultados no dependen del número de núcleos ni del orden de ejecución.

worker_init <- function(root) {
  assign(".proj_root", root, envir = globalenv())
  source(file.path(root, "R", "load_all.R"))
  RNGkind("L'Ecuyer-CMRG")
  invisible(TRUE)
}

make_pool <- function(ncores, root = getwd()) {
  if (ncores <= 1L) return(NULL)
  cl <- parallel::makeCluster(ncores)        # PSOCK: funciona igual en Windows/Mac/Linux
  parallel::clusterCall(cl, worker_init, root)
  cl
}

make_streams <- function(cfg, scenario_id, R) {
  old_kind <- RNGkind()
  old_seed <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    RNGkind(old_kind[1], old_kind[2], old_kind[3])
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv())
  })
  RNGkind("L'Ecuyer-CMRG")
  set.seed(cfg$base_seed)
  s <- get(".Random.seed", envir = globalenv())
  for (i in seq_len(scenario_id)) s <- parallel::nextRNGStream(s)   # stream por escenario
  out <- vector("list", R)
  for (r in seq_len(R)) {                                           # sub-stream por réplica
    out[[r]] <- s
    s <- parallel::nextRNGSubStream(s)
  }
  out
}

run_one_rep <- function(st, sc, cfg) {
  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", st, envir = globalenv())
  dat <- simulate_rep(sc, cfg)
  rows <- lapply(names(methods_registry), function(nm) {
    tryCatch({
      fit <- methods_registry[[nm]](dat$train, dat$test, cfg)
      rep_metrics(nm, fit, dat, cfg)
    }, error = function(e) fail_row(nm))
  })
  rows <- do.call(rbind, rows)
  cbind(sc[rep(1, nrow(rows)), c("scenario_id", "K", "nk", "N", "tau2_ratio", "rho", "balance")],
        rows, row.names = NULL)
}

# Ejecuta la malla completa; reanudable (salta escenarios con archivo existente).
run_grid <- function(grid, cfg, out_dir, overwrite = FALSE, verbose = TRUE, root = getwd()) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cl <- make_pool(cfg$ncores, root)
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl), add = TRUE)
  timing <- file.path(out_dir, "timing.csv")
  if (!file.exists(timing)) writeLines("scenario_id,seconds", timing)
  all_res <- list()
  for (i in seq_len(nrow(grid))) {
    sc <- grid[i, , drop = FALSE]
    f <- file.path(out_dir, sprintf("scenario_%03d.rds", sc$scenario_id))
    if (file.exists(f) && !overwrite) {
      if (verbose) message(sprintf("[%d/%d] escenario %d: ya existe, se omite", i, nrow(grid), sc$scenario_id))
      all_res[[i]] <- readRDS(f); next
    }
    t0 <- Sys.time()
    streams <- make_streams(cfg, sc$scenario_id, cfg$R)
    # Estados del RNG al inicio de cada réplica (Morris et al. 2019): permiten reproducir una
    # réplica puntual y ampliar R (make_streams con R mayor reproduce las primeras R réplicas).
    saveRDS(streams, file.path(out_dir, sprintf("states_%03d.rds", sc$scenario_id)))
    res <- if (is.null(cl)) {
      lapply(streams, run_one_rep, sc = sc, cfg = cfg)
    } else {
      parallel::parLapplyLB(cl, streams, run_one_rep, sc = sc, cfg = cfg)
    }
    res <- do.call(rbind, lapply(seq_along(res), function(r) cbind(res[[r]], rep = r)))
    saveRDS(res, f)
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cat(sprintf("%d,%.2f\n", sc$scenario_id, secs), file = timing, append = TRUE)
    if (verbose) message(sprintf("[%d/%d] escenario %d (K=%d, N=%d): %.1f s",
                                 i, nrow(grid), sc$scenario_id, sc$K, sc$N, secs))
    all_res[[i]] <- res
  }
  invisible(do.call(rbind, all_res))
}
