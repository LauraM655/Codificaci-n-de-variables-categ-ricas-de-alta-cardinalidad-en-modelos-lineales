# Aplicación a Saber 11 (periodo 2025-2): submuestreos de estudiantes dentro de colegios.
# Referencia: ajuste con todos los estudiantes de la población de muestreo. No se evalúan sesgo
# verdadero ni cobertura (el parámetro verdadero es desconocido): solo estabilidad, discrepancia
# con la referencia, ancho de IC y error de predicción fuera de muestra.

# Población de muestreo: colegios con al menos `min_students` estudiantes (para poder extraer
# hasta 20 de entrenamiento + 20 de prueba sin reposición).
app_pop_build <- function(clean, min_students = 40L) {
  ng   <- table(clean$school)
  keep <- names(ng)[ng >= min_students]
  d    <- clean[clean$school %in% keep, ]
  sch  <- factor(d$school)
  list(
    y      = d$y,
    x      = as.numeric(scale(d$x)),            # estrato estandarizado: beta = puntos por 1 DE
    g_int  = as.integer(sch),
    idx    = unname(split(seq_len(nrow(d)), sch)),
    schools = seq_len(nlevels(sch)),
    K      = nlevels(sch),
    n_students = nrow(d)
  )
}

# Ajusta los 10 métodos con todos los estudiantes de la población (referencia).
app_reference <- function(P, cfg) {
  train <- data.frame(y = P$y, x = P$x, g = factor(P$g_int, levels = seq_len(P$K)))
  test  <- train[seq_len(1000), ]
  out <- lapply(names(methods_registry), function(nm) {
    t0 <- Sys.time()
    r <- tryCatch({
      f <- methods_registry[[nm]](train, test, cfg)
      data.frame(method = nm, beta_ref = f$beta, se_ref = f$se, fail = FALSE)
    }, error = function(e) {
      message("  [error] ", nm, ": ", conditionMessage(e))
      data.frame(method = nm, beta_ref = NA_real_, se_ref = NA_real_, fail = TRUE)
    })
    r$secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    message(sprintf("  referencia %-13s beta = %8.3f  (%.0f s)", nm, r$beta_ref, r$secs))
    r
  })
  do.call(rbind, out)
}

# Una réplica de submuestreo. Usa el objeto global `app_pop` (exportado a los workers).
# cell: data.frame de una fila con K (colegios) y nk (estudiantes por colegio, entrenamiento).
app_one_rep <- function(st, cell, cfg) {
  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", st, envir = globalenv())
  P <- app_pop
  n_test <- cfg$n_test
  sch <- sample(P$schools, cell$K)
  smp <- lapply(sch, function(s) sample(P$idx[[s]], cell$nk + n_test))
  tr  <- unlist(lapply(smp, function(v) v[seq_len(cell$nk)]))
  te  <- unlist(lapply(smp, function(v) v[cell$nk + seq_len(n_test)]))
  train <- data.frame(y = P$y[tr], x = P$x[tr],
                      g = factor(rep(seq_len(cell$K), each = cell$nk), levels = seq_len(cell$K)))
  test  <- data.frame(y = P$y[te], x = P$x[te],
                      g = factor(rep(seq_len(cell$K), each = n_test), levels = seq_len(cell$K)))
  rows <- lapply(names(methods_registry), function(nm) {
    tryCatch({
      fit  <- methods_registry[[nm]](train, test, cfg)
      crit <- if (is.finite(fit$df)) qt(1 - cfg$alpha / 2, fit$df) else qnorm(1 - cfg$alpha / 2)
      data.frame(method = nm, beta = fit$beta, se = fit$se, width = 2 * crit * fit$se,
                 test_mse = mean((test$y - fit$pred_test)^2),
                 singular = as.numeric(fit$singular), fail = FALSE)
    }, error = function(e)
      data.frame(method = nm, beta = NA_real_, se = NA_real_, width = NA_real_,
                 test_mse = NA_real_, singular = NA_real_, fail = TRUE))
  })
  cbind(cell[rep(1, length(rows)), c("cell_id", "K", "nk")], do.call(rbind, rows), row.names = NULL)
}
