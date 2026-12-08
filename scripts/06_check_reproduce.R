# Verifica que los 8 métodos originales dan EXACTAMENTE los mismos resultados tras añadir
# te_glmm_cv y dml_cf (los métodos nuevos van al final del registro y no alteran el RNG de los anteriores).
# Requiere haber movido la corrida antigua a results/raw_v1_8metodos (ver docs/guia_ejecucion.md).
# Rscript scripts/06_check_reproduce.R
source("R/load_all.R")
old <- load_raw("results/raw_v1_8metodos")
new <- load_raw("results/raw")

key  <- c("scenario_id", "rep", "method")
cols <- intersect(names(old), names(new))
new8 <- new[new$method %in% unique(old$method), cols]
o <- old[do.call(order, old[key]), cols]; rownames(o) <- NULL
n <- new8[do.call(order, new8[key]), cols]; rownames(n) <- NULL

cat("Filas antiguas:", nrow(o), "| filas nuevas comparables:", nrow(n), "\n")
res <- all.equal(o, n)
if (isTRUE(res)) {
  cat("[OK] Los 8 métodos originales se reproducen exactamente.\n")
} else {
  cat("[DIFERENCIAS]\n"); print(res)
}
