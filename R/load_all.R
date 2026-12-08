# Carga todo el código del proyecto en el entorno global.
# Uso (desde la raíz del repo):  source("R/load_all.R")
# En los workers de un cluster PSOCK se define antes `.proj_root` (ver worker_init()).
.proj_root <- if (exists(".proj_root", envir = globalenv(), inherits = FALSE)) {
  get(".proj_root", envir = globalenv())
} else {
  getwd()
}

for (.f in c("00_packages.R", "config.R", "dgp.R", "encoders.R",
             "methods.R", "metrics.R", "runner.R", "plots.R", "saber.R")) {
  source(file.path(.proj_root, "R", .f))
}
rm(.f)
