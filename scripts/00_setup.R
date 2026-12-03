# Preparación del entorno reproducible (ejecutar UNA vez por máquina, desde la raíz del repo).
# Primera vez (quien crea el repo):  inicializa renv y toma el snapshot.
# Colaboradores / máquinas nuevas:   restaura las versiones exactas desde renv.lock.
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")

if (file.exists("renv.lock")) {
  renv::restore(prompt = FALSE)
} else {
  renv::init(bare = TRUE)
  renv::install(c("lme4", "dplyr", "tidyr", "ggplot2"))
  renv::snapshot(prompt = FALSE)   # genera renv.lock  -> hacer commit de este archivo
}
cat("Entorno listo. R:", R.version.string, "\n")
