# Guía de ejecución: de cero a resultados

Todos los comandos se corren desde la **raíz del repo** (`encoding-alta-cardinalidad/`). Suponen que ya copiaron al repo los archivos del último zip (R/metrics.R, encoders.R, methods.R, runner.R, plots.R; scripts/03, 04, 05; .gitignore; README; docs/).

## Orden de ejecución

``` bash
# 0. Entorno (una sola vez por máquina)
Rscript scripts/00_setup.R

# 1. Verificación: DEBE terminar con "Smoke test completo." (6 líneas [OK] + tabla de 10 métodos)
Rscript scripts/01_smoke_test.R

# 2. Tiempo del escenario más pesado con los 10 métodos -> decide si R = 500 cabe
Rscript scripts/02b_timing_k500.R 3

# 3. Conservar la corrida anterior (8 métodos) para la comprobación de reproducibilidad
mv results/raw results/raw_v1_8metodos
cp results/summary/summary.csv results/summary/summary_v1_8metodos.csv

# 4. Corrida PRINCIPAL (β = 0.5): 72 escenarios x R = 500 x 10 métodos
Rscript scripts/03_run_full.R 3
#    Si se interrumpe: repetir EXACTAMENTE el mismo comando (reanuda; NO usar "overwrite")

# 5. Comprobar que los 8 métodos originales dan resultados idénticos (debe decir [OK])
Rscript scripts/06_check_reproduce.R

# 6. Corrida NULA (β = 0), mismas semillas: sirve para el error tipo I
Rscript scripts/05_run_null.R 3

# 7. Resúmenes y figuras
Rscript scripts/04_summarize.R results/raw main
Rscript scripts/04_summarize.R results/raw_null null

# 8. Zip plots de escenarios críticos
Rscript scripts/07_zip_plots.R

# 9. Lee solo las 7 columnas necesarias, limpia y guarda data/processed/saber_clean.rds
Rscript scripts/08_saber_exploracion.R

# 10. Submuestreos: 6 celdas (K = 100 y 500, N/K = 2, 5 y 20) × 200 réplicas × 10 métodos
Rscript scripts/09_saber_aplicacion.R 3 200
```

Sustituyan `3` por el número de núcleos que quieran usar (déjenle uno libre al sistema). Los resultados no cambian con el número de núcleos.

## Qué hace cada archivo

| Archivo | Función |
|------------------------------------|------------------------------------|
| `R/00_packages.R` | Carga lme4, dplyr, tidyr, ggplot2, parallel |
| `R/config.R` | Parámetros del diseño (`config`) y `make_grid()` con los 72 escenarios |
| `R/dgp.R` | Proceso generador: tamaños de grupo (balanceado/desbalanceado), datos de entrenamiento y prueba |
| `R/encoders.R` | Codificaciones: ingenuo, suavizado ($m$ fijo o $m^*$ estimado), James–Stein (Morris), out-of-fold, GLMM-FCV |
| `R/methods.R` | Los 10 métodos de ajuste (OLS-dummy, RE, RE+Mundlak, JS, 3 TE, TE-CV, GLMM-CV, DML) y `methods_registry` |
| `R/metrics.R` | Métricas por réplica y resumen Monte Carlo con MCSE, ModSE y cobertura libre de sesgo |
| `R/runner.R` | Ejecución en paralelo reproducible (un flujo L'Ecuyer por escenario, un sub-flujo por réplica), guarda estados del RNG |
| `R/plots.R` | `plot_metric()` (paneles por factores) y `plot_zip()` |
| `R/load_all.R` | Carga todo el código; lo usan los scripts y los núcleos paralelos |
| `scripts/00_setup.R` | Crea o restaura el entorno `renv` (versiones fijas) |
| `scripts/01_smoke_test.R` | Valida DGP, encoders, equivalencia OLS-within = `lm`, que corren los 10 métodos y que dos corridas con la misma semilla coinciden |
| `scripts/02_pilot.R` | Piloto $R=50$ en subconjunto de la malla (ya ejecutado; no necesario de nuevo) |
| `scripts/02b_timing_k500.R` | Mide los escenarios más pesados y estima la duración total |
| `scripts/03_run_full.R` | Simulación principal → `results/raw/` (un `.rds` por escenario, `states_*.rds`, `timing.csv`, `config.rds`, `session_info.txt`) |
| `scripts/05_run_null.R` | Igual con $\beta=0$ → `results/raw_null/` |
| `scripts/06_check_reproduce.R` | Compara la corrida nueva con la antigua en los 8 métodos originales |
| `scripts/04_summarize.R` | Resumen por escenario y método → `results/summary/summary.csv` (o `summary_null.csv`) y figuras PNG |
| `scripts/07_zip_plots.R` | Zip plots → `results/figures/zip/` |
| `Makefile`, `.gitignore`, `.Rproj` | Atajos, archivos que no se versionan, proyecto de RStudio |
| `docs/` | `informe_metodologico.md`, `decisiones_diseno.md`, `derivacion_sesgo_te.md`, `github_setup.md`, `plan_trabajo.md`, esta guía |

## Qué esperar

-   **Smoke test:** al final imprime una tabla con 10 métodos y `fail_rate = 0`.
-   **Tiempo:** la corrida anterior (8 métodos) tardó ≈ 20 min con 3 núcleos; `te_glmm_cv` añade 6 ajustes `lmer` por réplica, así que el paso 2 le dice la cifra real.
-   **Archivos que salen:** `results/summary/summary.csv`, `summary_null.csv` y figuras en `results/figures/` (principal) y `results/figures/null/`.
-   **Qué no subir a GitHub:** `results/raw*`, `results/pilot`. Sí subir `renv.lock`, `results/summary/*.csv` y `results/figures/`.

## Si algo falla

| Síntoma | Causa probable | Qué hacer |
|------------------------|------------------------|------------------------|
| El smoke test falla en el paso 5 con `te_glmm_cv` o `dml_cf` | Código nuevo no probado | Enviar el mensaje de error completo |
| `fail_rate > 0` en algún método nuevo | Error capturado en réplicas | Enviar `summary.csv` filtrado por ese método |
| `06_check_reproduce.R` imprime diferencias | Algún método viejo cambió de resultado | No continuar; enviar la salida |
| La corrida se interrumpe | Cierre de sesión, suspensión del equipo | Repetir el mismo comando del paso 4 (o 6) |
