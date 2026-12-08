# Encodings de variables categóricas de alta cardinalidad en modelos lineales

Simulación Monte Carlo (72 escenarios × R = 500) que compara estimación, inferencia y predicción de
OLS con dummies, efectos aleatorios (REML, con y sin Mundlak), James–Stein (Morris 1983) y variantes
de target encoding (ingenuo, suavizado, suavizado con CV). Producto final: **Guía de Selección de
Encodings** según K, N, N/K, desbalance, τ²/σ² y ρ.

## Estructura
```
R/        código (config, dgp, encoders, methods, metrics, runner, plots)
scripts/  00_setup · 01_smoke_test · 02_pilot · 03_run_full · 04_summarize
docs/     decisiones_diseno.md · github_setup.md · plan_trabajo.md
results/  summary/ y figures/ (se versionan); raw/ y pilot/ (NO se versionan)
```

## Reproducir
```bash
Rscript scripts/00_setup.R        # entorno renv (una vez)
Rscript scripts/01_smoke_test.R   # verificación; DEBE pasar antes de lo demás
Rscript scripts/02_pilot.R        # R=50, mide tiempos
Rscript scripts/03_run_full.R 4   # simulación completa (argumento: núcleos)
Rscript scripts/04_summarize.R    # CSV + figuras
```
(o `make setup test pilot full summary`). Los resultados son idénticos sin importar el número de
núcleos: stream L'Ecuyer-CMRG por escenario y sub-stream por réplica, semilla base en `R/config.R`.

## Estado
Smoke test y piloto ejecutados (OK). Corrida principal (8 métodos) completa; ampliada a 10 métodos (+ te_glmm_cv, dml_cf) y corrida nula (beta1 = 0) pendientes de ejecutar: ver docs/informe_metodologico.md.
Ver `docs/plan_trabajo.md` para el calendario hasta el 15 de diciembre.
