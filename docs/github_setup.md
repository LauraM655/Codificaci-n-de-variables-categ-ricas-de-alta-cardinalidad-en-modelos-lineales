# Conectar con GitHub (y trabajar entre dos personas)

## 1. Una persona crea el repo (Laura o Nicolás)
```bash
cd encoding-alta-cardinalidad
git init -b main
git add .
git commit -m "Base reproducible del proyecto"
gh auth login                                   # una vez
gh repo create encoding-alta-cardinalidad --private --source=. --push
```
Sin `gh`: crear el repo vacío en github.com y luego
`git remote add origin <URL> && git push -u origin main`.

## 2. Agregar a la otra persona
GitHub → Settings → Collaborators → Add people. Luego:
```bash
git clone <URL> && cd encoding-alta-cardinalidad
Rscript scripts/00_setup.R        # restaura renv.lock
Rscript scripts/01_smoke_test.R
```

## 3. Flujo de trabajo (pocos días: simple)
- Una rama por tarea: `git switch -c feat/pilot`; PR a `main`; la otra persona revisa rápido.
- `git pull --rebase` antes de empezar cada sesión.
- Commits pequeños y en español descriptivo.
- Cada persona edita archivos distintos (p. ej. una `R/`, otra `docs/`/informe) para evitar conflictos.

## 4. Qué NO subir
`results/raw/`, `results/pilot/`, datos crudos de Saber 11 (ya en `.gitignore`). Sí subir:
`renv.lock`, `results/summary/summary.csv` y `results/figures/`.

## 5. Reproducibilidad en la entrega
Tras la corrida completa: guardar `results/raw/session_info.txt` y `config.rds`, y crear un tag:
`git tag -a v1.0-entrega -m "Resultados finales" && git push --tags`.
