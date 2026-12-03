.RECIPEPREFIX = >
.PHONY: setup test pilot full summary clean

setup:
> Rscript scripts/00_setup.R

test:
> Rscript scripts/01_smoke_test.R

pilot:
> Rscript scripts/02_pilot.R

full:
> Rscript scripts/03_run_full.R

summary:
> Rscript scripts/04_summarize.R

clean:
> rm -rf results/pilot results/raw
