# Zip plots (Morris et al. 2019) para escenarios críticos: muestran si la subcobertura viene de
# sesgo (IC corridos a un lado) o de error estándar subestimado (IC demasiado angostos).
# Rscript scripts/07_zip_plots.R
source("R/load_all.R")
cfg  <- readRDS("results/raw/config.rds")
raw  <- load_raw("results/raw")
grid <- make_grid(cfg)

pick <- function(K, nk, tau2_ratio, rho, balance)
  grid$scenario_id[grid$K == K & grid$nk == nk & grid$tau2_ratio == tau2_ratio &
                   grid$rho == rho & grid$balance == balance]

escenarios <- list(
  K500_nk2_rho05    = pick(500, 2, 0.5, 0.5, "balanced"),
  K500_nk20_rho0    = pick(500, 20, 0.5, 0, "balanced"),
  K100_nk5_rho05_ub = pick(100, 5, 2, 0.5, "unbalanced"),
  K20_nk2_rho0      = pick(20, 2, 0.5, 0, "balanced")
)
metodos <- intersect(c("ols_dummy", "re", "re_mundlak", "te_naive", "te_cv", "dml_cf"),
                     unique(raw$method))

dir.create("results/figures/zip", recursive = TRUE, showWarnings = FALSE)
for (nm in names(escenarios)) {
  p <- plot_zip(raw, escenarios[[nm]], metodos, cfg) + ggtitle(nm)
  ggsave(file.path("results/figures/zip", paste0("zip_", nm, ".png")), p,
         width = 10, height = 6, dpi = 200)
}
cat("Zip plots en results/figures/zip/\n")
