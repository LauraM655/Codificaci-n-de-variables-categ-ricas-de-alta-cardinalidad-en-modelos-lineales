# Configuración central del experimento (anteproyecto: 72 escenarios, R = 500)

default_cores <- function() {
  nc <- parallel::detectCores(logical = FALSE)
  if (is.na(nc)) nc <- 2L
  max(1L, as.integer(nc) - 1L)
}

config <- list(
  # Factores del diseño
  K_vals          = c(20L, 100L, 500L),
  nk_vals         = c(2L, 5L, 20L),         # N/K
  tau2_ratio_vals = c(0.5, 2),              # tau^2 / sigma^2
  rho_vals        = c(0, 0.5),              # Corr(x, u_g)
  balance_vals    = c("balanced", "unbalanced"),
  # Parámetros fijos del DGP
  sigma2   = 1,
  beta0    = 0,
  beta1    = 0.5,
  sd_unbal = 1,        # sd del log-peso de los grupos en el caso desbalanceado
  # Simulación
  R        = 500L,
  alpha    = 0.05,
  folds_te = 5L,
  base_seed = 20261202L,
  ncores    = default_cores()
)

make_grid <- function(cfg = config) {
  g <- expand.grid(
    K          = cfg$K_vals,
    nk         = cfg$nk_vals,
    tau2_ratio = cfg$tau2_ratio_vals,
    rho        = cfg$rho_vals,
    balance    = cfg$balance_vals,
    stringsAsFactors = FALSE
  )
  g$N <- as.integer(g$K * g$nk)
  g$scenario_id <- seq_len(nrow(g))
  g
}
