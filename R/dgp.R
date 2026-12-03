# Proceso generador de datos (DGP)
#   Y_gj = beta0 + beta1 x_gj + u_g + eps_gj,  u_g ~ N(0, tau^2), eps ~ N(0, sigma^2)
#   x_gj = rho * u_g/tau + sqrt(1 - rho^2) * w_gj,  w ~ N(0,1)  =>  Var(x)=1, Corr(x,u)=rho

# Tamaños de grupo: balanceado => N/K exacto; desbalanceado => 1 + Multinomial(N-K, p),
# p_g proporcional a exp(sd_unbal * z_g)  (mínimo 1 observación por grupo).
simulate_sizes <- function(K, N, balance, sd_unbal = 1) {
  if (balance == "balanced") {
    stopifnot(N %% K == 0)
    return(rep(as.integer(N / K), K))
  }
  p <- exp(sd_unbal * rnorm(K))
  p <- p / sum(p)
  1L + as.integer(rmultinom(1, size = N - K, prob = p))
}

gen_data <- function(n_g, u, tau, rho, beta0, beta1, sigma) {
  K <- length(n_g)
  g <- rep(seq_len(K), times = n_g)
  ug <- u[g]
  n <- length(g)
  x <- rho * ug / tau + sqrt(1 - rho^2) * rnorm(n)
  y <- beta0 + beta1 * x + ug + rnorm(n, sd = sigma)
  data.frame(y = y, x = x, g = factor(g, levels = seq_len(K)))
}

# Una réplica: u y tamaños nuevos; entrenamiento y prueba comparten grupos (u) y tamaños.
simulate_rep <- function(sc, cfg = config) {
  sigma <- sqrt(cfg$sigma2)
  tau   <- sqrt(sc$tau2_ratio * cfg$sigma2)
  n_g   <- simulate_sizes(sc$K, sc$N, sc$balance, cfg$sd_unbal)
  u     <- rnorm(sc$K, sd = tau)
  train <- gen_data(n_g, u, tau, sc$rho, cfg$beta0, cfg$beta1, sigma)
  test  <- gen_data(n_g, u, tau, sc$rho, cfg$beta0, cfg$beta1, sigma)
  list(train = train, test = test, alpha = cfg$beta0 + u, n_g = n_g)
}
