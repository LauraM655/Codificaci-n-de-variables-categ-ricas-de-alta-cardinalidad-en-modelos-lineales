# Prueba de humo: verifica DGP, encoders, equivalencia OLS-within == lm con dummies,
# que todos los métodos corren y que la simulación es reproducible.
# Ejecutar PRIMERO:  Rscript scripts/01_smoke_test.R
source("R/load_all.R")
cfg <- config
cfg$ncores <- 1L
ok <- function(msg) cat("[OK]", msg, "\n")

## 1. Tamaños de grupo
set.seed(1)
s_b <- simulate_sizes(20, 100, "balanced")
s_u <- simulate_sizes(20, 40, "unbalanced", 1)
stopifnot(all(s_b == 5L), sum(s_u) == 40, min(s_u) >= 1)
ok("tamaños de grupo (balanceado / desbalanceado, mínimo 1)")

## 2. DGP: Var(x) ~ 1, Corr(x, u) ~ rho
K <- 3000; n_g <- rep(40L, K); tau <- sqrt(2); rho <- 0.5
u <- rnorm(K, sd = tau)
d <- gen_data(n_g, u, tau, rho, 0, 0.5, 1)
stopifnot(abs(var(d$x) - 1) < 0.03, abs(cor(d$x, u[as.integer(d$g)]) - rho) < 0.03)
ok("DGP: Var(x)=1 y Corr(x,u)=rho")

## 3. Encoders sobre un ejemplo a mano
y <- c(1, 2, 3, 4, 5, 6); g <- factor(rep(1:3, each = 2))
stopifnot(all.equal(enc_naive(y, g)$levels, c(1.5, 3.5, 5.5)),
          all.equal(enc_smooth(y, g, m = Inf)$levels, rep(3.5, 3)),
          all.equal(enc_smooth(y, g, m = 0)$levels, c(1.5, 3.5, 5.5)),
          all.equal(enc_smooth(y, g, m = 2)$levels, c(2.5, 3.5, 4.5)))
ok("encoders: naive, smooth (m = 0, 2, Inf)")

## 4. OLS-within == lm con dummies (Frisch-Waugh-Lovell)
sc <- make_grid(cfg)[1, ]
set.seed(2); rep1 <- simulate_rep(sc, cfg)
f1 <- fit_ols_dummy(rep1$train, rep1$test, cfg)
f2 <- lm(y ~ x + g, data = rep1$train)
stopifnot(abs(f1$beta - coef(f2)[["x"]]) < 1e-8,
          abs(f1$se - summary(f2)$coefficients["x", 2]) < 1e-8,
          f1$df == f2$df.residual)
ok("OLS-within coincide con lm(y ~ x + g) en beta, se y gl")

## 5. Todos los métodos corren y devuelven valores finitos
for (nm in names(methods_registry)) {
  fit <- methods_registry[[nm]](rep1$train, rep1$test, cfg)
  stopifnot(is.finite(fit$beta), is.finite(fit$se), length(fit$level_hat) == sc$K,
            length(fit$pred_test) == nrow(rep1$test))
}
ok(paste("métodos:", paste(names(methods_registry), collapse = ", ")))

## 6. Mini-simulación reproducible (2 corridas idénticas) y cobertura razonable
cfg$R <- 20L
tmp1 <- tempfile("a"); tmp2 <- tempfile("b")
r1 <- run_grid(make_grid(cfg)[1, ], cfg, tmp1, verbose = FALSE)
r2 <- run_grid(make_grid(cfg)[1, ], cfg, tmp2, verbose = FALSE)
stopifnot(isTRUE(all.equal(r1, r2)))
ok("reproducibilidad: dos corridas con la misma semilla son idénticas")
print(summarise_results(r1, cfg)[, c("method", "bias", "emp_sd", "coverage", "test_excess", "fail_rate")])
cat("\nSmoke test completo.\n")
