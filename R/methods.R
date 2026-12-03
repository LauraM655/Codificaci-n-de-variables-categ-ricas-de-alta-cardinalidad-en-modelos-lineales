# Métodos de estimación. Cada uno recibe (train, test, cfg) y devuelve
#   list(beta, se, df, level_hat, pred_test, singular)
# level_hat[g] = intercepto ajustado del grupo g en x = 0 (estimando alpha_g = beta0 + u_g).

# (1) OLS con dummies  == estimador intra-grupos (within) por Frisch-Waugh-Lovell
fit_ols_dummy <- function(train, test, cfg) {
  g <- train$g
  xc <- train$x - ave(train$x, g)
  yc <- train$y - ave(train$y, g)
  sxx <- sum(xc^2)
  b <- sum(xc * yc) / sxx
  res <- yc - b * xc
  K1 <- length(unique(g)); N <- nrow(train)
  df <- N - K1 - 1
  s2 <- sum(res^2) / df
  gi <- as.integer(g)
  ybar <- tapply(train$y, gi, mean); xbar <- tapply(train$x, gi, mean)
  a <- numeric(nlevels(g)); a[as.integer(names(ybar))] <- ybar - b * xbar
  list(beta = b, se = sqrt(s2 / sxx), df = df, level_hat = a,
       pred_test = a[as.integer(test$g)] + b * test$x, singular = NA)
}

# (2) Efectos aleatorios (REML); mundlak = TRUE agrega la media grupal de x (Mundlak 1978)
fit_re <- function(train, test, cfg, mundlak = FALSE) {
  d <- train
  gm <- tapply(d$x, d$g, mean)               # media de x por grupo (entrenamiento)
  d$xbar <- as.numeric(gm[as.character(d$g)])
  fml <- if (mundlak) y ~ x + xbar + (1 | g) else y ~ x + (1 | g)
  fit <- suppressMessages(suppressWarnings(
    lmer(fml, data = d, REML = TRUE,
         control = lmerControl(check.conv.singular = "ignore"))))
  fe <- lme4::fixef(fit)
  re <- lme4::ranef(fit)$g
  u_hat <- numeric(nlevels(d$g)); names(u_hat) <- levels(d$g)
  u_hat[rownames(re)] <- re[, 1]
  gam <- if (mundlak) fe[["xbar"]] else 0
  xb  <- as.numeric(gm[levels(d$g)])
  level_hat <- fe[["(Intercept)"]] + gam * ifelse(is.na(xb), 0, xb) + u_hat
  pred <- level_hat[as.integer(test$g)] + fe[["x"]] * test$x
  list(beta = fe[["x"]], se = sqrt(as.numeric(vcov(fit)["x", "x"])), df = Inf,
       level_hat = as.numeric(level_hat), pred_test = as.numeric(pred),
       singular = lme4::isSingular(fit))
}

# (3) Regresión lineal sobre x y la codificación e = enc(y, g)
fit_te <- function(train, test, cfg, enc_fun) {
  enc <- enc_fun(train$y, train$g)
  d <- data.frame(y = train$y, x = train$x, e = enc$train)
  fit <- lm(y ~ x + e, data = d)
  cf <- coef(fit); cf[is.na(cf)] <- 0         # e colineal (p.ej. constante) => coef 0
  se <- summary(fit)$coefficients["x", "Std. Error"]
  level_hat <- cf[["(Intercept)"]] + cf[["e"]] * enc$levels
  pred <- level_hat[as.integer(test$g)] + cf[["x"]] * test$x
  list(beta = cf[["x"]], se = se, df = fit$df.residual,
       level_hat = as.numeric(level_hat), pred_test = as.numeric(pred),
       singular = NA)
}

methods_registry <- list(
  ols_dummy    = function(tr, te, cfg) fit_ols_dummy(tr, te, cfg),
  re           = function(tr, te, cfg) fit_re(tr, te, cfg, mundlak = FALSE),
  re_mundlak   = function(tr, te, cfg) fit_re(tr, te, cfg, mundlak = TRUE),
  js           = function(tr, te, cfg) fit_te(tr, te, cfg, enc_js),
  te_naive     = function(tr, te, cfg) fit_te(tr, te, cfg, enc_naive),
  te_smooth_m1 = function(tr, te, cfg) fit_te(tr, te, cfg, function(y, g) enc_smooth(y, g, m = 1)),
  te_smooth_eb = function(tr, te, cfg) fit_te(tr, te, cfg, function(y, g) enc_smooth(y, g)),
  te_cv        = function(tr, te, cfg) fit_te(tr, te, cfg, function(y, g) enc_oof(y, g, cfg$folds_te))
)
