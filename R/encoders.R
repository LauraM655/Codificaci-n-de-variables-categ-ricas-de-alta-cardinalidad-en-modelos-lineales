# Codificaciones de la variable categórica (target encodings).
# Cada encoder recibe (y, g) con g factor de K niveles y devuelve
#   list(train = codificación por fila del entrenamiento,
#        levels = codificación por nivel (vector de longitud K), usada para prueba)

group_stats <- function(y, g) {
  K  <- nlevels(g)
  gi <- as.integer(g)
  n  <- tabulate(gi, K)
  s  <- numeric(K); ss <- numeric(K)
  rs  <- rowsum(y, gi);   s[as.integer(rownames(rs))]  <- rs[, 1]
  rs2 <- rowsum(y^2, gi); ss[as.integer(rownames(rs2))] <- rs2[, 1]
  list(n = n, sum = s, ss = ss,
       mean = ifelse(n > 0, s / n, NA_real_), K = K)
}

# Parámetros empíricos-Bayes (ANOVA de una vía, estimador de momentos)
#   s2w  = MSW (varianza intra-grupo; para TE es marginal en y, incluye beta1^2 (1-rho^2))
#   tau2 = max(0, (MSB - MSW)/n0),  n0 = (N - sum n_g^2 / N)/(K - 1)
eb_params <- function(y, g) {
  st <- group_stats(y, g)
  ne <- st$n > 0
  K1 <- sum(ne); N <- length(y); mu <- mean(y)
  ssw <- sum(st$ss[ne]) - sum(st$n[ne] * st$mean[ne]^2)
  dfw <- N - K1
  s2w <- if (dfw > 0) max(0, ssw / dfw) else 0
  if (K1 > 1) {
    msb <- sum(st$n[ne] * (st$mean[ne] - mu)^2) / (K1 - 1)
    n0  <- (N - sum(st$n[ne]^2) / N) / (K1 - 1)
    tau2 <- max(0, (msb - s2w) / n0)
  } else tau2 <- 0
  list(mu = mu, s2w = s2w, tau2 = tau2, K1 = K1, N = N, st = st,
       m_eb = if (tau2 > 0) s2w / tau2 else Inf)
}

wrap_enc <- function(e_lvl, g) list(train = e_lvl[as.integer(g)], levels = e_lvl)

# (a) TE ingenuo: media del grupo incluyendo la propia observación (fuga de información)
enc_naive <- function(y, g) {
  st <- group_stats(y, g)
  e <- ifelse(st$n > 0, st$mean, mean(y))
  wrap_enc(e, g)
}

# (b) TE suavizado: (n_g ybar_g + m mu)/(n_g + m).  m = NULL => m* = s2w/tau2 (óptimo Bayes
# bajo prior normal, estimado por momentos). m = Inf => media global.
enc_smooth <- function(y, g, m = NULL) {
  p <- eb_params(y, g); st <- p$st
  if (is.null(m)) m <- p$m_eb
  if (is.infinite(m)) {
    e <- rep(p$mu, st$K)
  } else if (m <= 0) {
    e <- ifelse(st$n > 0, st$mean, p$mu)
  } else {
    e <- ifelse(st$n > 0, (st$sum + m * p$mu) / (st$n + m), p$mu)
  }
  wrap_enc(e, g)
}

# (c) James-Stein / Morris (1983) empírico-Bayes con varianzas desiguales D_g = s2w/n_g
enc_js <- function(y, g) {
  p <- eb_params(y, g); st <- p$st; ne <- st$n > 0
  K1 <- p$K1; ybar <- st$mean[ne]
  m0 <- mean(ybar)
  e <- rep(m0, st$K)
  if (K1 >= 4 && p$s2w > 0) {
    D <- p$s2w / st$n[ne]
    S <- sum((ybar - m0)^2)
    A <- max(0, S / (K1 - 1) - mean(D))
    B <- if (A <= 0) rep(1, K1) else ((K1 - 3) / (K1 - 1)) * D / (D + A)
    e[ne] <- (1 - B) * ybar + B * m0
  } else {
    e[ne] <- ybar  # K < 4: no hay contracción posible (fuera del diseño)
  }
  wrap_enc(e, g)
}

# (d) TE suavizado con validación cruzada F-fold: la codificación de cada fila se calcula
# sin ella (out-of-fold). Los niveles para prueba usan todo el entrenamiento.
enc_oof <- function(y, g, F = 5L,
                    level_fun = function(y, g) enc_smooth(y, g)$levels) {
  N <- length(y)
  folds <- sample(rep_len(seq_len(F), N))
  gi <- as.integer(g)
  e_tr <- numeric(N)
  for (f in seq_len(F)) {
    hold <- folds == f
    e_f <- level_fun(y[!hold], g[!hold])
    e_tr[hold] <- e_f[gi[hold]]
  }
  list(train = e_tr, levels = level_fun(y, g))
}

# (e) GLMM-FCV (Pargent et al. 2022): codificación = moda condicional de un LMM
# y ~ 1 + (1 | g) ajustado por REML; niveles ausentes => intercepto global.
glmm_levels <- function(y, g) {
  K <- nlevels(g)
  out <- tryCatch({
    d <- data.frame(y = y, g = droplevels(g))
    fit <- suppressMessages(suppressWarnings(
      lmer(y ~ 1 + (1 | g), data = d, REML = TRUE,
           control = lmerControl(check.conv.singular = "ignore"))))
    mu <- lme4::fixef(fit)[[1]]
    re <- lme4::ranef(fit)$g
    e <- rep(mu, K)
    e[match(rownames(re), levels(g))] <- mu + re[, 1]
    e
  }, error = function(err) enc_smooth(y, g)$levels)
  out
}

enc_glmm_oof <- function(y, g, F = 5L) enc_oof(y, g, F, level_fun = glmm_levels)
