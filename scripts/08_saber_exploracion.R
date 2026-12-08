# Exploración y limpieza de Saber 11 (2025-2).  Rscript scripts/08_saber_exploracion.R
# Entrada : data/raw/Examen_Saber_11_20252.txt  (separador ';')
# Salidas : data/processed/saber_clean.rds  y  results/saber/exploracion.txt
source("R/load_all.R")
f <- "data/raw/Examen_Saber_11_20252.txt"
stopifnot(file.exists(f))
dir.create("results/saber", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# Evita subir la base procesada y las corridas crudas de la aplicación
gi <- if (file.exists(".gitignore")) readLines(".gitignore") else character()
add <- setdiff(c("data/processed/", "results/saber/raw/"), gi)
if (length(add)) writeLines(c(gi, add), ".gitignore")

sink("results/saber/exploracion.txt", split = TRUE)

# ---- lectura solo de las columnas necesarias
hdr <- strsplit(readLines(f, n = 1, warn = FALSE), ";")[[1]]
hdr[1] <- sub("^﻿", "", hdr[1])
need <- c("periodo", "estu_estudiante", "cole_cod_dane_establecimiento",
          "cole_cod_mcpio_ubicacion", "cole_naturaleza", "fami_estratovivienda", "punt_global")
miss <- setdiff(need, hdr)
if (length(miss)) stop("Faltan columnas: ", paste(miss, collapse = ", "))
cc <- ifelse(hdr %in% need, "character", "NULL")
cc[hdr == "punt_global"] <- "numeric"
d <- read.table(f, sep = ";", header = TRUE, col.names = hdr, colClasses = cc, quote = "",
                comment.char = "", na.strings = c("", "NA"), fileEncoding = "UTF-8",
                stringsAsFactors = FALSE, fill = TRUE)

cat("\n== Lectura ==\nFilas:", nrow(d), "| columnas leídas:", ncol(d), "\n")
cat("\nPeriodo:\n"); print(table(d$periodo, useNA = "ifany"))
cat("\nestu_estudiante:\n"); print(table(d$estu_estudiante, useNA = "ifany"))
cat("\nfami_estratovivienda:\n"); print(table(d$fami_estratovivienda, useNA = "ifany"))
cat("\npunt_global:\n"); print(summary(d$punt_global))
cat("\nNA en cole_cod_dane_establecimiento:", sum(is.na(d$cole_cod_dane_establecimiento)), "\n")

# ---- filtros
n0 <- nrow(d)
d <- d[!is.na(d$estu_estudiante) & d$estu_estudiante == "ESTUDIANTE", ]; n1 <- nrow(d)
d$x_raw <- suppressWarnings(as.integer(sub("^Estrato ", "", d$fami_estratovivienda)))
d <- d[!is.na(d$punt_global) & !is.na(d$x_raw) & !is.na(d$cole_cod_dane_establecimiento), ]
n2 <- nrow(d)
cat(sprintf("\n== Filtros ==\nInicial: %d | solo ESTUDIANTE: %d | con puntaje, estrato 1-6 y colegio: %d\n", n0, n1, n2))

clean <- data.frame(y = d$punt_global, x = d$x_raw,
                    school = d$cole_cod_dane_establecimiento,
                    mcpio = d$cole_cod_mcpio_ubicacion,
                    naturaleza = d$cole_naturaleza, stringsAsFactors = FALSE)
saveRDS(clean, "data/processed/saber_clean.rds")

# ---- estructura de niveles
ng <- table(clean$school)
cat("\n== Colegios (K) y tamaños (N/K) ==\n")
cat("K =", length(ng), "| N =", nrow(clean), "| N/K medio =", round(nrow(clean) / length(ng), 1), "\n")
cat("Cuantiles de estudiantes por colegio:\n"); print(quantile(as.numeric(ng), c(0, .05, .25, .5, .75, .95, 1)))
for (m in c(2, 7, 22, 40)) cat(sprintf("Colegios con >= %d estudiantes: %d\n", m, sum(ng >= m)))
cat("Municipios distintos:", length(unique(clean$mcpio)), "\n")

# ---- estructura que importa para el estudio: confusión entre colegio y estrato
g  <- factor(clean$school)
ey <- eb_params(clean$y, g)
ex <- eb_params(as.numeric(clean$x), g)
cat("\n== Correlaciones intra-colegio (ICC por momentos) ==\n")
cat(sprintf("ICC de punt_global: %.3f | ICC de estrato: %.3f\n",
            ey$tau2 / (ey$tau2 + ey$s2w), ex$tau2 / (ex$tau2 + ex$s2w)))

xc <- clean$x - ave(clean$x, g); yc <- clean$y - ave(clean$y, g)
bW <- sum(xc * yc) / sum(xc^2)
st_y <- group_stats(clean$y, g); st_x <- group_stats(as.numeric(clean$x), g)
bB <- unname(coef(lm(st_y$mean ~ st_x$mean, weights = st_y$n))[2])
cat(sprintf("Pendiente within (OLS con dummies): %.2f | pendiente between (medias por colegio): %.2f\n", bW, bB))
cat(sprintf("Cor(media estrato, media puntaje) entre colegios: %.3f\n", cor(st_x$mean, st_y$mean)))
cat("Si within y between difieren mucho, hay confusión de nivel (rho != 0): el caso donde RE sin Mundlak sesga.\n")
sink()
cat("\nListo. Revisar results/saber/exploracion.txt y pegar su contenido.\n")
