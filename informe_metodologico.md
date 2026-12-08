# Informe metodológico del proyecto
## Codificación de variables categóricas de alta cardinalidad en modelos lineales: un estudio de simulación sobre estimación, inferencia y predicción

*Laura K. Martínez Castiblanco · Nicolás Suárez Gutiérrez — Maestría en Estadística, UNAL, Modelos Lineales*
*Estado a 7 de diciembre de 2026. Entrega: 15 de diciembre (23:59). Exposición: 16 de diciembre (8 min).*

> **Aviso de honestidad sobre el estado del código.** Las corridas del piloto y la principal (72 escenarios × R = 500, 8 métodos) **sí se ejecutaron** y sus resultados están en la sección 5. Las ampliaciones descritas en 3.5, 4 y 9 (métodos `te_glmm_cv` y `dml_cf`, corrida nula con β = 0, MCSE completos, cobertura libre de sesgo exacta, zip plots) **están escritas pero no se han ejecutado**; hay que correr primero `scripts/01_smoke_test.R`. Los números de la sección 5 provienen de `results/summary/summary.csv` (8 métodos). La cobertura libre de sesgo que aparece allí es una aproximación calculada a partir de ModSE/EmpSE, no el valor exacto.
> La bibliografía de la sección 11 sigue la del anteproyecto (numeración [1]–[17]); las referencias adicionales que usa este informe están marcadas con ‡.

---

## 1. Resumen ejecutivo

1. **Pregunta.** Cuando una variable categórica tiene $K$ grande y $N/K$ pequeño, ¿qué pasa con la estimación, la inferencia y la predicción según se la codifique (dummy/MCO, efectos aleatorios, James–Stein, target encoding ingenuo/suavizado/CV) o se la modele como parte aleatoria de un modelo mixto?
2. **Diseño.** Simulación Monte Carlo factorial, 72 escenarios ($K\in\{20,100,500\}$, $N/K\in\{2,5,20\}$, $\tau^2/\sigma^2\in\{0.5,2\}$, $\rho\in\{0,0.5\}$, balanceado/desbalanceado), $R=500$, bajo el estándar ADEMP de Morris, White & Crowther (2019).
3. **Hallazgos centrales.**
   - Solo **OLS-dummy** y **RE+Mundlak** tienen inferencia válida en todo el diseño (cobertura 0.945–0.955).
   - **RE sin Mundlak** es el más eficiente con $\rho=0$ (RMSE 13 % menor que OLS con $N/K=2$), pero con $\rho=0.5$ sesga $\hat\beta$ (+0.30, +0.13, +0.03 para $N/K=2,5,20$). Derivé una fórmula aproximada del sesgo que coincide con la simulación.
   - **Target encoding con fuga** (ingenuo, suavizado, JS) tiene sesgo de atenuación $\approx -\beta/n$ **que no desaparece al crecer $K$**: la cobertura cae a ≈ 0 con $K=500$. Derivé el límite exacto del sesgo y coincide con la simulación (diferencias ≤ 0.012).
   - **TE con CV** elimina la fuga (válido con $\rho=0$) pero **no** el confundimiento (con $\rho=0.5$ se comporta como el RE sin Mundlak).
   - Para **predecir**, el modelo mixto usado directamente (RE+Mundlak) iguala o supera a todas las variantes de encoding con $N/K$ pequeño (empata con TE-CV solo con $\rho=0.5$).
4. **Mensaje de fondo.** En un modelo lineal, el encoding es un procedimiento en dos etapas (plug-in) que aproxima, peor, lo que el modelo mixto hace en una sola etapa con verosimilitud conjunta. El encoding solo se justifica cuando el modelo final no admite efectos aleatorios.

---

## 2. Evaluación del proyecto frente a las consideraciones recibidas

| # | Consideración | Estado actual | Acción tomada / pendiente |
|---|---|---|---|
| 1 | Marco unificado: cada método como matriz de diseño/estimador con parámetro de contracción y estimando propio | Los 8 métodos implementados coinciden con la tabla propuesta; el estimando de nivel es $\alpha_l=\beta_0+u_l$ en todos | Se adopta la tabla (sección 3.1) como núcleo del marco teórico |
| 2 | Sesgo por confusión al contraer ($\rho\neq0$) | Confirmado empíricamente (RE y TE-CV: +0.30 con $N/K=2$) | Se añadió la fórmula aproximada de sesgo del RE (3.2) |
| 3 | Fuga de información y regresor generado distorsionan SE, cobertura y error tipo I | La **cobertura** sí colapsa, pero la causa dominante es el **sesgo**, no el SE: ModSE/EmpSE ≈ 0.90–0.94 con $N/K=2$ y ≈ 1.00 con $N/K=20$; cobertura libre de sesgo (aprox.) 0.92–0.95 | **Matiz a la consideración**: la narrativa debe decir «sesgo de atenuación + SE ligeramente subestimado», con el sesgo como causa principal. Se añadió `cover_be` exacto al resumen |
| 4 | Error tipo I bajo $\beta=0$ | Solo se tenía $1-$cobertura (dualidad, $H_0$ en el valor verdadero con $\beta=0.5$) | **Corrida nula** `scripts/05_run_null.R` (mismas semillas, $\beta=0$). Hipótesis a contrastar: como el sesgo de atenuación es $\propto\beta$, con $\beta=0$ el TE con $\rho=0$ podría verse «aceptable» en tipo I, mientras que con $\rho=0.5$ el confundimiento sí lo infla |
| 5 | CV no da ortogonalidad de Neyman | Confirmado: `te_cv` sesga igual que RE con $\rho=0.5$ | Se añadió `dml_cf` (partialling-out con cross-fitting) como extensión que sí usa un score ortogonal |
| 6 | GLMM-FCV de Pargent et al. | `te_cv` usaba suavizado EB por momentos, no el LMM | Se añadió `te_glmm_cv` (LMM intercepto-aleatorio por pliegue, REML) |
| 7 | ADEMP y MCSE de cada métrica | Teníamos MCSE solo de la cobertura | `summarise_results` ahora reporta MCSE de sesgo, EmpSE, ECM, ancho y cobertura; ModSE corregido a $\sqrt{\overline{\widehat{Var}}}$ |
| 8 | $R=500$ suficiente | Sí: MCSE máximo observado de la cobertura = 0.022 (cobertura ≈ 0.5) y ≈ 0.011 en cobertura 0.95 | Se reporta en el pie de tablas; con los estados del RNG se puede ampliar $R$ solo en escenarios clave |
| 9 | Semilla única, estados del RNG, flujos independientes, emparejamiento | Ya: flujo L'Ecuyer-CMRG por escenario y sub-flujo por réplica; mismos datos para todos los métodos; ningún método fija semilla | Ahora se guardan los estados (`states_XXX.rds`); extender $R$ reproduce las primeras 500 réplicas |
| 10 | *Fake-data simulation* previa | El smoke test valida DGP, encoders y OLS-within = `lm`; la cobertura de OLS en 576 filas (0.94–0.96) hace de validación | Citar esto en la metodología |
| 11 | Gráficos: nested-loop, lollipop, zip | Tenemos paneles por facetas | Se añadió `plot_zip()`; pendiente nested-loop y lollipop de escenarios clave |
| 12 | Aplicación a Saber 11 con submuestreos y métricas válidas | Pendiente (falta el archivo) | Protocolo en la sección 7 |
| 13 | Guía de selección por propósito (inferencia vs. predicción) | Borrador previo | Versión refinada con resultados en la sección 8 |

**Diferencias respecto a las consideraciones, para decidir con criterio:**
- Las consideraciones recomiendan `GLMM-5CV` como opción principal para predecir con $N/K$ pequeño. Nuestros resultados indican que, **en un modelo lineal**, usar el modelo mixto directamente (RE o RE+Mundlak) predice mejor que el encoding con CV (exceso de MSE 0.35 vs. 0.40 con $N/K=2$, balanceado). El encoding GLMM-CV sigue siendo la opción para **modelos finales no lineales** (árboles, GBM, redes), que es el contexto de Pargent et al.
- Las consideraciones dicen que Dummy/MCO «pierde precisión» con $N/K$ pequeño. Es cierto para la eficiencia, pero la inferencia de OLS es válida (cobertura 0.95) y RE+Mundlak da el **mismo** $\hat\beta$ que OLS con mejores niveles y predicciones.

---

## 3. Marco teórico unificado

### 3.0 Posicionamiento en la literatura (referencias del anteproyecto)

- **Pargent et al. (2022) [14]**: *benchmark* con cinco algoritmos en regresión y clasificación; el target encoding regularizado fue el mejor en predicción. Aporta la taxonomía de encoders, el pseudocódigo y el GLMM-FCV que implementamos; **no mide inferencia**.
- **Zhu, Qiu & Fu (2024) [17]**: comparan 14 encoders con ocho modelos en 28 conjuntos y demuestran que *one-hot* es óptimo para modelos que aplican transformaciones afines a la entrada (incluye la regresión lineal); con más observaciones por nivel, one-hot y target encoding se acercan al encoder óptimo. Nuestro estudio se ubica donde esa condición falla ($N/K$ bajo) y en inferencia, que ellos no abordan (ver 6.3).
- **Chiquet, Grandvalet & Rigaill (2016) [5]** y **Tutz & Gertheiss (2016) [16]**: la elección de la codificación puede pesar más que la del término de regularización; justifican comparar codificaciones bajo penalización. **Detmer & Slawski (2018) [6]** y **Mougan et al. (2021) [11]** complementan con codificación y estandarización en *group lasso* y con el *quantile encoder*.
- **Cerda & Varoquaux (2022) [2]** y **Cerda et al. (2018) [3]**: categorías de texto «sucio» con similitud morfológica; no aplican a códigos de colegio o municipio (contexto).
- **Base econométrica y de simulación:** Mundlak (1978) [12] (confusión de nivel), Pagan (1984) [13] (regresores generados), Chernozhukov et al. (2018) [4] (ortogonalidad de Neyman y *cross-fitting*), Morris et al. (2019) [10] (diseño ADEMP).

### 3.1 Modelo y estimandos
Muestra $(y_i,c_i,x_i)_{i=1}^N$, $c_i\in\{1,\dots,K\}$, $n_l$ observaciones en el nivel $l$:

$$y_i=\alpha_{c_i}+\beta x_i+\varepsilon_i,\qquad \varepsilon_i\sim N(0,\sigma^2),\qquad \alpha_l=\beta_0+u_l,\ u_l\sim N(0,\tau^2),$$

con $x_{lj}=\rho\,u_l/\tau+\sqrt{1-\rho^2}\,w_{lj}$ ($\mathrm{Var}(x)=1$, $\mathrm{Corr}(x,u)=\rho$). Estimandos: $\beta$ (inferencia), $\alpha_l$ (niveles) y $E[Y\mid X,C]$ (predicción).

| Método | Representación | Contracción | $\hat\beta$ | Ref. |
|---|---|---|---|---|
| **(a) Dummy/MCO** | $[\mathbf 1,\mathbf Z_{N\times(K-1)},\mathbf x]$; $\hat\theta=(X^\top X)^{-1}X^\top Y$ | Ninguna ($\tau^2\to\infty$) | Estimador intra-grupos (Frisch–Waugh–Lovell), gl $=N-K-1$ | Mundlak (1978) |
| **(b) Efectos aleatorios** | $Y=X\beta_{fijo}+Z\gamma+\varepsilon$, $\gamma\sim N(0,\tau^2I)$, $V=\tau^2ZZ^\top+\sigma^2I$ | $\omega_l=\frac{1}{1+n_l\tau^2/\sigma^2}$ (REML) | GLS: mezcla de within y between | Laird & Ware (1982); Robinson (1991); Bates et al. (2015); Gelman & Hill (2007) |
| **(b′) RE + Mundlak** | (b) con $\bar x_l$ como covariable | Igual que (b) | Recupera el within | Mundlak (1978); Gelman & Hill (2007) |
| **(c) James–Stein** | $\tilde z_i=B_{c_i}\bar y_{c_i}+(1-B_{c_i})\bar y$ y MCO sobre $[\mathbf1,\tilde z,x]$ | $1-B_l=\frac{K-3}{K-1}\frac{D_l}{D_l+\hat A}$, $D_l=\hat\sigma^2/n_l$ | MCO con regresor generado | James & Stein (1961); Efron & Morris (1975); Morris (1983) |
| **(d1) TE ingenuo** | $\tilde z_i=\bar y_{c_i}$ | Ninguna | MCO con fuga directa | Micci-Barreca (2001) |
| **(d2) TE suavizado** | $\tilde z_i=\lambda(n)\bar y_{c_i}+(1-\lambda(n))\bar y$, $\lambda=\frac{n}{n+m}$ | $m$; óptimo $m^*=\sigma^2/\tau^2$ | MCO; conserva fuga interna | Micci-Barreca (2001) |
| **(d3) TE con CV ($F=5$)** | $\tilde z_i^{CV}$ calculado sin el pliegue de $i$ | $m$ o $\hat\sigma^2/\hat\tau^2$ por pliegue | MCO; sin fuga, con confusión residual | Pargent et al. (2022); Prokhorenkova et al. (2018) |
| **(d3′) GLMM-FCV** | Moda condicional de $y\sim1+(1\mid c)$ por pliegue | REML en cada pliegue | Ídem (d3) | Pargent et al. (2022) |
| **(e) DML** *(extensión)* | $\tilde y=y-\hat g_y(c)$, $\tilde x=x-\hat g_x(c)$ con cross-fitting | Suavizado por pliegue | $\hat\beta=\sum\tilde x\tilde y/\sum\tilde x^2$, score ortogonal | Chernozhukov et al. (2018) |

**Elección del suavizado (decisión de diseño).** Bajo el prior $u_l\sim N(0,\tau^2)$ el mejor predictor bajo pérdida cuadrática es la media posterior $(n_l\bar y_l+m\mu)/(n_l+m)$ con $m^*=\sigma^2/\tau^2$ (es el $\omega_l$ del modelo mixto reescrito: $1-\omega_l=\lambda(n_l)$ con $m=m^*$). Se estima por momentos (ANOVA): $\hat\tau^2=\max\{0,(MSB-MSW)/n_0\}$, $n_0=(N-\sum n_l^2/N)/(K-1)$. Se prefiere el $m$-estimador a la sigmoide de Micci-Barreca porque tiene un solo hiperparámetro con interpretación bayesiana; la sigmoide $(k,f)$ queda fuera del diseño.

### 3.2 Por qué contraer deja confusión cuando $\rho\neq0$ (y cuánto)
OLS-dummy proyecta $y$ y $x$ fuera del espacio de las indicadoras: usa solo la variación **within** y no necesita supuestos sobre $\mathrm{Cov}(\alpha,x)$ (Mundlak, 1978). El GLS del modelo mixto es una mezcla ponderada del estimador within y del between:

$$\hat\beta_{GLS}=\frac{W_{xx}\hat\beta_W+\varphi B_{xx}\hat\beta_B}{W_{xx}+\varphi B_{xx}},\qquad \varphi=\frac{\sigma^2}{\sigma^2+n\tau^2}.$$

Con $\rho\neq0$, $\hat\beta_B\to\beta+\dfrac{\rho\tau}{\rho^2+(1-\rho^2)/n}$. En el caso balanceado, el **sesgo aproximado** del RE (con componentes de varianza conocidas) es

$$\mathrm{Sesgo}_{RE}\approx\omega_B\cdot\frac{\rho\tau}{\rho^2+(1-\rho^2)/n},\qquad \omega_B=\frac{\varphi\,[\rho^2+(1-\rho^2)/n]}{(1-\rho^2)(1-1/n)+\varphi\,[\rho^2+(1-\rho^2)/n]}.$$

Con $\rho=0.5$, $\sigma^2=1$:

| $N/K$ | $\tau^2/\sigma^2=0.5$ | $\tau^2/\sigma^2=2$ | Promedio fórmula | Simulación (promedio de $\tau^2$) |
|---|---|---|---|---|
| 2 | 0.257 | 0.283 | 0.270 | +0.297 |
| 5 | 0.141 | 0.101 | 0.121 | +0.126 |
| 20 | 0.043 | 0.024 | 0.034 | +0.033 |

La fórmula usa varianzas verdaderas; la simulación las estima por REML, de ahí la diferencia con $N/K=2$. **Corrección de Mundlak:** al incluir $\bar x_l$ en la parte fija, el coeficiente de $x$ es exactamente el estimador within (en nuestra corrida: sesgo y EmpSE idénticos a OLS-dummy, con 0.003 de sesgo en ambos).

### 3.3 Fuga de información y regresor generado
En el TE con $y$ in-sample, $\tilde z_i$ contiene $y_i$ (por ejemplo, $\lambda(n)\,y_i/n$), así que $\mathrm{Cov}(\tilde z_i,\varepsilon_i)\neq0$ (propiedad P1 violada: *conditional shift*, Prokhorenkova et al., 2018). Además $\tilde z$ es un regresor generado: el MCO clásico ignora la incertidumbre de la primera etapa (Pagan, 1984) y el score de $\beta$ no es Neyman-ortogonal (Chernozhukov et al., 2018).

**Proposición (sesgo del TE ingenuo, caso balanceado, $\rho=0$).** Con $e_l=\bar y_l=\beta\bar x_l+u_l+\bar\varepsilon_l$, se cumple la identidad exacta $y_{lj}=e_l+\beta\tilde x_{lj}+\tilde\varepsilon_{lj}$, donde $\tilde x=x-\bar x_l$ y $\tilde\varepsilon=\varepsilon-\bar\varepsilon_l$. Por Frisch–Waugh–Lovell, $\mathrm{Cov}(x^{\perp e},\tilde\varepsilon)=0$ y

$$\operatorname{plim}\hat\beta_{TE}=\beta\cdot\frac{1-1/n}{1-\dfrac{\beta^2}{n(\beta^2+n\tau^2+\sigma^2)}}\ \Longrightarrow\ \mathrm{Sesgo}\approx-\frac{\beta}{n}.$$

Consecuencias: (i) **no depende de $K$**, así que con $n$ fijo el estimador es inconsistente cuando $K\to\infty$; (ii) como $\mathrm{SE}\propto1/\sqrt{Kn}$, el cociente sesgo/SE crece como $\sqrt{K/n}$ y la cobertura tiende a 0. Verificación con la simulación (balanceado, $\rho=0$, TE ingenuo, $\beta=0.5$):

| $\tau^2/\sigma^2$ | $N/K$ | Sesgo simulado | Fórmula |
|---|---|---|---|
| 0.5 | 2 / 5 / 20 | −0.229 / −0.090 / −0.025 | −0.235 / −0.095 / −0.025 |
| 2 | 2 / 5 / 20 | −0.232 / −0.094 / −0.024 | −0.244 / −0.098 / −0.025 |

(Derivación completa: `docs/derivacion_sesgo_te.md`.)

### 3.4 Qué mitiga la CV y qué no
*Mitiga:* el esquema out-of-fold rompe la dependencia entre $y_i$ y $\tilde z_i$ (elimina el sesgo de sobreajuste). *No mitiga:* (i) el sesgo de regularización: el score no es ortogonal, así que con $\rho\neq0$ queda confusión residual; (ii) la incertidumbre de la primera etapa en el SE; (iii) con $N/K$ pequeño, muchos niveles faltan en el complemento de cada pliegue y se imputan a la media global; (iv) con $K\propto N$ el error por nivel no desaparece, y la condición de tasas del DML no se cumple.

### 3.5 Extensión Neyman-ortogonal (`dml_cf`)
Si el modelo es $y=\beta x+g(c)+U$, $x=m(c)+V$, el score $\psi=(\tilde y-\beta\tilde x)\tilde x$ con $\tilde y=y-\hat g_y^{(-f)}(c)$, $\tilde x=x-\hat g_x^{(-f)}(c)$ tiene derivada de Gateaux cero respecto de los nuisances, de modo que el sesgo de regularización es de segundo orden (producto de los errores de $\hat g_y$ y $\hat g_x$). **Hipótesis a contrastar:** con $N/K=2$ los dos errores son del orden de $1/\sqrt n$ y su producto no desaparece, así que `dml_cf` debería mejorar a `te_cv` con $\rho=0.5$ sin llegar a RE+Mundlak/OLS. Si no ocurre, también es un resultado.

---

## 4. Metodología (marco ADEMP, Morris et al., 2019)

- **A — Objetivos.** Comparar estimación, inferencia clásica y predicción de las codificaciones, cuantificando (i) el sesgo de confusión cuando $\rho\neq0$ y (ii) la distorsión inferencial por fuga y regresor generado.
- **D — Mecanismos generadores.** Diseño factorial completo $3\times3\times2\times2\times2=72$. $\sigma^2=1$, $\beta_0=0$, $\beta=0.5$ (y $\beta=0$ en la corrida nula). Desbalance: $n_l=1+\mathrm{Multinomial}(N-K,p)$, $p_l\propto e^{z_l}$, $z_l\sim N(0,1)$ (mínimo 1 por nivel). En cada réplica: $u$ y tamaños nuevos; el conjunto de prueba comparte niveles y tamaños (niveles no vistos fuera del alcance). Todos los métodos se ajustan a **los mismos datos** de cada réplica (emparejamiento).
- **E — Estimandos.** $\beta$ (principal); $\alpha_l$ (nivel: intercepto ajustado en $x=0$); $E[Y\mid x,c]$ (predicción); $H_0:\beta=0$ (corrida nula).
- **M — Métodos.** Los 8 de la corrida principal; en la ampliación, `te_glmm_cv` y `dml_cf`.
- **P — Medidas.** Sesgo, EmpSE, ECM, ModSE y ModSE/EmpSE, cobertura y cobertura libre de sesgo, ancho, rechazo de $H_0$ (tipo I en la corrida nula), MSE de niveles, exceso de MSE de prueba ($-\sigma^2$), tasa de fallas y de singularidad; todas con MCSE (Tabla 6 de Morris et al.).
- **Reproducibilidad.** `renv`; semilla base única; flujo L'Ecuyer-CMRG por escenario y sub-flujo por réplica (resultados independientes del número de núcleos); estados del RNG guardados; un archivo por escenario (reanudable).
- **Validación previa.** Smoke test (DGP con $N$ grande: $\mathrm{Var}(x)=1$, $\mathrm{Corr}(x,u)=\rho$; encoders a mano; OLS-within = `lm`); piloto con $R=50$; corrida completa.
- **Tamaño de simulación.** $\mathrm{MCSE}(\text{cob})=\sqrt{p(1-p)/R}$: 0.97 pp con $p=0.95$ y 2.24 pp en el peor caso ($p=0.5$). Máximo observado: 2.2 pp.

---

## 5. Resultados obtenidos (corrida principal, 8 métodos, $R=500$)

*MCSE máximo de la cobertura: 0.022; sin fallas en ningún método. Promedios sobre los demás factores.*

**Cobertura del IC 95 %** (nominal 0.95)

| $\rho$ | $N/K$ | OLS | RE | RE+Mundlak | JS | TE ingenuo | TE suav. EB | TE suav. m=1 | TE-CV |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 2 | 0.949 | 0.941 | 0.942 | 0.226 | 0.204 | 0.231 | 0.223 | 0.950 |
| 0 | 5 | 0.949 | 0.948 | 0.947 | 0.423 | 0.401 | 0.424 | 0.418 | 0.944 |
| 0 | 20 | 0.952 | 0.951 | 0.952 | 0.686 | 0.673 | 0.686 | 0.684 | 0.951 |
| 0.5 | 2 | 0.950 | **0.260** | 0.945 | 0.265 | 0.246 | 0.268 | 0.282 | **0.256** |
| 0.5 | 5 | 0.952 | **0.395** | 0.952 | 0.498 | 0.482 | 0.501 | 0.513 | **0.389** |
| 0.5 | 20 | 0.949 | **0.629** | 0.949 | 0.787 | 0.779 | 0.788 | 0.792 | **0.636** |

**Sesgo de $\hat\beta$**

| $\rho$ | $N/K$ | OLS / RE+Mundlak | RE | TE ingenuo | TE suav. EB | TE-CV |
|---|---|---|---|---|---|---|
| 0 | 2 / 5 / 20 | ≈ 0 | ≈ 0 | −0.232 / −0.093 / −0.024 | −0.215 / −0.086 / −0.023 | +0.006 / +0.004 / +0.001 |
| 0.5 | 2 / 5 / 20 | +0.003 / +0.001 / −0.001 | +0.297 / +0.126 / +0.033 | −0.225 / −0.086 / −0.022 | −0.212 / −0.081 / −0.021 | +0.318 / +0.130 / +0.032 |

**Cobertura vs. $K$** ($\rho=0$, $N/K=20$): TE ingenuo 0.924 ($K=20$) → 0.801 (100) → 0.294 (500). Con $N/K=2$ y $K=500$ la cobertura de todos los TE con fuga es 0.000.

**Calibración del error estándar (ModSE/EmpSE).** OLS y RE+Mundlak: 0.98–1.01. TE con fuga: 0.90–0.94 con $N/K=2$ y ≈ 1.00 con $N/K=20$. La cobertura libre de sesgo (aprox.) de los TE es 0.92–0.95: **la subcobertura es principalmente sesgo**. RE con $\rho=0.5$: ModSE/EmpSE = 0.87 (con $N/K=2$).

**Eficiencia con $\rho=0$ (balanceado, $N/K=2$).** Ancho medio del IC: RE 0.419, RE+Mundlak 0.489, OLS 0.512; RMSE de $\hat\beta$: RE 0.110, OLS/RE+Mundlak 0.127.

**Predicción (exceso de MSE sobre $\sigma^2$), balanceado.**

| $N/K$ | OLS | RE | RE+Mundlak | TE ingenuo | TE-CV |
|---|---|---|---|---|---|
| 2 | 0.529 | 0.389 | **0.349** | 0.576 | 0.396 |
| 5 | 0.206 | 0.177 | **0.156** | 0.211 | 0.173 |
| 20 | 0.050 | 0.048 | **0.042** | 0.051 | 0.048 |

OLS tiene exceso $\approx\sigma^2/n$ (0.5, 0.2, 0.05). Con $N/K=20$ la elección es casi irrelevante.

**MSE de niveles, desbalanceado, $\rho=0$, $N/K=2$.** TE ingenuo 0.798; OLS 0.711; suav. $m=1$ 0.615; JS 0.600; suav. EB 0.585; RE 0.412. El suavizado con $m^*$ gana a $m=1$ en $\rho=0$ (0.585 vs. 0.615; 0.317 vs. 0.337 con $N/K=5$). Con $\rho=0.5$ el orden se invierte (0.519 vs. 0.500, $N/K=2$): el TE codifica $y$ marginalmente, no condicionado en $x$.

**Equivalencia con grupos balanceados.** Los cuatro TE lineales (ingenuo, $m=1$, EB, JS) dan resultados idénticos (cobertura 0.211, 0.402, 0.667 con $\rho=0$): cualquier suavizado lineal es una transformación afín de $\bar y_l$ y `lm(y ~ x + e)` es invariante a ella. Solo se diferencian con desbalance (o si $\hat\tau^2=0$).

**Potencia.** RE y TE-CV muestran potencia 0.97 con $\rho=0.5$ pero está inflada por el sesgo: solo debe reportarse para métodos con tamaño válido.

**Singularidad del RE.** 12.5–13.4 % con $K=20$, $N/K=2$, $\tau^2/\sigma^2=0.5$; ≤ 1 % en el resto.

---

## 6. Justificación: por qué importan estos resultados y encoding frente a modelo mixto

### 6.1 Importancia
- Los *encodings* se usan por defecto en el aprendizaje automático (p. ej. `category_encoders`, `scikit-learn`, CatBoost) y, con frecuencia, el coeficiente de otra covariable se **interpreta** después de codificar. Nuestros resultados muestran que, con $K$ alto y $N/K$ pequeño, esa interpretación es inválida: la cobertura nominal del 95 % cae a ≈ 0 y el sesgo no desaparece al aumentar $K$.
- Los datos de alta cardinalidad con pocas observaciones por nivel son la norma (colegios, municipios, productos, usuarios), y los niveles suelen estar correlacionados con las covariables ($\rho\neq0$). Sin una guía cuantitativa, la elección del método es arbitraria.
- El aporte es doble: (i) una comparación sistemática bajo ADEMP en un marco gaussiano donde se conoce la verdad, y (ii) dos resultados analíticos verificados: el sesgo asintótico del TE ($-\beta/n$) y el sesgo del RE con $\rho\neq0$.

### 6.2 Encoding vs. modelo mixto (parte fija + parte aleatoria)

| Aspecto | Encoding (TE, JS, TE-CV, GLMM-CV) | Modelo mixto |
|---|---|---|
| **Estructura** | Dos etapas: (1) estimar $\hat g(c)$ con $y$; (2) tratar $\tilde z=\hat g(c)$ como covariable fija | Una sola etapa: verosimilitud conjunta de $y$ con $V=\tau^2ZZ^\top+\sigma^2I$ |
| **Dimensión** | Colapsa $K$ niveles en **una** columna; un solo coeficiente libre para $\tilde z$ | Mantiene $K$ efectos $\gamma_l$ con restricción de normalidad |
| **Contracción** | Impuesta antes del ajuste (hiperparámetro $m$ o CV); no la determina la verosimilitud final | Estimada por REML y coherente con el modelo (el mismo $\omega_l$ del E-BLUP) |
| **Uso de $y$** | $y$ entra dos veces (en $\tilde z$ y como respuesta): fuga | $y$ entra una vez, como respuesta |
| **Incertidumbre** | El MCO trata $\tilde z$ como fija (regresor generado) | El SE de $\hat\beta$ viene de $(X^\top V^{-1}X)^{-1}$ y refleja la estructura de covarianza |
| **Confusión ($\rho\neq0$)** | No puede separar within de between; el RE puro tampoco, pero **sí admite Mundlak** ($\bar x_l$ en la parte fija) | RE+Mundlak recupera el estimador within y conserva la contracción |
| **Interpretación** | El coeficiente de $\tilde z$ no tiene significado estructural | $\beta$ (fijo), $\tau^2$ (varianza entre niveles) y $\gamma_l$ (efectos) interpretables |
| **Niveles nuevos** | Se imputa la media global | Predicción con $\gamma=0$ (media poblacional) |
| **Modelos finales** | **Sirve con cualquier modelo** (árboles, GBM, redes) | Requiere un modelo con estructura de efectos aleatorios |
| **Cómputo** | Barato; escala a $K$ enormes | Más costoso (REML), con riesgo de singularidad si $N/K$ y $\tau^2$ son pequeños (≈ 13 % en nuestro peor caso) |

**Conclusión práctica.** En un modelo lineal gaussiano el encoding es una aproximación en dos etapas de lo que el modelo mixto hace de forma exacta. Nuestros datos lo confirman: RE+Mundlak tiene inferencia válida y el mejor o un empatado error de predicción, y los encodings no superan de forma consistente al mejor modelo mixto. Excepción puntual: con $\rho=0.5$, desbalanceado y $N/K=20$, JS/TE-CV tienen menor MSE de niveles (≈ 0.08 vs. 0.11), a costa de inferencia inválida. El encoding se justifica por una restricción del modelo final (no admite efectos aleatorios) o de cómputo, no por superioridad estadística. Cuando se usa por esa razón, hay que aplicar CV (o GLMM-FCV) y no interpretar $\hat\beta$ ni su SE sin correcciones.

### 6.3 Conexión con Zhu, Qiu & Fu (2024)
Su resultado (one-hot es óptimo cuando el modelo aplica transformaciones afines a la entrada) concuerda con lo que vemos: OLS-dummy es el método de referencia con inferencia válida (cobertura 0.95 en los 72 escenarios) y los encodings de una columna no lo mejoran para inferir $\beta$. Nuestro aporte lo complementa en dos puntos: (i) esa optimalidad se refiere a la **codificación** como mapa de la entrada; un modelo mixto no es un encoder sino un modelo con **estructura de covarianza**, y con $N/K$ pequeño (donde la condición de «datos suficientes por nivel» falla) la contracción de RE o RE+Mundlak reduce el error de predicción respecto a one-hot (exceso de MSE 0.35 vs. 0.53 con $N/K=2$); (ii) su análisis es predictivo, mientras que aquí se evalúan sesgo, cobertura y error tipo I de $\hat\beta$.

---

## 7. Protocolo para el contraste empírico con Saber 11 (Objetivo 5)

**Datos (por confirmar con el archivo real):** $Y$ = puntaje global; $C$ = establecimiento (alternativa: municipio); $x$ = estrato. Hay que verificar nombres de columnas y cantidad de niveles.

1. **Referencia poblacional.** Ajustar los métodos con todos los estudiantes del periodo: $\hat\beta_{pob}$, su SE y predicciones base.
2. **Submuestreos.** Extraer submuestras de estudiantes dentro de colegios variando $N/K$ ($\approx2$, 5, 20) y el desbalance, imitando los regímenes de la simulación; repetir varias veces por régimen.
3. **Niveles raros o no vistos.** Documentar el tratamiento: media global en TE/LMM; categoría de referencia o colapso en dummy.
4. **Evaluación:** validación cruzada de 5 pliegues (por estudiantes y también por colegios, para niveles no vistos).

| Métrica | ¿Válida? | Motivo |
|---|---|---|
| $\hat\beta_{sub}-\hat\beta_{pob}$, dispersión entre submuestreos, SE, ancho del IC, fallas | **Sí** | Mide estabilidad frente a la reducción de $N/K$ |
| RMSE/MAE fuera de muestra | **Sí** | No requiere conocer la verdad |
| Sesgo verdadero y cobertura real | **No** | $\beta$ verdadero desconocido; la diferencia con $\hat\beta_{pob}$ es discrepancia, no sesgo |
| Error tipo I real | **No** | No se sabe si $H_0$ es verdadera |

---

## 8. Guía de selección (borrador refinado)

**Rama A — Inferencia sobre $\beta$**

| Condición | Recomendación |
|---|---|
| $\rho$ desconocido (caso general) | **RE+Mundlak** u **OLS-dummy** (mismo $\hat\beta$, cobertura ≈ 0.95) |
| $\rho\approx0$ garantizado y $N/K\le5$ | **RE** (RMSE hasta 13 % menor; IC ≈ 18 % más angostos) |
| Cualquier $\rho$ | **No** usar TE ingenuo, suavizado, JS ni TE-CV para inferir $\beta$ (sesgo $-\beta/n$ o confusión; cobertura 0.0–0.95 según $K$) |

**Rama B — Predicción / estimación de niveles**

| Condición | Recomendación |
|---|---|
| Modelo final **lineal** y $N/K\le5$ | **RE+Mundlak** (exceso de MSE 0.35 vs. 0.53 OLS y 0.58 TE ingenuo con $N/K=2$) |
| Modelo final **no lineal** (GBM, árboles, redes) | GLMM-FCV o TE suavizado con CV de 5 pliegues; evitar TE ingenuo |
| $N/K\ge20$ | Cualquier método (diferencias ≈ 0.01) |
| Grupos desbalanceados con TE | Suavizado con $m^*$ estimado; ingenuo es el peor |

*(Los renglones de `te_glmm_cv` y `dml_cf` se confirman con la ampliación.)*

---

## 9. Próximos pasos y calendario

**Ampliación computacional (hoy, 7 dic)**
1. Smoke test: `Rscript scripts/01_smoke_test.R` (valida los 10 métodos).
2. Corrida nula: `Rscript scripts/05_run_null.R 3` y principal con 10 métodos: `Rscript scripts/03_run_full.R 3 overwrite` (estimo 1–2 h entre ambas con 3 núcleos).
3. Resúmenes: `Rscript scripts/04_summarize.R results/raw main` y `... results/raw_null null`.
4. Los 8 métodos originales deben reproducir **exactamente** los resultados anteriores (los nuevos se añaden al final del registro). Si no coinciden, avisen.

**Calendario**

| Fecha | Meta |
|---|---|
| 7 dic | Ampliación + empezar el esqueleto del artículo |
| 8 dic | Archivo de Saber 11; preparar scripts de la aplicación |
| 9 dic | Quiz 4 (día ligero) |
| 10 dic | Aplicación Saber 11; redacción de Resultados |
| 11 dic | Guía de selección final; zip plots y nested-loop plot |
| 12–13 dic | Borrador completo (≤ 10 págs.); diapositivas |
| 14 dic | Parcial 2 (solo revisión) |
| 15 dic | **Entrega antes de las 18:00** (límite 23:59; penalidad −0.5 por hora o fracción) |
| 16 dic | Exposición: 8 min, desde las 6:30 am |

**Plan de contingencia del anteproyecto:** si hay retraso, se recorta primero la variante $K$-fold y los datos reales, y se mantiene el núcleo de simulación.

**Lista de verificación de la entrega**
- Dos PDF/PPTX en Classroom, subidos **una sola vez** por un integrante.
- Nombres: «Artículo Trabajo final ML Apellido1_Apellido2» y «Presentación Trabajo final ML Apellido1_Apellido2» (−0.2 c/u si fallan).
- Reporte ≤ 10 páginas sin contar referencias: título, integrantes, resumen y *abstract* en inglés, ≤ 5 palabras clave, introducción, marco teórico, metodología, resultados, conclusiones/limitaciones/trabajo futuro, referencias.
- Rúbrica: redacción 10 %, marco teórico 10 %, metodología 10 %, resultados 10 %, diapositivas 10 %, manejo de la audiencia 30 %, tiempo 10 % (cada minuto de más entre 1 y 2 resta 5 %), interacción 10 %.
- La presentación pesa 60 %: ensayar con cronómetro; 3–4 mensajes (sesgo $-\beta/n$, RE+Mundlak, encoding vs. mixto, guía).

---

## 10. Limitaciones

Alcance en regresión gaussiana (clasificación queda como trabajo futuro); un solo DGP con una covariable; $\sigma^2$, $\beta$ fijos; niveles no vistos fuera de la simulación; inferencia de `lmer` con Wald-z sin corrección de grados de libertad (la diferencia con $t$ fue ≤ 0.01 en la cobertura); el sesgo del TE se derivó para el caso balanceado con $\rho=0$; la fórmula de sesgo del RE usa varianzas verdaderas.

---

## 11. Referencias

Numeración del anteproyecto; ‡ = referencia adicional usada en este informe.

1. Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using lme4. *J. Stat. Softw., 67*(1), 1–48.
2. Cerda, P., & Varoquaux, G. (2022). Encoding high-cardinality string categorical variables. *IEEE Trans. Knowl. Data Eng., 34*(3), 1164–1176.
3. Cerda, P., Varoquaux, G., & Kégl, B. (2018). Similarity encoding for learning with dirty categorical variables. *Mach. Learn., 107*, 1477–1494.
4. Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W., & Robins, J. (2018). Double/debiased machine learning for treatment and structural parameters. *Econom. J., 21*(1), C1–C68.
5. Chiquet, J., Grandvalet, Y., & Rigaill, G. (2016). On coding effects in regularized categorical regression. *Stat. Model., 16*(3), 228–237.
6. Detmer, F. J., & Slawski, M. (2018). A note on coding and standardization of categorical variables in (sparse) group lasso regression. arXiv:1805.06915.
7. Efron, B., & Morris, C. (1975). Data analysis using Stein's estimator and its generalizations. *J. Am. Stat. Assoc., 70*(350), 311–319.
8. Gelman, A., & Hill, J. (2007). *Data Analysis Using Regression and Multilevel/Hierarchical Models*. Cambridge University Press.
9. Micci-Barreca, D. (2001). A preprocessing scheme for high-cardinality categorical attributes in classification and prediction problems. *SIGKDD Explor., 3*(1), 27–32.
10. Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Stat. Med., 38*(11), 2074–2102.
11. Mougan, C., Masip, D., Nin, J., & Pujol, O. (2021). Quantile encoder: tackling high cardinality categorical features in regression problems. arXiv:2105.13783.
12. Mundlak, Y. (1978). On the pooling of time series and cross section data. *Econometrica, 46*(1), 69–85.
13. Pagan, A. (1984). Econometric issues in the analysis of regressions with generated regressors. *Int. Econ. Rev., 25*(1), 221–247.
14. Pargent, F., Pfisterer, F., Thomas, J., & Bischl, B. (2022). Regularized target encoding outperforms traditional methods in supervised machine learning with high cardinality features. *Comput. Stat., 37*, 2671–2692.
15. Prokhorenkova, L., Gusev, G., Vorobev, A., Dorogush, A. V., & Gulin, A. (2018). CatBoost: unbiased boosting with categorical features. *NeurIPS*.
16. Tutz, G., & Gertheiss, J. (2016). Regularized regression for categorical data. *Stat. Model., 16*(3), 161–200.
17. Zhu, W., Qiu, R., & Fu, Y. (2024). Comparative study on the performance of categorical variable encoders in classification and regression tasks. arXiv:2401.09682.

‡ James, W., & Stein, C. (1961). Estimation with quadratic loss. *Proc. Fourth Berkeley Symp. Math. Stat. Probab., 1*, 361–379.
‡ Laird, N. M., & Ware, J. H. (1982). Random-effects models for longitudinal data. *Biometrics, 38*(4), 963–974.
‡ Morris, C. N. (1983). Parametric empirical Bayes inference: theory and applications. *J. Am. Stat. Assoc., 78*(381), 47–55.
‡ Robinson, G. K. (1991). That BLUP is a good thing: the estimation of random effects. *Stat. Sci., 6*(1), 15–32.
‡ Rücker, G., & Schwarzer, G. (2014). Presenting simulation results in a nested loop plot. *BMC Med. Res. Methodol., 14*, 129.
