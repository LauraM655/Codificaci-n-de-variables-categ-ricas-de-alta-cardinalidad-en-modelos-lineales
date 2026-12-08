# Informe metodológico del proyecto
## Codificación de variables categóricas de alta cardinalidad en modelos lineales: un estudio de simulación sobre estimación, inferencia y predicción

*Laura K. Martínez Castiblanco · Nicolás Suárez Gutiérrez — Maestría en Estadística, UNAL, Modelos Lineales*
*Estado a 7 de diciembre de 2026. Entrega: 15 de diciembre (23:59). Exposición: 16 de diciembre (8 min).*

> **Estado a 7 de diciembre (23:30).** Ejecutados: piloto, **corrida principal** (72 escenarios × R = 500 × 10 métodos, 0 fallas), **corrida nula** (β = 0, mismas semillas) y la verificación de reproducibilidad (al añadir `te_glmm_cv` y `dml_cf`, las 288 000 filas de los 8 métodos originales se reproducen exactamente). Pendientes: aplicación a Saber 11, figuras finales y redacción del artículo. No se calcularon MCSE del exceso de MSE de prueba ni del MSE de niveles.
> La bibliografía de la sección 11 sigue la del anteproyecto (numeración [1]–[17]); las referencias adicionales que usa este informe están marcadas con ‡.

---

## 1. Resumen ejecutivo

1. **Pregunta.** Cuando una variable categórica tiene $K$ grande y $N/K$ pequeño, ¿qué pasa con la estimación, la inferencia y la predicción según se la codifique (dummy/MCO, efectos aleatorios, James–Stein, target encoding ingenuo/suavizado/CV) o se la modele como parte aleatoria de un modelo mixto?
2. **Diseño.** Simulación Monte Carlo factorial, 72 escenarios ($K\in\{20,100,500\}$, $N/K\in\{2,5,20\}$, $\tau^2/\sigma^2\in\{0.5,2\}$, $\rho\in\{0,0.5\}$, balanceado/desbalanceado), $R=500$, 10 métodos, bajo el estándar ADEMP de Morris, White & Crowther (2019). Se simula con $\beta=0.5$ (estimación, cobertura, predicción) y con $\beta=0$ (error tipo I), con las mismas semillas.
3. **Hallazgos centrales.**
   - **OLS-dummy y RE+Mundlak** son los únicos con inferencia válida en todo el diseño: cobertura 0.945–0.955 y error tipo I ≈ 0.05 (RE+Mundlak llega a 0.058–0.061 con $K=20$, $N/K=2$, por el Wald-z de `lmer`).
   - **Con $\rho=0.5$, RE, TE-CV y GLMM-CV sesgan $\hat\beta$** (+0.30, +0.13, +0.03 para $N/K=2,5,20$) **y su error tipo I se infla** (0.37–0.77, y hasta 0.96 con $K=500$). CV quita la fuga pero no el confundimiento.
   - **Target encoding con fuga** (ingenuo, suavizado, JS): sesgo de atenuación $\approx-\beta/n$ (fórmula exacta verificada, también con $\rho\neq0$) que no desaparece al crecer $K$; la cobertura cae a ≈ 0 con $K=500$. **Pero su error tipo I es nominal (0.04–0.054) incluso con $\rho=0.5$**: la hipótesis inicial de que la fuga inflaría el tipo I **se refutó**. La causa es que, bajo $\beta=0$, $y=e+\tilde\varepsilon$ con $\tilde\varepsilon$ independiente de $(x,e)$, y el sesgo de atenuación es proporcional a $\beta$. El contraste de $H_0:\beta=0$ es válido y de potencia comparable a OLS, pero $\hat\beta$ y su IC no.
   - **DML con cross-fitting** corrige parcialmente la confusión (sesgo +0.235, +0.068, +0.007 frente a +0.297, +0.126, +0.033 del RE) y es casi válido solo con $N/K=20$.
   - **GLMM-FCV y TE-CV por momentos son indistinguibles** en este diseño.
   - **Predicción:** con $\rho=0$ gana RE; con $\rho=0.5$, RE+Mundlak y TE-CV/GLMM-CV empatan (diferencias ≤ 0.01).
   - **Saber 11 (2025-2):** los datos reales están en el régimen de confusión fuerte (pendiente *within* −4.65, *between* +24.49). Con $N/K=2$, RE, TE-CV y DML dan un efecto de estrato **positivo** (+0.3 a +1.5) cuando el efecto *within* es negativo (−4.6): inversión de signo. OLS-dummy y RE+Mundlak son estables y RE+Mundlak predice mejor en las 6 celdas (hasta 16.5 % menos de MSE que OLS con $N/K=2$).
4. **Mensaje de fondo.** En un modelo lineal, el encoding es un procedimiento en dos etapas (plug-in) que aproxima, peor, lo que el modelo mixto hace en una sola etapa con verosimilitud conjunta. Se justifica cuando el modelo final no admite efectos aleatorios, y entonces con CV; $\hat\beta$ e IC solo deben interpretarse con OLS-dummy o RE+Mundlak.

---

## 2. Evaluación del proyecto frente a las consideraciones recibidas

| # | Consideración | Resultado |
|---|---|---|
| 1 | Marco unificado de métodos y estimandos | Adoptado (3.1); $\alpha_l=\beta_0+u_l$ en todos |
| 2 | Sesgo por confusión al contraer ($\rho\neq0$) | **Confirmado**: RE y TE-CV +0.30 con $N/K=2$; fórmula aproximada en 3.2 |
| 3 | Fuga + regresor generado distorsionan SE, cobertura y error tipo I | **Parcialmente confirmado.** Cobertura: sí, pero principalmente por **sesgo** (cobertura libre de sesgo 0.92–0.95; ModSE/EmpSE 0.90–0.94 con $N/K=2$). Tipo I: **no** se infla con la fuga (0.04–0.054) |
| 4 | Error tipo I bajo $\beta=0$ | **Corrida nula ejecutada.** Resultado inesperado y útil: el sesgo de atenuación es $\propto\beta$, por eso desaparece bajo $H_0$ (3.3) |
| 5 | CV no da ortogonalidad de Neyman | **Confirmado**: TE-CV y GLMM-CV sesgan igual que RE con $\rho=0.5$; el DML corrige solo en parte |
| 6 | GLMM-FCV de Pargent | Implementado; resultados **idénticos en la práctica** al TE-CV por momentos (cobertura 0.951 vs. 0.950; sesgo 0.005 vs. 0.006) |
| 7 | MCSE de cada métrica | Añadido al resumen (sesgo, EmpSE, ECM, ancho, cobertura); falta el de predicción y niveles |
| 8 | $R=500$ suficiente | Sí: MCSE máximo de la cobertura 0.022 (p ≈ 0.5), ≈ 0.011 con cobertura 0.95; del tipo I 0.012–0.022 |
| 9 | Semilla única, estados del RNG, flujos, emparejamiento | Cumplido; reproducibilidad exacta verificada |
| 10 | Validación previa (*fake-data*) | Smoke test + cobertura de OLS (0.94–0.96 en 72 escenarios) |
| 11 | Gráficos: zip, nested-loop, lollipop | Zip plots generados; pendiente elegir 3–4 figuras para el artículo |
| 12 | Saber 11 | Pendiente (protocolo en la sección 7) |
| 13 | Guía de selección por propósito | Actualizada (sección 8) |

**Matices respecto a las consideraciones:**
- Para predecir con un modelo final **lineal**, el modelo mixto directo (RE+Mundlak) empata con TE-CV/GLMM-CV (diferencias ≤ 0.01 con $\rho=0.5$) y supera a los demás encodings; con $\rho=0$ gana RE. El encoding con GLMM-CV es la opción para **modelos finales no lineales**.
- OLS-dummy «pierde precisión» con $N/K$ pequeño, pero su inferencia es válida y RE+Mundlak entrega el **mismo** $\hat\beta$.
- **Hipótesis refutada:** «la fuga infla el error tipo I». Lo que la fuga produce es atenuación de $\hat\beta$ (estimación y cobertura), no un test de tamaño inválido.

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

**Proposición (sesgo del TE ingenuo, caso balanceado, cualquier $\rho$).** Con $e_l=\bar y_l=\beta\bar x_l+u_l+\bar\varepsilon_l$ se cumple la identidad exacta $y_{lj}=e_l+\beta\tilde x_{lj}+\tilde\varepsilon_{lj}$, con $\tilde x=x-\bar x_l$ y $\tilde\varepsilon=\varepsilon-\bar\varepsilon_l$. Como $\tilde x$ y $\tilde\varepsilon$ son independientes de $(\bar x,u,\bar\varepsilon)$ (normalidad), por Frisch–Waugh–Lovell $\mathrm{Cov}(x^{\perp e},\tilde\varepsilon)=0$ y

$$\operatorname{plim}\hat\beta_{TE}=\beta\,\frac{V_{\tilde x}}{V_{\tilde x}+V_{\bar x}-C^2/V_e},$$

con $V_{\tilde x}=(1-\rho^2)(1-1/n)$, $V_{\bar x}=\rho^2+(1-\rho^2)/n$, $C=\beta V_{\bar x}+\rho\tau$ y $V_e=\beta^2V_{\bar x}+\tau^2+\sigma^2/n+2\beta\rho\tau$. Para $\rho=0$ y $n$ grande, $\mathrm{Sesgo}\approx-\beta/n$.

Consecuencias: (i) **no depende de $K$**: con $n$ fijo el estimador es inconsistente cuando $K\to\infty$, y como $\mathrm{SE}\propto1/\sqrt{Kn}$ el cociente sesgo/SE crece como $\sqrt{K/n}$ y la cobertura tiende a 0; (ii) **el sesgo es proporcional a $\beta$**: bajo $H_0:\beta=0$, $\hat\beta_{TE}$ es consistente aun con $\rho\neq0$ (la codificación absorbe el efecto de nivel), por lo que el contraste de $H_0$ conserva su tamaño aunque $\hat\beta$ e IC no sirvan. Verificación con la simulación (balanceado, TE ingenuo, $\beta=0.5$, $\sigma^2=1$):

| $\rho$ | $\tau^2/\sigma^2$ | $N/K=2$ sim. / fórmula | $N/K=5$ | $N/K=20$ |
|---|---|---|---|---|
| 0 | 0.5 | −0.229 / −0.235 | −0.090 / −0.095 | −0.025 / −0.025 |
| 0 | 2 | −0.232 / −0.244 | −0.094 / −0.098 | −0.024 / −0.025 |
| 0.5 | 0.5 | −0.226 / −0.235 | −0.089 / −0.092 | −0.022 / −0.023 |
| 0.5 | 2 | −0.223 / −0.229 | −0.082 / −0.087 | −0.021 / −0.021 |

Las diferencias (≤ 0.012) se deben a efectos de $K$ finito. (Derivación: `docs/derivacion_sesgo_te.md`.)

**Alcance de «$-\beta/n$».** El factor de atenuación general es $\lambda=V_{\tilde x}/\big(V_{\tilde x}+V_{\bar x}(1-r^2)\big)$, con $r=\mathrm{Corr}(\bar x,e)$. Solo se reduce a $1-1/n$ cuando $e$ absorbe casi toda la variación entre grupos de $x$ ($\rho=0$, donde $V_{\bar x}=1/n$, o $\rho$ alto con $\tau$ grande como en la simulación). Si la variación entre grupos de $x$ es grande y $e$ la explica poco, la atenuación **no desaparece con $n$**. Comprobación con Saber 11 (5.4): ICC del estrato 0.229, $n\approx87$ por colegio y $r\approx0.27$ dan $\lambda\approx0.78$, es decir $\hat\beta_{TE}\approx0.78\,\hat\beta_W\approx-3.6$, frente a −3.70 observado. (Cálculo aproximado, con la correlación entre medias de todos los colegios, sin ponderar.)

### 3.4 Qué mitiga la CV y qué no
*Mitiga:* el esquema out-of-fold rompe la dependencia entre $y_i$ y $\tilde z_i$ (elimina el sesgo de sobreajuste). *No mitiga:* (i) el sesgo de regularización: el score no es ortogonal, así que con $\rho\neq0$ queda confusión residual; (ii) la incertidumbre de la primera etapa en el SE; (iii) con $N/K$ pequeño, muchos niveles faltan en el complemento de cada pliegue y se imputan a la media global; (iv) con $K\propto N$ el error por nivel no desaparece, y la condición de tasas del DML no se cumple.

### 3.5 Extensión Neyman-ortogonal (`dml_cf`)
Si el modelo es $y=\beta x+g(c)+U$, $x=m(c)+V$, el score $\psi=(\tilde y-\beta\tilde x)\tilde x$ con $\tilde y=y-\hat g_y^{(-f)}(c)$, $\tilde x=x-\hat g_x^{(-f)}(c)$ tiene derivada de Gateaux cero respecto de los nuisances, de modo que el sesgo de regularización es de segundo orden (producto de los errores de $\hat g_y$ y $\hat g_x$). **Resultado (5.1):** con $N/K=2$ los dos errores son del orden de $1/\sqrt n$ y su producto no desaparece: `dml_cf` mejora a TE-CV con $\rho=0.5$ (sesgo +0.235 vs. +0.318) sin llegar a OLS/RE+Mundlak, y solo con $N/K=20$ queda casi válido (sesgo +0.007, cobertura 0.92).

---

## 4. Metodología (marco ADEMP, Morris et al., 2019)

- **A — Objetivos.** Comparar estimación, inferencia clásica y predicción de las codificaciones, cuantificando (i) el sesgo de confusión cuando $\rho\neq0$ y (ii) la distorsión inferencial por fuga y regresor generado.
- **D — Mecanismos generadores.** Diseño factorial completo $3\times3\times2\times2\times2=72$. $\sigma^2=1$, $\beta_0=0$, $\beta=0.5$ (y $\beta=0$ en la corrida nula). Desbalance: $n_l=1+\mathrm{Multinomial}(N-K,p)$, $p_l\propto e^{z_l}$, $z_l\sim N(0,1)$ (mínimo 1 por nivel). En cada réplica: $u$ y tamaños nuevos; el conjunto de prueba comparte niveles y tamaños (niveles no vistos fuera del alcance). Todos los métodos se ajustan a **los mismos datos** de cada réplica (emparejamiento).
- **E — Estimandos.** $\beta$ (principal); $\alpha_l$ (nivel: intercepto ajustado en $x=0$); $E[Y\mid x,c]$ (predicción); $H_0:\beta=0$ (corrida nula).
- **M — Métodos.** Los 10 de la sección 3.1: OLS-dummy, RE, RE+Mundlak, JS, TE ingenuo, TE suavizado ($m=1$ y $m^*$), TE-CV, GLMM-FCV y DML (extensión).
- **P — Medidas.** Sesgo, EmpSE, ECM, ModSE y ModSE/EmpSE, cobertura y cobertura libre de sesgo, ancho, rechazo de $H_0$ (tipo I en la corrida nula), MSE de niveles, exceso de MSE de prueba ($-\sigma^2$), tasa de fallas y de singularidad; todas con MCSE (Tabla 6 de Morris et al.).
- **Reproducibilidad.** `renv`; semilla base única; flujo L'Ecuyer-CMRG por escenario y sub-flujo por réplica (resultados independientes del número de núcleos); estados del RNG guardados; un archivo por escenario (reanudable).
- **Validación previa.** Al añadir métodos, los 8 originales se reproducen exactamente (288 000 filas idénticas). Smoke test (DGP con $N$ grande: $\mathrm{Var}(x)=1$, $\mathrm{Corr}(x,u)=\rho$; encoders a mano; OLS-within = `lm`); piloto con $R=50$; corrida completa.
- **Tamaño de simulación.** $\mathrm{MCSE}(\text{cob})=\sqrt{p(1-p)/R}$: 0.97 pp con $p=0.95$ y 2.24 pp en el peor caso ($p=0.5$). Máximo observado: 2.2 pp.

---

## 5. Resultados

Corrida principal: 72 escenarios × $R=500$ × 10 métodos, sin fallas. MCSE máximo de la cobertura 0.022 (0.011 en 0.95). Corrida nula ($\beta=0$): mismos escenarios y semillas; `rechazo` = error tipo I, MCSE máximo 0.012 (0.022 en los métodos con tipo I alto). Columnas: OLS, RE, RE+M (Mundlak), JS, TE-ing (ingenuo), TE-m1, TE-EB, TE-CV, GLMM (GLMM-FCV), DML. Promedios sobre los demás factores.

### 5.1 Corrida principal ($\beta=0.5$)

**Sesgo de $\hat\beta$**

| $\rho$ | $N/K$ | OLS | RE | RE+M | JS | TE-ing | TE-m1 | TE-EB | TE-CV | GLMM | DML |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 2 | .003 | .003 | .003 | −.215 | −.232 | −.219 | −.215 | .006 | .005 | .010 |
| 0 | 5 | .000 | .000 | .000 | −.087 | −.093 | −.088 | −.086 | .004 | .004 | .004 |
| 0 | 20 | .000 | .000 | .000 | −.023 | −.024 | −.023 | −.023 | .001 | .001 | .001 |
| 0.5 | 2 | .003 | **.297** | .003 | −.213 | −.225 | −.208 | −.212 | **.318** | **.318** | .235 |
| 0.5 | 5 | .001 | **.126** | .001 | −.082 | −.086 | −.079 | −.081 | **.130** | **.130** | .068 |
| 0.5 | 20 | −.001 | .033 | −.001 | −.021 | −.022 | −.021 | −.021 | .032 | .032 | .007 |

**Cobertura del IC 95 %** (nominal 0.95)

| $\rho$ | $N/K$ | OLS | RE | RE+M | JS | TE-ing | TE-m1 | TE-EB | TE-CV | GLMM | DML |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 2 | .949 | .941 | .942 | .226 | .204 | .223 | .231 | .950 | .951 | .930 |
| 0 | 5 | .949 | .948 | .947 | .423 | .401 | .418 | .424 | .944 | .946 | .939 |
| 0 | 20 | .952 | .951 | .952 | .686 | .673 | .684 | .686 | .951 | .950 | .949 |
| 0.5 | 2 | .950 | .260 | .945 | .265 | .246 | .282 | .268 | .256 | .257 | .350 |
| 0.5 | 5 | .952 | .395 | .952 | .498 | .482 | .513 | .501 | .389 | .390 | .610 |
| 0.5 | 20 | .949 | .629 | .949 | .787 | .779 | .792 | .788 | .636 | .635 | .918 |

**Efecto de $K$ en la cobertura.** TE ingenuo con $\rho=0$: $N/K=2$: 0.589 ($K=20$), 0.022 (100), 0.000 (500); $N/K=20$: 0.924, 0.801, 0.294. Con $\rho=0.5$ y $N/K=20$: OLS 0.95 (todos los $K$); DML 0.935, 0.933, 0.887; RE 0.906, 0.728, 0.253.

**Calibración (ModSE/EmpSE) y cobertura libre de sesgo.** OLS y RE+M: 0.99–1.01. TE con fuga: 0.905–0.948 con $N/K=2$ y ≈ 1.00 con $N/K=20$; su cobertura libre de sesgo es 0.92–0.95. RE con $\rho=0.5$: 0.87 ($N/K=2$), cobertura libre de sesgo 0.91. **La subcobertura de los TE es sobre todo sesgo.**

**RMSE de $\hat\beta$.** $\rho=0$, $N/K=2$: RE 0.110; DML 0.119; GLMM 0.120; TE-CV 0.121; OLS/RE+M 0.127; TE con fuga 0.235–0.248. $\rho=0.5$, $N/K=2$: OLS/RE+M 0.147; DML 0.280; RE 0.334; GLMM/TE-CV 0.35.

**Exceso de MSE en prueba** (sobre $\sigma^2$)

| $\rho$ | $N/K$ | OLS | RE | RE+M | JS | TE-ing | TE-m1 | TE-EB | TE-CV | GLMM | DML |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 2 | .532 | **.351** | .366 | .593 | .631 | .599 | .591 | .436 | .441 | .393 |
| 0 | 5 | .207 | **.164** | .166 | .230 | .245 | .232 | .229 | .197 | .197 | .190 |
| 0 | 20 | .051 | **.047** | **.047** | .060 | .062 | .061 | .060 | .057 | .057 | .056 |
| 0.5 | 2 | .531 | .399 | **.322** | .498 | .525 | .496 | .497 | .333 | .333 | .354 |
| 0.5 | 5 | .205 | .170 | .139 | .168 | .177 | .169 | .168 | **.133** | **.133** | .156 |
| 0.5 | 20 | .051 | .048 | .039 | .040 | .040 | .040 | .040 | **.037** | **.037** | .046 |

OLS tiene exceso ≈ $\sigma^2/n$ (0.5, 0.2, 0.05). Con $\rho=0.5$, RE+M y TE-CV/GLMM empatan (diferencias ≤ 0.01).

**MSE de niveles, desbalanceado.** $\rho=0$, $N/K=2$: TE ingenuo 0.798; OLS 0.711; TE-m1 0.615; JS 0.600; TE-EB 0.585; GLMM 0.503; TE-CV 0.496; DML 0.456; RE+M 0.428; RE 0.412. El suavizado con $m^*$ gana a $m=1$ (0.585 vs. 0.615; 0.317 vs. 0.337 con $N/K=5$). Con $\rho=0.5$ y desbalance, TE-CV, JS y TE-EB superan a RE+M con $N/K\ge5$ (0.082–0.084 vs. 0.113 con $N/K=20$).

**Equivalencia con grupos balanceados.** JS, TE ingenuo, TE-m1 y TE-EB dan resultados idénticos (cualquier suavizado lineal es una transformación afín de $\bar y_l$ y `lm(y ~ x + e)` es invariante). Solo se diferencian con desbalance.

**Singularidad del RE.** 12.5–13.4 % con $K=20$, $N/K=2$, $\tau^2/\sigma^2=0.5$; ≤ 1 % en el resto.

### 5.2 Corrida nula ($\beta=0$): error tipo I empírico (nominal 0.05)

| $\rho$ | $N/K$ | OLS | RE | RE+M | JS | TE-ing | TE-m1 | TE-EB | TE-CV | GLMM | DML |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 2 | .051 | .059 | .058 | .054 | .053 | .053 | .054 | .048 | .049 | .066 |
| 0 | 5 | .051 | .052 | .053 | .049 | .050 | .050 | .049 | .049 | .050 | .060 |
| 0 | 20 | .048 | .049 | .048 | .048 | .047 | .048 | .048 | .049 | .050 | .052 |
| 0.5 | 2 | .050 | **.739** | .055 | .043 | .040 | .043 | .042 | **.768** | **.766** | **.678** |
| 0.5 | 5 | .048 | **.605** | .047 | .043 | .041 | .045 | .042 | **.669** | **.666** | **.450** |
| 0.5 | 20 | .051 | **.371** | .051 | .048 | .049 | .047 | .048 | **.454** | **.454** | .098 |

Con $\rho=0.5$ el tipo I de RE sube con $K$: 0.212, 0.590, 0.913 ($K=20,100,500$); TE-CV: 0.246, 0.685, 0.960; DML: 0.152, 0.397, 0.676; OLS y los TE con fuga: ≈ 0.05 en todos los $K$. En esta corrida los TE con fuga tienen sesgo ≈ 0 (0.001–0.005) y cobertura libre de sesgo 0.947–0.960.

### 5.3 Lectura conjunta
1. **El tipo I y la cobertura cuentan historias distintas** para los TE con fuga: el contraste de $H_0:\beta=0$ es válido (con potencia 0.82–1.00, igual a la de OLS), pero $\hat\beta$ está atenuado en un $\beta/n$ y los IC fallan. Reportar solo el tipo I ocultaría el problema.
2. **Lo contrario ocurre con RE, TE-CV y GLMM-CV:** con $\rho=0.5$ el sesgo de confusión es independiente de $\beta$ y por eso infla el tipo I. Su potencia alta (0.98) bajo $\beta=0.5$ es falsa.
3. **DML** reduce el sesgo de regularización, pero con $N/K$ pequeño sigue sin ser válido; solo con $N/K=20$ alcanza tipo I 0.098 y cobertura 0.92.
4. **GLMM-FCV (REML) y TE-CV (momentos)** coinciden hasta el tercer decimal: la estimación de $\tau^2$ no es el factor relevante.

### 5.4 Aplicación a Saber 11 (periodo 2025-2)

**Datos.** 576 213 registros; 547 381 con `estu_estudiante = ESTUDIANTE`; tras exigir puntaje, estrato 1–6 (se excluye «Sin Estrato») y colegio, quedan $N=462\,110$ estudiantes en $K=10\,645$ colegios ($N/K$ medio 43.4, mediana 27; 25 % de los colegios tiene ≤ 13 estudiantes y 5 % ≤ 4). Estructura: ICC del puntaje global 0.353, ICC del estrato 0.229, pendiente *within* −4.65 puntos por nivel de estrato y *between* +24.49; correlación entre medias de colegio 0.273. Es el régimen $\rho\neq0$ fuerte de la simulación.

**Diseño.** Población de muestreo: colegios con ≥ 40 estudiantes (3 958 colegios, 346 259 estudiantes; estrato estandarizado, $\beta$ en puntos por 1 DE). Celdas: $K\in\{100,500\}$ colegios × $N/K\in\{2,5,20\}$ estudiantes de entrenamiento por colegio (balanceado), $B=200$ submuestras por celda, 10 métodos; prueba: 20 estudiantes distintos por colegio. Referencia: ajuste con todos los estudiantes de la población. **No se evalúan sesgo verdadero ni cobertura** (el parámetro verdadero es desconocido): solo estabilidad (DE entre submuestras), discrepancia con la referencia, ancho del IC y error de predicción.

**Referencia (todos los estudiantes, EE entre paréntesis).** OLS-dummy y RE+Mundlak −4.62 (0.085); DML −4.60 (0.084); RE −4.39 (0.085); JS, TE ingenuo y suavizado −3.70 (0.076); TE-CV −3.54 y GLMM-CV −3.53 (0.077).

**$\hat\beta$ en submuestras, $K=500$ (media y DE entre submuestras)**

| Método | $N/K=2$ | $N/K=5$ | $N/K=20$ |
|---|---|---|---|
| OLS-dummy = RE+Mundlak | −4.99 (2.14) | −4.81 (1.10) | −4.89 (0.52) |
| RE | **+1.08** (1.75) | −1.69 (1.10) | −3.97 (0.52) |
| JS = TE ingenuo = TE-EB | −1.93 (0.83) | −3.04 (0.71) | −3.71 (0.41) |
| TE-CV | **+1.54** (1.59) | −0.98 (0.97) | −3.06 (0.45) |
| GLMM-CV | **+1.48** (1.65) | −0.94 (0.96) | −3.06 (0.44) |
| DML | **+0.32** (1.64) | −2.93 (1.07) | −4.68 (0.53) |

Con $K=100$ el patrón es el mismo con mayor dispersión (OLS: −5.77 (4.51), −5.01 (2.65), −4.81 (1.21); RE: +0.62, −1.90, −3.90; DML: −0.32, −3.10, −4.62).

**MSE de prueba, $K=500$** (menor es mejor)

| Método | $N/K=2$ | $N/K=5$ | $N/K=20$ |
|---|---|---|---|
| OLS-dummy | 2 823 | 2 246 | 1 966 |
| RE | 2 390 | 2 155 | 1 960 |
| **RE+Mundlak** | **2 357** | **2 137** | **1 957** |
| JS / TE ingenuo | 2 845 | 2 264 | 1 976 |
| TE-CV / GLMM-CV | 2 389 | 2 163 | 1 968 |
| DML | 2 384 | 2 153 | 1 960 |

**Lectura.**
1. **Inversión de signo.** Con $N/K=2$, RE, TE-CV, GLMM-CV y DML estiman un efecto de estrato positivo (+0.3 a +1.5) cuando el efecto *within* es −4.6. Es la confusión de nivel de 3.2 con datos reales: el estimador *between* (+24.49) contamina a los métodos que contraen. Se corrige solo al crecer $N/K$ (RE: +1.08 → −1.69 → −3.97).
2. **OLS-dummy y RE+Mundlak coinciden exactamente** en $\hat\beta$ y son los únicos cercanos a la referencia en todas las celdas. DML solo se les acerca con $N/K=20$ (−4.68), como en la simulación.
3. **Atenuación de los TE con fuga:** ≈ 20 % ya en la referencia (−3.70 vs. −4.62) aunque $n\approx87$, y 61 % con $N/K=2$. Es mucho mayor que $\beta/n$; lo explica el factor $\lambda$ de 3.3. Sus DE son la mitad de las de OLS (0.83 vs. 2.14 con $N/K=2$): estabilidad aparente alrededor de un valor equivocado.
4. **Predicción:** RE+Mundlak es el mejor en las 6 celdas (con $K=500$ y $N/K=2$, 16.5 % menos MSE que OLS; 4.9 % con $N/K=5$; 0.5 % con $N/K=20$). JS y TE ingenuo no mejoran a OLS con $N/K=2$ (2 845 vs. 2 823), igual que en la simulación.
5. **Advertencia sobre la referencia.** El ajuste completo pondera cada colegio por su tamaño y el submuestreo balanceado lo hace por igual; si las pendientes por colegio son heterogéneas, hasta los estimadores *within* se desvían (OLS −0.26 con $K=500$, $N/K=20$, con error Monte Carlo ≈ 0.04). Es una explicación probable, no probada, y conviene tomarla como piso de ruido de la discrepancia, no como sesgo del método.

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

**Conclusión práctica.** En un modelo lineal gaussiano el encoding es una aproximación en dos etapas de lo que el modelo mixto hace de forma exacta. Los datos lo confirman: RE+Mundlak tiene inferencia válida (cobertura 0.95 y tipo I 0.05) y un error de predicción igual o mejor que cualquier encoding con $\rho=0$ o $\rho=0.5$ (empata con TE-CV/GLMM-CV cuando $\rho=0.5$). Excepción puntual: con $\rho=0.5$, desbalanceado y $N/K\ge5$, JS/TE-CV tienen menor MSE de niveles (≈ 0.08 vs. 0.11 con $N/K=20$). El encoding se justifica por una restricción del modelo final (no admite efectos aleatorios) o de cómputo; entonces conviene CV o GLMM-FCV, y no hay que interpretar $\hat\beta$ ni su IC: solo el contraste de $H_0$ con TE con fuga es fiable, y con TE-CV/GLMM-CV ni siquiera eso si $\rho\neq0$.

### 6.3 Conexión con Zhu, Qiu & Fu (2024)
Su resultado (one-hot es óptimo cuando el modelo aplica transformaciones afines a la entrada) concuerda con lo que vemos: OLS-dummy es el método de referencia con inferencia válida (cobertura 0.95 en los 72 escenarios) y los encodings de una columna no lo mejoran para inferir $\beta$. Nuestro aporte lo complementa en dos puntos: (i) esa optimalidad se refiere a la **codificación** como mapa de la entrada; un modelo mixto no es un encoder sino un modelo con **estructura de covarianza**, y con $N/K$ pequeño (donde la condición de «datos suficientes por nivel» falla) la contracción de RE o RE+Mundlak reduce el error de predicción respecto a one-hot (exceso de MSE 0.35 vs. 0.53 con $N/K=2$); (ii) su análisis es predictivo, mientras que aquí se evalúan sesgo, cobertura y error tipo I de $\hat\beta$.

---

## 7. Protocolo para el contraste empírico con Saber 11 (Objetivo 5)

**Estado: ejecutado con la base 2025-2 (único periodo, como en el anteproyecto); resultados en 5.4.** Datos: $Y$ = `punt_global`; $C$ = `cole_cod_dane_establecimiento`; $x$ = `fami_estratovivienda` (1–6, numérica).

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

## 8. Guía de selección

**Rama A — Inferencia sobre $\beta$**

| Objetivo | Condición | Recomendación |
|---|---|---|
| Estimar $\beta$, IC y contrastes | $\rho$ desconocido (caso general) | **RE+Mundlak** u **OLS-dummy** (cobertura 0.95, tipo I 0.05) |
| Estimar $\beta$, IC y contrastes | $\rho\approx0$ garantizado, $N/K\le5$ | **RE** (RMSE 0.110 vs. 0.127; IC ≈ 18 % más angostos) |
| Solo decidir si $\beta\neq0$ | Cualquier $\rho$ | TE con fuga (ingenuo, suavizado, JS): tipo I 0.04–0.054 y potencia igual a OLS; **no** reportar $\hat\beta$ ni IC |
| Cualquiera | $\rho\neq0$ | **No** usar RE sin Mundlak, TE-CV ni GLMM-CV (tipo I 0.37–0.77, hasta 0.96 con $K=500$) |
| Cualquiera | $\rho\neq0$, $N/K\ge20$ | DML es aceptable (cobertura 0.92, tipo I 0.098); con $N/K\le5$ no |

**Rama B — Predicción / estimación de niveles**

| Condición | Recomendación |
|---|---|
| Modelo final lineal, $\rho=0$ | **RE** (exceso 0.351 vs. 0.532 de OLS con $N/K=2$) |
| Modelo final lineal, $\rho\neq0$ o desconocido | **RE+Mundlak** o TE-CV/GLMM-CV (empate; diferencias ≤ 0.01) |
| Modelo final no lineal (GBM, árboles, redes) | GLMM-FCV o TE suavizado con CV de 5 pliegues; evitar TE ingenuo |
| Desbalance con TE | Suavizado con $m^*$ estimado; el ingenuo es el peor |
| $N/K\ge20$ | Cualquier método (diferencias ≈ 0.01) |

---

## 9. Próximos pasos y calendario

**Hecho:** piloto, corrida principal (10 métodos), corrida nula, verificación de reproducibilidad, resúmenes, zip plots y aplicación a Saber 11.

**Pendiente, en orden de prioridad**
1. **Aplicación a Saber 11:** ejecutada (5.4). Opcional si hay tiempo: variante con tamaños desbalanceados y municipio como nivel alternativo.
2. **Elegir 3–4 figuras del artículo** (sesgo, cobertura, tipo I y predicción por $N/K$ y $\rho$; un zip plot con $K=500$, $N/K=2$, $\rho=0.5$).
3. **Redactar el artículo** (≤ 10 páginas sin referencias) con las secciones 3–8 de este informe.
4. **Diapositivas** (8 minutos): 4 mensajes: (i) sesgo $-\beta/n$ del TE y por qué desaparece bajo $H_0$; (ii) confusión de RE con $\rho\neq0$ y la solución de Mundlak; (iii) encoding frente a modelo mixto; (iv) la guía.

| Fecha | Meta |
|---|---|
| 8 dic | Aplicación a Saber 11 ejecutada; empezar a redactar Resultados |
| 9 dic | Quiz 4 (día ligero) |
| 10 dic | Aplicación Saber 11; redacción de Resultados |
| 11 dic | Figuras finales; redacción de Metodología y Marco teórico |
| 12–13 dic | Borrador completo y diapositivas |
| 14 dic | Parcial 2 (solo revisión) |
| 15 dic | **Entrega antes de las 18:00** (límite 23:59; penalidad −0.5 por hora o fracción) |
| 16 dic | Exposición: 8 min, desde las 6:30 am |

**Plan de contingencia del anteproyecto:** si hay retraso, se recorta primero la variante $K$-fold y los datos reales, y se mantiene el núcleo de simulación.

**Lista de verificación de la entrega**
- Dos PDF/PPTX en Classroom, subidos **una sola vez** por un integrante.
- Nombres: «Artículo Trabajo final ML Apellido1_Apellido2» y «Presentación Trabajo final ML Apellido1_Apellido2» (−0.2 c/u si fallan).
- Reporte ≤ 10 páginas sin contar referencias: título, integrantes, resumen y *abstract* en inglés, ≤ 5 palabras clave, introducción, marco teórico, metodología, resultados, conclusiones/limitaciones/trabajo futuro, referencias.
- Rúbrica: redacción 10 %, marco teórico 10 %, metodología 10 %, resultados 10 %, diapositivas 10 %, manejo de la audiencia 30 %, tiempo 10 % (cada minuto de más entre 1 y 2 resta 5 %), interacción 10 %.

---

## 10. Limitaciones

Alcance en regresión gaussiana (clasificación queda como trabajo futuro); un solo DGP con una covariable; $\sigma^2$ y $\beta$ fijos (un solo valor de $\beta\neq0$: el sesgo del TE es proporcional a $\beta$); niveles no vistos fuera de la simulación; inferencia de `lmer` con Wald-z sin corrección de grados de libertad (tipo I 0.058–0.061 con $K=20$, $N/K=2$); el sesgo del TE se derivó para el caso balanceado y la fórmula de sesgo del RE usa varianzas verdaderas; no se calcularon MCSE del exceso de MSE ni del MSE de niveles, por lo que diferencias ≤ 0.01 en predicción se interpretan como empates; los promedios de las tablas mezclan escenarios heterogéneos ($K$, $\tau^2/\sigma^2$, balance). En Saber 11: estrato tratado como numérico lineal, un solo periodo, submuestras balanceadas y referencia ponderada por tamaño de colegio.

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
