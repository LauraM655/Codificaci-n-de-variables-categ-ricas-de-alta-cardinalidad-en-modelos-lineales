# Decisiones de diseño y justificación teórica

## 1. Modelo generador
Y_gj = β0 + β1 x_gj + u_g + ε_gj, u_g ~ N(0, τ²), ε_gj ~ N(0, σ²), g = 1..K, j = 1..n_g.
σ² = 1, β0 = 0, β1 = 0.5, τ² = (τ²/σ²)·σ². Covariable: x_gj = ρ u_g/τ + √(1−ρ²) w_gj, w ~ N(0,1),
de modo que Var(x)=1 y Corr(x, u_g)=ρ. Con ρ ≠ 0 la covariable está correlacionada con el efecto de nivel
(violación del supuesto de exogeneidad del modelo de efectos aleatorios).

Desbalance: n_g = 1 + Multinomial(N−K, p), p_g ∝ exp(sd·z_g), sd = 1. El mínimo de 1 observación por grupo
hace que incluso N/K = 2 sea desbalanceado. Cada réplica genera u y tamaños nuevos. La muestra de prueba
usa los mismos grupos (efectos u) y tamaños, con x y ε nuevos; niveles no vistos quedan fuera del alcance.

## 2. Métodos
1. **OLS-dummy**: equivale al estimador intra-grupos (Frisch–Waugh–Lovell): β̂ = Σ x̃ỹ / Σ x̃², con x̃, ỹ
   centrados por grupo, gl = N−K−1. Insesgado para β1 aun con ρ ≠ 0.
2. **RE (lmer, REML)**: BLUP de u_g; inferencia de β1 con Wald-z. Con ρ ≠ 0 sesga β̂ hacia el estimador
   between (sesgo del estimador between ≈ ρτ / (ρ² + (1−ρ²)/n), n = tamaño de grupo en el caso balanceado).
3. **RE + Mundlak**: añade x̄_g como covariable (Mundlak 1978); recupera el estimador within para β1 y mantiene
   la contracción de los efectos de nivel. Método extra justificado por ρ ≠ 0.
4. **James–Stein / Morris (1983)**: ȳ_g contraído hacia la media con D_g = s²_w/n_g,
   Â = max(0, S/(K−1) − mean(D)), B_g = ((K−3)/(K−1))·D_g/(D_g+Â) (B=1 si Â=0). Con grupos balanceados
   coincide con James–Stein de parte positiva.
5. **TE ingenuo**: media del grupo incluyendo la propia fila. Genera fuga de información: el regresor
   depende de y, viola la exogeneidad (S4) y es un regresor generado (Pagan 1984; Chernozhukov et al. 2018).
6. **TE suavizado m=1** y **7. TE suavizado EB**: (n_g ȳ_g + m μ̂)/(n_g + m).
8. **TE-CV (F=5)**: codificación out-of-fold para el entrenamiento; para prueba, la codificación con todo el
   entrenamiento (desajuste entrenamiento/prueba conocido).

## 3. Elección del hiperparámetro de suavizado m
Bajo el prior normal u_g ~ N(0, τ²), el mejor predictor bajo pérdida cuadrática es la media posterior
E[α_g | ȳ_g] = (n_g ȳ_g + m μ)/(n_g + m) con **m\* = σ²/τ²** (conexión con "el mejor predictor MSE es E[Y|X]").
Es la opción teóricamente óptima. Se estima por momentos (ANOVA): τ̂² = max(0, (MSB − MSW)/n0),
n0 = (N − Σn_g²/N)/(K−1), m̂ = MSW/τ̂² (m̂ = ∞ si τ̂² = 0, es decir, media global).
Matiz: el TE codifica y marginalmente, por lo que MSW incluye β1²(1−ρ²); es una característica del método,
no un error de implementación. El método m=1 es la referencia "por defecto" de librerías.

## 4. Estimandos y métricas (por escenario y método, R = 500)
- **Estimación**: sesgo, SD empírica, RMSE de β̂1; SE medio y razón SE/SD.
- **Inferencia**: cobertura del IC 95% (+ error MC), amplitud, potencia para H0: β1 = 0.
  Con la prueba de H0: β1 = β1 verdadero, error tipo I = 1 − cobertura (dualidad); se reporta ambos.
  Extensión opcional: covariable placebo con β = 0.
  Métodos lm usan t(gl); lmer usa Wald-z (sin Satterthwaite).
- **Niveles**: MSE y sesgo de α̂_g (intercepto ajustado en x = 0) frente a α_g = β0 + u_g.
- **Predicción**: MSE en prueba y exceso sobre σ².
- **Diagnóstico**: tasa de singularidad (RE) y de fallas.
Error Monte Carlo de la cobertura ≈ √(.95·.05/500) ≈ 1 pp (Morris et al. 2019).

## 5. Reproducibilidad
renv (versiones fijas), generador L'Ecuyer-CMRG: un stream por escenario (`nextRNGStream` desde
`base_seed`) y un sub-stream por réplica (`nextRNGSubStream`) ⇒ resultados independientes del número de
núcleos y del orden. Cluster PSOCK. Un archivo `.rds` por escenario ⇒ corrida reanudable.

## 6. Limitaciones declaradas
Alcance en regresión (el anteproyecto menciona clasificación como extensión); un solo DGP gaussiano; niveles no
vistos fuera del alcance; X univariada; σ², β fijos.

## 7. Referencias a agregar
Morris, C. (1983). Parametric empirical Bayes inference. *JASA*, 78, 47–55. Mundlak (1978), Pagan (1984),
Chernozhukov et al. (2018), Morris, White & Crowther (2019), Bates et al. (2015, lme4).
