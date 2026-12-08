# Sesgo asintótico del TE ingenuo (caso balanceado, ρ = 0)

**Modelo.** y_gj = β1 x_gj + u_g + ε_gj (β0 = 0), x ~ N(0,1) independiente de u y ε, n_g = n.
Codificación ingenua: e_g = ȳ_g = β1 x̄_g + u_g + ε̄_g. Se ajusta OLS de y sobre (1, x, e).

**Paso 1 (identidad clave).** Con x̃_gj = x_gj − x̄_g y ε̃_gj = ε_gj − ε̄_g:

  y_gj = e_g + β1 x̃_gj + ε̃_gj  (exacta).

**Paso 2 (Frisch–Waugh–Lovell).** β̂_x = Cov(x⊥e, y⊥e)/Var(x⊥e), donde ⊥e es el residuo de regresar sobre e.
Como y⊥e = β1 x̃⊥e + ε̃⊥e y x̃ es independiente de (x̄, u, ε̄) (normalidad), se tiene x̃⊥e = x̃ y
x⊥e = x̃ + (x̄ ⊥ e).

**Paso 3 (momentos).**
- Cov(x⊥e, x̃) = Var(x̃) = 1 − 1/n.
- Cov(x⊥e, ε̃) = −b·Cov(e, ε̃) = −b·Cov(ε̄, ε − ε̄) = 0  ⇒ el término del error no aporta sesgo.
- Var(x⊥e) = (1 − 1/n) + 1/n − Cov(x̄,e)²/Var(e) = 1 − β1² / [ n (β1² + nτ² + σ²) ].

**Resultado.**

  plim β̂_TE = β1 · (1 − 1/n) / ( 1 − β1² / [ n(β1² + nτ² + σ²) ] ),

de modo que Sesgo ≈ −β1/n para n grande. **No depende de K**: con n fijo el estimador es inconsistente
cuando K → ∞, y como el SE decrece como 1/√(Kn), el cociente sesgo/SE crece como √(K/n) (cobertura → 0).

**Verificación con la simulación (balanceado, ρ = 0, TE ingenuo, β1 = 0.5, σ² = 1):**

| τ²/σ² | N/K | sesgo simulado | fórmula |
|---|---|---|---|
| 0.5 | 2 | −0.229 | −0.235 |
| 0.5 | 5 | −0.090 | −0.095 |
| 0.5 | 20 | −0.025 | −0.025 |
| 2 | 2 | −0.232 | −0.244 |
| 2 | 5 | −0.094 | −0.098 |
| 2 | 20 | −0.024 | −0.025 |

Las diferencias menores (≤ 0.012) se deben a efectos de K finito. La fórmula es un límite en K.


## Extensión a ρ ≠ 0 (balanceado) y corolario bajo H0

La identidad y_gj = e_g + β x̃_gj + ε̃_gj sigue valiendo. Como x̃ = √(1−ρ²) w̃ es independiente de (x̄, u, ε̄), la prueba se repite con
V_x̃ = (1−ρ²)(1−1/n), V_x̄ = ρ² + (1−ρ²)/n, C = Cov(x̄, e) = β V_x̄ + ρτ, V_e = β² V_x̄ + τ² + σ²/n + 2βρτ:

  plim β̂_TE = β · V_x̃ / ( V_x̃ + V_x̄ − C²/V_e ).

**Corolario (H0).** Si β = 0, entonces y = e + ε̃ con ε̃ independiente de (x, e), y β̂_TE → 0 aun con ρ ≠ 0:
el sesgo de atenuación es proporcional a β y el contraste de H0: β = 0 conserva su tamaño (simulación nula: 0.04–0.054).

**Verificación (TE ingenuo, balanceado, β = 0.5, σ² = 1; simulado / fórmula):**

| ρ | τ²/σ² | N/K = 2 | N/K = 5 | N/K = 20 |
|---|---|---|---|---|
| 0 | 0.5 | −0.229 / −0.235 | −0.090 / −0.095 | −0.025 / −0.025 |
| 0 | 2 | −0.232 / −0.244 | −0.094 / −0.098 | −0.024 / −0.025 |
| 0.5 | 0.5 | −0.226 / −0.235 | −0.089 / −0.092 | −0.022 / −0.023 |
| 0.5 | 2 | −0.223 / −0.229 | −0.082 / −0.087 | −0.021 / −0.021 |
