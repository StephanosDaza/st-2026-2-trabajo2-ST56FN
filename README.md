https://github.com/StephanosDaza/st-2026-2-trabajo2-ST56FN · Equipo **ST56FN**

# Trabajo 2 · Series de tiempo univariadas (3009297) · UNAL Medellín · 2026-II

Escala, orden de integración, identificación, estimación y validación de modelos ARIMA para las tres series del equipo ST56FN.

## Integrantes

| Integrante | Qué hizo |
|---|---|
| Esteban Daza Palomino | Revisión de la exploración contra el enunciado y la rúbrica; organización del repositorio de entrega con la estructura exigida; recálculo con la serie completa; ejecución y verificación de `correr-todo.R`, del informe y de las piezas propias; diapositivas y README. |
| Juan David Garro Arboleda | Exploración de las tres series: escala, número de diferencias, candidatos y validación; de ahí salieron las decisiones de λ y d. |
| Sara Jurado Giraldo | Revisión del trabajo y Construcción de las Diapositivas para la Presentación FINAL |

## Qué contiene el repositorio

| Archivo | Contenido | Autor |
|---|---|---|
| `datos/ST56FN-serie-{1,2,3}.csv` | Las tres series, tal como se entregaron | Profesor |
| `R/00-lectura.R` | `leer_serie()`, `ficha_serie()` | COMPLETAR |
| `R/01-transformacion.R` | `boxcox_tr()`, `boxcox_inv()`, `dispersion_nivel()`, `loglik_boxcox()`, `perfil_lambda()`, `verificar_perfil()` | COMPLETAR |
| `R/02-integracion.R` | `tabla_diferencias()`, `valores_criticos_df()`, `adf_propia()`, `verificar_adf()`, `t_media()` | COMPLETAR |
| `R/03-identificacion.R` | `acf_pacf_tabla()`, `graficar_acf_pacf()`, `eacf_propia()`, `verificar_eacf()` | COMPLETAR |
| `R/04-modelos.R` | `ajustar_modelo()`, `criterios()`, `mcc_propio()`, `verificar_mcc()` | COMPLETAR |
| `R/05-validacion.R` | `raices_modelo()`, `prueba_ultimo_coef()`, `ljung_box()`, `verificar_ljung_box()`, `jarque_bera()`, `sobreajuste()` | COMPLETAR |
| `analisis/correr-todo.R` | Carga `R/`, corre las tres series en orden, guarda figuras, resultados y `sesion-info.txt` | COMPLETAR |
| `analisis/resultados.rds` | Resultados que lee el informe (lo regenera `correr-todo.R`) | generado |
| `informe/informe.qmd` | Informe | COMPLETAR |
| `informe/informe.html` | Informe renderizado | generado |
| `exposicion/ST56FN.qmd` | Fuente de las diapositivas | COMPLETAR |
| `exposicion/ST56FN.pdf` | Diapositivas de la exposición | generado |
| `figs/` | Figuras con el número de la serie en el nombre | generado |
| `sesion-info.txt` | Salida de `sessionInfo()` | generado |

No se reutilizaron funciones del Trabajo 1 ni de las tareas.

## Cómo se corre

Requiere R ≥ 4.3 y Quarto ≥ 1.4. Paquetes, con las versiones con las que se cerró la entrega:

| Paquete | Versión | Para qué |
|---|---|---|
| forecast | 8.21.1 | `auto.arima()` y `ndiffs()` como contraste |
| urca | 1.3.3 | `ur.df()` para verificar la prueba ADF propia |
| TSA | 1.3.1 | `eacf()` para verificar la EACF propia |
| knitr | 1.45 | Renderizado |
| rmarkdown | 2.25 | Renderizado |

```r
install.packages(c("forecast", "urca", "TSA", "knitr", "rmarkdown"))
```

Desde la raíz del repositorio:

```r
source("analisis/correr-todo.R")
```

y en una terminal, también desde la raíz:

```
quarto render informe/informe.qmd
quarto render exposicion/ST56FN.qmd
```

Tiempo observado: `correr-todo.R` tarda unos 4 segundos y el informe unos 30 segundos. COMPLETAR con el tiempo de la máquina de cierre.

## Resumen de resultados

| Serie | λ | d | Constante | Modelo elegido | σ̂² (MV exacta) | AIC | SBC | Valor p Ljung-Box (m = 24) |
|---|---|---|---|---|---|---|---|---|
| 1. Solicitudes por semana | 0,5 | 1 | sí, θ̂₀ = 0,2295 | ARIMA(1,1,0), φ̂₁ = 0,286 | 0,3658 | −170,10 | −163,78 | 0,884 |
| 2. Asociados activos | 1 | 2 | no | ARIMA(1,2,0), φ̂₁ = −0,319 | 0,00119 | −879,45 | −876,58 | 0,843 |
| 3. Tasa CDT 90 días | 1 | 1 | no | ARIMA(0,1,1), θ̂₁ = −0,474 | 0,01436 | −682,59 | −679,51 | 0,198 |

AIC y SBC con la regla del curso: mínimos cuadrados condicionales sobre la muestra común de N residuos de los candidatos de cada serie, σ̂² = S*/N, AIC = N ln σ̂² + 2M y SBC = N ln σ̂² + M ln N. θ̂₁ en la convención del curso, θ(B) = 1 − θ₁B.

## Tabla de herramientas

Funciones de paquete que intervienen en una decisión del análisis.

| Función | Qué calcula | Argumentos que fijamos | Valores por defecto que afectan el resultado | Alternativa descartada | Cómo se verificó |
|---|---|---|---|---|---|
| `stats::arima()` con `method = "ML"` | Estimación por máxima verosimilitud exacta de cada candidato (sección 6a) y de los sobreajustes (7e) | `order`; `xreg = t^d/d!` cuando hay constante con d ≥ 1, para que la constante de la serie diferenciada sea su coeficiente; `include.mean` solo si d = 0 | `transform.pars = TRUE` restringe la parte AR a la región estacionaria durante la optimización; `kappa = 1e6` como varianza difusa de los valores iniciales de la parte integrada; optimización por BFGS | `forecast::Arima()`, que llama a la misma rutina; se prefirió la función base para controlar el regresor de la constante | Con p = q = 0 su log-verosimilitud coincide exactamente con la fórmula cerrada de `loglik_boxcox()` (sección 8); los AIC que reporta coinciden con los de `auto.arima()` para el mismo orden |
| `stats::arima()` con `method = "CSS"` | Mínimos cuadrados condicionales para la comparación por AIC y SBC (6c) y la estimación condicional del modelo elegido (6b) | `n.cond` igual al mayor p de los candidatos, para que todas las recursiones arranquen en el mismo t | Ninguno que cambie S* | Comparar con `AIC()` y `BIC()` de los ajustes exactos: cada modelo usaría su propia muestra, cosa que la regla del curso no admite | S* y N se calculan aparte con los residuos; `mcc_propio()` con `optim()` reproduce los coeficientes a 1e-6 (sección 8) |
| `stats::acf()`, `stats::pacf()` | ACF y PACF muestrales (secciones 4a, 5a y 7c) | `lag.max = m`, con m = 26 en la serie semanal y 24 en las mensuales | `demean = TRUE` y divisor n en las autocovarianzas | `forecast::Acf()`, que da los mismos valores | La autocorrelación escrita a mano en `ljung_box()` y en `eacf_propia()` da los mismos valores (los Q coinciden con `Box.test()` y la EACF con `TSA::eacf()`) |
| `stats::lm()`, `stats::BIC()` | Regresiones de Dickey y Fuller dentro de `adf_propia()`, elección de rezagos y pendiente de la dispersión contra el nivel | Rezagos de 0 a k_max = ⌊12(T/100)^{1/4}⌋, todos sobre la muestra que deja k_max | BIC usa ln(n) con n el número de filas de la regresión | AIC para elegir rezagos, que tiende a tomar más rezagos y resta potencia | El τ de `adf_propia()` coincide con `urca::ur.df()` con los mismos rezagos (sección 8) |
| `stats::optim()` | Minimización de S(φ, θ, μ) en `mcc_propio()` | `method = "BFGS"`, `reltol = 1e-12`, `maxit = 1000`, arranque en ceros y en la media | Gradiente numérico | Nelder-Mead, menos preciso con varios parámetros | Coeficientes contra `arima(..., method = "CSS")`, diferencias de 1e-6 |
| `base::polyroot()` | Raíces de φ̂(B) y θ̂(B) (7a) | Coeficientes con los signos del polinomio en B: `c(1, -phi)` y `c(1, theta_R)` | Ninguno | `forecast::autoplot()` de las raíces inversas, que no da el módulo en tabla | En los AR(1) y MA(1) el módulo es 1/│coeficiente│, que se comprueba a mano |
| `forecast::auto.arima()` | Selección automática solo como contraste (6d), después de la identificación propia | `lambda` (0,5 en la serie 1), `seasonal = FALSE`, `stepwise = FALSE`, `approximation = FALSE`, `ic = "aicc"`, `test = "kpss"` | `max.p = 5`, `max.q = 5`, `allowdrift = TRUE`; d por KPSS al 5 % | `stepwise = TRUE`, que puede no visitar el mejor modelo | Para el orden que propone, sus coeficientes y su AIC coinciden con los de `arima()` |
| `forecast::ndiffs()` | Número de diferencias según ADF y según KPSS, como contraste de la sección 4 | `test = "adf"` y `test = "kpss"` | `alpha = 0.05`, `type = "level"` | Ninguna: solo se usa para explicar el contraste | Coincide con las decisiones de la sección 4 salvo ADF en la serie 2, discutido en el informe |
| `urca::ur.df()` | Solo verificación de `adf_propia()` | `type` y `lags = k` iguales a los de la prueba propia, `selectlags = "Fixed"` | Ninguno | — | — |
| `TSA::eacf()` | Solo verificación de `eacf_propia()` | `ar.max = 7`, `ma.max = 13` | — | — | — |
| `stats::Box.test()` | Solo verificación de `ljung_box()` | `type = "Ljung-Box"`, `lag = 24`, `fitdf = p + q` | — | — | — |
| `stats::qt()`, `qchisq()`, `qnorm()`, `pt()`, `pchisq()` | Valores críticos y valores p de las pruebas t, Ljung-Box, Jarque-Bera y de los intervalos | Nivel del 5 % | — | — | — |

Los valores críticos de Dickey y Fuller no salen de ninguna función: están escritos en `valores_criticos_df()` a partir de la tabla 8.5.2 de Fuller (1976), la misma que usa `urca`.

## Implementación propia

Cinco piezas en R base, cada una con su bloque de verificación, que corre dentro de `correr-todo.R` y se muestra en la sección 8 del informe.

| Pieza | Función y archivo | Verificación |
|---|---|---|
| Regresión de Dickey y Fuller aumentada con selección de rezagos | `adf_propia()`, `R/02-integracion.R` | `verificar_adf()` contra `urca::ur.df()` con la misma especificación y los mismos rezagos: τ idéntico en las tres series |
| Perfil de log-verosimilitud de λ con el jacobiano | `loglik_boxcox()` y `perfil_lambda()`, `R/01-transformacion.R` | `verificar_perfil()`: log-verosimilitud de `arima()` sobre la serie transformada más el jacobiano en λ = 0; 0,5 y 1; diferencia 0 |
| Estimación por mínimos cuadrados condicionales con `optim()` | `mcc_propio()`, `R/04-modelos.R` | `verificar_mcc()` contra `arima(..., method = "CSS")`; diferencias del orden de 1e-6 |
| Tabla EACF a partir de regresiones iteradas | `eacf_propia()`, `R/03-identificacion.R` | `verificar_eacf()` contra `TSA::eacf()`; valores iguales hasta 1e-14 y símbolos idénticos |
| Prueba de Ljung y Box con m − p − q grados de libertad | `ljung_box()`, `R/05-validacion.R` | `verificar_ljung_box()` contra `Box.test(..., type = "Ljung-Box", fitdf = p + q)` con m = 24; Q, valor p y grados de libertad idénticos |

## Declaración de uso de IA

- **Juan David** usó Claude Code y Codex en un entorno propio de análisis para explorar las tres series. *Pidió* correr y documentar cada etapa; *recibió* informes por serie; *verificó* y decidió él mismo λ, d y los candidatos.
- **Esteban** revisó esa exploración contra el enunciado y la rúbrica, y usó Claude para auditarla y tomarla de referencia. *Pidió* propuesta de código para el informe qmd del trabajo 2; *recibió* el código y estructura del informe; *verificó* que `informe.qmd` corre en limpio y renderiza perfectamente y que las cifras coinciden con las salidas.