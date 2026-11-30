for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f, encoding = "UTF-8")
dir.create("figs", showWarnings = FALSE)
inicio_reloj <- Sys.time()

series <- list(
  list(id = 1, archivo = "datos/ST56FN-serie-1.csv",
       nombre = "Solicitudes de crédito recibidas por la aplicación móvil",
       corto = "Solicitudes por semana", unidad = "solicitudes por semana", frecuencia = "semanal",
       bloque = 8, grilla = seq(-1, 2, by = 0.005), perfil = list(d = 1, constante = TRUE, p = 0),
       lambda = 0.5, tipo_adf = "trend", tipo_adf_d1 = "drift", d = 1, constante = TRUE, K = 4, m_acf = 26,
       candidatos = list(c(1, 1, 0), c(0, 1, 1), c(0, 1, 2), c(1, 1, 1)), elegido = 1),
  list(id = 2, archivo = "datos/ST56FN-serie-2.csv",
       nombre = "Asociados activos al cierre del mes",
       corto = "Asociados activos", unidad = "miles de asociados", frecuencia = "mensual",
       bloque = 12, grilla = seq(-1, 3, by = 0.005), perfil = list(d = 2, constante = FALSE, p = 1),
       lambda = 1, tipo_adf = "trend", tipo_adf_d1 = "drift", d = 2, constante = FALSE, K = 2, m_acf = 24,
       candidatos = list(c(1, 2, 0), c(0, 2, 1), c(0, 2, 2), c(1, 2, 1)), elegido = 1,
       intentos = list(c(1, 1, 0), c(2, 1, 0), c(1, 1, 1))),
  list(id = 3, archivo = "datos/ST56FN-serie-3.csv",
       nombre = "Tasa de interés promedio de los CDT a 90 días",
       corto = "Tasa CDT 90 días", unidad = "porcentaje efectivo anual", frecuencia = "mensual",
       bloque = 12, grilla = seq(-2, 5, by = 0.005), perfil = list(d = 1, constante = FALSE, p = 0),
       lambda = 1, tipo_adf = "drift", tipo_adf_d1 = "none", d = 1, constante = FALSE, K = 1, m_acf = 24,
       candidatos = list(c(0, 1, 1), c(2, 1, 0), c(1, 1, 1), c(1, 1, 0)), elegido = 1)
)

nombre_fig <- function(s, que) file.path("figs", sprintf("serie%d-%s.png", s$id, que))

graficar_tiempo <- function(s, d) {
  png(nombre_fig(s, "tiempo"), width = 1600, height = 750, res = 150)
  par(mar = c(5.5, 4.5, 3, 1))
  plot(d$fecha, d$valor, type = "l", lwd = 1.4, xaxt = "n", xlab = "Fecha",
       ylab = s$unidad, main = s$nombre)
  marcas <- seq(as.Date(format(min(d$fecha), "%Y-01-01")), max(d$fecha), by = "year")
  axis.Date(1, at = marcas, format = "%Y")
  grid(nx = NA, ny = NULL, col = "grey85")
  mtext(sprintf("T = %d observaciones, %s a %s", nrow(d), format(min(d$fecha)), format(max(d$fecha))),
        side = 1, line = 4.2, cex = 0.8, adj = 1)
  dev.off()
}

graficar_dispersion <- function(s, dn) {
  png(nombre_fig(s, "dispersion"), width = 1200, height = 900, res = 150)
  tab <- dn$tabla
  plot(tab$media, tab$desv, log = "xy", pch = 19, xlab = paste("Media del bloque,", s$unidad),
       ylab = "Desv. estándar de la primera diferencia",
       main = sprintf("Dispersión contra nivel, bloques de %d", dn$b))
  x <- seq(min(tab$media), max(tab$media), length.out = 50)
  a <- mean(log(tab$desv)) - dn$pendiente * mean(log(tab$media))
  lines(x, exp(a + dn$pendiente * log(x)), col = "firebrick", lwd = 2)
  legend("topleft", bty = "n",
         legend = sprintf("pendiente = %.3f (ee %.3f); 1 - pendiente = %.2f", dn$pendiente, dn$ee, dn$lambda_sugerido))
  dev.off()
}

graficar_perfil <- function(s, pf) {
  png(nombre_fig(s, "perfil-lambda"), width = 1300, height = 850, res = 150)
  tab <- pf$tabla
  zona <- tab$loglik > pf$loglik_max - 15
  plot(tab$lambda[zona], tab$loglik[zona], type = "l", lwd = 2, xlab = expression(lambda),
       ylab = "Log-verosimilitud con jacobiano", main = "Perfil de Box-Cox")
  abline(h = pf$corte, lty = 2, col = "grey40")
  abline(v = c(pf$lambda_hat, s$lambda), col = c("firebrick", "navy"), lty = c(1, 3))
  legend("bottomright", bty = "n", lty = c(1, 3, 2), col = c("firebrick", "navy", "grey40"),
         legend = c(sprintf("máximo en %.3f", pf$lambda_hat), sprintf("valor elegido %.1f", s$lambda),
                    "corte del IC 95 %"))
  dev.off()
}

graficar_residuos <- function(s, d, m) {
  a <- m$residuos[-(1:m$orden[2])]
  fechas <- d$fecha[-(1:m$orden[2])]
  png(nombre_fig(s, "residuos"), width = 1600, height = 650, res = 150)
  par(mar = c(4.5, 4.5, 3, 1))
  plot(fechas, a, type = "h", xlab = "Fecha", ylab = expression(hat(a)[t]),
       main = "Residuos del modelo elegido")
  abline(h = c(-2, 0, 2) * sqrt(m$sigma2), lty = c(2, 1, 2), col = c("firebrick", 1, "firebrick"))
  dev.off()
  graficar_acf_pacf(a, s$m_acf, sprintf("de los residuos, serie %d", s$id), nombre_fig(s, "residuos-acf"))
  png(nombre_fig(s, "qq"), width = 900, height = 900, res = 150)
  qqnorm(a / sd(a), main = "Cuantil-cuantil de los residuos estandarizados",
         xlab = "Cuantiles teóricos N(0, 1)", ylab = "Cuantiles muestrales")
  abline(0, 1, col = "firebrick")
  dev.off()
}

analizar_serie <- function(s) {
  message("Serie ", s$id, ": ", s$nombre)
  d <- leer_serie(s$archivo)
  z <- d$valor
  r <- list(config = s, datos = d)
  r$ficha <- ficha_serie(d, s$nombre, s$unidad, s$frecuencia)

  graficar_tiempo(s, d)
  r$dispersion <- lapply(c(8, 12, 16), function(b) dispersion_nivel(z, b))
  names(r$dispersion) <- c(8, 12, 16)
  r$disp <- r$dispersion[[as.character(s$bloque)]]
  graficar_dispersion(s, r$disp)
  r$perfil <- perfil_lambda(z, s$grilla, s$perfil$d, s$perfil$constante, s$perfil$p)
  r$verif_perfil <- verificar_perfil(z, c(0, 0.5, 1), s$perfil$d, s$perfil$constante)
  graficar_perfil(s, r$perfil)
  g <- boxcox_tr(z, s$lambda)

  r$tabla_dif <- tabla_diferencias(g)
  graficar_acf_pacf(g, s$m_acf, sprintf("de g(Z), serie %d", s$id), nombre_fig(s, "acf-d0"))
  graficar_acf_pacf(diff(g), s$m_acf, sprintf("de la 1.ª diferencia, serie %d", s$id), nombre_fig(s, "acf-d1"))
  graficar_acf_pacf(diff(g, differences = 2), s$m_acf, sprintf("de la 2.ª diferencia, serie %d", s$id), nombre_fig(s, "acf-d2"))
  r$adf <- list(
    nivel = adf_propia(g, s$tipo_adf),
    d1 = adf_propia(diff(g), s$tipo_adf_d1),
    d2 = adf_propia(diff(g, differences = 2), "none")
  )
  r$verif_adf <- verificar_adf(g, r$adf$nivel)
  w <- diff(g, differences = s$d)
  r$media <- t_media(w, s$K)

  r$acf_w <- acf_pacf_tabla(w, s$m_acf)
  graficar_acf_pacf(w, s$m_acf, sprintf("de W, serie %d", s$id), nombre_fig(s, "acf-w"))
  r$eacf <- eacf_propia(w)

  r$ajustes <- lapply(s$candidatos, function(o) ajustar_modelo(z, o, s$lambda, s$constante))
  names(r$ajustes) <- sapply(s$candidatos, function(o) sprintf("ARIMA(%d,%d,%d)", o[1], o[2], o[3]))
  r$criterios <- criterios(z, s$candidatos, s$lambda, s$constante)
  m <- r$ajustes[[s$elegido]]
  r$elegido <- m
  r$elegido_css <- ajustar_modelo(z, m$orden, s$lambda, s$constante, metodo = "CSS")
  aa <- forecast::auto.arima(z, lambda = if (s$lambda == 1) NULL else s$lambda,
                             seasonal = FALSE, stepwise = FALSE, approximation = FALSE,
                             ic = "aicc", test = "kpss")
  r$auto <- list(orden = forecast::arimaorder(aa), coef = aa$coef, aicc = aa$aicc,
                 aic = aa$aic, bic = aa$bic, constante = "drift" %in% names(aa$coef))
  r$ndiffs_adf <- forecast::ndiffs(g, test = "adf")
  r$ndiffs_kpss <- forecast::ndiffs(g, test = "kpss")
  p <- m$orden[1]; q <- m$orden[3]
  r$verif_mcc <- verificar_mcc(w, p, q, s$constante)

  a <- m$residuos[-(1:m$orden[2])]
  r$raices <- raices_modelo(m)
  r$ultimo <- prueba_ultimo_coef(m)
  r$correlacion <- correlacion_estimadores(m)
  r$lb <- lapply(c(12, 24), function(mm) ljung_box(a, mm, p + q))
  r$verif_lb <- verificar_ljung_box(a, 24, p + q)
  r$jb <- jarque_bera(a)
  r$sobreajuste <- sobreajuste(z, m)
  r$diag_candidatos <- do.call(rbind, lapply(names(r$ajustes), function(nm) {
    mm <- r$ajustes[[nm]]
    aa <- mm$residuos[-(1:mm$orden[2])]
    lb <- ljung_box(aa, 24, mm$orden[1] + mm$orden[3])
    rz <- raices_modelo(mm)
    data.frame(modelo = nm, sigma2 = mm$sigma2, Q24 = lb$Q, gl = lb$gl, p_LB = lb$p,
               modulo_min = if (is.null(rz)) NA else min(rz$modulo),
               max_p_coef = max(mm$coeficientes$p[mm$coeficientes$parametro != "constante"]))
  }))
  if (!is.null(s$intentos)) {
    r$intentos <- lapply(s$intentos, function(o) {
      mm <- ajustar_modelo(z, o, s$lambda, TRUE)
      aa <- mm$residuos[-(1:o[2])]
      list(modelo = sprintf("ARIMA(%d,%d,%d) con constante", o[1], o[2], o[3]),
           coef = mm$coeficientes, raices = raices_modelo(mm),
           lb = ljung_box(aa, 24, o[1] + o[3]))
    })
  }
  graficar_residuos(s, d, m)
  r
}

resultados <- lapply(series, analizar_serie)
names(resultados) <- paste0("serie", seq_along(series))
saveRDS(resultados, "analisis/resultados.rds")

writeLines(capture.output(sessionInfo()), "sesion-info.txt")
message(sprintf("Listo en %.1f segundos", as.numeric(difftime(Sys.time(), inicio_reloj, units = "secs"))))
