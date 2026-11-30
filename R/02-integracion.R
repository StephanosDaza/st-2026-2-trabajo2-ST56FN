# Diferencias y Dickey-Fuller

tabla_diferencias <- function(g, dmax = 2) {
  do.call(rbind, lapply(0:dmax, function(d) {
    w <- if (d == 0) g else diff(g, differences = d)
    data.frame(d = d, n = length(w), varianza = var(w),
               r1 = acf(w, lag.max = 1, plot = FALSE)$acf[2])
  }))
}


valores_criticos_df <- function(tipo, n) {
  tab <- switch(tipo,
    none  = rbind(c(-2.66, -1.95, -1.60), c(-2.62, -1.95, -1.61), c(-2.60, -1.95, -1.61),
                  c(-2.58, -1.95, -1.62), c(-2.58, -1.95, -1.62), c(-2.58, -1.95, -1.62)),
    drift = rbind(c(-3.75, -3.00, -2.63), c(-3.58, -2.93, -2.60), c(-3.51, -2.89, -2.58),
                  c(-3.46, -2.88, -2.57), c(-3.44, -2.87, -2.57), c(-3.43, -2.86, -2.57)),
    trend = rbind(c(-4.38, -3.60, -3.24), c(-4.15, -3.50, -3.18), c(-4.04, -3.45, -3.15),
                  c(-3.99, -3.43, -3.13), c(-3.98, -3.42, -3.13), c(-3.96, -3.41, -3.12)))
  fila <- findInterval(n, c(25, 50, 100, 250, 500)) + 1
  setNames(tab[fila, ], c("1%", "5%", "10%"))
}

regresion_df <- function(y, tipo, k, desde = k + 1) {
  dy <- diff(y)
  n <- length(dy)
  filas <- desde:n
  datos <- data.frame(dy = dy[filas], ylag = y[filas], tt = filas)
  if (k > 0) for (j in seq_len(k)) datos[[paste0("dy", j)]] <- dy[filas - j]
  rez <- if (k > 0) paste0("dy", seq_len(k)) else NULL
  det <- switch(tipo, none = "- 1", drift = NULL, trend = "tt")
  f <- as.formula(paste("dy ~", paste(c("ylag", det, rez), collapse = " + ")))
  lm(f, data = datos)
}


adf_propia <- function(y, tipo = c("none", "drift", "trend"), kmax = NULL) {
  tipo <- match.arg(tipo)
  if (is.null(kmax)) kmax <- floor(12 * (length(y) / 100)^0.25)
  bic <- sapply(0:kmax, function(k) {
    m <- regresion_df(y, tipo, k, desde = kmax + 1)
    BIC(m)
  })
  k <- (0:kmax)[which.min(bic)]
  m <- regresion_df(y, tipo, k)
  cf <- summary(m)$coefficients["ylag", ]
  n <- length(diff(y))
  list(
    tipo = tipo, k = k, kmax = kmax,
    gamma = unname(cf[1]), ee = unname(cf[2]), tau = unname(cf[3]),
    criticos = valores_criticos_df(tipo, n),
    rechaza = unname(cf[3]) < valores_criticos_df(tipo, n)["5%"],
    n = n, n_reg = nobs(m), bic = data.frame(k = 0:kmax, bic = bic),
    modelo = m
  )
}

verificar_adf <- function(y, prueba) {
  u <- urca::ur.df(y, type = prueba$tipo, lags = prueba$k, selectlags = "Fixed")
  c(tau_propio = prueba$tau, tau_urca = unname(u@teststat[1]),
    diferencia = prueba$tau - unname(u@teststat[1]),
    critico_propio = unname(prueba$criticos["5%"]), critico_urca = unname(u@cval[1, "5pct"]))
}


t_media <- function(w, K) {
  n <- length(w)
  c0 <- sum((w - mean(w))^2) / n
  r <- acf(w, lag.max = max(K, 1), plot = FALSE)$acf[-1]
  factor <- 1 + 2 * sum(r[seq_len(K)])
  ee <- sqrt(c0 / n * factor)
  t <- mean(w) / ee
  list(media = mean(w), ee = ee, ee_sin_corregir = sqrt(c0 / n), K = K,
       r = r[seq_len(K)], t = t, gl = n - 1, critico = qt(0.975, n - 1),
       p = 2 * pt(-abs(t), n - 1))
}
