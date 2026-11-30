

boxcox_tr <- function(z, lambda) {
  if (any(z <= 0)) stop("Box-Cox requiere valores positivos")
  if (abs(lambda) < 1e-8) log(z) else (z^lambda - 1) / lambda
}

boxcox_inv <- function(y, lambda) {
  if (abs(lambda) < 1e-8) exp(y) else (lambda * y + 1)^(1 / lambda)
}

dispersion_nivel <- function(z, b) {
  nb <- floor(length(z) / b)
  sobra <- length(z) - nb * b
  zz <- z[(sobra + 1):length(z)]
  bloque <- rep(seq_len(nb), each = b)
  media <- tapply(zz, bloque, mean)
  desv <- tapply(zz, bloque, function(x) sd(diff(x)))
  ajuste <- lm(log(desv) ~ log(media))
  pend <- unname(coef(ajuste)[2])
  list(
    tabla = data.frame(bloque = seq_len(nb), media = as.numeric(media), desv = as.numeric(desv)),
    pendiente = pend,
    ee = summary(ajuste)$coefficients[2, 2],
    r2 = summary(ajuste)$r.squared,
    lambda_sugerido = 1 - pend,
    b = b, descartadas = sobra
  )
}


loglik_boxcox <- function(z, lambda, d = 1, constante = TRUE, p = 0) {
  w <- diff(boxcox_tr(z, lambda), differences = d)
  n <- length(w)
  y <- w[(p + 1):n]
  if (p > 0) {
    X <- sapply(seq_len(p), function(i) w[(p + 1 - i):(n - i)])
    if (constante) X <- cbind(1, X)
    e <- qr.resid(qr(X), y)
  } else {
    e <- if (constante) y - mean(y) else y
  }
  m <- length(e)
  s2 <- sum(e^2) / m
  jac <- (lambda - 1) * sum(log(z[(d + p + 1):length(z)]))
  -m / 2 * (log(2 * pi * s2) + 1) + jac
}

perfil_lambda <- function(z, lambdas = seq(-1, 2, by = 0.005), d = 1, constante = TRUE, p = 0) {
  ll <- sapply(lambdas, function(l) loglik_boxcox(z, l, d, constante, p))
  imax <- which.max(ll)
  corte <- ll[imax] - qchisq(0.95, 1) / 2
  dentro <- lambdas[ll >= corte]
  list(
    tabla = data.frame(lambda = lambdas, loglik = ll),
    lambda_hat = lambdas[imax], loglik_max = ll[imax],
    ic = range(dentro), corte = corte,
    d = d, constante = constante, p = p
  )
}

# chequeo contra arima() + jacobiano (p = 0)
verificar_perfil <- function(z, lambdas, d = 1, constante = TRUE) {
  t(sapply(lambdas, function(l) {
    w <- diff(boxcox_tr(z, l), differences = d)
    a <- arima(w, order = c(0, 0, 0), include.mean = constante, method = "ML")
    jac <- (l - 1) * sum(log(z[(d + 1):length(z)]))
    propia <- loglik_boxcox(z, l, d, constante, 0)
    c(lambda = l, propia = propia, arima_mas_jac = a$loglik + jac,
      diferencia = propia - (a$loglik + jac))
  }))
}
