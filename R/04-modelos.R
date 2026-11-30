
regresor_constante <- function(T, d) {
  
  matrix((seq_len(T))^d / factorial(d), ncol = 1, dimnames = list(NULL, "constante"))
}

ajustar_modelo <- function(z, orden, lambda, constante, tendencia = FALSE, metodo = "ML",
                           n.cond = NULL) {
  g <- boxcox_tr(z, lambda)
  T <- length(g)
  p <- orden[1]; d <- orden[2]; q <- orden[3]
  args <- list(x = g, method = metodo)
  if (!is.null(n.cond) && metodo == "CSS") args$n.cond <- n.cond
  if (tendencia) {
    args$order <- c(p, 0, q)
    args$xreg <- matrix(seq_len(T), ncol = 1, dimnames = list(NULL, "t"))
    args$include.mean <- TRUE
  } else if (d == 0) {
    args$order <- orden
    args$include.mean <- constante
  } else {
    args$order <- orden
    if (constante) args$xreg <- regresor_constante(T, d)
  }
  fit <- do.call(arima, args)

  est <- fit$coef
  V <- fit$var.coef
  ee <- sqrt(diag(V))
  curso <- est
  es_ma <- grepl("^ma", names(est))
  curso[es_ma] <- -est[es_ma]
  gl <- sum(!is.na(fit$residuals)) - length(est)
  tab <- data.frame(
    parametro = names(est), est_R = unname(est), est_curso = unname(curso), ee = unname(ee),
    li = unname(curso - qnorm(0.975) * ee), ls = unname(curso + qnorm(0.975) * ee),
    t = unname(curso / ee), p = unname(2 * pnorm(-abs(curso / ee))),
    row.names = NULL
  )

  phi <- est[grepl("^ar", names(est))]
  theta0 <- NULL
  if (constante && !tendencia) {
    mu_nombre <- if (d == 0) "intercept" else "constante"
    mu <- est[mu_nombre]
    
    grad <- setNames(rep(0, length(est)), names(est))
    grad[mu_nombre] <- 1 - sum(phi)
    grad[names(phi)] <- -mu
    theta0 <- c(media = unname(mu), theta0 = unname(mu * (1 - sum(phi))),
                ee = sqrt(drop(t(grad) %*% V %*% grad)))
  }

  list(
    modelo = fit, coeficientes = tab, sigma2 = fit$sigma2, vcov = V,
    residuos = as.numeric(fit$residuals), loglik = fit$loglik,
    orden = orden, lambda = lambda, constante = constante, tendencia = tendencia,
    metodo = metodo, theta0 = theta0, g = g
  )
}


criterios <- function(z, ordenes, lambda, constante) {
  pmax <- max(sapply(ordenes, `[`, 1))
  d <- ordenes[[1]][2]
  if (any(sapply(ordenes, `[`, 2) != d)) stop("todos los candidatos deben tener la misma d")
  filas <- lapply(ordenes, function(o) {
    m <- ajustar_modelo(z, o, lambda, constante, metodo = "CSS", n.cond = pmax)
    a <- m$residuos
    t0 <- d + pmax + 1
    e <- a[t0:length(a)]
    N <- length(e)
    S <- sum(e^2)
    M <- o[1] + o[3] + as.integer(constante)
    s2 <- S / N
    data.frame(modelo = sprintf("ARIMA(%d,%d,%d)", o[1], o[2], o[3]), M = M, t0 = t0, N = N,
               S = S, sigma2 = s2, AIC = N * log(s2) + 2 * M, SBC = N * log(s2) + M * log(N))
  })
  out <- do.call(rbind, filas)
  out$dAIC <- out$AIC - min(out$AIC)
  out$dSBC <- out$SBC - min(out$SBC)
  out
}


suma_cuadrados <- function(par, w, p, q, media) {
  phi <- if (p > 0) par[1:p] else numeric(0)
  th <- if (q > 0) par[p + 1:q] else numeric(0)
  mu <- if (media) par[p + q + 1] else 0
  x <- w - mu
  n <- length(x)
  a <- numeric(n)
  for (t in (p + 1):n) {
    ar <- if (p > 0) sum(phi * x[t - seq_len(p)]) else 0
    ma <- 0
    if (q > 0) {
      j <- seq_len(q)
      j <- j[t - j >= 1]
      ma <- sum(th[j] * a[t - j])
    }
    a[t] <- x[t] - ar - ma
  }
  sum(a[(p + 1):n]^2)
}

mcc_propio <- function(w, p, q, media = TRUE) {
  ini <- c(rep(0, p + q), if (media) mean(w))
  objetivo <- function(par) suma_cuadrados(par, w, p, q, media)
  op <- optim(ini, objetivo, method = "BFGS", control = list(reltol = 1e-12, maxit = 1000))
  nombres <- c(if (p > 0) paste0("ar", 1:p), if (q > 0) paste0("ma", 1:q), if (media) "intercept")
  n_ef <- length(w) - p
  list(coef = setNames(op$par, nombres), S = op$value, sigma2 = op$value / n_ef,
       convergencia = op$convergence)
}

verificar_mcc <- function(w, p, q, media = TRUE) {
  propio <- mcc_propio(w, p, q, media)
  ref <- arima(w, order = c(p, 0, q), include.mean = media, method = "CSS")
  data.frame(parametro = names(propio$coef), propio = unname(propio$coef),
             arima_CSS = unname(ref$coef[names(propio$coef)]),
             diferencia = unname(propio$coef - ref$coef[names(propio$coef)]))
}
