# ACF, PACF y EACF muestrales

acf_pacf_tabla <- function(w, m) {
  n <- length(w)
  r <- acf(w, lag.max = m, plot = FALSE)$acf[-1]
  phi <- pacf(w, lag.max = m, plot = FALSE)$acf[, 1, 1]
  # Bartlett
  bart <- 2 * sqrt((1 + 2 * c(0, cumsum(r^2))[seq_len(m)]) / n)
  data.frame(k = seq_len(m), acf = r, banda_bartlett = bart,
             pacf = phi, banda_ruido = 2 / sqrt(n))
}

graficar_acf_pacf <- function(w, m, titulo, archivo = NULL) {
  tab <- acf_pacf_tabla(w, m)
  if (!is.null(archivo)) png(archivo, width = 1600, height = 650, res = 150)
  op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 3, 1))
  lim <- range(c(-1, 1) * max(abs(c(tab$acf, tab$pacf, tab$banda_bartlett))) * 1.1)
  plot(tab$k, tab$acf, type = "h", lwd = 2, ylim = lim, xlab = "Rezago k",
       ylab = expression(r[k]), main = paste("ACF", titulo))
  abline(h = 0)
  lines(tab$k, tab$banda_bartlett, lty = 2, col = "firebrick")
  lines(tab$k, -tab$banda_bartlett, lty = 2, col = "firebrick")
  abline(h = c(-1, 1) * tab$banda_ruido[1], lty = 3, col = "grey40")
  plot(tab$k, tab$pacf, type = "h", lwd = 2, ylim = lim, xlab = "Rezago k",
       ylab = expression(hat(phi)[kk]), main = paste("PACF", titulo))
  abline(h = 0)
  abline(h = c(-1, 1) * tab$banda_ruido[1], lty = 2, col = "firebrick")
  par(op)
  if (!is.null(archivo)) dev.off()
  invisible(tab)
}

# EACF (Tsay y Tiao, 1984) con la recursion de las regresiones iteradas
ar_mco <- function(z, k) {
  n <- length(z)
  X <- sapply(seq_len(k), function(i) z[(k + 1 - i):(n - i)])
  y <- z[(k + 1):n]
  qr.coef(qr(X), y)
}

filtrar_ar <- function(z, phi) {
  k <- length(phi)
  n <- length(z)
  out <- z[(k + 1):n]
  for (i in seq_len(k)) out <- out - phi[i] * z[(k + 1 - i):(n - i)]
  out
}

autocor <- function(x, j) {
  x <- x - mean(x)
  sum(x[(j + 1):length(x)] * x[1:(length(x) - j)]) / sum(x^2)
}

eacf_propia <- function(w, ar.max = 7, ma.max = 13) {
  z <- w - mean(w)
  n <- length(z)
  kmax_total <- ar.max + ma.max + 1
  coef <- lapply(seq_len(kmax_total), function(k) ar_mco(z, k))
  valores <- matrix(NA_real_, ar.max + 1, ma.max + 1,
                    dimnames = list(AR = 0:ar.max, MA = 0:ma.max))
  for (j in 0:ma.max) {
    nuevos <- vector("list", length(coef) - 1)
    for (k in seq_len(length(coef) - 1)) {
      a <- coef[[k]]
      b <- coef[[k + 1]]
      a_rez <- c(-1, a)
      nuevos[[k]] <- (b - a_rez * b[k + 1] / a[k])[seq_len(k)]
    }
    coef <- nuevos
    valores[1, j + 1] <- autocor(z, j + 1)
    for (k in seq_len(ar.max)) valores[k + 1, j + 1] <- autocor(filtrar_ar(z, coef[[k]]), j + 1)
  }
  umbral <- outer(0:ar.max, 0:ma.max, function(k, j) 2 / sqrt(n - k - j - 1))
  simbolos <- ifelse(abs(valores) > umbral, "x", "o")
  dimnames(simbolos) <- dimnames(valores)
  list(valores = valores, simbolos = simbolos)
}

imprimir_eacf <- function(e) {
  s <- e$simbolos
  cat("AR/MA ", paste(formatC(colnames(s), width = 2), collapse = " "), "\n")
  for (i in seq_len(nrow(s))) {
    cat(formatC(rownames(s)[i], width = 5), " ", paste(formatC(s[i, ], width = 2), collapse = " "), "\n")
  }
}

verificar_eacf <- function(w, e) {
  t <- utils::capture.output(ref <- TSA::eacf(w, ar.max = nrow(e$valores) - 1,
                                              ma.max = ncol(e$valores) - 1))
  list(max_dif_valores = max(abs(ref$eacf - e$valores)),
       simbolos_iguales = all(ref$symbol == e$simbolos))
}
