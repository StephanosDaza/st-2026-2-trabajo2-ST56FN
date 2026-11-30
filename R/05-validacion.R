raices_modelo <- function(m) {
  est <- m$modelo$coef
  phi <- est[grepl("^ar", names(est))]
  th_R <- est[grepl("^ma", names(est))]
  r_ar <- if (length(phi)) polyroot(c(1, -phi)) else complex(0)
  r_ma <- if (length(th_R)) polyroot(c(1, th_R)) else complex(0)
  arma <- function(r, parte) {
    if (!length(r)) return(NULL)
    data.frame(polinomio = parte, real = Re(r), imaginaria = Im(r), modulo = Mod(r))
  }
  rbind(arma(r_ar, "phi(B)"), arma(r_ma, "theta(B)"))
}

prueba_ultimo_coef <- function(m) {
  tab <- m$coeficientes
  p <- m$orden[1]; q <- m$orden[3]
  N <- sum(!is.na(m$residuos)) - m$orden[2]
  gl <- N - nrow(tab)
  ult <- c(if (p > 0) paste0("ar", p), if (q > 0) paste0("ma", q))
  out <- tab[tab$parametro %in% ult, c("parametro", "est_curso", "ee", "t")]
  out$gl <- gl
  out$critico <- qt(0.975, gl)
  out$p <- 2 * pt(-abs(out$t), gl)
  out
}

correlacion_estimadores <- function(m) cov2cor(m$vcov)


ljung_box <- function(a, m, fitdf) {
  a <- a[!is.na(a)]
  n <- length(a)
  a <- a - mean(a)
  r <- sapply(seq_len(m), function(k) sum(a[(k + 1):n] * a[1:(n - k)]) / sum(a^2))
  Q <- n * (n + 2) * sum(r^2 / (n - seq_len(m)))
  gl <- m - fitdf
  list(Q = Q, m = m, gl = gl, critico = qchisq(0.95, gl), p = pchisq(Q, gl, lower.tail = FALSE), n = n)
}

verificar_ljung_box <- function(a, m, fitdf) {
  pr <- ljung_box(a, m, fitdf)
  ref <- Box.test(a, lag = m, type = "Ljung-Box", fitdf = fitdf)
  c(Q_propio = pr$Q, Q_Box.test = unname(ref$statistic), p_propio = pr$p,
    p_Box.test = ref$p.value, gl_propio = pr$gl, gl_Box.test = unname(ref$parameter))
}

jarque_bera <- function(a) {
  a <- a[!is.na(a)]
  n <- length(a)
  e <- a - mean(a)
  s2 <- mean(e^2)
  S <- mean(e^3) / s2^1.5
  K <- mean(e^4) / s2^2
  JB <- n / 6 * (S^2 + (K - 3)^2 / 4)
  list(n = n, asimetria = S, curtosis = K, JB = JB, critico = qchisq(0.95, 2),
       p = pchisq(JB, 2, lower.tail = FALSE))
}


sobreajuste <- function(z, m) {
  o <- m$orden
  extra <- list(c(o[1] + 1, o[2], o[3]), c(o[1], o[2], o[3] + 1))
  nuevo <- c(paste0("ar", o[1] + 1), paste0("ma", o[3] + 1))
  do.call(rbind, lapply(1:2, function(i) {
    mm <- ajustar_modelo(z, extra[[i]], m$lambda, m$constante, m$tendencia)
    fila <- mm$coeficientes[mm$coeficientes$parametro == nuevo[i], ]
    data.frame(modelo = sprintf("ARIMA(%d,%d,%d)", extra[[i]][1], extra[[i]][2], extra[[i]][3]),
               coef_nuevo = nuevo[i], est_curso = fila$est_curso, ee = fila$ee, t = fila$t,
               p = fila$p, sigma2 = mm$sigma2, loglik = mm$loglik)
  }))
}
