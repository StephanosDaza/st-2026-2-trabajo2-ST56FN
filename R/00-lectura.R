# Lectura

leer_serie <- function(ruta) {
  d <- read.csv(ruta, stringsAsFactors = FALSE)
  if (!all(c("fecha", "valor") %in% names(d))) stop("el archivo debe traer las columnas fecha y valor")
  d$fecha <- as.Date(d$fecha)
  d
}

ficha_serie <- function(d, nombre, unidad, frecuencia) {
  pasos <- as.numeric(diff(d$fecha))
  regular <- if (frecuencia == "semanal") all(pasos == 7) else all(pasos >= 28 & pasos <= 31)
  data.frame(
    nombre = nombre, unidad = unidad, frecuencia = frecuencia,
    inicio = format(min(d$fecha)), fin = format(max(d$fecha)),
    T = nrow(d), minimo = min(d$valor), maximo = max(d$valor),
    media = mean(d$valor), faltantes = sum(is.na(d$valor)),
    fechas_regulares = regular
  )
}
