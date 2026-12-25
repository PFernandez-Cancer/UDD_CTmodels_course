# Funciones auxiliares del curso ----
# Se cargan con source("R/functions.R") al principio de R/02_modelos_clase.R.
# Solo resumen o dibujan resultados de un ajuste ya hecho. La especificación,
# el ajuste y la comprobación de los modelos se hacen con funciones de ctsem.

## Tabla de matrices: estimación e intervalo del 95 % ----
# Resume summary(fit)$parmatrices. matrices: nombres como aparecen allí
# (DRIFT, DIFFUSIONcov, dtDRIFT, asymDIFFUSIONcov, MANIFESTcov, TDPREDEFFECT...)
# from: la variable de la columna (la que envía la flecha);
# to: la de la fila (la que la recibe). En las covarianzas y correlaciones,
# from y to son solo el par de variables. En los vectores (CINT, asymCINT,
# MANIFESTMEANS, T0MEANS), from es "intercepto".
tabla_matrices <- function(fit, matrices) {
  pm <- summary(fit)$parmatrices
  pm <- pm[pm$matrix %in% matrices, ]
  simetrica <- grepl("cov$|cor$", pm$matrix)
  pm <- pm[!simetrica | pm$row >= pm$col, ]            # sin duplicados
  pm <- pm[!(grepl("cor$", pm$matrix) & pm$row == pm$col), ]

  # Nombres de las filas y las columnas de cada matriz
  lat <- fit$model$latentNames
  man <- fit$model$manifestNames
  nombres_fila <- function(m) if (grepl("^MANIFEST|^LAMBDA", m)) man else lat
  nombres_col <- function(m) {
    if (m == "TDPREDEFFECT") fit$model$TDpredNames
    else if (grepl("^MANIFEST(cov|cor)", m)) man
    else if (m %in% c("CINT", "asymCINT", "MANIFESTMEANS", "T0MEANS")) "intercepto"
    else lat
  }
  from <- mapply(function(m, c) nombres_col(m)[c], pm$matrix, pm$col)
  to   <- mapply(function(m, r) nombres_fila(m)[r], pm$matrix, pm$row)

  data.frame(matriz = pm$matrix, from = unname(from), to = unname(to),
             estimacion = round(pm[["50%"]], 3),
             li_95 = round(pm[["2.5%"]], 3), ls_95 = round(pm[["97.5%"]], 3),
             row.names = NULL)
}

## Tabla de efectos aleatorios: DT entre personas y correlaciones ----
# Resume summary(fit)$popsd (matriz "DT") y summary(fit)$rawpopcorr (matriz
# "correlacion"), con el mismo formato que tabla_matrices(). from y to son los
# parámetros que varían entre personas (en la DT, el mismo en las dos columnas).
tabla_aleatorios <- function(fit) {
  s <- summary(fit)
  fila <- function(x, matriz, from, to) {
    data.frame(matriz = rep(matriz, length(to)), from = from, to = to,
               estimacion = round(x[, "50%"], 3),
               li_95 = round(x[, "2.5%"], 3), ls_95 = round(x[, "97.5%"], 3),
               row.names = NULL)
  }
  out <- NULL
  if (NROW(s$popsd) > 0) {
    out <- fila(s$popsd, "DT", rownames(s$popsd), rownames(s$popsd))
  }
  if (NROW(s$rawpopcorr) > 0) {                        # hace falta más de un efecto
    par <- rownames(s$rawpopcorr)                      # "fila__columna"
    out <- rbind(out, fila(s$rawpopcorr, "correlacion",
                           sub("^.*__", "", par), sub("__.*$", "", par)))
  }
  out
}

## Comparar varios modelos ----
# fits: lista con los modelos, tantos como se quiera; cada uno es una columna.
#   Con nombres, list(modelo1 = fit1, modelo2 = fit2), son los de las columnas;
#   sin nombres, list(fit1, fit2), se usan los de los objetos.
# matriz: nombres como en tabla_matrices(), o "RANDOMEFFECTS" para las DT de los
#   efectos aleatorios y sus correlaciones.
# Si un modelo no tiene un parámetro, su celda es NA.
comparar <- function(fits, matriz) {
  if (is.null(names(fits))) {
    objetos <- as.character(substitute(fits))[-1]
    names(fits) <- if (length(objetos) == length(fits)) objetos else
      paste0("modelo", seq_along(fits))
  }
  vacia <- data.frame(matriz = character(), from = character(), to = character(),
                      estimacion = numeric(), li_95 = numeric(), ls_95 = numeric())
  tablas <- lapply(fits, function(fit) {
    partes <- list(tabla_matrices(fit, setdiff(matriz, "RANDOMEFFECTS")),
                   if ("RANDOMEFFECTS" %in% matriz) tabla_aleatorios(fit))
    do.call(rbind, c(list(vacia), Filter(function(p) NROW(p) > 0, partes)))
  })
  clave <- function(d) paste(d$matriz, d$from, d$to)
  out <- unique(do.call(rbind, lapply(unname(tablas), function(d) d[, c("matriz", "from", "to")])))
  if (NROW(out) == 0) stop("Ningún modelo tiene: ", paste(matriz, collapse = ", "))
  out <- out[order(match(out$matriz, unique(out$matriz))), ]
  for (m in names(tablas)) {
    out[[m]] <- tablas[[m]]$estimacion[match(clave(out), clave(tablas[[m]]))]
  }
  rownames(out) <- NULL
  out
}

## Efectos a lo largo del tiempo, a partir de las muestras de ctExtract() ----
# ctDiscretePars() calcula e^(DRIFT · t) con los predictores que varían en el
# tiempo a 0. Para ver la dinámica con post = 1 (modelo 7) o la respuesta a un
# predictor, se hace la misma cuenta con las muestras de los parámetros, como
# en vignette("interventions") de ctsem.

# DRIFT de cada muestra con post = 0 o 1: pop_DRIFT + taller · post.
# Los cambios del taller no tienen transformación, así que se suman tal cual.
drift_muestras <- function(fit, post = 0) {
  e <- ctExtract(fit)
  A <- e$pop_DRIFT                                     # muestras x 2 x 2
  if (post == 0) return(A)
  pars <- fit$model$pars
  nombres <- pars$param[pars$matrix == "PARS"]         # orden de las filas de PARS
  taller <- e$pop_PARS[, match(c("taller_eta1", "taller_eta1_eta2",
                                 "taller_eta2_eta1", "taller_eta2"), nombres), 1]
  A[, 1, 1] <- A[, 1, 1] + taller[, 1] * post
  A[, 1, 2] <- A[, 1, 2] + taller[, 2] * post
  A[, 2, 1] <- A[, 2, 1] + taller[, 3] * post
  A[, 2, 2] <- A[, 2, 2] + taller[, 4] * post
  A
}

# e^(DRIFT · t) de cada muestra y cada intervalo: muestras x intervalos x 2 x 2
expm_muestras <- function(A, intervalos) {
  out <- array(NA_real_, c(dim(A)[1], length(intervalos), 2, 2))
  for (i in seq_len(dim(A)[1]))
    for (k in seq_along(intervalos))
      out[i, k, , ] <- expm::expm(A[i, , ] * intervalos[k])
  out
}

# Mediana e intervalo del 95 % de cada columna
resumir <- function(x) t(apply(x, 2, function(v)
  c(estimacion = median(v), li_95 = unname(quantile(v, 0.025)),
    ls_95 = unname(quantile(v, 0.975)))))

# Efectos de un intervalo t (e^(DRIFT · t)), con post = 0 y post = 1
efectos_taller <- function(fit, intervalos = seq(0, 7, by = 0.1),
                           post = c("antes del taller" = 0, "después del taller" = 1)) {
  # Mismo orden que la matriz DRIFT: fila = proceso que recibe el efecto
  efectos <- c("eta1 -> eta1", "eta2 -> eta1", "eta1 -> eta2", "eta2 -> eta2")
  celdas <- list(c(1, 1), c(1, 2), c(2, 1), c(2, 2))
  out <- do.call(rbind, lapply(names(post), function(cond) {
    E <- expm_muestras(drift_muestras(fit, post[[cond]]), intervalos)
    do.call(rbind, lapply(1:4, function(j) {
      rc <- celdas[[j]]
      data.frame(condicion = cond, efecto = efectos[j], intervalo = intervalos,
                 resumir(E[, , rc[1], rc[2]]))
    }))
  }))
  out$efecto <- factor(out$efecto, levels = efectos)
  out
}

# Respuesta de los dos procesos a una unidad de un predictor: e^(DRIFT · t) · M,
# con M la columna del predictor en TDPREDEFFECT
respuesta_impulso <- function(fit, predictor, intervalos = seq(0, 7, by = 0.1),
                              post = c(" " = 0)) {
  e <- ctExtract(fit)
  M <- e$pop_TDPREDEFFECT[, , match(predictor, fit$model$TDpredNames)]  # muestras x 2
  do.call(rbind, lapply(names(post), function(cond) {
    E <- expm_muestras(drift_muestras(fit, post[[cond]]), intervalos)
    do.call(rbind, lapply(1:2, function(r) {
      resp <- E[, , r, 1] * M[, 1] + E[, , r, 2] * M[, 2]   # muestras x intervalos
      data.frame(condicion = cond, predictor = predictor,
                 proceso = c("eta1", "eta2")[r], intervalo = intervalos,
                 resumir(resp))
    }))
  }))
}

# Varianza nueva que entra en un intervalo t (equivalente discreto de DIFFUSION):
#   Q(t) = Q∞ − e^(DRIFT · t) Q∞ e^(DRIFT' · t),  con Q∞ = asymDIFFUSIONcov
# Va de 0 (t = 0) a Q∞ (intervalos largos). Con los predictores a 0.
difusion_intervalo <- function(fit, intervalos = seq(0, 7, by = 0.1)) {
  e <- ctExtract(fit)
  Qinf <- e$pop_asymDIFFUSIONcov                       # muestras x 2 x 2
  E <- expm_muestras(e$pop_DRIFT, intervalos)          # muestras x intervalos x 2 x 2
  Q <- E
  for (i in seq_len(dim(E)[1]))
    for (k in seq_along(intervalos))
      Q[i, k, , ] <- Qinf[i, , ] - E[i, k, , ] %*% Qinf[i, , ] %*% t(E[i, k, , ])
  celdas <- list("varianza eta1" = c(1, 1), "covarianza eta1, eta2" = c(2, 1),
                 "varianza eta2" = c(2, 2))
  out <- do.call(rbind, lapply(names(celdas), function(n) {
    rc <- celdas[[n]]
    data.frame(condicion = " ", elemento = n, intervalo = intervalos,
               resumir(Q[, , rc[1], rc[2]]))
  }))
  out$elemento <- factor(out$elemento, levels = names(celdas))
  out
}

## Gráfico de efectos con su intervalo del 95 % ----
grafico_efectos <- function(df, faceta, titulo, ylab = "Efecto",
                            xlab = "Intervalo (días)") {
  una_condicion <- length(unique(df$condicion)) == 1
  df$condicion <- factor(df$condicion, levels = unique(df$condicion))  # orden dado
  ggplot(df, aes(intervalo, estimacion, colour = condicion, fill = condicion)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_ribbon(aes(ymin = li_95, ymax = ls_95), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.8) +
    facet_wrap(as.formula(paste("~", faceta))) +
    labs(title = titulo, x = xlab, y = ylab, colour = NULL, fill = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = if (una_condicion) "none" else "top")
}

## Reparto de la varianza de cada variable ----
# Divide la varianza de cada variable observada, según el modelo, en:
#   Entre personas:   varianza del nivel habitual (MANIFESTMEANS aleatorio, popsd^2)
#   Proceso dinámico: varianza a largo plazo del proceso (LAMBDA y asymDIFFUSIONcov)
#   Error de medida:  MANIFESTcov
# Sirve para tiempo discreto y continuo. Usa las medianas. No incluye la varianza
# que añaden los predictores (TDpred y TIpred): con ellos, las proporciones son
# de la varianza que los predictores no explican.
tabla_varianza <- function(fit) {
  s <- summary(fit)
  pars <- fit$model$pars
  man <- fit$model$manifestNames
  aleatorio <- pars$indvarying %in% TRUE
  otros <- setdiff(pars$matrix[aleatorio], c("MANIFESTMEANS", "T0MEANS"))
  if (length(otros) > 0)
    stop("tabla_varianza() solo admite efectos aleatorios en MANIFESTMEANS; ",
         "este modelo los tiene también en: ", paste(otros, collapse = ", "))

  matriz <- function(nombre) {
    pm <- s$parmatrices[s$parmatrices$matrix == nombre, ]
    m <- matrix(0, max(pm$row), max(pm$col))
    m[cbind(pm$row, pm$col)] <- pm[["50%"]]
    m
  }
  L <- matriz("LAMBDA")
  entre <- rep(0, length(man))
  mm <- pars[aleatorio & pars$matrix == "MANIFESTMEANS", ]
  entre[mm$row] <- s$popsd[mm$param, "50%"]^2

  partes <- c("Entre personas", "Proceso dinámico", "Error de medida")
  out <- data.frame(
    variable = factor(rep(man, times = 3), levels = man),
    parte = factor(rep(partes, each = length(man)), levels = partes),
    varianza = c(entre, diag(L %*% matriz("asymDIFFUSIONcov") %*% t(L)),
                 diag(matriz("MANIFESTcov"))))
  out$proporcion <- out$varianza / ave(out$varianza, out$variable, FUN = sum)
  out
}

# Gráfico de barras de tabla_varianza(). entre: nombre de la parte entre
# personas en la leyenda (p. ej., "Entre parejas"). nombres: cómo llamar a las
# variables, en el orden de manifestNames.
grafico_varianza <- function(fit, titulo = NULL, entre = "Entre personas",
                             nombres = fit$model$manifestNames) {
  d <- tabla_varianza(fit)
  levels(d$variable) <- nombres
  levels(d$parte)[1] <- entre
  d <- d[order(d$variable, d$parte), ]
  d$centro <- ave(d$proporcion, d$variable, FUN = cumsum) - d$proporcion / 2
  d$etiqueta <- sub(".", ",", sprintf("%.2f", d$proporcion), fixed = TRUE)
  colores <- setNames(c("#8A8A8A", "#3B5BA5", "#C0392B"), levels(d$parte))
  # Las partes pequeñas llevan el número encima de la barra; las nulas, ninguno
  dentro <- d[d$proporcion >= 0.07, ]
  encima <- d[d$proporcion < 0.07 & d$proporcion >= 0.005, ]

  ggplot(d, aes(proporcion, variable)) +
    geom_col(aes(fill = parte), width = 0.6,
             position = position_stack(reverse = TRUE)) +
    geom_text(data = dentro, aes(x = centro, label = etiqueta),
              colour = "white", size = 5) +
    geom_text(data = encima, aes(x = centro, label = etiqueta),
              colour = colores[as.character(encima$parte)], vjust = -3.2, size = 4.5) +
    scale_fill_manual(values = colores, drop = FALSE) +
    scale_x_continuous(labels = function(x) sub(".", ",", x, fixed = TRUE),
                       expand = expansion(c(0, 0.03))) +
    scale_y_discrete(limits = rev(levels(d$variable))) +
    labs(title = titulo, x = "Proporción de la varianza", y = NULL, fill = NULL) +
    theme_classic(base_size = 14) +
    theme(legend.position = "top")
}

# Varios modelos en un solo gráfico: una barra por variable y modelo.
# fits: lista con nombres, p. ej. list("modelo 1" = fit1, "modelo 2" = fit2).
# nombres: cómo llamar a las variables, en el orden de manifestNames.
grafico_varianza_modelos <- function(fits, nombres = fits[[1]]$model$manifestNames) {
  d <- do.call(rbind, lapply(names(fits), function(m)
    data.frame(modelo = m, tabla_varianza(fits[[m]]))))
  d$barra <- paste(nombres[as.integer(d$variable)], "·", d$modelo)
  orden <- unique(d$barra[order(d$variable)])
  ggplot(d, aes(proporcion, barra, fill = parte)) +
    geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = ifelse(proporcion > 0.07,
                                 sub(".", ",", sprintf("%.2f", proporcion), fixed = TRUE), "")),
              position = position_stack(vjust = 0.5, reverse = TRUE),
              colour = "white", size = 5) +
    scale_fill_manual(values = c("Entre personas" = "#8A8A8A",
                                 "Proceso dinámico" = "#3B5BA5",
                                 "Error de medida" = "#C0392B")) +
    scale_x_continuous(labels = function(x) sub(".", ",", x, fixed = TRUE)) +
    scale_y_discrete(limits = rev(orden)) +
    labs(x = "Proporción de la varianza", y = NULL, fill = NULL) +
    theme_bw(base_size = 14) +
    theme(legend.position = "top")
}

## Efectos según el intervalo, a partir de ctDiscretePars() ----
# efectos: resultado de ctDiscretePars(fit, times = ..., standardise = TRUE).
# Muestras de cada efecto en formato largo: muestra, dt, a (proceso que recibe
# el efecto), de (proceso que lo envía) y valor. Al estandarizar, las muestras de
# un proceso que no vuelve a su nivel (autoefecto >= 0) no tienen varianza a
# largo plazo: salen NaN y se descartan.
muestras_efectos <- function(efectos) {
  e <- as.data.frame(efectos)
  e <- e[, grep("^popmean\\.", names(e))]
  validas <- complete.cases(e)
  if (any(!validas))
    message(sum(!validas), " de ", nrow(e), " muestras descartadas (NaN)")
  e <- e[validas, ]
  patron <- "^popmean\\.([0-9.]*[0-9])\\.([^.]+)\\.([^.]+)$"
  data.frame(muestra = rep(seq_len(nrow(e)), times = ncol(e)),
             dt = rep(as.numeric(sub(patron, "\\1", names(e))), each = nrow(e)),
             a  = rep(sub(patron, "\\2", names(e)), each = nrow(e)),
             de = rep(sub(patron, "\\3", names(e)), each = nrow(e)),
             valor = unlist(e, use.names = FALSE))
}

# Autorregresivos a la izquierda (donde la curva cruza la línea de 0,5 está la
# vida media) y efectos cruzados a la derecha. Línea de puntos: 1 día.
# nombres: cómo llamar a los dos procesos, p. ej. c(eta_testo = "Testosterona", ...)
grafico_intervalos <- function(efectos, nombres) {
  m <- muestras_efectos(efectos)
  d <- aggregate(valor ~ dt + a + de, data = m, FUN = quantile, c(0.5, 0.025, 0.975))
  d <- data.frame(d[, c("dt", "a", "de")], mediana = d$valor[, 1],
                  li_95 = d$valor[, 2], ls_95 = d$valor[, 3])
  p1 <- nombres[[1]]; p2 <- nombres[[2]]
  etiquetas <- c(p1, p2, paste(p1, "\u2192", tolower(p2)), paste(p2, "\u2192", tolower(p1)))
  d$efecto <- factor(ifelse(d$a == d$de, nombres[d$a],
                            paste(nombres[d$de], "\u2192", tolower(nombres[d$a]))),
                     levels = etiquetas)
  tipos <- c("Autorregresivos", "Efectos cruzados (estandarizados)")
  d$tipo <- factor(ifelse(d$a == d$de, tipos[1], tipos[2]), levels = tipos)
  colores <- setNames(c("#2A7F8E", "#7A5195", "#A87400", "#6B6B6B"), etiquetas)
  lineas <- data.frame(tipo = factor(tipos, levels = tipos), y = c(0.5, 0))
  ggplot(d, aes(dt, mediana, colour = efecto, fill = efecto)) +
    geom_hline(data = lineas, aes(yintercept = y), linetype = c("dashed", "solid"),
               colour = "grey40") +
    geom_vline(xintercept = 1, linetype = "dotted", colour = "grey40") +
    geom_ribbon(aes(ymin = li_95, ymax = ls_95), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 1.1) +
    facet_wrap(~ tipo, scales = "free_y") +
    scale_colour_manual(values = colores) +
    scale_fill_manual(values = colores) +
    labs(x = "Intervalo Δt (días)", y = "Efecto discreto", colour = NULL, fill = NULL) +
    theme_bw(base_size = 14) +
    theme(legend.position = "bottom")
}

# Resumen de la curva de cada efecto (mediana de las muestras), a partir de
# summary() de ctDiscretePars(). Un efecto por fila (de -> a) y en columnas:
#   peak: valor más alejado de 0; peaktime: intervalo en el que se alcanza;
#   halftime: intervalo en el que, tras el pico, queda la mitad (en los
#     autorregresivos, la vida media); area: área bajo la curva.
# halftime y area dependen de hasta dónde lleguen los intervalos (times).
tabla_curvas <- function(efectos) {
  s <- summary(efectos)
  parametro <- paste(s$col, "->", s$row)
  filas <- unique(parametro)
  columnas <- c("peak", "peaktime", "halftime", "area")
  valores <- sapply(columnas, function(q) {
    x <- s[s$quantity == q, ]
    round(x[["50%"]][match(filas, parametro[s$quantity == q])], 2)
  })
  data.frame(parametro = filas, valores)
}

# Un efecto cruzado negativo en varios modelos: su valor a 1 día y su pico (en
# cada muestra, el intervalo en el que el efecto es más negativo y su valor).
# efectos: lista con nombres; de: proceso que envía el efecto; a: el que lo recibe.
tabla_pico <- function(efectos, de, a) {
  do.call(rbind, lapply(names(efectos), function(modelo) {
    m <- muestras_efectos(efectos[[modelo]])
    m <- m[m$de == de & m$a == a, ]
    picos <- do.call(rbind, lapply(split(m, m$muestra), function(x) x[which.min(x$valor), ]))
    q <- rbind(quantile(m$valor[m$dt == 1], c(0.5, 0.025, 0.975)),
               quantile(picos$dt, c(0.5, 0.025, 0.975)),
               quantile(picos$valor, c(0.5, 0.025, 0.975)))
    data.frame(modelo = modelo,
               medida = c("Efecto a 1 día", "Momento del pico (días)", "Valor del pico"),
               estimacion = round(q[, 1], 2), li_95 = round(q[, 2], 2),
               ls_95 = round(q[, 3], 2))
  }))
}

## Estabilidad de los parámetros a lo largo del estudio ----
# Dibuja lo que contrasta ctScoreTest(fit, tests = "instability") al ordenar por
# tiempo. Cada fila de datos "tira" de cada parámetro hacia arriba o hacia abajo
# (su score). La curva es la suma acumulada de esos tirones: si el parámetro es
# estable, oscila alrededor de 0; si cambia durante el estudio, se dobla.
# ctScoreTest() no guarda las curvas, así que se recalculan igual que él, con
# funciones internas de ctsem 4.0.0 (:::), que podrían cambiar en otra versión.
# La media de curva^2 es el estadístico L de la tabla de ctScoreTest().
curvas_estabilidad <- function(fit) {
  est <- ctsem:::.ctFitRawEstimate(fit)
  ctsem:::.ctJuliaHoldModes(fit$model_spec, ctsem:::.ctJuliaFitModes(fit))
  pars <- ctsem:::.ctScoreParameterTable(fit)
  s <- ctsem:::.ctBackendRowScores(fit, est, diag(length(est)))   # filas x parámetros
  dia <- ctsem:::.ctAdequacyErrors(fit)$time
  validas <- apply(is.finite(s), 1, all)
  orden <- order(dia)
  orden <- orden[validas[orden]]
  s <- s[orden, , drop = FALSE]
  # Se descuenta que los parámetros se han estimado con estos mismos datos
  H <- crossprod(s)
  s_corr <- s - s * as.numeric(s %*% (ctsem:::.ctScorePinv(H)$inv %*% colSums(s)))
  probados <- which(pars$kind == "model" & !pars$matrix %in% c("T0MEANS", "T0VAR"))
  do.call(rbind, lapply(probados, function(j) {
    data.frame(parametro = pars$name[j], dia = dia[orden],
               fraccion = seq_along(orden) / length(orden),
               curva = cumsum(s_corr[, j]) / sqrt(H[j, j]))
  }))
}

# fit: el ajuste; estab: su ctScoreTest(). parametros: nombres, "todos" o, por
# defecto, los que forman el DRIFT.
# Las filas van ordenadas por tiempo; el eje indica en qué día cae cada una.
# Naranja: p ajustada < 0.05 en estab. Zona gris: donde estaría la curva el 95 %
# de las veces en cada momento si el parámetro fuera estable. Una curva estable
# puede salirse un poco: lo que decide es la prueba (el color), no la zona.
grafico_estabilidad <- function(fit, estab, parametros = NULL,
                                titulo = "¿Son estables los parámetros?") {
  d <- curvas_estabilidad(fit)
  if (is.null(parametros)) {
    pars <- fit$model$pars
    drift <- pars$param[pars$matrix == "DRIFT"]
    # Si las celdas son expresiones, ctsem las guarda como PARS[fila,1]
    en_pars <- paste0("PARS[", pars$row, ",1]")
    usado <- pars$param %in% drift | (pars$matrix == "PARS" &
      sapply(en_pars, function(x) any(grepl(x, drift, fixed = TRUE))))
    parametros <- intersect(pars$param[usado], d$parametro)
  } else if (identical(parametros, "todos")) {
    parametros <- unique(d$parametro)
  }
  faltan <- setdiff(parametros, d$parametro)
  if (length(faltan) > 0) stop("Parámetros no contrastados: ", paste(faltan, collapse = ", "))

  p <- estab$instability$parameters
  p <- p[p$ordering == "time", ]
  p_adj <- p$p_adj[match(parametros, p$parameter)]
  texto_p <- ifelse(p_adj < 0.01, "p aj. < 0,01",
                    paste("p aj. =", sub(".", ",", sprintf("%.2f", p_adj), fixed = TRUE)))
  d <- d[d$parametro %in% parametros, ]
  i <- match(d$parametro, parametros)
  d$panel <- factor(paste0(parametros, "  (", texto_p, ")")[i],
                    levels = paste0(parametros, "  (", texto_p, ")"))
  d$resultado <- factor(ifelse(p_adj[i] < 0.05, "Cambia", "Sin indicios de cambio"),
                        levels = c("Cambia", "Sin indicios de cambio"))
  d$zona <- 1.96 * sqrt(d$fraccion * (1 - d$fraccion))

  dias <- pretty(d$dia)
  dias <- dias[dias >= min(d$dia) & dias <= max(d$dia)]
  posicion <- sapply(dias, function(x) min(d$fraccion[d$dia >= x]))

  ggplot(d, aes(fraccion, curva)) +
    geom_ribbon(aes(ymin = -zona, ymax = zona), fill = "grey90") +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_line(aes(colour = resultado), linewidth = 0.7) +
    facet_wrap(~ panel) +
    scale_x_continuous(breaks = posicion, labels = dias) +
    scale_colour_manual(values = c("Cambia" = "#D9541E",
                                   "Sin indicios de cambio" = "#2A7F8E")) +
    labs(title = titulo, x = "Día del estudio",
         y = "Suma acumulada de\nlas contribuciones", colour = NULL) +
    theme_bw(base_size = 12) +
    theme(legend.position = "top", panel.grid.minor = element_blank())
}

## Modelo univariante en tiempo discreto (juego de la caja negra) ----
# Funciones para un modelo con un proceso (type = "dt") ajustado a varios
# grupos de datos, como los tres juegos de R/BlackBox_clase.R. fits: lista con
# nombre, un ajuste por juego. En tiempo discreto DRIFT es la autorregresión
# de una ronda a la siguiente y el equilibrio es CINT / (1 - DRIFT).

# Nombre del parámetro libre de una matriz (la primera celda libre)
nombre_par <- function(fit, matriz) {
  p <- fit$model$pars
  p$param[p$matrix == matriz & !is.na(p$param)][1]
}

# Mediana, 2.5 % y 97.5 % de cada parámetro poblacional
cuantiles_pars <- function(fit) {
  s <- summary(fit)
  q <- c("50%", "2.5%", "97.5%")
  m <- function(matriz) s$popmeans[nombre_par(fit, matriz), q]
  drift <- m("DRIFT")
  # Equilibrio: nivel al que tiende la persona media, con las estimaciones de
  # CINT y DRIFT. Su intervalo sale de las muestras de los parámetros
  # (ctExtract), calculando el cociente en cada una.
  e <- ctExtract(fit)
  equilibrio <- c(m("CINT")[[1]] / (1 - drift[[1]]),
                  quantile(e$pop_CINT[, 1, 1] / (1 - e$pop_DRIFT[, 1, 1]),
                           c(0.025, 0.975)))
  # DT del equilibrio entre personas: DT de CINT / (1 - DRIFT), igual
  dt_cint <- s$popsd[nombre_par(fit, "CINT"), q]
  dt_equilibrio <- c(dt_cint[[1]] / (1 - drift[[1]]),
                     quantile(e$popsd[, nombre_par(fit, "CINT")] /
                                (1 - e$pop_DRIFT[, 1, 1]), c(0.025, 0.975)))
  out <- list(T0MEANS = m("T0MEANS"),
              CINT = m("CINT"),
              "DT de CINT" = dt_cint,
              "Equilibrio (CINT / (1 - DRIFT))" = setNames(equilibrio, q),
              "DT del equilibrio (DT de CINT / (1 - DRIFT))" = setNames(dt_equilibrio, q),
              DRIFT = drift,
              # El mismo efecto en tiempo continuo (por ronda): log(DRIFT). Si el
              # intervalo del DRIFT llega a 0 o menos, el del logaritmo llega a -Inf.
              "DRIFT en tiempo continuo (log(DRIFT))" =
                setNames(log(pmax(unlist(drift), 0)), q),
              # Rondas hasta que se pierde la mitad de una desviación: log(0.5) / log(DRIFT).
              # Es una transformación del DRIFT: hereda su intervalo y su asterisco.
              "Vida media (rondas)" = setNames(log(0.5) / log(unlist(drift)), q),
              DIFFUSION = m("DIFFUSION"),
              MANIFESTVAR = m("MANIFESTVAR"))
  p <- fit$model$pars
  # Correlaciones entre los efectos aleatorios, si hay más de uno. ctsem las
  # llama "parametro1__parametro2"; aquí, con el nombre de sus matrices
  if (NROW(s$rawpopcorr) > 0) {
    pares <- strsplit(rownames(s$rawpopcorr), "__", fixed = TRUE)
    correlaciones <- lapply(seq_along(pares), function(i) s$rawpopcorr[i, q])
    names(correlaciones) <- sapply(pares, function(x)
      paste0("Correlación (", paste(rev(p$matrix[match(x, p$param)]), collapse = ", "), ")"))
    out <- append(out, correlaciones, after = match("DRIFT", names(out)) - 1)
  }
  # Efectos de los predictores que varían en el tiempo (TDPREDEFFECT), si hay
  b <- p$param[p$matrix == "TDPREDEFFECT" & !is.na(p$param)]
  c(out, lapply(setNames(b, b), function(n) s$popmeans[n, q]))
}

# Tabla: una fila por parámetro y una columna por juego. En cada celda, la
# estimación y, entre paréntesis, los percentiles 2.5 y 97.5. Asterisco: el
# intervalo del 95 % no incluye el 0 (en la vida media, el del DRIFT; en la
# DT del equilibrio, el de la DT de CINT). Sin asterisco si el intervalo no
# se puede calcular (parámetro pegado a 0). En el DRIFT en tiempo continuo, 0
# equivale a un DRIFT de 1: con asterisco, el proceso vuelve a su equilibrio.
tabla_parametros <- function(fits, decimales = 2) {
  celdas <- lapply(fits, function(fit) {
    q <- lapply(cuantiles_pars(fit), unlist)
    num <- function(x) formatC(x, format = "f", digits = decimales)
    intervalo <- sapply(q, function(v) paste0(" (", num(v[2]), ", ", num(v[3]), ")"))
    # A partir de aquí, q solo sirve para decidir el asterisco
    q[["Vida media (rondas)"]][2:3] <- q$DRIFT[2:3]   # contraste del DRIFT
    q[["DT del equilibrio (DT de CINT / (1 - DRIFT))"]][2:3] <-
      q[["DT de CINT"]][2:3]                                  # contraste de la DT de CINT
    estimacion <- sapply(q, function(v)
      paste0(num(v[1]), ifelse(!is.na(v[2]) & (v[2] > 0 | v[3] < 0), "*", "")))
    paste0(estimacion, intervalo)
  })
  data.frame(parametro = names(cuantiles_pars(fits[[1]])), celdas, check.names = FALSE,
             row.names = NULL)
}

# Trayectoria media esperada del proceso: m(1) = T0MEANS y
# m(r) = CINT + DRIFT · m(r - 1). Y su equilibrio, CINT / (1 - DRIFT).
# Si el modelo tiene predictores que varían en el tiempo, hay que dar también
# los datos con los que se ajustó: en cada ronda se suma su efecto (TDPREDEFFECT)
# por su media en esa ronda, y el equilibrio incluye su efecto medio (en las
# rondas en las que no son 0). Sin datos, los predictores valen 0.
trayectoria_media <- function(fit, datos = NULL, rondas = 1:16) {
  q <- sapply(cuantiles_pars(fit), function(v) unname(unlist(v)[1]))
  efecto <- numeric(length(rondas))                    # de los predictores, por ronda
  if (!is.null(datos)) {
    pars <- fit$model$pars
    b <- pars$param[pars$matrix == "TDPREDEFFECT"]     # en el orden de TDpredNames
    for (i in seq_along(b)) {
      media <- tapply(datos[[fit$model$TDpredNames[i]]], datos$ronda, mean)
      efecto <- efecto + q[[b[i]]] * as.numeric(media[as.character(rondas)])
    }
  }
  m <- numeric(length(rondas))
  m[1] <- q[["T0MEANS"]] + efecto[1]
  for (r in seq_along(rondas)[-1])
    m[r] <- q[["CINT"]] + q[["DRIFT"]] * m[r - 1] + efecto[r]
  efecto_medio <- if (any(efecto != 0)) mean(efecto[efecto != 0]) else 0
  data.frame(ronda = rondas, esperada = m,
             equilibrio = (q[["CINT"]] + efecto_medio) / (1 - q[["DRIFT"]]))
}

# Predicciones de Kalman (ctPredict) sobre lo observado, una persona por panel.
# Gris: lo observado. Color: lo que el modelo predice para cada ronda a partir
# de las rondas (o días) anteriores de esa persona (yprior), ya recortado a los
# límites si la medida es censurada.
# personas: los id de las que se quieren dibujar. variable: cuál, si hay varias.
grafico_kalman <- function(fit, personas, color = "#3B5BA5", titulo = NULL,
                           variable = fit$model$manifestNames[1],
                           xlab = "Ronda", ylab = "Monedas") {
  k <- as.data.frame(ctPredict(fit, subjects = personas, timestep = "asdata"))
  k <- k[k$Row %in% variable, ]
  observado <- k[k$Element == "y" & !is.na(k$value), ]
  predicho <- k[k$Element == "yprior", ]
  ggplot(observado, aes(Time, value)) +
    geom_line(colour = "grey70") + geom_point(colour = "grey60", size = 1) +
    geom_line(data = predicho, colour = color, linewidth = 1) +
    facet_wrap(~ Subject) +
    labs(title = titulo, x = xlab, y = ylab) +
    theme_bw(base_size = 12) +
    theme(strip.text = element_blank(), panel.grid.minor = element_blank())
}

# Reparto de la varianza de las observaciones, una vez estable el proceso:
#   entre personas: varianza del equilibrio de cada persona, (DT de CINT / (1 - DRIFT))^2
#   proceso dinámico: varianza de las desviaciones que se arrastran, DIFFUSION^2 / (1 - DRIFT^2)
#   error de medida: MANIFESTVAR^2
# DIFFUSION, MANIFESTVAR y la DT de CINT están en desviaciones típicas.
# Con la medida censurada, es el reparto de la respuesta antes de recortarla.
descomponer_varianza <- function(fit) {
  q <- sapply(cuantiles_pars(fit), function(v) unname(unlist(v)[1]))
  v <- c("Entre personas" = (q[["DT de CINT"]] / (1 - q[["DRIFT"]]))^2,
         "Proceso dinámico" = q[["DIFFUSION"]]^2 / (1 - q[["DRIFT"]]^2),
         "Error de medida" = q[["MANIFESTVAR"]]^2)
  v / sum(v)
}

# Reparto de la varianza en cada juego, listo para grafico_reparto()
reparto_varianza <- function(fits) {
  reparto <- do.call(rbind, lapply(seq_along(fits), function(j) {
    v <- descomponer_varianza(fits[[j]])
    data.frame(juego = j, fuente = names(v), proporcion = unname(v))
  }))
  reparto$juego_f <- factor(reparto$juego, 3:1,
    labels = paste("Juego", 3:1, c("(influencia baja)", "(influencia baja)",
                                   "(influencia alta)")))
  reparto$fuente <- factor(reparto$fuente,
    levels = c("Entre personas", "Error de medida", "Proceso dinámico"))
  reparto
}

# Barras apiladas: proporción de la varianza de cada fuente en cada juego
grafico_reparto <- function(reparto, titulo = NULL) {
  ggplot(reparto, aes(proporcion, juego_f, fill = fuente)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = ifelse(proporcion > 0.04,
                                 format(round(proporcion, 2), nsmall = 2,
                                        decimal.mark = ","), "")),
              position = position_stack(vjust = 0.5), colour = "white", size = 5) +
    scale_fill_manual(values = c("Entre personas" = "grey60",
                                 "Error de medida" = "#C0392B",
                                 "Proceso dinámico" = "#3B5BA5"),
                      breaks = c("Entre personas", "Error de medida",
                                 "Proceso dinámico")) +
    scale_x_continuous(labels = function(x) format(x, nsmall = 2, decimal.mark = ","),
                       expand = c(0, 0)) +
    labs(x = "Proporción de la varianza", y = NULL, fill = NULL, title = titulo) +
    theme_classic(base_size = 12) +
    theme(legend.position = "top", plot.margin = margin(5, 15, 5, 5))
}

# Respuesta al impulso en tiempo discreto: cuánto cambia la aportación esperada
# k rondas después de que un predictor valga `valor` (el resto, a 0):
#   b · valor · DRIFT^k
# Con la mediana y el intervalo del 95 % de las muestras (ctExtract).
impulso_dt <- function(fits, b, valor = 10, rondas = 0:10) {
  do.call(rbind, lapply(seq_along(fits), function(j) {
    e <- ctExtract(fits[[j]])
    efecto <- sapply(rondas, function(k)
      e$popmeans[, b] * valor * e$pop_DRIFT[, 1, 1]^k)   # muestras x rondas
    q <- apply(efecto, 2, quantile, c(0.5, 0.025, 0.975))
    data.frame(juego = j, ronda = rondas, estimacion = q[1, ],
               li_95 = q[2, ], ls_95 = q[3, ])
  }))
}
