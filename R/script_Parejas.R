# Modelado dinámico con ctsem: afecto negativo en parejas en terapia ----
#
# eta1 / AN1: afecto negativo de quien pidió la terapia (miembro 1)
# eta2 / AN2: afecto negativo de su pareja (miembro 2)
# Sujeto: la pareja (columna "pareja")

# Preparación ----

library(ctsem)
library(ggplot2)
library(tinytex)
library(pdftools)
source("functions.R")

## Datos ----
# Una fila por pareja y día, con dos variables de tiempo:
#   tiempodt: tiempo discreto, el número de día
#   tiempoct: tiempo continuo, momento exacto de la respuesta en días (NA si no hubo)
datos <- read.csv("parejas.csv")

# Tiempo discreto: todos los días, NA en los días sin respuesta
dat_dt <- datos
# Tiempo continuo: solo las filas con respuesta (no se permiten NAs en la variable temporal)
dat_ct <- datos[!is.na(datos$tiempoct), ]

head(dat_dt)
head(dat_ct)

# Modelo 1. Tiempo discreto sin error de medida ----
#   eta(t) = DRIFT eta(t-1) + innovación,           innovación ~ N(0, DIFFUSION)
#   y(t)   = LAMBDA eta(t) + MANIFESTMEANS + error,  error ~ N(0, MANIFESTVAR)

## Especificación ----
modelo1 <- ctModel(type = "dt",                       # tiempo discreto
  id = "pareja", time = "tiempodt", silent = TRUE,
  manifestNames = c("AN1", "AN2"),                    # variables observadas
  latentNames = c("eta1", "eta2"),                    # procesos
  LAMBDA = diag(2),                                   # cada AN mide su proceso
  DRIFT = matrix(c("drift_eta1",      "drift_eta1_eta2",
                   "drift_eta2_eta1", "drift_eta2"), 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_eta1",      0,
                       "diff_eta2_eta1", "diff_eta2"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),                             # sin intercepto dinámico
  MANIFESTMEANS = matrix(c("mm_AN1, indvarying=TRUE",            # nivel habitual de cada
                           "mm_AN2, indvarying=TRUE"), 2, 1),    # miembro, distinto por pareja
  MANIFESTVAR = matrix(0, 2, 2),                      # sin error de medida
  T0MEANS = matrix(0, 2, 1),                          # primer día
  T0VAR = matrix(c("T0var_eta1",      0,
                   "T0var_eta2_eta1", "T0var_eta2"), 2, 2, byrow = TRUE))

modelo1                    # matrices del modelo
# modelo1$pars
# ctModelLatex(modelo1)    # ecuaciones en pdf (necesita LaTeX instalado)

## Ajuste ----
fit1 <- ctFit(datalong = dat_dt,   # datos en formato largo
              model = modelo1,     # modelo de ctModel()
              optimize = TRUE,     # por defecto: busca el máximo (no muestrea)
              priors = FALSE)      # por defecto al optimizar: máxima verosimilitud
summary(fit1)

## Resultados ----

### Autorregresivos y cruzados (de un día al siguiente) ----
tabla_matrices(fit1, "DRIFT")

### Innovaciones diarias ----
tabla_matrices(fit1, c("DIFFUSIONcov", "DIFFUSIONcor"))

### Nivel habitual de cada miembro ----
summary(fit1)$popmeans[c("mm_AN1", "mm_AN2"), ]
summary(fit1)$popsd                    # cuánto varía entre parejas
summary(fit1)$rawpopcorr               # correlación entre los dos niveles

### Efectos a varios días vista ----
# En la leyenda, "eta2.eta1" es la celda [eta2, eta1]: efecto de eta1 sobre eta2
ef1 <- ctDiscretePars(fit1, times = 1:7)
ctDiscreteParsPlot(ef1)

### Reparto de la varianza ----
# Entre parejas (nivel habitual), proceso dinámico y error de medida (aquí, fijado en 0)
grafico_varianza(fit1, entre = "Entre parejas")


# Modelo 2. Tiempo discreto con error de medida ----

## Especificación ----
modelo2 <- ctModel(type = "dt",
  id = "pareja", time = "tiempodt", silent = TRUE,
  manifestNames = c("AN1", "AN2"),
  latentNames = c("eta1", "eta2"),
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_eta1",      "drift_eta1_eta2",
                   "drift_eta2_eta1", "drift_eta2"), 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_eta1",      0,
                       "diff_eta2_eta1", "diff_eta2"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),
  MANIFESTMEANS = matrix(c("mm_AN1, indvarying = TRUE",
                           "mm_AN2, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c("mvarAN1", 0,                # NUEVO: error de medida
                         0,         "mvarAN2"), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),
  T0VAR = matrix(c("T0var_eta1",      0,
                   "T0var_eta2_eta1", "T0var_eta2"), 2, 2, byrow = TRUE))

## Ajuste ----
fit2 <- ctFit(datalong = dat_dt, model = modelo2)
summary(fit2)

## Resultados ----

### Error de medida ----
tabla_matrices(fit2, "MANIFESTcov")

### Autorregresivos y cruzados: modelo 1 frente a modelo 2 ----
comparar(list(modelo1 = fit1, modelo2 = fit2), "DRIFT")

### Innovaciones: modelo 1 frente a modelo 2 ----
comparar(list(modelo1 = fit1, modelo2 = fit2), "DIFFUSIONcov")

### Nivel habitual de cada miembro ----
comparar(list(modelo1 = fit1, modelo2 = fit2), "MANIFESTMEANS")

# DT entre parejas y correlación entre los dos niveles
comparar(list(modelo1 = fit1, modelo2 = fit2), "RANDOMEFFECTS")

### Ajuste: modelo 1 frente a modelo 2 ----
anova(fit1, fit2)

### Reparto de la varianza ----
# Entre parejas (nivel habitual), proceso dinámico y error de medida (aquí, fijado en 0)
grafico_varianza(fit2, entre = "Entre parejas")



# Modelo 3. Tiempo continuo ----
#   d eta(t) = (DRIFT eta(t) + CINT) dt + DIFFUSION dW(t)
#   y(t)     = LAMBDA eta(t) + MANIFESTMEANS + error

## Especificación ----
modelo3 <- ctModel(type = "ct",                       # NUEVO: tiempo continuo
  id = "pareja", time = "tiempoct", silent = TRUE,    # tiempo exacto, en días
  manifestNames = c("AN1", "AN2"),
  latentNames = c("eta1", "eta2"),
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_eta1",      "drift_eta1_eta2",   # autoefectos (diagonal)
                   "drift_eta2_eta1", "drift_eta2"),       # y efectos cruzados
                 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_eta1",      0,
                       "diff_eta2_eta1", "diff_eta2"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),
  MANIFESTMEANS = matrix(c("mm_AN1, indvarying = TRUE",
                           "mm_AN2, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c("mvarAN1", 0,
                         0,         "mvarAN2"), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),
  T0VAR = matrix(c("T0var_eta1",      0,
                   "T0var_eta2_eta1", "T0var_eta2"), 2, 2, byrow = TRUE))

## Ajuste ----
fit3 <- ctFit(datalong = dat_ct, model = modelo3)
summary(fit3)

## Resultados en tiempo continuo ----

### DRIFT: autoefectos y efectos cruzados ----
tabla_matrices(fit3, "DRIFT")

### CINT y nivel de equilibrio ----
tabla_matrices(fit3, c("CINT", "asymCINT"))

### DIFFUSION: perturbaciones ----
tabla_matrices(fit3, c("DIFFUSIONcov", "DIFFUSIONcor"))

### Variabilidad dentro de la pareja a largo plazo ----
tabla_matrices(fit3, c("asymDIFFUSIONcov", "asymDIFFUSIONcor"))

### Error de medida ----
tabla_matrices(fit3, "MANIFESTcov")

## De tiempo continuo a tiempo discreto ----

### Efectos a un día: modelo 3 frente a modelo 2 ----
tabla_matrices(fit3, "dtDRIFT")            # e^(DRIFT · 1 día)
tabla_matrices(fit2, "DRIFT")

### Efectos según el intervalo (crosseffects estandarizados) ----
ef3 <- ctDiscretePars(fit3, times = seq(0, 7, by = 0.1), standardise = TRUE)
ctDiscreteParsPlot(ef3)
summary(ef3)                               # pico, momento del pico, vida media


### Perturbaciones acumuladas según el intervalo ----
# Varianza nueva que entra entre dos respuestas: crece con el intervalo y se
# acerca a asymDIFFUSIONcov. ctsem no la da por intervalo; se calcula con las
# muestras de ctExtract(fit3)
dif3 <- difusion_intervalo(fit3)
grafico_efectos(dif3, faceta = "elemento",
                titulo = "Perturbaciones acumuladas en un intervalo",
                ylab = "Varianza / covarianza")

# Modelo 4. Predictor invariante: apego ansioso ----
# El apego de cada miembro modera el efecto cruzado que le llega:
#   drift_eta1_eta2 = drift_eta1_eta2 + b · apego1
#   drift_eta2_eta1 = drift_eta2_eta1 + b · apego2

## Especificación ----
modelo4 <- ctModel(type = "ct",
  id = "pareja", time = "tiempoct", silent = TRUE,
  manifestNames = c("AN1", "AN2"),
  latentNames = c("eta1", "eta2"),
  TIpredNames = c("apego1", "apego2"),                # NUEVO: predictores invariantes
  tipredDefault = FALSE,                              # solo donde se indique
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_eta1", "drift_eta1_eta2, tipreds=apego1",  # NUEVO: , tipreds=apego1
                   "drift_eta2_eta1, tipreds=apego2", "drift_eta2"), # NUEVO: , tipreds=apego2
                 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_eta1",      0,
                       "diff_eta2_eta1", "diff_eta2"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),
  MANIFESTMEANS = matrix(c("mm_AN1, indvarying = TRUE",
                           "mm_AN2, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c("mvarAN1",         0,
                                 0, "mvarAN2"), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),
  T0VAR = matrix(c("T0var_eta1",      0,
                   "T0var_eta2_eta1", "T0var_eta2"), 2, 2, byrow = TRUE))

## Ajuste ----
fit4 <- ctFit(datalong = dat_ct, model = modelo4)
summary(fit4)

## Resultados ----

### Efecto del apego sobre los efectos cruzados ----
summary(fit4)$tipreds

### DRIFT según el apego de cada miembro ----
# DRIFT[1,2]: efecto de eta2 sobre eta1, moderado por apego1
ctTIpredEffects(fit4, whichTIpreds = 1, whichpars = "DRIFT", plot = TRUE)
# DRIFT[2,1]: efecto de eta1 sobre eta2, moderado por apego2
ctTIpredEffects(fit4, whichTIpreds = 2, whichpars = "DRIFT", plot = TRUE)

### Ajuste: modelo 3 frente a modelo 4 ----
anova(fit3, fit4)


# Modelo 5. Predictor que varía en el tiempo: estrés laboral ----
# Impulso en cada respuesta: eta(t) += TDPREDEFFECT · estrés(t)

## Especificación ----
modelo5 <- ctModel(type = "ct",
  id = "pareja", time = "tiempoct", silent = TRUE,
  manifestNames = c("AN1", "AN2"),
  latentNames = c("eta1", "eta2"),
  TIpredNames = c("apego1", "apego2"),
  tipredDefault = FALSE,
  TDpredNames = c("estres1", "estres2"),              # NUEVO: predictores que varían
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_eta1", "drift_eta1_eta2, tipreds=apego1",
                   "drift_eta2_eta1, tipreds=apego2", "drift_eta2"),
                 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_eta1",      0,
                       "diff_eta2_eta1", "diff_eta2"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),
  TDPREDEFFECT = matrix(c("td_eta1_estres1", "td_eta1_estres2",   # NUEVO: filas =
                          "td_eta2_estres1", "td_eta2_estres2"),  # procesos, columnas =
                        2, 2, byrow = TRUE),                      # predictores
  MANIFESTMEANS = matrix(c("mm_AN1, indvarying = TRUE",
                           "mm_AN2, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c("mvarAN1", 0,
                         0,         "mvarAN2"), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),
  T0VAR = matrix(c("T0var_eta1",      0,
                   "T0var_eta2_eta1", "T0var_eta2"), 2, 2, byrow = TRUE))

## Ajuste ----
fit5 <- ctFit(datalong = dat_ct, model = modelo5)
summary(fit5)

## Resultados ----

### Efecto inmediato del estrés: spillover (diagonal) y efecto directo sobre el otro ----
tabla_matrices(fit5, "TDPREDEFFECT")

### Respuesta a un día de estrés a lo largo del tiempo (crossover a través del DRIFT) ----
# e^(DRIFT · t) · TDPREDEFFECT, con las muestras de ctExtract(fit5)
resp5 <- rbind(respuesta_impulso(fit5, "estres1"),
               respuesta_impulso(fit5, "estres2"))
grafico_efectos(resp5, faceta = "predictor + proceso",
                titulo = "Respuesta a un punto de estrés laboral",
                ylab = "Cambio en el afecto negativo")

# Modelo 6. Shock: comida con la familia política ----

## Especificación ----
modelo6 <- ctModel(type = "ct",
  id = "pareja", time = "tiempoct", silent = TRUE,
  manifestNames = c("AN1", "AN2"),
  latentNames = c("eta1", "eta2"),
  TIpredNames = c("apego1", "apego2"),
  tipredDefault = FALSE,
  TDpredNames = c("estres1", "estres2", "comida"),    # NUEVO: comida (1 ese día)
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_eta1", "drift_eta1_eta2, tipreds=apego1",
                   "drift_eta2_eta1, tipreds=apego2", "drift_eta2"),
                 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_eta1",      0,
                       "diff_eta2_eta1", "diff_eta2"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),
  TDPREDEFFECT = matrix(c("td_eta1_estres1", "td_eta1_estres2", "td_eta1_comida",
                          "td_eta2_estres1", "td_eta2_estres2", "td_eta2_comida"),
                        2, 3, byrow = TRUE),
  MANIFESTMEANS = matrix(c("mm_AN1, indvarying = TRUE",
                           "mm_AN2, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c("mvarAN1", 0,
                         0,         "mvarAN2"), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),
  T0VAR = matrix(c("T0var_eta1",      0,
                   "T0var_eta2_eta1", "T0var_eta2"), 2, 2, byrow = TRUE))

## Ajuste ----
fit6 <- ctFit(datalong = dat_ct, model = modelo6)
summary(fit6)

## Resultados ----

### Efecto inmediato de la comida ----
tabla_matrices(fit6, "TDPREDEFFECT")

### Respuesta a la comida a lo largo del tiempo ----
resp6 <- respuesta_impulso(fit6, "comida")
grafico_efectos(resp6, faceta = "proceso",
                titulo = "Respuesta a la comida familiar",
                xlab = "Días desde la comida", ylab = "Cambio en el afecto negativo")

# Comprobación del ajuste del modelo 6 ----
# ¿Son estables los parámetros a lo largo del estudio? Si la dinámica cambia
# en algún momento, los parámetros del DRIFT no lo serán.
estab6 <- ctScoreTest(fit6, tests = "instability")
estab6

# Una curva por parámetro del DRIFT: si se dobla, el parámetro cambia durante el estudio
grafico_estabilidad(fit6, estab6)

# Modelo 7. Cambio en la dinámica: taller de comunicación ----
# post = 0 antes del taller y 1 después. Cada celda del DRIFT cambia con post:
#   DRIFT = drift + taller · post
# Los parámetros de una expresión se declaran en PARS.

## Especificación ----
modelo7 <- ctModel(type = "ct",
  id = "pareja", time = "tiempoct", silent = TRUE,
  manifestNames = c("AN1", "AN2"),
  latentNames = c("eta1", "eta2"),
  TIpredNames = c("apego1", "apego2"),
  tipredDefault = FALSE,
  TDpredNames = c("estres1", "estres2", "comida", "post"),   # NUEVO: post
  LAMBDA = diag(2),
  PARS = c("drift_eta1", "drift_eta1_eta2, tipreds=apego1",
           "drift_eta2_eta1, tipreds=apego2", "drift_eta2",
           "taller_eta1", "taller_eta1_eta2",  # NUEVO: parámetros
           "taller_eta2_eta1", "taller_eta2"), # de las expresiones
  DRIFT = matrix(c("drift_eta1 + taller_eta1 * post",
                   "drift_eta1_eta2 + taller_eta1_eta2 * post",
                   "drift_eta2_eta1 + taller_eta2_eta1 * post",
                   "drift_eta2 + taller_eta2 * post"), 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_eta1",      0,
                       "diff_eta2_eta1", "diff_eta2"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),
  TDPREDEFFECT = matrix(c("td_eta1_estres1", "td_eta1_estres2", "td_eta1_comida", 0,
                          "td_eta2_estres1", "td_eta2_estres2", "td_eta2_comida", 0),
                        2, 4, byrow = TRUE),          # post no da impulso: 0
  MANIFESTMEANS = matrix(c("mm_AN1, indvarying = TRUE",
                           "mm_AN2, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c("mvarAN1", 0,
                         0,         "mvarAN2"), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),
  T0VAR = matrix(c("T0var_eta1",      0,
                   "T0var_eta2_eta1", "T0var_eta2"), 2, 2, byrow = TRUE))

## Ajuste ----
fit7 <- ctFit(datalong = dat_ct, model = modelo7)
summary(fit7)

## Resultados ----

### Cambios en el DRIFT con el taller ----
summary(fit7)$popmeans[c("taller_eta1", "taller_eta1_eta2",
                         "taller_eta2_eta1", "taller_eta2"), ]

### Efectos según el intervalo, antes y después del taller ----
ef7 <- efectos_taller(fit7)
grafico_efectos(ef7, faceta = "efecto", titulo = "Dinámica antes y después del taller")

### Respuesta a la comida antes y después del taller ----
# No es el DRIFT otra vez: es el efecto inmediato de la comida propagado por él
# (autoefectos y efectos cruzados juntos). Un panel por miembro de la pareja.
resp7 <- respuesta_impulso(fit7, "comida",
                           post = c("antes del taller" = 0, "después del taller" = 1))
grafico_efectos(resp7, faceta = "proceso",
                titulo = "Respuesta a la comida, antes y después del taller",
                xlab = "Días desde la comida", ylab = "Cambio en el afecto negativo")

## Comprobación del ajuste ----

### ¿Son estables ahora los parámetros? ----
estab7 <- ctScoreTest(fit7, tests = "instability")
estab7

# Una curva por parámetro del DRIFT: si se dobla, el parámetro cambia durante el estudio
grafico_estabilidad(fit7, estab7)


### Modelo 6 frente a modelo 7 ----
anova(fit6, fit7)

# Resumen: ajuste de los modelos en tiempo continuo ----
# (los modelos 1 y 2 usan otros datos, los de tiempo discreto, y no se comparan aquí)
fits_ct <- list(fit3, fit4, fit5, fit6, fit7)
data.frame(modelo = paste("Modelo", 3:7),
           parametros = sapply(fits_ct, function(f) summary(f)$npars),
           AIC = round(sapply(fits_ct, function(f) summary(f)$aic), 1))
