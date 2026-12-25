# =============================================================================
# Testosterona y deseo sexual día a día: datos de Catena et al. (2024)
# Script de clase
# =============================================================================
#
# Catena, T., Crewther, B. T., Eisenbruch, A. B., Grillot, R. L., Maestripieri, D.
# y Roney, J. R. (2024). Day-to-day associations between testosterone, sexual
# desire and courtship efforts in young men. Proc. R. Soc. B, 291, 20241508.
#
# 41 hombres jóvenes, 31 días. Cada día, una muestra de saliva (testosterona) y
# un cuestionario por la mañana sobre el día anterior (deseo sexual).
#
# Requiere ctsem 4 (backend de Julia). Ajustar cada modelo lleva un rato.

library(ctsem)
library(ggplot2)

source("functions.R")


# 1. Los datos -----------------------------------------------------------------

# Una fila por persona y día:
#   dia: días desde el inicio (0 a 30)
#   T_res: testosterona sin el efecto de la hora de la muestra (residuo, en pg/mL)
#   deseo: deseo sexual, de 3 a 21
catena <- read.csv("catena.csv")

head(catena, 10)
colSums(!is.na(catena[, c("T_res", "deseo")]))   # observaciones de cada variable

# Trayectorias de las 41 personas
largo <- rbind(
  data.frame(catena[, c("id", "dia")], variable = "Testosterona",
             valor = as.numeric(scale(catena$T_res))),
  data.frame(catena[, c("id", "dia")], variable = "Deseo sexual",
             valor = as.numeric(scale(catena$deseo))))
ggplot(na.omit(largo), aes(dia, valor)) +
  geom_line(aes(group = id), alpha = 0.2) +
  stat_summary(fun = mean, geom = "line", colour = "firebrick", linewidth = 1) +
  facet_wrap(~ variable, ncol = 1) +
  labs(x = "Día", y = "Valor estandarizado") +
  theme_bw()


# 2. Modelo 1: réplica del artículo ----------------------------------------------

## Los datos ----
# Como los autores: cada variable, estandarizada con la media y la DT de cada persona
estandarizar_persona <- function(x) ave(x, catena$id, FUN = function(z) as.numeric(scale(z)))
dat1 <- data.frame(id = catena$id, dia = catena$dia,
  testo = estandarizar_persona(catena$T_res),
  deseo = estandarizar_persona(catena$deseo))

## El modelo 1 en ctsem ----
modelo1 <- ctModel(type = "ct",
  id = "id", time = "dia",
  manifestNames = c("testo", "deseo"),
  latentNames = c("eta_testo", "eta_deseo"),
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_testo",       "drift_testo_deseo",
                   "drift_deseo_testo", "drift_deseo"),
                 2, 2, byrow = TRUE), 
  DIFFUSION = matrix(c("diff_testo",       0,
                       "diff_deseo_testo", "diff_deseo"), 2, 2, byrow = TRUE),
  CINT = matrix(c("cint_testo, indvarying = FALSE",
                  "cint_deseo, indvarying = FALSE"), 2, 1),
  MANIFESTMEANS = matrix(0, 2, 1),                     # datos centrados: sin nivel propio
  MANIFESTVAR = matrix(c(sqrt(0.1022), 0,              # error de medida FIJO, como en el
                         0, sqrt(0.02)), 2, 2, byrow = TRUE),  # artículo (se escribe la DT)
  T0MEANS = matrix(c("T0m_testo, indvarying = FALSE",
                     "T0m_deseo, indvarying = FALSE"), 2, 1),
  T0VAR = matrix(c("T0var_testo",       0,
                   "T0var_deseo_testo", "T0var_deseo"), 2, 2, byrow = TRUE))

fit1 <- ctFit(datalong = dat1, model = modelo1)
summary(fit1)

## Parámetros en tiempo continuo ----
tabla_matrices(fit1, c("DRIFT", "DIFFUSIONcov"))
tabla_matrices(fit1, c("CINT", "T0MEANS", "T0cov"))

## Efectos en tiempo discreto con intervalo de un día, estandarizados ----
# eta_deseo.eta_testo = efecto de la testosterona sobre el deseo
un_dia <- as.data.frame(ctDiscretePars(fit1, times = 1, standardise = TRUE))
round(t(apply(un_dia, 2, quantile, c(0.5, 0.025, 0.975), na.rm = TRUE)), 3)

## Efectos según el intervalo ----
efectos1 <- ctDiscretePars(fit1, times = seq(0, 5, by = 0.1), standardise = TRUE)
# ctDiscreteParsPlot(efectos1)
grafico_intervalos(efectos1, nombres = c(eta_testo = "Testosterona", eta_deseo = "Deseo"))

## Pico y duración de cada efecto ----
# peak = valor máximo; peaktime = cuándo se alcanza; halftime = cuándo queda la mitad (días)
tabla_curvas(efectos1)

# Vidas medias (en horas): tiempo para que una desviación se reduzca a la mitad
drift1 <- tabla_matrices(fit1, "DRIFT")$estimacion
log(2) / abs(drift1[c(1, 4)]) * 24

## Reparto de la varianza ----
# Sin parte entre personas (se eliminó al estandarizar) y con el error fijado
grafico_varianza(fit1, nombres = c("Testosterona", "Deseo"))


# 3. Modelo 2: interceptos aleatorios y error de medida libre --------------------

## Los datos ----
# Nosotros: cada variable, estandarizada con la media y la DT de toda la muestra
dat2 <- data.frame(id = catena$id, dia = catena$dia,
  testo = as.numeric(scale(catena$T_res)),
  deseo = as.numeric(scale(catena$deseo)))
# Solo las filas con alguna de las dos variables
dat2 <- dat2[!is.na(dat2$testo) | !is.na(dat2$deseo), ]

## El modelo 2 en ctsem ----
modelo2 <- ctModel(type = "ct",
  id = "id", time = "dia",
  manifestNames = c("testo", "deseo"),
  latentNames = c("eta_testo", "eta_deseo"),
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_testo",       "drift_testo_deseo",
                   "drift_deseo_testo", "drift_deseo"), 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_testo",       0,
                       "diff_deseo_testo", "diff_deseo"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),                              # NUEVO: el nivel va en MANIFESTMEANS
  MANIFESTMEANS = matrix(c("mm_testo, indvarying = TRUE",   # NUEVO: nivel de cada persona
                           "mm_deseo, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c("mvar_testo", 0,              # NUEVO: error de medida estimado
                         0,            "mvar_deseo"), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),                           # NUEVO: el primer día, en su nivel
  T0VAR = matrix(c("T0var_testo",       0,
                   "T0var_deseo_testo", "T0var_deseo"), 2, 2, byrow = TRUE))

fit2 <- ctFit(datalong = dat2, model = modelo2) 
# El aviso ocurre porque testosterona = NA en t0 en todos los sujetos
summary(fit2)

## Resultados: dinámica en continuo y a un día ----
tabla_matrices(fit2, c("DRIFT", "DIFFUSIONcov"))

# Efectos a un día, estandarizados
un_dia <- as.data.frame(ctDiscretePars(fit2, times = 1, standardise = TRUE))
round(t(apply(un_dia, 2, quantile, c(0.5, 0.025, 0.975), na.rm = TRUE)), 3)

# Vidas medias, ahora en días
drift2 <- tabla_matrices(fit2, "DRIFT")$estimacion
log(2) / abs(drift2[c(1, 4)])                  # testosterona y deseo

## Error de medida y diferencias entre personas ----
tabla_matrices(fit2, "MANIFESTcov")            # error de medida (varianza)
tabla_aleatorios(fit2)                         # nivel habitual: DT entre personas y correlación

## ¿Adónde ha ido la variación? ----
# Reparto de la varianza de cada variable en los dos modelos
grafico_varianza_modelos(list("modelo 1" = fit1, "modelo 2" = fit2),
                         nombres = c("Testosterona", "Deseo"))

## Los efectos según el intervalo ----
efectos2 <- ctDiscretePars(fit2, times = seq(0, 30, by = 0.5), standardise = TRUE)
grafico_intervalos(efectos2, nombres = c(eta_testo = "Testosterona", eta_deseo = "Deseo"))

## El efecto cruzado en los dos modelos ----
# Testosterona -> deseo, estandarizado: a 1 día y en su pico
tabla_pico(list("modelo 1" = efectos1, "modelo 2" = efectos2),
           de = "eta_testo", a = "eta_deseo")


# 4. ¿Qué modelo describe mejor los datos? ---------------------------------------

## ¿Rechazan los datos el error de medida fijado? ----
# Mismos datos que el modelo 2, con el error fijado como en el artículo
modelo2_fijo <- ctModel(type = "ct",
  id = "id", time = "dia",
  manifestNames = c("testo", "deseo"),
  latentNames = c("eta_testo", "eta_deseo"),
  LAMBDA = diag(2),
  DRIFT = matrix(c("drift_testo",       "drift_testo_deseo",
                   "drift_deseo_testo", "drift_deseo"), 2, 2, byrow = TRUE),
  DIFFUSION = matrix(c("diff_testo",       0,
                       "diff_deseo_testo", "diff_deseo"), 2, 2, byrow = TRUE),
  CINT = matrix(0, 2, 1),
  MANIFESTMEANS = matrix(c("mm_testo, indvarying = TRUE",
                           "mm_deseo, indvarying = TRUE"), 2, 1),
  MANIFESTVAR = matrix(c(sqrt(0.1022), 0,              # error FIJADO, como en el modelo 1
                         0, sqrt(0.02)), 2, 2, byrow = TRUE),
  T0MEANS = matrix(0, 2, 1),
  T0VAR = matrix(c("T0var_testo",       0,
                   "T0var_deseo_testo", "T0var_deseo"), 2, 2, byrow = TRUE))
fit2_fijo <- ctFit(datalong = dat2, model = modelo2_fijo)

anova(fit2_fijo, fit2)


# 5. ¿Recupera el modelo 2 las trayectorias? -------------------------------------

## Trayectoria media esperada y media observada ----
# El modelo 2 no tiene tendencia (T0MEANS y CINT son 0): la trayectoria media
# esperada es plana, en el nivel medio de cada variable (MANIFESTMEANS)
variables <- c("Testosterona", "Deseo")
colores <- c("Testosterona" = "#2A7F8E", "Deseo" = "#7A5195")
esperada <- data.frame(variable = factor(variables, levels = variables),
                       nivel = tabla_matrices(fit2, "MANIFESTMEANS")$estimacion)
largo2 <- na.omit(data.frame(dat2[, c("id", "dia")],
  variable = factor(rep(variables, each = nrow(dat2)), levels = variables),
  valor = c(dat2$testo, dat2$deseo), row.names = NULL))
media_dia <- aggregate(valor ~ variable + dia, largo2, mean)

ggplot(largo2, aes(dia, valor)) +
  geom_line(aes(group = id), colour = "grey80", alpha = 0.4) +      # personas
  geom_point(data = media_dia, size = 1.5) +                        # media observada
  geom_hline(data = esperada, aes(yintercept = nivel, colour = variable),
             linewidth = 1.2) +                                     # esperada
  facet_wrap(~ variable) +
  scale_colour_manual(values = colores, guide = "none") +
  labs(x = "Día", y = "Valor estandarizado") +
  theme_bw(base_size = 12)

## Predicciones de Kalman para cada persona ----
# Gris: lo observado. Color: lo que el modelo predice para cada día a partir de
# los días anteriores de esa persona (de las dos variables). 12 personas al azar.
set.seed(2024)
muestra <- sample(unique(dat2$id), 12)
grafico_kalman(fit2, muestra, colores[["Testosterona"]], "Testosterona",
               variable = "testo", xlab = "Día", ylab = "Valor estandarizado")
grafico_kalman(fit2, muestra, colores[["Deseo"]], "Deseo",
               variable = "deseo", xlab = "Día", ylab = "Valor estandarizado")


ctKalman(fit = fit2, plot = TRUE, subjects = 6, removeObs = F)
