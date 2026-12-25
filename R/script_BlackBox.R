# Experimento de la caja negra (Burton-Chellew y West, 2021) ----
#
# Cada persona juega 16 rondas. En cada ronda mete de 0 a 20 monedas en una
# "caja negra" y recibe una ganancia. No sabe que es un juego de bienes
# públicos: la ganancia es 20 - aportacion + MPCR * suma_grupo, y depende de
# lo que meten los demás miembros de su grupo, a quienes no ve.
#   juego 1: grupos de 3,  MPCR 0.4 (su aportación pesa mucho en su ganancia)
#   juego 2: grupos de 12, MPCR 0.4 (pesa poco)
#   juego 3: grupos de 3,  MPCR 0.8 (pesa poco)
# Usamos solo el primer juego que jugó cada persona: 72 personas por juego.
# Datos: R/crear_caja_negra.R.

library(ctsem)
library(ggplot2)
source("functions.R")

## Datos ----
datos <- read.csv("BlackBox.csv")
datos$juego <- datos$caja                      # lo que en los datos se llama caja
datos <- datos[c("id", "juego", "ronda", "aportacion", "ganancia")]
head(datos)

colores <- c("1" = "#21808D", "2" = "#A87C0A", "3" = "#7B5A9E")
nombres_juego <- c("1" = "N = 3, MPCR = 0,4",
                   "2" = "N = 12, MPCR = 0,4",
                   "3" = "N = 3, MPCR = 0,8")

## Trayectorias individuales: 12 personas de cada juego ----
set.seed(2021)
personas <- unique(datos[c("id", "juego")])
muestra <- unlist(lapply(split(personas$id, personas$juego), sample, 12))
datos_muestra <- datos[datos$id %in% muestra, ]
datos_muestra$persona <- ave(datos_muestra$id, datos_muestra$juego,
                             FUN = function(x) match(x, unique(x)))

ggplot(datos_muestra, aes(ronda, aportacion, colour = factor(juego))) +
  geom_line() + geom_point(size = 0.8) +
  facet_grid(juego ~ persona) +
  scale_colour_manual(values = colores, guide = "none") +
  scale_x_continuous(breaks = c(1, 16)) +
  scale_y_continuous(breaks = c(0, 10, 20)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(strip.text = element_blank(), panel.spacing.x = unit(1, "lines"))



## Modelo 1: aportación censurada, tiempo discreto ----
# En tiempo discreto, de una ronda r - 1 a la siguiente r:
#   apo(r) = DRIFT · apo(r - 1) + CINT + ruido ~ N(0, DIFFUSION^2)
#   aportacion(r) = apo(r) + error ~ N(0, MANIFESTVAR^2), recortada a [0, 20]
# apo es la inclinación a aportar: se ve solo entre 0 y 20.
modelo1 <- ctModel(type = "dt",                # tiempo discreto
  id = "id", time = "ronda",
  manifestNames = "aportacion",                # variable observada
  latentNames = "apo",                         # proceso: inclinación a aportar
  LAMBDA = matrix(1),                          # la aportación mide apo
  T0MEANS = matrix("T0m_apo, indvarying = TRUE"),# inclinación en la ronda 1, distinta en
                                               # cada persona y correlacionada con su CINT
  T0VAR = matrix(0),                           # esas diferencias ya están en T0MEANS
  DRIFT = matrix("drift_apo"),                 # autorregresión: qué parte de la
                                               # inclinación pasa a la ronda siguiente
  CINT = matrix("cint_apo, indvarying = TRUE"),# intercepto, distinto en cada persona:
                                               # equilibrio = CINT / (1 - DRIFT)
  DIFFUSION = matrix("diff_apo"),              # DT de los cambios que se arrastran
  MANIFESTMEANS = matrix(0),                   # el nivel ya está en CINT
  MANIFESTVAR = matrix("mvar_apo"),            # DT de las desviaciones de una sola ronda
  manifesttype = 4,                            # medida censurada
  censormin = 0, censormax = 20)               # límites: de 0 a 20 monedas

# Un ajuste por juego
fit1 <- ctFit(datalong = datos[datos$juego == 1, ], model = modelo1, cores = 1)
fit2 <- ctFit(datalong = datos[datos$juego == 2, ], model = modelo1, cores = 1)
fit3 <- ctFit(datalong = datos[datos$juego == 3, ], model = modelo1, cores = 1)

fits_m1 <- list("Juego 1" = fit1, "Juego 2" = fit2, "Juego 3" = fit3)

# Parámetros en cada juego: estimación e intervalo del 95 % (* no incluye el 0)
tabla_parametros(fits_m1)

## Trayectoria media esperada y aportación media observada ----
esperada <- rbind(data.frame(juego = 1, trayectoria_media(fit1)),
                  data.frame(juego = 2, trayectoria_media(fit2)),
                  data.frame(juego = 3, trayectoria_media(fit3)))
media_ronda <- aggregate(aportacion ~ juego + ronda, datos, mean)

ggplot(datos, aes(ronda, aportacion)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "grey93") +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 20, ymax = Inf, fill = "grey93") +
  geom_line(aes(group = id), colour = "grey80", alpha = 0.4) +      # personas
  geom_point(data = media_ronda, size = 1.5) +                      # media observada
  geom_hline(data = esperada[esperada$ronda == 1, ],                # equilibrio
             aes(yintercept = equilibrio, colour = factor(juego)), linetype = "dashed") +
  geom_line(data = esperada, aes(y = esperada, colour = factor(juego)),
            linewidth = 1.2) +                                      # esperada
  facet_wrap(~ juego, labeller = as_labeller(nombres_juego)) +
  scale_colour_manual(values = colores, guide = "none") +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 16)) +
  coord_cartesian(ylim = c(-5, 25)) +
  labs(x = "Ronda", y = "Monedas") +
  theme_bw(base_size = 12)

## Reparto de la varianza ----
# Varianza de la aportación (antes de recortarla) cuando el proceso es estable:
# entre personas, proceso dinámico y error de medida. Ver R/functions.R.
reparto_m1 <- reparto_varianza(fits_m1)
reparto_m1
grafico_reparto(reparto_m1)

## Predictores que varían en el tiempo: aprendizaje por la ganancia ----
# Al decidir cuánto mete en la ronda r, la persona solo sabe lo que hizo antes
# y lo que ganó. Si aprende por refuerzo, repite lo que le fue bien: si subir
# su aportación le subió la ganancia, sigue subiendo; si le bajó la ganancia,
# da marcha atrás. Lo recogen dos variables construidas con las rondas r - 2 y
# r - 1:
#
# cambio_ant: cuánto cambió su aportación de la ronda r - 2 a la r - 1.
#   Positivo si subió, negativo si bajó. Su efecto dice si la gente tiende a
#   seguir en la misma dirección (efecto > 0) o a corregir (efecto < 0), pase
#   lo que pase con la ganancia.
#
# senal: cambio_ant multiplicado por el signo del cambio de la ganancia entre
#   esas dos rondas. Señala hacia dónde le aconseja moverse lo que acaba de
#   pasar: en la misma dirección del cambio si la ganancia subió, en la
#   contraria si bajó, y 0 si no cambió. Positiva = subir la aportación.
#     subió y ganó más  -> positiva (seguir subiendo)
#     subió y ganó menos -> negativa (volver a bajar)
#     bajó y ganó más   -> negativa (seguir bajando)
#     bajó y ganó menos -> positiva (volver a subir)
#   Su tamaño es el del cambio. Su efecto es el aprendizaje: si es positivo,
#   la persona repite lo que le funcionó y deshace lo que no.
#   Ejemplo (persona 1, ronda 6): en la 5 subió de 10 a 20 y ganó menos
#   (de 34 a 24.8): cambio_ant = 10 y senal = -10.
#   La ganancia depende también de lo que hicieron los demás, que la persona
#   no ve: aprende de una señal con ruido.
#
# Las dos van juntas en el modelo porque senal contiene a cambio_ant: con
# cambio_ant dentro, el efecto de senal es solo la parte que depende de la
# ganancia.
#
# Las dos se colocan en la fila de la ronda r. En ctsem, un predictor que
# varía en el tiempo da un impulso al proceso en la fila en que aparece, antes
# de la medida: la información de las rondas r - 2 y r - 1 empuja la
# aportación de la ronda r. En las rondas 1 y 2 no hay cambio anterior: 0.
anterior <- function(x, id) ave(x, id, FUN = function(v) c(NA, head(v, -1)))

datos$cambio <- datos$aportacion - anterior(datos$aportacion, datos$id)
datos$cambio_ganancia <- datos$ganancia - anterior(datos$ganancia, datos$id)
datos$cambio_ant <- anterior(datos$cambio, datos$id)
datos$senal <- datos$cambio_ant * sign(anterior(datos$cambio_ganancia, datos$id))
datos$cambio_ant[is.na(datos$cambio_ant)] <- 0
datos$senal[is.na(datos$senal)] <- 0
head(datos[c("id", "ronda", "aportacion", "ganancia", "cambio_ant", "senal")], 8)

## Modelo 2: modelo 1 + señal y cambio anterior ----
modelo2 <- ctModel(type = "dt",
  id = "id", time = "ronda",
  manifestNames = "aportacion",
  latentNames = "apo",
  TDpredNames = c("senal", "cambio_ant"),      # NUEVO: predictores que varían en el tiempo
  LAMBDA = matrix(1),
  T0MEANS = matrix("T0m_apo, indvarying = TRUE"),
  T0VAR = matrix(0),
  DRIFT = matrix("drift_apo"),
  CINT = matrix("cint_apo, indvarying = TRUE"),
  DIFFUSION = matrix("diff_apo"),
  TDPREDEFFECT = matrix(c("b_senal", "b_cambio"), 1, 2),   # NUEVO: impulso de cada
                                                           # predictor sobre apo
  MANIFESTMEANS = matrix(0),
  MANIFESTVAR = matrix("mvar_apo"),
  manifesttype = 4,
  censormin = 0, censormax = 20)

# Un ajuste por juego
fit1_m2 <- ctFit(datalong = datos[datos$juego == 1, ], model = modelo2, cores = 1)
fit2_m2 <- ctFit(datalong = datos[datos$juego == 2, ], model = modelo2, cores = 1)
fit3_m2 <- ctFit(datalong = datos[datos$juego == 3, ], model = modelo2, cores = 1)

fits_m2 <- list("Juego 1" = fit1_m2, "Juego 2" = fit2_m2, "Juego 3" = fit3_m2)

# Parámetros en cada juego: estimación e intervalo del 95 % (* no incluye el 0).
# El equilibrio es el de una persona sin señal ni cambio anterior (los dos a 0).
tabla_parametros(fits_m2)

# Reparto de la varianza
reparto_m2 <- reparto_varianza(fits_m2)
reparto_m2
grafico_reparto(reparto_m2)

## Trayectoria media esperada y aportación media observada ----
# Con los datos, incluye el efecto de los predictores (su media en cada ronda)
esperada <- rbind(
  data.frame(juego = 1, trayectoria_media(fit1_m2, datos[datos$juego == 1, ])),
  data.frame(juego = 2, trayectoria_media(fit2_m2, datos[datos$juego == 2, ])),
  data.frame(juego = 3, trayectoria_media(fit3_m2, datos[datos$juego == 3, ])))
media_ronda <- aggregate(aportacion ~ juego + ronda, datos, mean)

ggplot(datos, aes(ronda, aportacion)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "grey93") +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 20, ymax = Inf, fill = "grey93") +
  geom_line(aes(group = id), colour = "grey80", alpha = 0.4) +      # personas
  geom_point(data = media_ronda, size = 1.5) +                      # media observada
  geom_hline(data = esperada[esperada$ronda == 1, ],                # equilibrio
             aes(yintercept = equilibrio, colour = factor(juego)), linetype = "dashed") +
  geom_line(data = esperada, aes(y = esperada, colour = factor(juego)),
            linewidth = 1.2) +                                      # esperada
  facet_wrap(~ juego, labeller = as_labeller(nombres_juego)) +
  scale_colour_manual(values = colores, guide = "none") +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 16)) +
  coord_cartesian(ylim = c(-5, 25)) +
  labs(x = "Ronda", y = "Monedas") +
  theme_bw(base_size = 12)

## Predicciones de Kalman para cada persona ----
# Gris: aportación observada. Color: lo que el modelo predice para cada ronda a
# partir de las rondas anteriores de esa persona. Son las mismas 12 personas por
# juego del primer gráfico.
grafico_kalman(fit1_m2, muestra[1:12], colores[["1"]], "Juego 1")
grafico_kalman(fit2_m2, muestra[13:24], colores[["2"]], "Juego 2")
grafico_kalman(fit3_m2, muestra[25:36], colores[["3"]], "Juego 3")
