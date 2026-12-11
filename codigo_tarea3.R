# Tarea 3 
# Creador: Juan Pablo Maldonado
# Revisor:.

dir.create("figuras", showWarnings = FALSE); dir.create("tablas", showWarnings = FALSE)

library(tidyverse)
library(fixest)
library(rdrobust)
library(rdd)        
library(knitr)      # Ocupé kable y tibble para generar las tablas para poder homologar los modelos en una sola.
theme_set(theme_minimal(base_size = 11))

panel <- read_csv("panel_municipios.csv", show_col_types = FALSE)
mp    <- panel %>% filter(muestra_principal == 1)  
a19   <- mp %>% filter(anio == 1919)              

# Caso 1919
# Corro la regresion ingenua de Y sobre D con errores robustos y paso el coeficiente a porcentaje.
m1a <- feols(log_gasto_pc ~ democracia_directa, a19, vcov = "hetero")
etable(m1a)
100 * (exp(coef(m1a)[2]) - 1)

# Para la primera etapa agrupo los municipios en intervalos de 20 habitantes contados desde el
# corte hacia afuera, dentro de +-300. Con pmin() meto el borde exacto de 300 al ultimo intervalo, y
# con x <= 0 dejo a la poblacion de 1,500 (que si es elegible) del lado izquierdo.
a19 <- a19 %>% mutate(x = dist_corte1918, z = abajo_corte1918,
                      k = pmin(floor(abs(x) / 20), 14),
                      bin = ifelse(x <= 0, -(k * 20 + 10), k * 20 + 10))
bins <- a19 %>% filter(abs(x) <= 300) %>% group_by(bin) %>%
  summarise(D = mean(democracia_directa), Y = mean(log_gasto_pc), n = n())
ggplot(bins, aes(bin, D)) + geom_point() + geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = "Primera etapa en 1919", x = "Poblacion en 1918 - 1,500", y = "Proporcion con democracia directa")
ggsave("figuras/fig1_primera_etapa_1919.pdf", width = 6.5, height = 4)

# Proporciones de tipos. Como arriba del corte nadie puede tener asamblea, entre los elegibles la
# fraccion con asamblea son los compliers y el resto never-takers. Lo calculo en la ventana y en toda la muestra.
a19 %>% filter(abs(x) <= 300) %>% summarise(pC = mean(democracia_directa[z == 1]), pN = 1 - pC)
a19 %>% summarise(pC = mean(democracia_directa[z == 1]), pN = 1 - pC)

# Forma reducida:para la grafica no ocupo geom_smooth ni rdplot: construyo una malla de x con tibble y evaluo
# el modelo con predict. Esto para generar que ese es el modelo que generar la gráfica sino rdplot la genera por dentro
m1d <- feols(log_gasto_pc ~ z + x + z:x, filter(a19, abs(x) <= 300), vcov = "hetero")
etable(m1d)
rectas <- tibble(x = -300:300, z = as.integer(x <= 0))
rectas$Y <- predict(m1d, newdata = rectas)
ggplot(bins, aes(bin, Y)) + geom_point() + geom_line(data = rectas, aes(x, Y, group = z)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = "Forma reducida en 1919", x = "Poblacion en 1918 - 1,500", y = "log gasto real per capita")
ggsave("figuras/fig2_forma_reducida_1919.pdf", width = 6.5, height = 4)

# Segunda parte 
# Replico la Tabla V: poblacion de 1918, anios 1919-1925, ventana de 60, kernel uniforme.
# Defino x = 1500 - W porque rdrobust pone el tratamiento a la derecha del corte.
t5  <- mp %>% filter(anio <= 1925) %>% mutate(x = 1500 - pob1918, z = as.integer(x >= 0))
w60 <- t5 %>% filter(abs(x) <= 60)
fe  <- model.matrix(~ factor(anio), t5)[, -1]
rd  <- function(y, fuzzy = NULL, covs = NULL)
  rdrobust(y, t5$x, c = 0, h = 60, kernel = "uniform", p = 1, covs = covs,
           cluster = t5$id_mun, vce = "hc1", fuzzy = fuzzy)
summary(rd(t5$log_gasto_pc, covs = fe))     

# Lo mismo con MCO en una linea. Lo pongo en una funcion porque los tres modelos (forma reducida,
# primera etapa y 2SLS) se vuelven a estimar en (2.c) con otra muestra.
tres <- function(d, ef = NULL) list(
  rf = feols(log_gasto_pc ~ z + x + z:x, d, fixef = ef, cluster = ~id_mun),
  fs = feols(democracia_directa ~ z + x + z:x, d, fixef = ef, cluster = ~id_mun),
  iv = feols(log_gasto_pc ~ x + z:x | democracia_directa ~ z, d, fixef = ef, cluster = ~id_mun))
e2 <- tres(w60, "anio")
etable(e2)

# Tabla de (2.a). La armo a mano con tibble y kable porque mezcla rdrobust, MCO y los numeros del
# paper, y no encontré otra forma de juntarlos. Stargazer no me dejaba.
# Ocupo dos ayudas: fmt escribe "coeficiente (error estandar)" con tres decimales y rdv()
# corre rd y devuelve esa celda.
fmt <- function(b, s) sprintf("%.3f (%.3f)", b, s)
rdv <- function(y, ...) { m <- rd(y, ...); fmt(m$coef[1], m$se[1]) }
tabla2a <- tibble(
  Panel = c("A. Forma reducida", "B. Primera etapa", "C. Efecto (IV)"),
  `rdrobust sin EF`   = c(rdv(t5$log_gasto_pc), rdv(t5$democracia_directa), rdv(t5$log_gasto_pc, fuzzy = t5$democracia_directa)),
  `rdrobust con EF`   = c(rdv(t5$log_gasto_pc, covs = fe), rdv(t5$democracia_directa, covs = fe), rdv(t5$log_gasto_pc, fuzzy = t5$democracia_directa, covs = fe)),
  `MCO / 2SLS con EF` = c(fmt(coef(e2$rf)["z"], se(e2$rf)["z"]), fmt(coef(e2$fs)["z"], se(e2$fs)["z"]), fmt(coef(e2$iv)["fit_democracia_directa"], se(e2$iv)["fit_democracia_directa"])),
  Paper = c("-0.292 (0.188)", "0.452 (0.106)", "-0.645 (0.411)"))
tabla2a
kable(tabla2a, "latex", booktabs = TRUE) %>% writeLines("tablas/tabla2a_tablaV.tex")

# Saco las magnitudes que ocupo para interpretar
b <- c(rf = coef(e2$rf)[["z"]], fs = coef(e2$fs)[["z"]], iv = coef(e2$iv)[["fit_democracia_directa"]])
100 * (exp(b[c("rf", "iv")]) - 1)                       # efectos en %
w60 %>% group_by(z) %>% summarise(D = mean(democracia_directa), n = n())
b / sd(w60$log_gasto_pc)                                # en desviaciones estandar

# Variantes 
# Para la variante (3) construyo la ventana con la poblacion del anio anterior,
# con lo que entran todos los anios 1919-1938. Como ya tengo tres(), solo la llamo con cada muestra.

w_t1 <- mp %>% mutate(x = 1500 - pob_rezagada, z = as.integer(x >= 0)) %>% filter(abs(x) <= 60)
e1 <- tres(w60); e3 <- tres(w_t1, "anio")
etable(e1$rf, e2$rf, e3$rf, e1$fs, e2$fs, e3$fs, e1$iv, e2$iv, e3$iv, keep = c("z", "democracia"))

# Tabla de (2.c). Decidi armarla con tibble y kable, igual que la de (2.a), y no con modelsummary:
# modelsummary genera otro formato y no quería tener dos modelos distintos.
fila <- function(e, nombre, d) tibble(Especificacion = nombre,
  `Forma reducida` = fmt(coef(e$rf)["z"], se(e$rf)["z"]), `Primera etapa` = fmt(coef(e$fs)["z"], se(e$fs)["z"]),
  `Efecto (IV)` = fmt(coef(e$iv)["fit_democracia_directa"], se(e$iv)["fit_democracia_directa"]), N = nobs(e$rf), Municipios = n_distinct(d$id_mun))
tabla2c <- bind_rows(fila(e1, "(1) Pob. 1918, sin EF", w60), fila(e2, "(2) Pob. 1918, con EF", w60),
                     fila(e3, "(3) Pob. t-1, con EF", w_t1))
tabla2c
kable(tabla2c, "latex", booktabs = TRUE, format.args = list(big.mark = ",")) %>% writeLines("tablas/tabla2c_variantes.tex")
# Cuento cuanto de la variacion en (3) es del mismo municipio: anios que esta en la ventana, si aparece
# de los dos lados del corte y si cambia de regimen.
w_t1 %>% group_by(id_mun) %>% summarise(anios = n(), lados = n_distinct(z), reg = n_distinct(democracia_directa)) %>%
  summarise(mun = n(), anios_prom = mean(anios), ambos_lados = sum(lados == 2), cambian_regimen = sum(reg == 2))


# McCrary sobre la poblacion en t-1. Pongo el corte en 1,501 porque la prueba compara "menor
# que" contra "mayor o igual" y 1,500 todavia es elegible. La corro con el ancho de banda del paper
# (1,187) y luego dejo que la prueba elija el suyo.
x_t1 <- mp$pob_rezagada[!is.na(mp$pob_rezagada)]
mc   <- DCdensity(x_t1, cutpoint = 1501, bw = 1187, plot = FALSE, ext.out = TRUE)
# theta es el salto en el log de la densidad en el corte (el estadistico de la prueba), se su error
# estandar y p el p-value. Vienen en la lista que devuelve DCdensity con ext.out = TRUE.
c(theta = mc$theta, se = mc$se, p = mc$p)
DCdensity(x_t1, cutpoint = 1501, plot = FALSE, ext.out = TRUE)[c("bw", "theta", "p")]

# Grafica. No ocupo la grafica directa de DCdensity porque dibuja todo el rango de poblacion y el
# ajuste queda ilegible.
celdas <- as_tibble(mc$data) %>% filter(between(cellmp, 300, 3500))
ajuste <- function(x0, izq) {
  d <- filter(celdas, (cellmp < 1501) == izq)
  predict(lm(cellval ~ cellmp, d, weights = pmax(0, 1 - abs(d$cellmp - x0) / 1187)), tibble(cellmp = x0))
}
curvas <- bind_rows(tibble(cellmp = seq(1501, 314, -10), izq = TRUE),
                    tibble(cellmp = seq(1501, 2688, 10), izq = FALSE)) %>%
  mutate(f = map2_dbl(cellmp, izq, ajuste))
ggplot(celdas, aes(cellmp, cellval)) + geom_point(size = 0.8, alpha = 0.6) +
  geom_line(data = curvas, aes(y = f, group = izq), linewidth = 1) +
  geom_vline(xintercept = 1501, linetype = "dashed") +
  labs(title = "Prueba de McCrary, poblacion en t-1", x = "Poblacion en t-1", y = "Densidad estimada")
ggsave("figuras/fig3_mccrary_t1.pdf", width = 6.5, height = 4)

# Falsificacion.
# Con map_dfr() recorro las cuatro variables: paste y as.formula arman la formula con cada nombre,
# y cada vuelta devuelve un renglon con media, salto, error estandar y p-value.
pre <- c("log_gasto_pc1918", "prop_organizados1917", "prop_izquierda1917", "base_gravable_real1918")
w60 <- w60 %>% mutate(base_gravable_real1918 = base_gravable_real1918 / 1000)   # en miles
tabla3b <- map_dfr(pre, function(v) {
  m <- feols(as.formula(paste(v, "~ z + x + z:x | anio")), w60, cluster = ~id_mun)
  tibble(variable = v, media = mean(w60[[v]]), salto = coef(m)["z"], ee = se(m)["z"], p = pvalue(m)["z"])
})
tabla3b
kable(tabla3b, "latex", booktabs = TRUE, digits = 3) %>% writeLines("tablas/tabla3b_falsificacion.tex")

# Cortes placebo con la especificacion de (2.a). Como son cinco cortes con el mismo procedimiento,
# lo pongo en placebo: elige la muestra, recentra x en el corte, estima y devuelve un renglon; map_dfr
# la aplica a cada corte y apila.
placebo <- function(c0) {
  d <- if (c0 == 1500) t5 else filter(t5, if (c0 < 1500) pob1918 <= 1500 else pob1918 > 1500)
  d <- d %>% mutate(x = c0 - pob1918, z = as.integer(x >= 0)) %>% filter(abs(x) <= 60)
  m <- feols(log_gasto_pc ~ z + x + z:x | anio, d, cluster = ~id_mun)
  tibble(corte = c0, salto = coef(m)["z"], ee = se(m)["z"], p = pvalue(m)["z"], n = nobs(m), mun = n_distinct(d$id_mun))
}
tabla3c <- map_dfr(c(1300, 1400, 1500, 1600, 1700), placebo)
tabla3c
kable(tabla3c, "latex", booktabs = TRUE, digits = 3) %>% writeLines("tablas/tabla3c_placebo.tex")
ggplot(tabla3c, aes(corte, salto)) + geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(ymin = salto - 1.96 * ee, ymax = salto + 1.96 * ee)) +
  labs(title = "Cortes placebo", x = "Corte", y = "Salto en log gasto (IC 95%)")
ggsave("figuras/fig4_placebo.pdf", width = 6.5, height = 4)

