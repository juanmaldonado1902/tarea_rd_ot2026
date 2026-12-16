# Tarea 3: Democracia directa y redistribucion
# Creador: Juan Pablo Maldonado
# Revisor: Arturo Aguilar

# Librerias
install.packages("jtools", type = "binary")
install <- function(packages){
  new.packages <- packages[!(packages %in% installed.packages()[, "Package"])]
  if (length(new.packages))
    install.packages(new.packages, dependencies = TRUE)
  sapply(packages, require, character.only = TRUE)
}
required.packages <- c("tidyverse","fixest","sandwich","car","stargazer","rdrobust","rdd","lmtest","AER","Formula")

install(required.packages)
install.packages("https://cran.r-project.org/src/contrib/Archive/rdd/rdd_0.57.tar.gz",
                 repos = NULL, type = "source")

library('jtools')
library('rdd')
# Crear sub-carpetas para guardar resultados y formato de graficas
walk(c("figuras", "tablas"), dir.create, showWarnings = FALSE)
theme_set(theme_minimal(base_size = 11))

# Abrir base de datos
panel <- read_csv("panel_municipios.csv", show_col_types = FALSE)
mp <- filter(panel, muestra_principal == 1)


# ====/// 1.a: OLS simple \\\=====
a19 <- filter(mp, anio == 1919)

m1a <- lm(log_gasto_pc ~ democracia_directa, data = a19)
se_m1a <- sqrt(diag(vcovHC(m1a, type = "HC1")))

stargazer(m1a, se = list(se_m1a), digits = 3, header = FALSE, table.placement = "!htbp",
          title = "Estimación de MCO simple", label = "tab:mco",
          notes = c("Errores estándar heterocedásticos (HC1). Significativo al *** 1%, ** 5%, * 10%"),
          out = "tablas/tabla1_mco.tex")

# ====/// 1.c: Grafica de 1a etapa simple \\\=====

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

# ====/// 1.d: Forma reducida simple \\\=====

m1d <- lm(log_gasto_pc ~ z + x + z:x, data = a19 %>% filter(abs(x) <= 300))
se_m1d <- sqrt(diag(vcovHC(m1d, type = "HC1")))
summ(m1d, robust = "HC1", digits = 4)


rectas <- tibble(x = -300:300, z = as.integer(x <= 0))
rectas$Y <- predict(m1d, newdata = rectas)
ggplot(bins, aes(bin, Y)) + geom_point() + geom_line(data = rectas, aes(x, Y, group = z)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = "Forma reducida en 1919", x = "Poblacion en 1918 - 1,500", y = "log gasto real per capita")
ggsave("figuras/fig2_forma_reducida_1919.pdf", width = 6.5, height = 4)


# ====/// 2.a: Replicacion Tabla 5 \\\=====

# Replico la Tabla V: poblacion de 1918, anios 1919-1925, ventana de 60, kernel uniforme.
# Defino x = 1500 - W porque rdrobust pone el tratamiento a la derecha del corte.
t5  <- mp %>% filter(anio <= 1925) %>% mutate(x = 1500 - pob1918, z = as.integer(x >= 0))
fe  <- model.matrix(~ factor(anio), t5)[, -1]

# Panel A: forma reducida
rf_rd <- rdrobust(t5$log_gasto_pc, t5$x, c = 0, h = 60, kernel = "uniform", p = 1,
                  covs = fe, cluster = t5$id_mun, vce = "hc1")
summary(rf_rd)

# Panel B: primera etapa
fs_rd <- rdrobust(t5$democracia_directa, t5$x, c = 0, h = 60, kernel = "uniform", p = 1,
                  covs = fe, cluster = t5$id_mun, vce = "hc1")
summary(fs_rd)

# Panel C: efecto de la democracia directa (RD difuso)
iv_rd <- rdrobust(t5$log_gasto_pc, t5$x, c = 0, h = 60, kernel = "uniform", p = 1,
                  fuzzy = t5$democracia_directa,
                  covs = fe, cluster = t5$id_mun, vce = "hc1")
summary(iv_rd)

# OLS con una sola linea
rf_mco <- feols(log_gasto_pc ~ z + x + z:x | anio, data = t5 %>% filter(abs(x)<=60), 
                cluster = ~id_mun)
summary(rf_mco)

# Tabla: cada coeficiente en un renglon y su error estandar abajo, entre parentesis
tabla2a <- data.frame(
  Panel = c("A. Forma reducida", "", "B. Primera etapa", "", "C. Efecto (IV)", ""),
  rdrobust = c(sprintf("%.3f", rf_rd$coef[1]), sprintf("(%.3f)", rf_rd$se[1]),
               sprintf("%.3f", fs_rd$coef[1]), sprintf("(%.3f)", fs_rd$se[1]),
               sprintf("%.3f", iv_rd$coef[1]), sprintf("(%.3f)", iv_rd$se[1])),
  MCO = c(sprintf("%.3f", coef(rf_mco)["z"]), sprintf("(%.3f)", se(rf_mco)["z"]),
          "", "", "", ""),
  Paper = c("-0.292", "(0.188)", "0.452", "(0.106)", "-0.645", "(0.411)"))
tabla2a
stargazer(tabla2a, summary = FALSE, rownames = FALSE, type = "latex", float = FALSE,
          out = "tablas/tabla2a_tablaV.tex")

# ====/// 2.c: Variantes \\\=====

# (1) Poblacion de 1918, sin efectos fijos de anio
rf1 <- rdrobust(t5$log_gasto_pc, t5$x, c = 0, h = 60, kernel = "uniform", p = 1,
                cluster = t5$id_mun, vce = "hc1")
fs1 <- rdrobust(t5$democracia_directa, t5$x, c = 0, h = 60, kernel = "uniform", p = 1,
                cluster = t5$id_mun, vce = "hc1")
iv1 <- rdrobust(t5$log_gasto_pc, t5$x, c = 0, h = 60, kernel = "uniform", p = 1,
                fuzzy = t5$democracia_directa, cluster = t5$id_mun, vce = "hc1")

# (3) Poblacion del anio anterior (t-1), con efectos fijos de anio, anios 1919-1938
t1 <- filter(mp, !is.na(pob_rezagada))
t1 <- mutate(t1, x = 1500 - pob_rezagada)
fe2 <- model.matrix(~ factor(anio), data = t1)[, -1]

rf3 <- rdrobust(t1$log_gasto_pc, t1$x, c = 0, h = 60, kernel = "uniform", p = 1,
                covs = fe2, cluster = t1$id_mun, vce = "hc1")
fs3 <- rdrobust(t1$democracia_directa, t1$x, c = 0, h = 60, kernel = "uniform", p = 1,
                covs = fe2, cluster = t1$id_mun, vce = "hc1")
iv3 <- rdrobust(t1$log_gasto_pc, t1$x, c = 0, h = 60, kernel = "uniform", p = 1,
                fuzzy = t1$democracia_directa,
                covs = fe2, cluster = t1$id_mun, vce = "hc1")

# Observaciones y municipios dentro de la ventana de 60
w60 <- filter(t5, abs(x) <= 60)
w60_t1 <- filter(t1, abs(x) <= 60)

# Tabla: una columna por especificacion; coeficiente y abajo su error estandar
tabla2c <- data.frame(
  Panel = c("A. Forma reducida", "", "B. Primera etapa", "", "C. Efecto (IV)", "",
            "Observaciones", "Municipios"),
  `(1) Pob. 1918, sin EF` = c(
    sprintf("%.3f", rf1$coef[1]), sprintf("(%.3f)", rf1$se[1]),
    sprintf("%.3f", fs1$coef[1]), sprintf("(%.3f)", fs1$se[1]),
    sprintf("%.3f", iv1$coef[1]), sprintf("(%.3f)", iv1$se[1]),
    format(nrow(w60), big.mark = ","), n_distinct(w60$id_mun)),
  `(2) Pob. 1918, con EF` = c(
    sprintf("%.3f", rf_rd$coef[1]), sprintf("(%.3f)", rf_rd$se[1]),
    sprintf("%.3f", fs_rd$coef[1]), sprintf("(%.3f)", fs_rd$se[1]),
    sprintf("%.3f", iv_rd$coef[1]), sprintf("(%.3f)", iv_rd$se[1]),
    format(nrow(w60), big.mark = ","), n_distinct(w60$id_mun)),
  `(3) Pob. t-1, con EF` = c(
    sprintf("%.3f", rf3$coef[1]), sprintf("(%.3f)", rf3$se[1]),
    sprintf("%.3f", fs3$coef[1]), sprintf("(%.3f)", fs3$se[1]),
    sprintf("%.3f", iv3$coef[1]), sprintf("(%.3f)", iv3$se[1]),
    format(nrow(w60_t1), big.mark = ","), n_distinct(w60_t1$id_mun)),
  check.names = FALSE)
tabla2c
stargazer(tabla2c, summary = FALSE, rownames = FALSE, type = "latex", float = FALSE,
          out = "tablas/tabla2c_variantes.tex")

# ====/// 3.a: McCrary \\\=====

pob_t1 <- mp$pob_rezagada[!is.na(mp$pob_rezagada)]
h <- 1187

# DCdensity separa "menor que el corte" de "mayor o igual". Como 1,500 todavia es
# elegible, pongo el corte en 1,501. Uso el ancho de banda del paper (1,187)
mccrary <- DCdensity(pob_t1, cutpoint = 1501, bw = h, plot = TRUE, ext.out = TRUE)

# Grafica. Uso los intervalos que construye DCdensity (cellmp = punto medio,
# cellval = densidad del intervalo)
celdas <- as_tibble(mccrary$data)

# Ajuste local lineal con kernel triangular, como en la prueba, a cada lado del corte.
puntos_izq <- seq(1501, 1501 - h, by = -10)
celdas_izq <- filter(celdas, cellmp < 1501)
puntos_der <- seq(1501, 1501 + h, by = 10)
celdas_der <- filter(celdas, cellmp >= 1501)

curvas <- data.frame()
for (p0 in puntos_izq) {
  pesos <- pmax(0, 1 - abs(celdas_izq$cellmp - p0) / h)
  ajuste <- lm(cellval ~ cellmp, data = celdas_izq, weights = pesos)
  f <- predict(ajuste, newdata = data.frame(cellmp = p0))
  curvas <- rbind(curvas, data.frame(cellmp = p0, f = f, lado = "izquierda"))
}
for (p0 in puntos_der) {
  pesos <- pmax(0, 1 - abs(celdas_der$cellmp - p0) / h)
  ajuste <- lm(cellval ~ cellmp, data = celdas_der, weights = pesos)
  f <- predict(ajuste, newdata = data.frame(cellmp = p0))
  curvas <- rbind(curvas, data.frame(cellmp = p0, f = f, lado = "derecha"))
}

# Solo grafico de 300 a 3,500 habitantes; con todo el rango no se ve el corte
celdas_graf <- celdas %>% filter(cellmp >= 300, cellmp <= 3500)

ggplot(celdas_graf, aes(x = cellmp, y = cellval)) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_line(data = curvas, aes(x = cellmp, y = f, group = lado), linewidth = 1) +
  geom_vline(xintercept = 1501, linetype = "dashed") +
  theme_minimal() +
  labs(title = "Prueba de McCrary, poblacion en t-1",
       x = "Poblacion en t-1", y = "Densidad estimada")
ggsave("figuras/fig3_mccrary_t1.pdf", width = 6.5, height = 4)


# ====/// 3.b: Test de falsificacion \\\=====

t5 <- mutate(t5, base_gravable_miles1918 = base_gravable_real1918 / 1000)
w60 <- filter(t5, abs(x) <= 60)

variables_previas <- c("log_gasto_pc1918", "prop_organizados1917",
                       "prop_izquierda1917", "base_gravable_miles1918")
nombres <- c("Log gasto per cápita en asistencia, 1918",
             "Proporción de ciudadanos organizados, 1917",
             "Proporción de voto de izquierda, 1917",
             "Base gravable real, 1918 (miles)")

tabla3b <- data.frame()
for (i in 1:4) {
  y <- t5[[variables_previas[i]]]
  m <- rdrobust(y, t5$x, c = 0, h = 60, kernel = "uniform", p = 1,
                covs = fe, cluster = t5$id_mun, vce = "hc1")
  renglon <- data.frame(Variable = nombres[i],
                        Salto = sprintf("%.3f", m$coef[1]),
                        SE = sprintf("%.3f", m$se[1]),
                        p = sprintf("%.3f", m$pv[1]))
  tabla3b <- rbind(tabla3b, renglon)
}
tabla3b
stargazer(tabla3b, summary = FALSE, rownames = FALSE,
          type = "latex", float = FALSE, out = "tablas/tabla3b_falsificacion.tex")

# ====/// 3.c: Cortes placebo \\\=====

cortes <- c(1300, 1400, 1500, 1600, 1700)
tabla3c <- data.frame()

for (corte in cortes) {
  # Recentro la poblacion en el corte: x >= 0 queda a la derecha para rdrobust
  muestra <- t5 %>% mutate(x = corte - pob1918)
  fe_c <- model.matrix(~ factor(anio), data = muestra)[, -1]
  
  m <- rdrobust(muestra$log_gasto_pc, muestra$x, c = 0, h = 60, kernel = "uniform", p = 1,
                covs = fe_c, cluster = muestra$id_mun, vce = "hc1")
  
  ventana <- filter(muestra, abs(x) <= 60)
  renglon <- data.frame(Corte = corte,
                        Salto = m$coef[1],
                        EE = m$se[1],
                        p = m$pv[1],
                        N = nrow(ventana),
                        Municipios = n_distinct(ventana$id_mun))
  tabla3c <- rbind(tabla3c, renglon)
}
tabla3c

# Tabla de LaTeX: los numeros como texto para que stargazer no los altere
tabla3c_tex <- data.frame(Corte = format(tabla3c$Corte, big.mark = ","),
                          Salto = sprintf("%.3f", tabla3c$Salto),
                          SE = sprintf("%.3f", tabla3c$EE),
                          p = sprintf("%.3f", tabla3c$p),
                          N = tabla3c$N,
                          Municipios = tabla3c$Municipios)
stargazer(tabla3c_tex, summary = FALSE, rownames = FALSE,
          type = "latex", float = FALSE, out = "tablas/tabla3c_placebo.tex")

ggplot(tabla3c, aes(x = Corte, y = Salto)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(ymin = Salto - 1.96 * EE, ymax = Salto + 1.96 * EE)) +
  theme_minimal() +
  labs(title = "Cortes placebo", x = "Corte", y = "Salto en log gasto (IC 95%)")
ggsave("figuras/fig4_placebo.pdf", width = 6.5, height = 4)