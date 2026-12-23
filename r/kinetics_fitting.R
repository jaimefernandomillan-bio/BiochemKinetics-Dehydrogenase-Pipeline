# Módulo 3: Ajuste bioestadístico de Michaelis-Menten
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2", repos = "https://cloud.r-project.org")
}
library(ggplot2)

# 1. Leer datos generados por MATLAB
datos <- read.csv("data/synthetic_kinetics.csv")

# 2. Valores iniciales automáticos para nls()
vmax_init <- max(datos$Velocidad)
km_init   <- median(datos$Sustrato)

# 3. Ajuste no lineal (Non-linear Least Squares)
modelo <- nls(
  Velocidad ~ (Vmax * Sustrato) / (Km + Sustrato),
  data = datos,
  start = list(Vmax = vmax_init, Km = km_init)
)

# Resumen, errores estándar e intervalos de confianza al 95%
resumen <- summary(modelo)
ic_95   <- confint(modelo, level = 0.95)

cat("=== Parámetros ajustados de Michaelis-Menten ===\n")
print(resumen$coefficients)
cat("\n=== Intervalos de confianza al 95% ===\n")
print(ic_95)

# 4. Curva directa de Michaelis-Menten
s_grid <- data.frame(
  Sustrato = seq(0, max(datos$Sustrato), length.out = 200)
)
s_grid$Velocidad <- predict(modelo, newdata = s_grid)

vmax_est <- coef(modelo)["Vmax"]
km_est   <- coef(modelo)["Km"]
etiqueta <- sprintf("Vmax = %.3f mM/s\nKm = %.3f mM", vmax_est, km_est)

p_mm <- ggplot(datos, aes(x = Sustrato, y = Velocidad)) +
  geom_point(color = "#1f4e79", size = 3, alpha = 0.85) +
  geom_line(data = s_grid, aes(x = Sustrato, y = Velocidad),
            color = "#c0392b", linewidth = 1.1) +
  annotate("text", x = max(datos$Sustrato) * 0.65, y = max(datos$Velocidad) * 0.25,
           label = etiqueta, hjust = 0, size = 4, fontface = "bold") +
  labs(
    title = "Ajuste no lineal de Michaelis-Menten",
    subtitle = "Datos sintéticos simulados en MATLAB y ajustados con nls() en R",
    x = "Concentración de sustrato [S] (mM)",
    y = "Velocidad inicial v0 (mM/s)"
  ) +
  theme_minimal(base_size = 13)

ggsave("output/michaelis_menten_plot.png", plot = p_mm, width = 7, height = 5, dpi = 300)

# 5. Linealización de Lineweaver-Burk (1/v0 vs 1/[S])
datos_lb <- subset(datos, Sustrato > 0 & Velocidad > 0)
datos_lb$inv_S <- 1 / datos_lb$Sustrato
datos_lb$inv_v <- 1 / datos_lb$Velocidad

p_lb <- ggplot(datos_lb, aes(x = inv_S, y = inv_v)) +
  geom_point(color = "#2e7d32", size = 3, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, level = 0.95, color = "#1b5e20", fill = "#a5d6a7") +
  labs(
    title = "Linealización de Lineweaver-Burk",
    subtitle = "Regresión lineal con intervalo de confianza al 95%",
    x = "1 / [S] (1/mM)",
    y = "1 / v0 (s/mM)"
  ) +
  theme_minimal(base_size = 13)

ggsave("output/lineweaver_burk_plot.png", plot = p_lb, width = 7, height = 5, dpi = 300)
cat("\nGráficas guardadas en la carpeta output/.\n")
