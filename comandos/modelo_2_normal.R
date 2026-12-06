# Modelo 2: Normal con varianza conocida - Principio de Máxima Entropía (MEP) -------------------

library(ggplot2)
library(TeachingDemos)

## 1. Datos simulados (adaptación de Gelman et al., 2014, Cap. 2, Ej. 8)
sigma <- 20
sigma2 <- sigma^2
theta.true <- 150

RNGkind(sample.kind = "Rejection")
set.seed(2026)
y.100 <- rnorm(100, mean = theta.true, sd = sigma)
y <- y.100[1:10]

n <- length(y)
y.bar <- mean(y)
round(y, 2)
n
y.bar

## 2. A priori deducida por MEP con restricciones de desigualdad (KKT)
# Restricciones: E[(theta - 180)^2] <= 400 y E[theta] <= 164
mu.0 <- 164
tau2.0 <- 400 - (164 - 180)^2
tau.0 <- sqrt(tau2.0)
mu.0
tau2.0
tau.0

## 3. Distribución posterior (n = 10)
tau2.n <- 1 / (1 / tau2.0 + n / sigma2)
tau.n <- sqrt(tau2.n)
mu.n <- (mu.0 / tau2.0 + n * y.bar / sigma2) * tau2.n
w.prior <- (1 / tau2.0) / (1 / tau2.0 + n / sigma2)
mu.n
tau2.n
tau.n
w.prior

# Verificación numérica de la constante de normalización con integrate()
nucleo <- function(theta) {
  exp(-0.5 * ((theta - mu.0)^2 / tau2.0 + n * (theta - y.bar)^2 / sigma2))
}
k <- 1 / integrate(nucleo, lower = 50, upper = 250)$value
k

posterior <- function(theta) {
  k * nucleo(theta)
}
integrate(posterior, lower = 50, upper = 250)$value

## 4. Estimación puntual bajo funciones de pérdida (n = 10)
# Pérdida cuadrática (media posterior)
theta.est.1 <- mu.n
theta.est.1

# Pérdida valor absoluto (mediana posterior)
theta.est.2 <- qnorm(0.5, mean = mu.n, sd = tau.n)
theta.est.2

# Pérdida 0-1 (moda posterior / MAP)
theta.est.3 <- optimize(posterior, interval = c(mu.n - 20, mu.n + 20),
                        maximum = TRUE, tol = 1e-10)$maximum
theta.est.3

## 5. Intervalos de credibilidad al 95% (n = 10)
# Intervalo de credibilidad central
q1 <- qnorm(0.025, mean = mu.n, sd = tau.n)
q2 <- qnorm(0.975, mean = mu.n, sd = tau.n)
c(q1, q2)

# Intervalo de máxima densidad posterior (HPD)
ic.hpd <- hpd(qnorm, mean = mu.n, sd = tau.n, conf = 0.95)
ic.hpd

## 6. Simulación de Monte Carlo (n = 10)
m <- 5000
RNGkind(sample.kind = "Rejection")
set.seed(500)
theta.sim <- rnorm(m, mean = mu.n, sd = tau.n)

h.media <- mean(theta.sim)
ee.media <- sqrt(var(theta.sim) / m)
h.var <- var(theta.sim)
ic.mc <- quantile(theta.sim, probs = c(0.025, 0.975))

h.prob.160 <- mean(theta.sim < 160)
ee.prob.160 <- sqrt(var(theta.sim < 160) / m)

c(h.media = h.media, ee.media = ee.media, h.var = h.var,
  h.prob.160 = h.prob.160, ee.prob.160 = ee.prob.160)
ic.mc

## 7. Análisis de sensibilidad: muestra pequeña (n = 10) vs. muestra grande (n = 100)
n.g <- length(y.100)
y.bar.g <- mean(y.100)
tau2.n.g <- 1 / (1 / tau2.0 + n.g / sigma2)
tau.n.g <- sqrt(tau2.n.g)
mu.n.g <- (mu.0 / tau2.0 + n.g * y.bar.g / sigma2) * tau2.n.g
w.prior.g <- (1 / tau2.0) / (1 / tau2.0 + n.g / sigma2)
q1.g <- qnorm(0.025, mean = mu.n.g, sd = tau.n.g)
q2.g <- qnorm(0.975, mean = mu.n.g, sd = tau.n.g)

c(n.g = n.g, y.bar.g = y.bar.g, mu.n.g = mu.n.g, tau.n.g = tau.n.g,
  w.prior.g = w.prior.g, q1.g = q1.g, q2.g = q2.g)

## 8. Gráficos con ggplot2
grid.theta <- seq(115, 205, length.out = 600)
df.act <- data.frame(
  theta = rep(grid.theta, 3),
  densidad = c(
    dnorm(grid.theta, mean = mu.0, sd = tau.0),
    dnorm(grid.theta, mean = y.bar, sd = sigma / sqrt(n)),
    dnorm(grid.theta, mean = mu.n, sd = tau.n)
  ),
  curva = factor(
    rep(c("A priori MEP", "Verosimilitud (reescalada)", "Posterior (n = 10)"),
        each = length(grid.theta)),
    levels = c("A priori MEP", "Verosimilitud (reescalada)", "Posterior (n = 10)")
  )
)

p1 <- ggplot(df.act, aes(x = theta, y = densidad, color = curva, linetype = curva)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = theta.true, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#E67E22", "#1F4E79")) +
  labs(title = "Actualización bayesiana con a priori MEP (n = 10)",
       x = expression(theta ~ "(peso medio en lb)"), y = "Densidad",
       color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

p.mc <- ggplot(data.frame(theta = theta.sim), aes(x = theta)) +
  geom_histogram(aes(y = after_stat(density)), bins = 35,
                 fill = "#59A14F", color = "white", alpha = 0.65) +
  stat_function(fun = dnorm, args = list(mean = mu.n, sd = tau.n),
                color = "#1F4E79", linewidth = 1) +
  labs(title = "Simulación de Monte Carlo (m = 5000) vs. densidad exacta (n = 10)",
       x = expression(theta ~ "(peso medio en lb)"), y = "Densidad") +
  theme_minimal(base_size = 11)

df.sens <- data.frame(
  theta = rep(grid.theta, 3),
  densidad = c(
    dnorm(grid.theta, mean = mu.0, sd = tau.0),
    dnorm(grid.theta, mean = mu.n, sd = tau.n),
    dnorm(grid.theta, mean = mu.n.g, sd = tau.n.g)
  ),
  escenario = factor(
    rep(c("A priori MEP", "Posterior (n = 10)", "Posterior (n = 100)"),
        each = length(grid.theta)),
    levels = c("A priori MEP", "Posterior (n = 10)", "Posterior (n = 100)")
  )
)

p2 <- ggplot(df.sens, aes(x = theta, y = densidad, color = escenario, linetype = escenario)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = theta.true, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#2E86C1", "#1B4F72")) +
  labs(title = "Sensibilidad de la posterior frente al tamaño muestral",
       x = expression(theta ~ "(peso medio en lb)"), y = "Densidad",
       color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
