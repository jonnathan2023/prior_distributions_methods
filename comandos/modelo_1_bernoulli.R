# Modelo 1: Bernoulli - Emparejamiento de Momentos (Moment Matching) -----------

library(ggplot2)
library(TeachingDemos)

## 1. Datos históricos y calibración a priori por Emparejamiento de Momentos ----
# Caso de tumores en ratas de laboratorio (Gelman et al., 2014, Cap. 5.1, Tabla 5.1)
mu.0 <- 0.136
tau.0 <- 0.103
tau2.0 <- tau.0^2

### Fórmulas de emparejamiento de momentos para Beta(alpha, beta) --------------
suma.hp <- mu.0 * (1 - mu.0) / tau2.0 - 1
alpha.calc <- mu.0 * suma.hp
beta.calc <- (1 - mu.0) * suma.hp
c(suma.hp = suma.hp, alpha.calc = alpha.calc, beta.calc = beta.calc)

### Calibración adoptada reportada en Gelman et al. (2014, p. 103) -------------
alpha <- 1.4
beta <- 8.6

## 2. Datos del experimento actual (n = 14) y distribución posterior -----------
n <- 14
suma.y <- 4
y.bar <- suma.y / n

alpha.n <- alpha + suma.y
beta.n <- beta + n - suma.y
w.prior <- (alpha + beta) / (alpha + beta + n)
c(alpha.n = alpha.n, beta.n = beta.n, w.prior = w.prior)

### Verificación numérica de la constante de normalización k con integrate() ----
nucleo <- function(theta) {
  theta^(alpha.n - 1) * (1 - theta)^(beta.n - 1)
}
k <- 1 / integrate(nucleo, lower = 0, upper = 1)$value
k

posterior <- function(theta) {
  k * nucleo(theta)
}
integrate(posterior, lower = 0, upper = 1)$value

## 3. Estimación puntual bajo funciones de pérdida (n = 14) --------------------
### Pérdida cuadrática (media posterior) ---------------------------------------
theta.est.1 <- alpha.n / (alpha.n + beta.n)
theta.est.1

### Pérdida valor absoluto (mediana posterior) ---------------------------------
theta.est.2 <- qbeta(0.5, shape1 = alpha.n, shape2 = beta.n)
theta.est.2

### Pérdida 0-1 (moda posterior / MAP) -----------------------------------------
theta.est.3 <- (alpha.n - 1) / (alpha.n + beta.n - 2)
theta.est.3

## 4. Intervalos de credibilidad al 95% (n = 14) -------------------------------
### Intervalo de credibilidad central ------------------------------------------
q1 <- qbeta(0.025, shape1 = alpha.n, shape2 = beta.n)
q2 <- qbeta(0.975, shape1 = alpha.n, shape2 = beta.n)
c(q1, q2, amplitud = q2 - q1)

### Intervalo de máxima densidad posterior (HPD) -------------------------------
ic.hpd <- hpd(qbeta, shape1 = alpha.n, shape2 = beta.n, conf = 0.95)
c(ic.hpd, amplitud = ic.hpd[2] - ic.hpd[1])

## 5. Simulación de Monte Carlo (n = 14) ---------------------------------------
m <- 5000
RNGkind(sample.kind = "Rejection")
set.seed(500)
theta.sim <- rbeta(m, shape1 = alpha.n, shape2 = beta.n)

h.media <- mean(theta.sim)
ee.media <- sqrt(var(theta.sim) / m)
h.var <- var(theta.sim)

h.log <- mean(log(theta.sim))
ee.log <- sqrt(var(log(theta.sim)) / m)
log.exacto <- digamma(alpha.n) - digamma(alpha.n + beta.n)

h.prob.25 <- mean(theta.sim < 0.25)
ee.prob.25 <- sqrt(var(theta.sim < 0.25) / m)
prob.25.exacta <- pbeta(0.25, shape1 = alpha.n, shape2 = beta.n)

ic.mc <- quantile(theta.sim, probs = c(0.025, 0.975))

c(h.media = h.media, ee.media = ee.media, h.var = h.var,
  h.log = h.log, ee.log = ee.log, log.exacto = log.exacto,
  h.prob.25 = h.prob.25, ee.prob.25 = ee.prob.25, prob.25.exacta = prob.25.exacta)
ic.mc

## 6. Análisis de sensibilidad: muestra pequeña (n = 14) vs. muestra grande simulada (n = 200) ----
theta.true <- 0.28
n.g <- 200
RNGkind(sample.kind = "Rejection")
set.seed(100)
y.200 <- rbinom(n.g, size = 1, prob = theta.true)
suma.y.g <- sum(y.200)
y.bar.g <- mean(y.200)

alpha.n.g <- alpha + suma.y.g
beta.n.g <- beta + n.g - suma.y.g
w.prior.g <- (alpha + beta) / (alpha + beta + n.g)
media.g <- alpha.n.g / (alpha.n.g + beta.n.g)
de.g <- sqrt((alpha.n.g * beta.n.g) / ((alpha.n.g + beta.n.g)^2 * (alpha.n.g + beta.n.g + 1)))
q1.g <- qbeta(0.025, shape1 = alpha.n.g, shape2 = beta.n.g)
q2.g <- qbeta(0.975, shape1 = alpha.n.g, shape2 = beta.n.g)
ic.hpd.g <- hpd(qbeta, shape1 = alpha.n.g, shape2 = beta.n.g, conf = 0.95)

c(n.g = n.g, suma.y.g = suma.y.g, y.bar.g = y.bar.g,
  alpha.n.g = alpha.n.g, beta.n.g = beta.n.g, w.prior.g = w.prior.g,
  media.g = media.g, de.g = de.g, q1.g = q1.g, q2.g = q2.g,
  hpd1.g = ic.hpd.g[1], hpd2.g = ic.hpd.g[2])

## 7. Dos únicos gráficos con ggplot2: Actualización y Sensibilidad ------------
grid.theta <- seq(0.001, 0.70, length.out = 600)

df.act <- data.frame(
  theta = rep(grid.theta, 3),
  densidad = c(
    dbeta(grid.theta, shape1 = alpha, shape2 = beta),
    dbeta(grid.theta, shape1 = suma.y + 1, shape2 = n - suma.y + 1),
    dbeta(grid.theta, shape1 = alpha.n, shape2 = beta.n)
  ),
  curva = factor(
    rep(c("A priori BE(1.4, 8.6)", "Verosimilitud (reescalada)", "Posterior (n = 14)"),
        each = length(grid.theta)),
    levels = c("A priori BE(1.4, 8.6)", "Verosimilitud (reescalada)", "Posterior (n = 14)")
  )
)

p1 <- ggplot(df.act, aes(x = theta, y = densidad, color = curva, linetype = curva)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = y.bar, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#E67E22", "#1F4E79")) +
  labs(title = "Actualización bayesiana con a priori por Momentos (n = 14)",
       x = expression(theta ~ "(probabilidad de tumor)"), y = "Densidad",
       color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

df.sens <- data.frame(
  theta = rep(grid.theta, 3),
  densidad = c(
    dbeta(grid.theta, shape1 = alpha, shape2 = beta),
    dbeta(grid.theta, shape1 = alpha.n, shape2 = beta.n),
    dbeta(grid.theta, shape1 = alpha.n.g, shape2 = beta.n.g)
  ),
  escenario = factor(
    rep(c("A priori BE(1.4, 8.6)", "Posterior (n = 14)", "Posterior (n = 200)"),
        each = length(grid.theta)),
    levels = c("A priori BE(1.4, 8.6)", "Posterior (n = 14)", "Posterior (n = 200)")
  )
)

p2 <- ggplot(df.sens, aes(x = theta, y = densidad, color = escenario, linetype = escenario)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = theta.true, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#2E86C1", "#1B4F72")) +
  labs(title = "Sensibilidad de la posterior frente al tamaño muestral",
       x = expression(theta ~ "(probabilidad de tumor)"), y = "Densidad",
       color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
