# Modelo 4: Normal biparamétrico - A priori de Referencia (Bernardo & Berger) ----

library(ggplot2)

## 1. Datos simulados (adaptación de Gelman et al., 2014, Cap. 3, Sec. 3.2) ----
mu.true <- 25
sigma.true <- 10
sigma2.true <- sigma.true^2

RNGkind(sample.kind = "Rejection")
set.seed(2026)
y.100 <- rnorm(100, mean = mu.true, sd = sigma.true)
y <- y.100[1:10]

n <- length(y)
y.bar <- mean(y)
s2 <- var(y)
s <- sqrt(s2)

round(y, 2)
c(n = n, y.bar = y.bar, s2 = s2, s = s)

## 2. A priori de referencia de Bernardo & Berger para theta = (mu, sigma^2) ----
# Ordenamiento (mu, sigma): f(mu, sigma) proporcional a 1/sigma
# Por transformación jacobiana a (mu, sigma^2): f(mu, sigma^2) proporcional a 1/sigma^2
# Es impropia sobre R x (0, Inf), pero genera una posterior propia para n >= 2.

## 3. Distribución posterior marginal de mu e integración numérica (n = 10) ----
# Factorización:
#   sigma^2 | y ~ Inv-chi^2(n - 1, s^2)
#   mu | sigma^2, y ~ N(y.bar, sigma^2 / n)
# Marginal de interés:
#   mu | y ~ t_{n-1}(y.bar, s^2 / n)

se.mu <- s / sqrt(n)
nucleo.mu <- function(mu) {
  (1 + n * (mu - y.bar)^2 / ((n - 1) * s2))^(-n / 2)
}
k <- 1 / integrate(nucleo.mu, lower = -Inf, upper = Inf)$value
k

posterior.mu <- function(mu) {
  k * nucleo.mu(mu)
}
int.check <- integrate(posterior.mu, lower = -Inf, upper = Inf)$value
int.check

## 4. Estimación puntual bajo funciones de pérdida (n = 10) --------------------
### Pérdida cuadrática (media posterior) ---------------------------------------
esperado.mu <- function(mu) {
  mu * posterior.mu(mu)
}
mu.est.1 <- integrate(esperado.mu, lower = -Inf, upper = Inf)$value
mu.est.1

### Pérdida valor absoluto (mediana posterior) ---------------------------------
cuantiles.mu <- function(mu, q) {
  integrate(posterior.mu, lower = -Inf, upper = mu)$value - q
}
mu.est.2 <- uniroot(cuantiles.mu, interval = c(y.bar - 30, y.bar + 30),
                    q = 0.5, tol = 1e-10)$root
mu.est.2

### Pérdida 0-1 (moda posterior / MAP) -----------------------------------------
mu.est.3 <- optimize(posterior.mu, interval = c(y.bar - 20, y.bar + 20),
                     maximum = TRUE, tol = 1e-10)$maximum
mu.est.3

## 5. Intervalos de credibilidad al 95% para mu (n = 10) -----------------------
### Intervalo de credibilidad central (usando cuantiles numéricos y exactos t_{n-1}) ----
q1 <- uniroot(cuantiles.mu, interval = c(y.bar - 40, y.bar + 40),
              q = 0.025, tol = 1e-10)$root
q2 <- uniroot(cuantiles.mu, interval = c(y.bar - 40, y.bar + 40),
              q = 0.975, tol = 1e-10)$root
c(q1, q2, amplitud = q2 - q1)
y.bar + qt(c(0.025, 0.975), df = n - 1) * se.mu

### Intervalo de máxima densidad posterior (HPD) con q.post --------------------
q.post <- function(p, a, b) {
  uniroot(cuantiles.mu, interval = c(a, b), q = p, tol = 1e-10)$root
}
if (requireNamespace("TeachingDemos", quietly = TRUE)) {
  ic.hpd <- TeachingDemos::hpd(q.post, conf = 0.95, a = y.bar - 40, b = y.bar + 40)
} else {
  opt.hpd <- optimize(function(u) q.post(u + 0.95, y.bar - 40, y.bar + 40) -
                        q.post(u, y.bar - 40, y.bar + 40),
                      interval = c(0, 0.05), tol = 1e-10)
  ic.hpd <- c(q.post(opt.hpd$minimum, y.bar - 40, y.bar + 40),
              q.post(opt.hpd$minimum + 0.95, y.bar - 40, y.bar + 40))
}
c(ic.hpd, amplitud = ic.hpd[2] - ic.hpd[1])

## 6. Simulación conjunta de Monte Carlo por composición (n = 10) --------------
# Estrategia multiparamétrica (Gelman et al., 2014, Sec. 3.2):
# 1) sigma^2 | y ~ Inv-chi^2(n - 1, s^2) = (n - 1) * s^2 / chi^2_{n-1}
# 2) mu | sigma^2, y ~ N(y.bar, sigma^2 / n)
m <- 5000
RNGkind(sample.kind = "Rejection")
set.seed(500)
chi2.sim <- rchisq(m, df = n - 1)
sigma2.sim <- (n - 1) * s2 / chi2.sim
mu.sim <- rnorm(m, mean = y.bar, sd = sqrt(sigma2.sim / n))

### Valores analíticos exactos vs. Monte Carlo ---------------------------------
media.mu.exacta <- y.bar
var.mu.exacta <- ((n - 1) / (n - 3)) * (s2 / n)
media.s2.exacta <- ((n - 1) / (n - 3)) * s2
prob.25.exacta <- 1 - pt((25 - y.bar) / se.mu, df = n - 1)

h.mu <- mean(mu.sim)
ee.mu <- sqrt(var(mu.sim) / m)
h.var.mu <- var(mu.sim)
h.s2 <- mean(sigma2.sim)
ee.s2 <- sqrt(var(sigma2.sim) / m)
h.prob.25 <- mean(mu.sim > 25)
ee.prob.25 <- sqrt(var(mu.sim > 25) / m)
ic.mc.mu <- quantile(mu.sim, probs = c(0.025, 0.975))

c(media.exacta = media.mu.exacta, h.mu = h.mu, ee.mu = ee.mu,
  var.exacta = var.mu.exacta, h.var.mu = h.var.mu,
  s2.exacta = media.s2.exacta, h.s2 = h.s2, ee.s2 = ee.s2,
  prob.exacta = prob.25.exacta, h.prob.25 = h.prob.25, ee.prob.25 = ee.prob.25)
ic.mc.mu

## 7. Análisis de sensibilidad: muestra pequeña (n = 10) vs. muestra grande (n = 100) ----
n.g <- length(y.100)
y.bar.g <- mean(y.100)
s2.g <- var(y.100)
s.g <- sqrt(s2.g)
se.mu.g <- s.g / sqrt(n.g)
de.mu.marg <- sqrt(var.mu.exacta)
de.mu.marg.g <- sqrt(((n.g - 1) / (n.g - 3)) * (s2.g / n.g))

q1.g <- y.bar.g + qt(0.025, df = n.g - 1) * se.mu.g
q2.g <- y.bar.g + qt(0.975, df = n.g - 1) * se.mu.g

c(n.g = n.g, y.bar.g = y.bar.g, s2.g = s2.g,
  de.mu.marg = de.mu.marg, de.mu.marg.g = de.mu.marg.g,
  q1.g = q1.g, q2.g = q2.g, amp.g = q2.g - q1.g)

## 8. Dos únicos gráficos con ggplot2: Actualización y Sensibilidad ------------
grid.mu <- seq(8, 34, length.out = 600)
dens.t.n <- dt((grid.mu - y.bar) / se.mu, df = n - 1) / se.mu
dens.t.ng <- dt((grid.mu - y.bar.g) / se.mu.g, df = n.g - 1) / se.mu.g
dens.norm.cond <- dnorm(grid.mu, mean = y.bar, sd = se.mu)
prior.ref.nivel <- rep(0.015, length(grid.mu))

df.act <- data.frame(
  mu = rep(grid.mu, 3),
  densidad = c(prior.ref.nivel, dens.norm.cond, dens.t.n),
  curva = factor(
    rep(c("A priori de referencia plana",
          "Verosimilitud condicional (s^2 fijo)",
          "Posterior marginal t9 (n = 10)"),
        each = length(grid.mu)),
    levels = c("A priori de referencia plana",
               "Verosimilitud condicional (s^2 fijo)",
               "Posterior marginal t9 (n = 10)")
  )
)

p1 <- ggplot(df.act, aes(x = mu, y = densidad, color = curva, linetype = curva)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = mu.true, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#E67E22", "#1F4E79")) +
  labs(title = "Actualización bayesiana con a priori de referencia (n = 10)",
       x = expression(mu ~ "(media poblacional)"), y = "Densidad",
       color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

df.sens <- data.frame(
  mu = rep(grid.mu, 3),
  densidad = c(prior.ref.nivel, dens.t.n, dens.t.ng),
  escenario = factor(
    rep(c("A priori de referencia plana", "Posterior marginal (n = 10)", "Posterior marginal (n = 100)"),
        each = length(grid.mu)),
    levels = c("A priori de referencia plana", "Posterior marginal (n = 10)", "Posterior marginal (n = 100)")
  )
)

p2 <- ggplot(df.sens, aes(x = mu, y = densidad, color = escenario, linetype = escenario)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = mu.true, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#2E86C1", "#1B4F72")) +
  labs(title = "Sensibilidad de la posterior marginal frente al tamaño muestral",
       x = expression(mu ~ "(media poblacional)"), y = "Densidad",
       color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
