# ==============================================================================
# Modelo 3: Exponencial — f(y|theta) = theta * exp(-theta * y)
# Método de construcción de la a priori: Quantile Matching (Método de Cuantiles)
# ==============================================================================

library(ggplot2)

# 1. Calibración de la distribución a priori Gamma por Quantile Matching -------
# Cuartiles elicitados del experto sobre la tasa de fallas theta (fallas / 100 h)
p.elicit <- c(0.25, 0.50, 0.75)
Q.elicit <- c(0.50, 1.00, 1.80)

# Mínimos cuadrados sobre la función cuantil de Gamma(alpha_0, beta_0)
perdida.cuantiles <- function(par) {
  a <- exp(par[1])
  b <- exp(par[2])
  q.teo <- qgamma(p.elicit, shape = a, rate = b)
  sum((q.teo - Q.elicit)^2)
}

opt.qm <- optim(
  par = c(0, 0),
  fn = perdida.cuantiles,
  method = "BFGS",
  control = list(reltol = 1e-12, maxit = 1000)
)

alpha.0 <- exp(opt.qm$par[1])
beta.0  <- exp(opt.qm$par[2])
sse.qm  <- opt.qm$value
Q.ajus  <- qgamma(p.elicit, shape = alpha.0, rate = beta.0)

media.0 <- alpha.0 / beta.0
de.0    <- sqrt(alpha.0) / beta.0
ic.0    <- qgamma(c(0.025, 0.975), shape = alpha.0, rate = beta.0)

cat("--- Distribución a priori Gamma (Quantile Matching) ---\n")
cat("alpha_0 =", round(alpha.0, 4), " beta_0 =", round(beta.0, 4),
    " SSE =", formatC(sse.qm, format = "e", digits = 3), "\n")
cat("Cuartiles ajustados:", paste(round(Q.ajus, 4), collapse = ", "), "\n")
cat("Media previa:", round(media.0, 4), " DE previa:", round(de.0, 4), "\n")
cat("IC 95% previo: [", round(ic.0[1], 4), ",", round(ic.0[2], 4), "]\n\n")

# 2. Simulación de datos bajo parámetro verdadero conocido ---------------------
# Datos simulados: Y_i | theta ~ E(theta) con theta_verdadero = 2.0
theta.true <- 2.0

RNGkind(sample.kind = "Rejection")
set.seed(2026)
y.100 <- rexp(100, rate = theta.true)
y <- y.100[1:10]

n     <- length(y)
sum.y <- sum(y)
y.bar <- mean(y)
mle.n <- 1 / y.bar

# 3. Distribución posterior (n = 10): conjugada Gamma e integrate() ------------
alpha.n <- alpha.0 + n
beta.n  <- beta.0 + sum.y
w.prior <- beta.0 / (beta.0 + sum.y)

nucleo <- function(theta) {
  theta^(alpha.n - 1) * exp(-beta.n * theta)
}
k <- 1 / integrate(nucleo, lower = 0, upper = Inf)$value
posterior <- function(theta) k * nucleo(theta)
int.check <- integrate(posterior, lower = 0, upper = Inf)$value

cat("--- Posterior exacta y verificación numérica (n = 10) ---\n")
cat("n =", n, " suma(y) =", round(sum.y, 4), " y_bar =", round(y.bar, 4),
    " EMV (1/y_bar) =", round(mle.n, 4), "\n")
cat("alpha_n =", round(alpha.n, 4), " beta_n =", round(beta.n, 4),
    " Peso previo (beta_0 / beta_n):", round(w.prior * 100, 1), "%\n")
cat("Constante k =", formatC(k, format = "e", digits = 4),
    " Integral posterior =", round(int.check, 6), "\n\n")

# 4. Estimación puntual bajo funciones de pérdida e intervalos al 95% ----------
theta.est.1 <- alpha.n / beta.n
theta.est.2 <- qgamma(0.5, shape = alpha.n, rate = beta.n)
theta.est.3 <- optimize(posterior, interval = c(0.01, 5),
                        maximum = TRUE, tol = 1e-10)$maximum
var.exact   <- alpha.n / (beta.n^2)
de.exact    <- sqrt(var.exact)

q1 <- qgamma(0.025, shape = alpha.n, rate = beta.n)
q2 <- qgamma(0.975, shape = alpha.n, rate = beta.n)

q.post <- function(p) qgamma(p, shape = alpha.n, rate = beta.n)
if (requireNamespace("TeachingDemos", quietly = TRUE)) {
  ic.hpd <- TeachingDemos::hpd(q.post, conf = 0.95)
} else {
  opt.hpd <- optimize(function(u) q.post(u + 0.95) - q.post(u),
                      interval = c(0, 0.05), tol = 1e-10)
  ic.hpd <- c(q.post(opt.hpd$minimum), q.post(opt.hpd$minimum + 0.95))
}

cat("--- Estimación puntual e intervalos al 95% (n = 10) ---\n")
cat("Pérdida cuadrática (Media):", round(theta.est.1, 4), "\n")
cat("Pérdida absoluta (Mediana):", round(theta.est.2, 4), "\n")
cat("Pérdida 0-1 (Moda / MAP):  ", round(theta.est.3, 4), "\n")
cat("IC central 95%: [", round(q1, 4), ",", round(q2, 4), "] (amplitud:", round(q2 - q1, 4), ")\n")
cat("IC HPD 95%:     [", round(ic.hpd[1], 4), ",", round(ic.hpd[2], 4), "] (amplitud:", round(ic.hpd[2] - ic.hpd[1], 4), ")\n\n")

# Gráfico 1: Actualización bayesiana (n = 10)
grid.theta <- seq(0.01, 3.8, length.out = 600)
df.act <- data.frame(
  theta = rep(grid.theta, 3),
  densidad = c(
    dgamma(grid.theta, shape = alpha.0, rate = beta.0),
    dgamma(grid.theta, shape = n + 1, rate = sum.y),
    dgamma(grid.theta, shape = alpha.n, rate = beta.n)
  ),
  curva = factor(
    rep(c("A priori Gamma (QM)", "Verosimilitud (reescalada)", "Posterior (n = 10)"),
        each = length(grid.theta)),
    levels = c("A priori Gamma (QM)", "Verosimilitud (reescalada)", "Posterior (n = 10)")
  )
)

p1 <- ggplot(df.act, aes(x = theta, y = densidad, color = curva, linetype = curva)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = mle.n, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#E67E22", "#1F4E79")) +
  labs(
    title = "Modelo 3 (Quantile Matching): actualización bayesiana (n = 10)",
    x = expression(theta ~ "(tasa de fallas por 100 h)"),
    y = "Densidad",
    color = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

# 5. Simulación de Monte Carlo (m = 5000) --------------------------------------
m <- 5000
RNGkind(sample.kind = "Rejection")
set.seed(500)
theta.sim <- rgamma(m, shape = alpha.n, rate = beta.n)

h.media  <- mean(theta.sim)
ee.media <- sqrt(var(theta.sim) / m)
h.var    <- var(theta.sim)

log.exact <- digamma(alpha.n) - log(beta.n)
h.log     <- mean(log(theta.sim))
ee.log    <- sqrt(var(log(theta.sim)) / m)

prob.gt2.exact <- pgamma(2, shape = alpha.n, rate = beta.n, lower.tail = FALSE)
h.prob.gt2     <- mean(theta.sim > 2)
ee.prob.gt2    <- sqrt(var(theta.sim > 2) / m)
ic.mc          <- quantile(theta.sim, probs = c(0.025, 0.975))

cat("--- Verificación Monte Carlo (m = 5000) ---\n")
cat("E[theta|y]       Exacto =", round(theta.est.1, 4), " MC =", round(h.media, 4), " EE =", round(ee.media, 4), "\n")
cat("Var(theta|y)     Exacto =", round(var.exact, 4),   " MC =", round(h.var, 4), "\n")
cat("E[log(theta)|y]  Exacto =", round(log.exact, 4),   " MC =", round(h.log, 4),   " EE =", round(ee.log, 4), "\n")
cat("P(theta > 2|y)   Exacto =", round(prob.gt2.exact, 4), " MC =", round(h.prob.gt2, 4), " EE =", round(ee.prob.gt2, 4), "\n")
cat("IC empírico MC 95%: [", round(ic.mc[1], 4), ",", round(ic.mc[2], 4), "]\n\n")

# 6. Comparación n pequeño (n = 10) vs. n grande (n = 100) ---------------------
n.g       <- length(y.100)
sum.y.g   <- sum(y.100)
y.bar.g   <- mean(y.100)
mle.g     <- 1 / y.bar.g
alpha.n.g <- alpha.0 + n.g
beta.n.g  <- beta.0 + sum.y.g
w.prior.g <- beta.0 / (beta.0 + sum.y.g)
media.g   <- alpha.n.g / beta.n.g
de.g      <- sqrt(alpha.n.g) / beta.n.g
q1.g      <- qgamma(0.025, shape = alpha.n.g, rate = beta.n.g)
q2.g      <- qgamma(0.975, shape = alpha.n.g, rate = beta.n.g)

cat("--- Sensibilidad al tamaño muestral (n = 10 vs n = 100) ---\n")
cat("n = 100: suma(y) =", round(sum.y.g, 4), " y_bar =", round(y.bar.g, 4),
    " EMV =", round(mle.g, 4), "\n")
cat("Posterior (n = 100): Media =", round(media.g, 4), " DE =", round(de.g, 4),
    " Peso previo =", round(w.prior.g * 100, 1), "%\n")
cat("IC 95% (n = 100): [", round(q1.g, 4), ",", round(q2.g, 4), "] (amplitud:", round(q2.g - q1.g, 4), ")\n")

# Gráfico 2: Sensibilidad n = 10 vs. n = 100
df.sens <- data.frame(
  theta = rep(grid.theta, 3),
  densidad = c(
    dgamma(grid.theta, shape = alpha.0, rate = beta.0),
    dgamma(grid.theta, shape = alpha.n, rate = beta.n),
    dgamma(grid.theta, shape = alpha.n.g, rate = beta.n.g)
  ),
  escenario = factor(
    rep(c("A priori Gamma (QM)", "Posterior (n = 10)", "Posterior (n = 100)"),
        each = length(grid.theta)),
    levels = c("A priori Gamma (QM)", "Posterior (n = 10)", "Posterior (n = 100)")
  )
)

p2 <- ggplot(df.sens, aes(x = theta, y = densidad, color = escenario, linetype = escenario)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = theta.true, linetype = "dotted", color = "grey30", linewidth = 0.8) +
  scale_color_manual(values = c("#7F8C8D", "#2E86C1", "#1B4F72")) +
  labs(
    title = "Modelo 3 (Quantile Matching): sensibilidad según tamaño muestral",
    x = expression(theta ~ "(tasa de fallas por 100 h)"),
    y = "Densidad",
    color = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

if (interactive()) {
  print(p1)
  print(p2)
}

cat("\nSCRIPT3_OK\n")
