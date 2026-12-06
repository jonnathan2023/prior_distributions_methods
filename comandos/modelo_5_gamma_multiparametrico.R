# Modelo 5: Gamma multiparamétrico (2 parámetros) - A priori de Potencia (Power Priors) ----
# Nota de implementación no conjugada:
# - Posterior conjunta f(alpha, beta | y, y0, a0) factorizada como f(alpha | y, y0, a0) * f(beta | alpha, y, y0, a0)
# - Constante de normalización k de la marginal de alpha mediante integrate()
# - Intervalo HPD marginal usando función cuantil numérica q.post + TeachingDemos::hpd(q.post, ...)
# - Muestreo de rechazo con bucle while hasta completar exactamente m = 5000 valores aceptados
#   y muestreo por composición para beta | alpha ~ Gamma(n* alpha + c0, S* + d0).

library(ggplot2)
library(TeachingDemos)

## 1. Datos históricos (y0) y actuales (y) simulados (confiabilidad de válvulas hidráulicas) ----
# Variable: tiempo hasta falla (en cientos de horas de operación continua), y_i | (alpha, beta) ~ G(alpha, beta)
# Datos históricos (generación anterior, n0 = 60) y datos actuales (nueva línea, n = 15)
alpha.hist.true <- 3.0
beta.hist.true  <- 0.60   # media histórica verdadera = 5.00 (cientos de horas)

alpha.true <- 3.5
beta.true  <- 0.65        # media actual verdadera = 5.3846 (cientos de horas)
mu.true    <- alpha.true / beta.true

RNGkind(sample.kind = "Rejection")
set.seed(2026)
n0 <- 60
y0 <- rgamma(n0, shape = alpha.hist.true, rate = beta.hist.true)

set.seed(2027)
n <- 15
y <- rgamma(n, shape = alpha.true, rate = beta.true)

# Estadísticos suficientes: S = sum(y_i), P = sum(log(y_i))
S0 <- sum(y0); P0 <- sum(log(y0)); y0.bar <- mean(y0)
S  <- sum(y);  P  <- sum(log(y));  y.bar  <- mean(y)

cat("=== Resumen de datos ===\n")
cat(sprintf("Históricos (n0 = %d): media = %.4f, DE = %.4f, S0 = %.4f, P0 = %.4f\n",
            n0, y0.bar, sd(y0), S0, P0))
cat(sprintf("Actuales   (n  = %d): media = %.4f, DE = %.4f, S  = %.4f, P  = %.4f\n",
            n, y.bar, sd(y), S, P))

## 2. A priori inicial f0(alpha, beta) = G(c1, d1) * G(c0, d0) débilmente informativa y propia ----
# Con c1 = 1, d1 = 0.01 y c0 = 1, d0 = 0.01 equivale a exponenciales independientes E(0.01)
c1 <- 1; d1 <- 0.01
c0 <- 1; d0 <- 0.01

## 3. Funciones auxiliares para la posterior y la a priori de potencia (integrando beta analíticamente) ----
### Log-núcleo marginal de alpha dado (n_eff, S_eff, P_eff) --------------------
log_nucleo_alpha <- function(alpha, n_eff, S_eff, P_eff) {
  lgamma(n_eff * alpha + c0) -
    n_eff * lgamma(alpha) -
    (n_eff * alpha + c0) * log(S_eff + d0) +
    (c1 - 1) * log(alpha) +
    (alpha - 1) * P_eff -
    d1 * alpha
}

### Constructor de la densidad marginal normalizada de alpha con integrate() ----
construir_marginal_alpha <- function(n_eff, S_eff, P_eff, upper_init = 30) {
  opt_mode <- optimize(
    function(a) log_nucleo_alpha(a, n_eff, S_eff, P_eff),
    interval = c(0.05, upper_init),
    maximum = TRUE,
    tol = 1e-10
  )
  a_mode <- opt_mode$maximum
  log_max <- opt_mode$objective

  # Curvatura local para delimitar soporte efectivo con precisión numérica
  eps <- 1e-4
  d2 <- (log_nucleo_alpha(a_mode + eps, n_eff, S_eff, P_eff) -
           2 * log_max +
           log_nucleo_alpha(a_mode - eps, n_eff, S_eff, P_eff)) / (eps^2)
  sd_approx <- if (is.finite(d2) && d2 < 0) sqrt(-1 / d2) else max(0.5, a_mode)

  a_low  <- max(1e-4, a_mode - 8 * sd_approx)
  a_high <- a_mode + 10 * sd_approx

  nucleo <- function(a) {
    exp(log_nucleo_alpha(a, n_eff, S_eff, P_eff) - log_max)
  }

  int_res <- integrate(nucleo, lower = a_low, upper = a_high, rel.tol = 1e-10)
  k <- 1 / int_res$value

  dens <- function(a) k * nucleo(a)
  log_Z <- log_max + log(int_res$value)  # log de la integral sin escalar

  list(
    dens = dens,
    nucleo = nucleo,
    k = k,
    log_Z = log_Z,
    mode = a_mode,
    sd_approx = sd_approx,
    low = a_low,
    high = a_high
  )
}

### Función de muestreo de rechazo (bucle while hasta completar exactamente m = 5000 valores aceptados) ----
# seguida de muestreo por composición para beta | alpha
muestrear_posterior <- function(n_eff, S_eff, P_eff, marg, m = 5000, seed = 500) {
  # Envolvente Gamma g(alpha) con colas más pesadas que la marginal objetivo:
  # Para asegurar acotación en cola derecha, rate_g < K_f = n_eff * log(S_eff / n_eff) - P_eff + d1
  K_f <- n_eff * log((S_eff + d0) / n_eff) - P_eff + d1
  rate_init  <- marg$mode / (2.5 * marg$sd_approx^2)
  rate_g     <- min(rate_init, 0.5 * K_f)
  shape_g    <- max(1.05, marg$mode * rate_g)
  if (shape_g >= n_eff + c1 - 0.5) {
    shape_g <- 0.5 * (n_eff + c1)
    rate_g  <- shape_g / marg$mode
  }

  # Constante envolvente M = 1.05 * max(f(alpha) / g(alpha))
  ratio_fn <- function(a) marg$dens(a) / dgamma(a, shape = shape_g, rate = rate_g)
  opt_M <- optimize(ratio_fn, interval = c(marg$low, marg$high), maximum = TRUE, tol = 1e-8)
  M <- 1.05 * opt_M$objective

  RNGkind(sample.kind = "Rejection")
  set.seed(seed)
  alpha.sim <- numeric(m)
  aceptados <- 0L
  intentos  <- 0L

  while (aceptados < m) {
    a_prop <- rgamma(1, shape = shape_g, rate = rate_g)
    u <- runif(1)
    intentos <- intentos + 1L
    if (a_prop > 0 && u <= marg$dens(a_prop) / (M * dgamma(a_prop, shape = shape_g, rate = rate_g))) {
      aceptados <- aceptados + 1L
      alpha.sim[aceptados] <- a_prop
    }
  }

  # Muestreo por composición: beta | alpha, y, y0, a0 ~ Gamma(n_eff * alpha + c0, S_eff + d0)
  beta.sim <- rgamma(m, shape = n_eff * alpha.sim + c0, rate = S_eff + d0)
  mu.sim   <- alpha.sim / beta.sim

  list(
    alpha = alpha.sim,
    beta = beta.sim,
    mu = mu.sim,
    tasa_aceptacion = m / intentos,
    intentos = intentos,
    M = M,
    shape_g = shape_g,
    rate_g = rate_g
  )
}

### Función completa de inferencia marginal exacta (para alpha) y Rao-Blackwellizada (para beta) ----
resumen_escenario <- function(a0, m = 5000, seed = 500) {
  n_eff <- n + a0 * n0
  S_eff <- S + a0 * S0
  P_eff <- P + a0 * P0

  marg <- construir_marginal_alpha(n_eff, S_eff, P_eff)

  # Momentos exactos de alpha por integración numérica
  media_a <- integrate(function(a) a * marg$dens(a), lower = marg$low, upper = marg$high, rel.tol = 1e-9)$value
  m2_a    <- integrate(function(a) a^2 * marg$dens(a), lower = marg$low, upper = marg$high, rel.tol = 1e-9)$value
  var_a   <- m2_a - media_a^2
  de_a    <- sqrt(var_a)
  moda_a  <- marg$mode

  # CDF y función cuantil numérica q.post para alpha
  F.post.a <- function(x) {
    if (x <= marg$low) return(0)
    if (x >= marg$high) return(1)
    integrate(marg$dens, lower = marg$low, upper = x, rel.tol = 1e-9)$value
  }
  q.post.a <- function(p) {
    uniroot(function(x) F.post.a(x) - p, interval = c(marg$low, marg$high), tol = 1e-8)$root
  }

  mediana_a <- q.post.a(0.5)
  ic_cent_a <- c(q.post.a(0.025), q.post.a(0.975))
  ic_hpd_a  <- TeachingDemos::hpd(q.post.a, conf = 0.95)

  # Simulación por muestreo de rechazo (alpha) + composición (beta | alpha)
  sim <- muestrear_posterior(n_eff, S_eff, P_eff, marg, m = m, seed = seed)

  # Marginal de beta (Rao-Blackwellizada exacta sobre la muestra de alpha)
  dens_b <- function(b) {
    sapply(b, function(bv) mean(dgamma(bv, shape = n_eff * sim$alpha + c0, rate = S_eff + d0)))
  }
  F.post.b <- function(b) {
    mean(pgamma(b, shape = n_eff * sim$alpha + c0, rate = S_eff + d0))
  }
  b_low  <- max(1e-4, min(sim$beta) * 0.5)
  b_high <- max(sim$beta) * 1.5
  q.post.b <- function(p) {
    uniroot(function(x) F.post.b(x) - p, interval = c(b_low, b_high), tol = 1e-7)$root
  }

  media_b   <- mean(sim$beta)
  de_b      <- sd(sim$beta)
  mediana_b <- q.post.b(0.5)
  moda_b    <- optimize(dens_b, interval = c(quantile(sim$beta, 0.1), quantile(sim$beta, 0.9)),
                        maximum = TRUE, tol = 1e-6)$maximum
  ic_cent_b <- c(q.post.b(0.025), q.post.b(0.975))
  ic_hpd_b  <- TeachingDemos::hpd(q.post.b, conf = 0.95)

  # Criterio DIC(a0) evaluado sobre la muestra posterior
  dev_fn <- function(a, b) {
    -2 * (n * a * log(b) - n * lgamma(a) + (a - 1) * P - b * S)
  }
  dev_sim  <- dev_fn(sim$alpha, sim$beta)
  E_dev    <- mean(dev_sim)
  dev_bar  <- dev_fn(media_a, media_b)
  pD       <- E_dev - dev_bar
  DIC      <- 2 * E_dev - dev_bar

  # Criterio MLC(a0) = -2 * log m(a0) para a0 > 0
  neg2_log_m <- NA_real_
  if (a0 > 0) {
    marg_prior <- construir_marginal_alpha(a0 * n0, a0 * S0, a0 * P0)
    # Constante logarítmica faltante de c0, d0, c1, d1 se cancela entre numerador y denominador
    log_m <- marg$log_Z - marg_prior$log_Z
    neg2_log_m <- -2 * log_m
  }

  list(
    a0 = a0, n_eff = n_eff, S_eff = S_eff, P_eff = P_eff,
    marg = marg, sim = sim, dens_b = dens_b,
    alpha_res = c(media = media_a, mediana = mediana_a, moda = moda_a, de = de_a,
                  q1 = ic_cent_a[1], q2 = ic_cent_a[2], hpd1 = ic_hpd_a[1], hpd2 = ic_hpd_a[2]),
    beta_res  = c(media = media_b, mediana = mediana_b, moda = moda_b, de = de_b,
                  q1 = ic_cent_b[1], q2 = ic_cent_b[2], hpd1 = ic_hpd_b[1], hpd2 = ic_hpd_b[2]),
    mu_res    = c(media = mean(sim$mu), mediana = median(sim$mu), de = sd(sim$mu),
                  q1 = unname(quantile(sim$mu, 0.025)), q2 = unname(quantile(sim$mu, 0.975))),
    DIC = DIC, pD = pD, neg2_log_m = neg2_log_m
  )
}

## 4. Evaluación principal en a0 = 0.50 (escenario de referencia intermedio) ----
res_base <- resumen_escenario(a0 = 0.50, m = 5000, seed = 500)
int_check <- integrate(res_base$marg$dens, lower = res_base$marg$low, upper = res_base$marg$high)$value

cat("\n=== Escenario principal: a0 = 0.50 ===\n")
cat(sprintf("Constante k (marginal alpha) = %.6f | Integral verificada = %.6f\n",
            res_base$marg$k, int_check))
cat(sprintf("Muestreo de rechazo (m = 5000): intentos = %d | tasa de aceptación = %.2f%%\n",
            res_base$sim$intentos, 100 * res_base$sim$tasa_aceptacion))
cat("Resumen marginal de alpha:\n"); print(round(res_base$alpha_res, 4))
cat("Resumen marginal de beta:\n");  print(round(res_base$beta_res, 4))
cat("Resumen marginal de mu = alpha/beta:\n"); print(round(res_base$mu_res, 4))

## 5. Verificación Monte Carlo (Rechazo, m = 5000) frente a integración numérica exacta para alpha ----
h_media_a <- mean(res_base$sim$alpha)
ee_media_a <- sd(res_base$sim$alpha) / sqrt(5000)
h_var_a <- var(res_base$sim$alpha)
prob_gt3_exact <- integrate(res_base$marg$dens, lower = 3, upper = res_base$marg$high, rel.tol = 1e-9)$value
h_prob_gt3 <- mean(res_base$sim$alpha > 3)
ee_prob_gt3 <- sqrt(var(res_base$sim$alpha > 3) / 5000)

cat("\n=== Verificación Muestreo de Rechazo vs. Integración Exacta (alpha, a0 = 0.50) ===\n")
print(data.frame(
  Cantidad = c("E[alpha|y,y0]", "Var(alpha|y,y0)", "P(alpha > 3|y,y0)"),
  Exacto = round(c(res_base$alpha_res["media"], res_base$alpha_res["de"]^2, prob_gt3_exact), 4),
  MC = round(c(h_media_a, h_var_a, h_prob_gt3), 4),
  EE_MC = c(round(ee_media_a, 4), NA, round(ee_prob_gt3, 4))
))

## 6. Análisis de sensibilidad según el parámetro de descuento a0 y valores guía (MLC y DIC) ----
a0_grid_sens <- c(0, 0.2, 0.5, 0.8, 1.0)
lista_sens <- lapply(a0_grid_sens, function(a0) resumen_escenario(a0, m = 5000, seed = 500))

tab_sens <- do.call(rbind, lapply(lista_sens, function(r) {
  data.frame(
    a0 = r$a0,
    n_eff = r$n_eff,
    alpha_media = round(r$alpha_res["media"], 4),
    alpha_de = round(r$alpha_res["de"], 4),
    alpha_IC95 = sprintf("[%.3f, %.3f]", r$alpha_res["q1"], r$alpha_res["q2"]),
    beta_media = round(r$beta_res["media"], 4),
    beta_de = round(r$beta_res["de"], 4),
    beta_IC95 = sprintf("[%.3f, %.3f]", r$beta_res["q1"], r$beta_res["q2"]),
    DIC = round(r$DIC, 3),
    MLC = ifelse(is.na(r$neg2_log_m), NA, round(r$neg2_log_m, 3))
  )
}))
cat("\n=== Sensibilidad frente al parámetro de descuento a0 ===\n")
print(tab_sens, row.names = FALSE)

### Grilla fina para ubicar el valor guía óptimo de a0 según MLC (-2 log m(a0)) ----
a0_fino <- seq(0.05, 1.00, by = 0.05)
mlc_vals <- sapply(a0_fino, function(a0) {
  mp <- construir_marginal_alpha(n + a0 * n0, S + a0 * S0, P + a0 * P0)
  m0 <- construir_marginal_alpha(a0 * n0, a0 * S0, a0 * P0)
  -2 * (mp$log_Z - m0$log_Z)
})
a0_opt_mlc <- a0_fino[which.min(mlc_vals)]
cat(sprintf("\nValor guía óptimo MLC: a0_opt_MLC = %.2f (-2 log m = %.3f)\n",
            a0_opt_mlc, min(mlc_vals)))

## 7. Dos únicos gráficos estándar con ggplot2: Actualización y Sensibilidad ----
### Gráfico 1: Actualización bayesiana (A priori de potencia a0 = 0.50, Verosimilitud marginal a0 = 0, Posterior a0 = 0.50) ----
marg_prior_05 <- construir_marginal_alpha(0.5 * n0, 0.5 * S0, 0.5 * P0)
sim_prior_05  <- muestrear_posterior(0.5 * n0, 0.5 * S0, 0.5 * P0, marg_prior_05, m = 5000, seed = 501)
dens_b_prior  <- function(b) sapply(b, function(bv) mean(dgamma(bv, shape = 0.5 * n0 * sim_prior_05$alpha + c0, rate = 0.5 * S0 + d0)))

res_a0_0 <- lista_sens[[1]] # a0 = 0 representa la evidencia pura de los datos actuales (bajo f0 casi plana)

grid_a <- seq(1.0, 7.5, length.out = 300)
grid_b <- seq(0.15, 1.50, length.out = 300)

df_act <- rbind(
  data.frame(
    valor = rep(grid_a, 3),
    densidad = c(marg_prior_05$dens(grid_a), res_a0_0$marg$dens(grid_a), res_base$marg$dens(grid_a)),
    curva = rep(c("A priori de potencia (a0 = 0.5)", "Evidencia actual (a0 = 0)", "Posterior (a0 = 0.5)"), each = length(grid_a)),
    parametro = "Parámetro de forma (alpha)"
  ),
  data.frame(
    valor = rep(grid_b, 3),
    densidad = c(dens_b_prior(grid_b), res_a0_0$dens_b(grid_b), res_base$dens_b(grid_b)),
    curva = rep(c("A priori de potencia (a0 = 0.5)", "Evidencia actual (a0 = 0)", "Posterior (a0 = 0.5)"), each = length(grid_b)),
    parametro = "Parámetro de tasa (beta)"
  )
)
df_act$curva <- factor(df_act$curva, levels = c("A priori de potencia (a0 = 0.5)", "Evidencia actual (a0 = 0)", "Posterior (a0 = 0.5)"))

df_vline <- data.frame(
  parametro = c("Parámetro de forma (alpha)", "Parámetro de tasa (beta)"),
  verdadero = c(alpha.true, beta.true)
)

p1 <- ggplot(df_act, aes(x = valor, y = densidad, color = curva, linetype = curva)) +
  geom_line(linewidth = 0.95) +
  geom_vline(data = df_vline, aes(xintercept = verdadero), linetype = "dotted", color = "grey30", linewidth = 0.8) +
  facet_wrap(~ parametro, scales = "free") +
  scale_color_manual(values = c("#7F8C8D", "#E67E22", "#1F4E79")) +
  labs(title = "Actualización bayesiana con A priori de Potencia (a0 = 0.5)",
       x = "Valor del parámetro", y = "Densidad marginal", color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

### Gráfico 2: Sensibilidad de las posteriores marginales de (alpha, beta) frente a a0 ----
df_sens_list <- lapply(lista_sens, function(r) {
  lbl <- paste0("a0 = ", sprintf("%.1f", r$a0))
  rbind(
    data.frame(valor = grid_a, densidad = r$marg$dens(grid_a), escenario = lbl, parametro = "Parámetro de forma (alpha)"),
    data.frame(valor = grid_b, densidad = r$dens_b(grid_b),    escenario = lbl, parametro = "Parámetro de tasa (beta)")
  )
})
df_sens <- do.call(rbind, df_sens_list)
df_sens$escenario <- factor(df_sens$escenario, levels = paste0("a0 = ", sprintf("%.1f", a0_grid_sens)))

p2 <- ggplot(df_sens, aes(x = valor, y = densidad, color = escenario, linetype = escenario)) +
  geom_line(linewidth = 0.9) +
  geom_vline(data = df_vline, aes(xintercept = verdadero), linetype = "dotted", color = "grey30", linewidth = 0.8) +
  facet_wrap(~ parametro, scales = "free") +
  scale_color_manual(values = c("#95A5A6", "#5DADE2", "#2E86C1", "#1F618D", "#154360")) +
  labs(title = "Sensibilidad de las posteriores marginales frente al descuento histórico a0",
       x = "Valor del parámetro", y = "Densidad marginal", color = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")
