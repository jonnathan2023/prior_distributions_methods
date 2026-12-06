# Modelo 5: Gamma multiparamétrico (2 parámetros) - A priori de Potencia (Power Priors) --------
# Nota para implementación no conjugada:
# - Intervalo HPD marginal usando función cuantil numérica q.post + TeachingDemos::hpd(q.post, ...)
# - Muestreo de rechazo con bucle while hasta completar exactamente m = 5000 valores aceptados.
