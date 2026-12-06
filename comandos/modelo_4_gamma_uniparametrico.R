# Modelo 4: Gamma uniparamétrico - A priori de Referencia (Bernardo) ---------------------------
# Nota para implementación no conjugada:
# - Intervalo HPD usando función cuantil numérica q.post + TeachingDemos::hpd(q.post, conf = 0.95, a = ..., b = ...)
# - Muestreo de rechazo con bucle while hasta alcanzar exactamente m = 5000 valores aceptados.
