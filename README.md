# Métodos de Construcción de la Distribución a Priori

[![R](https://img.shields.io/badge/R-%3E%3D4.0-blue.svg)](https://www.r-project.org/)
[![Status](https://img.shields.io/badge/Estado-En%20desarrollo-blue.svg)]()
[![UNALM](https://img.shields.io/badge/UNALM-Estad%C3%ADstica%20Bayesiana-darkgreen.svg)](https://www.lamolina.edu.pe/)

Trabajo de investigación para el curso de **Estadística Bayesiana** (Ciclo 2026-II), Departamento de Estadística e Informática, **Universidad Nacional Agraria La Molina (UNALM)**.

---

## 📌 Descripción del Proyecto

El proyecto desarrolla el fundamento teórico, la clasificación taxonómica y la evaluación comparativa de **cinco métodos de construcción de distribuciones *a priori*** distintos de la regla estándar de Jeffreys y de la simple adopción por defecto de familias conjugadas, ilustrando luego el desempeño de cada método mediante un ejercicio independiente en **R**.

> **Alcance metodológico:** La comparación entre los cinco métodos se realiza **exclusivamente en el plano teórico** bajo cinco propiedades rigurosas. En la parte práctica, cada modelo paramétrico ilustra un único método (con datos muestrales, históricos y resúmenes expertos simulados o supuestos) para analizar actualización posterior, funciones de pérdida, intervalos de credibilidad y sensibilidad.

---

## 🔬 Estado y Componentes del Proyecto

### 1. Desarrollo Teórico (`informe/informe_final.Rmd`)
- [x] **Introducción, objetivos y alcance**
- [x] **Clasificación de distribuciones *a priori*** (contenido informativo, origen de la información y naturaleza constructiva)
- [x] **Propiedades teóricas fundamentales** (requerimiento de información externa, propiedad matemática/integrabilidad, invarianza ante reparametrizaciones continua y discreta, robustez ante mala especificación/colas y tratabilidad analítica)
- [x] **Protocolo de herramientas de análisis en R** (actualización gráfica, estimadores bajo pérdidas cuadrática, absoluta y 0–1, intervalos central y HPD al 95%, y análisis de sensibilidad)
- [x] **Método 1 — Principio de Máxima Entropía (MEP):** cálculo variacional, problemas isoperimétricos, concavidad y condiciones KKT, ejemplos paso a paso (igualdad e inecuaciones) y evaluación de propiedades
- [x] **Método 2 — *A priori* de Referencia (Bernardo & Berger):** información mutua KL esperada, coincidencia uniparamétrica con Jeffreys, separación interés–ruido en dos bloques $(\theta_1, \theta_2)$ y generalización por grupos ordenados y compactos $\Theta_n$
- [x] **Método 3 — *A priori* de Potencia (*Power Priors*):** formulación con parámetro de descuento $a_0 \in [0, 1]$, extensión a $K_0$ estudios históricos, derivación cerrada en Bernoulli y Regresión Lineal Normal, criterios DIC/MLC y evaluación de propiedades
- [x] **Método 4 — Método de Cuantiles (*Quantile Matching*):** elicitación por bisección, sistema exacto ($k = d$) y mínimos cuadrados cuantílicos ($k > d$), invarianza monótona y evaluación de propiedades
- [x] **Método 5 — Emparejamiento de Momentos (*Moment Matching*):** deducción cerrada para familias conjugadas (Beta, Gamma, Normal) y evaluación por propiedades
- [x] **Cuadro comparativo teórico**

### 2. Aplicaciones Prácticas en R (`comandos/` e informe)
Implementación independiente de un método por modelo paramétrico (integración numérica con `integrate()`, Monte Carlo y muestreo de rechazo con tamaño de muestra fijo cuando corresponde):

- [x] **Modelo 1 — Bernoulli** $y|\theta \sim \mathcal{B}(\theta)$ $\longrightarrow$ *Emparejamiento de Momentos*
- [x] **Modelo 2 — Normal con varianza conocida** $y|\theta \sim \mathcal{N}(\theta, \sigma^2)$ $\longrightarrow$ *Principio de Máxima Entropía (MEP)*
- [x] **Modelo 3 — Exponencial** $f(y|\theta) = \theta \exp\{-\theta y\}$ $\longrightarrow$ *Método de Cuantiles*
- [x] **Modelo 4 — Normal biparamétrico** $y|(\mu, \sigma^2) \sim \mathcal{N}(\mu, \sigma^2)$ $\longrightarrow$ *A priori de Referencia (Bernardo & Berger)*
- [x] **Modelo 5 — Gamma multiparamétrico (2 parámetros)** $y|(\alpha, \beta) \sim \mathcal{G}(\alpha, \beta)$ $\longrightarrow$ *A priori de Potencia*

> **Paquetes de R requeridos:** `ggplot2` (gráficos) y `TeachingDemos` (intervalos HPD con `hpd()`), además de `rmarkdown` y `knitr` para compilar el informe. Instalación: `install.packages(c("ggplot2", "TeachingDemos", "rmarkdown", "knitr"))`.

### 3. Cierre y Compilación
- [x] **Síntesis de resultados, conclusiones, recomendaciones y limitaciones**
- [x] **Compilación base en R Markdown / XeLaTeX** (`informe/informe_final.pdf`)

---

## 📁 Estructura del Repositorio

```text
prior_distributions_methods/
│
├── README.md                                        # Descripción y estado general del proyecto
│
├── informe/                                         # Informe de investigación
│   ├── informe_final.Rmd                            # Documento reproducible en R Markdown (XeLaTeX)
│   ├── informe_final.pdf                            # Informe compilado
│   ├── preamble.tex                                 # Configuración de formato y estilo LaTeX
│   └── logo.png                                     # Imagen institucional
│
├── .gitignore                                       # Archivos temporales excluidos de Git
│
├── comandos/                                        # Scripts computacionales (uno por modelo)
│   ├── modelo_1_bernoulli.R                         # Bernoulli - Emparejamiento de Momentos
│   ├── modelo_2_normal.R                            # Normal (varianza conocida) - MEP
│   ├── modelo_3_exponencial.R                       # Exponencial - Método de Cuantiles
│   ├── modelo_4_normal_biparametrico.R                # Normal biparamétrico - Referencia
│   └── modelo_5_gamma_multiparametrico.R            # Gamma multiparamétrico - Power Priors
│
└── presentacion/                                    # Diapositivas de exposición
    ├── presentacion_metodos_apriori.html
    └── logo.png
```

> **Nota sobre bibliografía:** Por derechos de autor, los archivos PDF completos de libros y artículos consultados no se redistribuyen en la versión pública del repositorio; todas las citas y referencias completas se encuentran detalladas en `informe/informe_final.Rmd`.

---

## 👥 Datos Académicos

- **Universidad:** Universidad Nacional Agraria La Molina (UNALM)
- **Facultad:** Facultad de Economía y Planificación (FEP)
- **Curso:** Estadística Bayesiana (2026-II)
- **Docente:** Carlos López de Castilla Vásquez
- **Grupo 1:**
  - Pedraza Laboriano, Jonnathan Jesús (20231505)
  - Fuentes Bueno, Fiorella (20230395)
  - Castillo Ruiz, Mauricio Gabriel (20230384)
  - Ríos Vera, Sebastián (20211828)
