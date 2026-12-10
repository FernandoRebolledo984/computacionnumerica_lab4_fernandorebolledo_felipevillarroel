# Laboratorio 4 - Cálculo Numérico: Sistema frontal de junio 2023 en el Maule

**Estudiantes y RUT:** Fernando Rebolledo Norambuena 21.663.248-6, Felipe Villarroel Ramos 21.553.287-9

**Sección:** Sección 2

## Descripción del problema y de los datos
Este laboratorio aplica métodos numéricos de interpolación (Tema 4) y de diferenciación e integración numérica (Tema 5) al análisis hidrometeorológico del sistema frontal que afectó a la Región del Maule entre el 22 y el 26 de junio de 2023:
* `data/lluvia_talca.csv`: Precipitación acumulada $P(t)$ [mm] en Talca registrada cada 3 horas entre el 22 y el 26 de junio de 2023 (33 lecturas, con dato faltante en $t = 48\text{ h}$ por falla del sensor). Fuente: Reanálisis ERA5 (Open-Meteo).
* `data/caudal_maule.csv`: Caudal medio diario $Q(t)$ [$\text{m}^3/\text{s}$] del río Maule cerca de Constitución entre el 15 de junio ($t = -7$) y el 15 de julio de 2023 ($t = 23$) (31 registros diarios). Fuente: GloFAS (Open-Meteo).

## Estructura del repositorio
```text
computacionnumerica_lab4_fernandorebolledo/
├── README.md
├── informe.md
├── requirements.txt
├── .gitignore
├── data/
│   ├── lluvia_talca.csv
│   └── caudal_maule.csv
├── src/
│   ├── p1_newton.py
│   ├── p2_vandermonde_lagrange.py
│   ├── p3_derivacion.py
│   ├── p4_integracion.py
│   └── p5_volumenes.py
└── results/
    ├── p1_diferencias_divididas.csv
    └── p4_volumenes.csv
```

## Cómo ejecutar
* **Versión de Python:** Python 3.10 o superior (los scripts utilizan únicamente librerías estándar de Python: `csv`, `math` y `pathlib`).
* **Instalación de dependencias:**
  ```bash
  pip install -r requirements.txt
  ```
* **Ejecución de los scripts (desde la carpeta raíz del repositorio):**
  ```bash
  python3 src/p1_newton.py
  python3 src/p2_vandermonde_lagrange.py
  python3 src/p3_derivacion.py
  python3 src/p4_integracion.py
  python3 src/p5_volumenes.py
  ```

## Herramientas de IA utilizadas
* **Gemini (Google):** Apoyo en funciones de lectura/exportación de archivos CSV, formateo de salidas en consola y redacción en LaTeX/Markdown de las fórmulas del informe (detallado en `informe.md`).