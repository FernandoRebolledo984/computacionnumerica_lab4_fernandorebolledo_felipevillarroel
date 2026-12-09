import csv
import math
from pathlib import Path

DATA_PATH = Path(__file__).resolve().parent.parent / "data" / "caudal_maule.csv"


def cargar_caudal(ruta):
    datos = {}
    with open(ruta, mode="r", encoding="utf-8") as archivo:
        lector = csv.DictReader(archivo)
        for fila in lector:
            t = float(fila["t_dias"])
            datos[t] = float(fila["Q_m3s"])
    return datos


def construir_vandermonde(x):
    n = len(x)
    matriz = []
    for i in range(n):
        fila = []
        for j in range(n):
            exponente = n - 1 - j
            fila.append(x[i] ** exponente)
        matriz.append(fila)
    return matriz


def resolver_sistema_gauss(A, b):
    n = len(b)
    # Copiamos A y b para no modificar los originales
    M = []
    for i in range(n):
        fila_copia = []
        for j in range(n):
            fila_copia.append(float(A[i][j]))
        M.append(fila_copia)

    vec_b = []
    for i in range(n):
        vec_b.append(float(b[i]))

    # Eliminacion hacia adelante con pivoteo parcial
    for k in range(n - 1):
        max_fila = k
        for i in range(k + 1, n):
            if abs(M[i][k]) > abs(M[max_fila][k]):
                max_fila = i

        # Intercambiar filas
        M[k], M[max_fila] = M[max_fila], M[k]
        vec_b[k], vec_b[max_fila] = vec_b[max_fila], vec_b[k]

        for i in range(k + 1, n):
            factor = M[i][k] / M[k][k]
            for j in range(k, n):
                M[i][j] = M[i][j] - factor * M[k][j]
            vec_b[i] = vec_b[i] - factor * vec_b[k]

    # Sustitucion regresiva
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        suma = 0.0
        for j in range(i + 1, n):
            suma = suma + M[i][j] * x[j]
        x[i] = (vec_b[i] - suma) / M[i][i]

    return x


def evaluar_polinomio(coeficientes, t):
    n = len(coeficientes)
    resultado = 0.0
    for i in range(n):
        exponente = n - 1 - i
        resultado = resultado + coeficientes[i] * (t ** exponente)
    return resultado


def evaluar_lagrange(t, x, y):
    n = len(x)
    suma = 0.0
    for i in range(n):
        termino = y[i]
        for j in range(n):
            if i != j:
                termino = termino * (t - x[j]) / (x[i] - x[j])
        suma = suma + termino
    return suma


def convertir_a_fecha_hora(t_dias):
    # t = 0 corresponde al 22 de junio de 2023 a las 00:00
    dias_enteros = int(t_dias)
    dia_junio = 22 + dias_enteros

    fraccion_dia = t_dias - dias_enteros
    horas_totales = fraccion_dia * 24.0
    horas = int(horas_totales)
    minutos = round((horas_totales - horas) * 60.0)

    if minutos == 60:
        horas = horas + 1
        minutos = 0
    if horas == 24:
        dia_junio = dia_junio + 1
        horas = 0

    return f"{dia_junio} de junio a las {horas:02d}:{minutos:02d} hrs"


def main():
    datos = cargar_caudal(DATA_PATH)
    nodos_s = [0.0, 1.0, 2.0, 3.0]
    caudales_s = [datos[t] for t in nodos_s]

    print("=== PREGUNTA 2: VANDERMONDE Y LAGRANGE ===\n")

    # ---------------------------------------------------------
    # P2.1: Sistema 4x4 con Vandermonde
    # ---------------------------------------------------------
    print("--- P2.1: Sistema AX = B (Vandermonde 4x4) ---")
    A = construir_vandermonde(nodos_s)
    coef_cubico = resolver_sistema_gauss(A, caudales_s)

    print("Matriz A (Vandermonde):")
    for fila in A:
        print([round(val, 4) for val in fila])

    print("\nVector B (Caudales en m^3/s):")
    print([round(val, 4) for val in caudales_s])

    print("\nCoeficientes P3(t) = a3*t^3 + a2*t^2 + a1*t + a0 (Eliminacion Gaussiana):")
    print(f"  a3 = {coef_cubico[0]:.4f}")
    print(f"  a2 = {coef_cubico[1]:.4f}")
    print(f"  a1 = {coef_cubico[2]:.4f}")
    print(f"  a0 = {coef_cubico[3]:.4f}\n")

    # ---------------------------------------------------------
    # P2.2: Polinomio de Lagrange y verificacion en t = 2.5
    # ---------------------------------------------------------
    print("--- P2.2: Verificacion Vandermonde vs Lagrange en t = 2.5 dias ---")
    t_eval = 2.5
    val_vandermonde = evaluar_polinomio(coef_cubico, t_eval)
    val_lagrange = evaluar_lagrange(t_eval, nodos_s, caudales_s)
    diferencia = abs(val_vandermonde - val_lagrange)

    print(f"  P3(2.5) por Vandermonde = {val_vandermonde:.4f} m^3/s")
    print(f"  L3(2.5) por Lagrange    = {val_lagrange:.4f} m^3/s")
    print(f"  Diferencia absoluta     = {diferencia:.4f} m^3/s\n")

    # ---------------------------------------------------------
    # P2.3: Derivada P3'(t) = 0 y peak cubico
    # ---------------------------------------------------------
    print("--- P2.3: Calculo del Peak con Polinomio Cubico ---")
    a3, a2, a1, a0 = coef_cubico
    # Derivada: P3'(t) = (3*a3)*t^2 + (2*a2)*t + a1 = 0
    A_der = 3.0 * a3
    B_der = 2.0 * a2
    C_der = a1

    print(f"  Ecuacion derivada: {A_der:.4f}*t^2 + {B_der:.4f}*t + {C_der:.4f} = 0")

    discriminante = (B_der ** 2) - (4.0 * A_der * C_der)
    raiz_1 = (-B_der + math.sqrt(discriminante)) / (2.0 * A_der)
    raiz_2 = (-B_der - math.sqrt(discriminante)) / (2.0 * A_der)

    print(f"  Raiz 1: t = {raiz_1:.4f} dias")
    print(f"  Raiz 2: t = {raiz_2:.4f} dias")

    # Elegir raiz con sentido fisico dentro de [0, 3]
    if 0.0 <= raiz_1 <= 3.0:
        t_peak_3 = raiz_1
    else:
        t_peak_3 = raiz_2

    q_peak_3 = evaluar_polinomio(coef_cubico, t_peak_3)
    fecha_peak_3 = convertir_a_fecha_hora(t_peak_3)

    print(f"  Raiz elegida (dentro de [0, 3]): t* = {t_peak_3:.4f} dias")
    print(f"  Caudal maximo P3(t*) = {q_peak_3:.4f} m^3/s")
    print(f"  Fecha y hora estimada: {fecha_peak_3}\n")

    # ---------------------------------------------------------
    # P2.4: Comparacion con polinomio de grado 2 en S = {1, 2, 3}
    # ---------------------------------------------------------
    print("--- P2.4: Comparacion con Polinomio de Grado 2 en S = {1, 2, 3} ---")
    nodos_s2 = [1.0, 2.0, 3.0]
    caudales_s2 = [datos[t] for t in nodos_s2]

    A2 = construir_vandermonde(nodos_s2)
    coef_cuadratico = resolver_sistema_gauss(A2, caudales_s2)
    b2, b1, b0 = coef_cuadratico

    print(f"  Polinomio P2(t) = {b2:.4f}*t^2 + {b1:.4f}*t + {b0:.4f}")
    # Derivada: P2'(t) = 2*b2*t + b1 = 0  =>  t* = -b1 / (2*b2)
    t_peak_2 = -b1 / (2.0 * b2)
    q_peak_2 = evaluar_polinomio(coef_cuadratico, t_peak_2)
    fecha_peak_2 = convertir_a_fecha_hora(t_peak_2)

    print(f"  Instante del peak (grado 2): t* = {t_peak_2:.4f} dias ({fecha_peak_2})")
    print(f"  Caudal maximo P2(t*)       = {q_peak_2:.4f} m^3/s")
    print(f"  Diferencia de caudal (P3 - P2) = {(q_peak_3 - q_peak_2):.4f} m^3/s")
    print(f"  Diferencia de tiempo (t3 - t2) = {(t_peak_3 - t_peak_2):.4f} dias")

    tipo_3 = "Interpolacion" if (0.0 <= t_peak_3 <= 3.0) else "Extrapolacion"
    tipo_2 = "Interpolacion" if (1.0 <= t_peak_2 <= 3.0) else "Extrapolacion"
    print(f"  Clasificacion grado 3 (en [0, 3]): {tipo_3}")
    print(f"  Clasificacion grado 2 (en [1, 3]): {tipo_2}")


if __name__ == "__main__":
    main()