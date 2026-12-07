import csv
from pathlib import Path

#Variables globales
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_PATH = BASE_DIR / "data" / "lluvia_talca.csv"
RESULTS_DIR = BASE_DIR / "results"

#============ FUNCIONES ============

def guardar_tabla_csv(x, tabla, ruta_salida):
    ruta_salida.parent.mkdir(parents=True, exist_ok=True)
    n = len(x)
    encabezados = ["i", "t_h", "P_mm"] + [f"Orden_{j}" for j in range(1, n)]

    with open(ruta_salida, mode="w", newline="", encoding="utf-8") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezados)
        for i in range(n):
            fila = [i, f"{x[i]:.1f}", f"{tabla[i][0]:.4f}"]
            for j in range(1, n):
                if j < n - i:
                    fila.append(f"{tabla[i][j]:.4f}")
                else:
                    fila.append("")
            escritor.writerow(fila)

def cargar_lluvia(ruta):
    datos = {}
    with open(ruta, mode="r", encoding="utf-8") as archivo:
        lector = csv.DictReader(archivo)
        for fila in lector:
            t = float(fila["t_h"])
            if fila["P_mm"].strip() != "":
                datos[t] = float(fila["P_mm"])
    return datos

def tabla_diferencias_divididas(x, y):
    n = len(x)
    tabla = [[0.0] * n for _ in range(n)]
    for i in range(n):
        tabla[i][0] = y[i]

    for j in range(1, n):
        for i in range(n - j):
            numerador = tabla[i+1][j-1] - tabla[i][j-1]
            denominador = x[i+j] - x[i]
            tabla[i][j] = numerador/denominador
    return tabla

def imprimir_tabla(x, tabla):
    n = len(x)
    encabezado = f"{'i':<3} {'t_i [h]':<10} {'P(t_i)':<10}"
    for j in range(1, n):
        encabezado += f" {'Orden ' + str(j):<12}"
    print(encabezado)
    print("-" * len(encabezado))

    for i in range(n):
        fila = f"{i:<3} {x[i]:<10.1f} {tabla[i][0]:<10.4f}"
        for j in range(1, n - i):
            fila += f" {tabla[i][j]:<12.4f}"
        print(fila)

def evaluar_newton_regresivo(t, x, tabla):
    n = len(x)
    resultado = tabla[n - 1][0]
    producto = 1.0

    for j in range(1, n):
        producto = producto * (t - x[n - j])
        coeficiente = tabla[n - 1 - j][j]
        resultado = resultado + coeficiente * producto
    return resultado

def estimar_error_newton(t, x_ext, tabla_ext):
    n_ext = len(x_ext)
    diferencia_orden_5 = tabla_ext[0][n_ext - 1]

    producto = 1.0
    for i in range(n_ext - 1):
        producto = producto * (t - x_ext[i])
    return diferencia_orden_5 * producto

#============ MAIN ============

def main():
    datos = cargar_lluvia(DATA_PATH)
    t_objetivo = 48.0

    # Pregunta 1.1: Tabla de diferencias divididas con 5 nodos
    nodos_p1 = [39.0, 42.0, 45.0, 51.0, 54.0]
    valores_p1 = [datos[t] for t in nodos_p1]

    print("=== P1.1: TABLA DE DIFERENCIAS DIVIDIDAS (ORDEN 4) ===")
    tabla = tabla_diferencias_divididas(nodos_p1, valores_p1)
    imprimir_tabla(nodos_p1, tabla)
    guardar_tabla_csv(nodos_p1, tabla, RESULTS_DIR / "p1_diferencias_divididas.csv")

    # Pregunta 1.2: Evaluacion de Newton regresivo con t = 48
    p48_est = evaluar_newton_regresivo(t_objetivo, nodos_p1, tabla)
    coef_regresivos = [tabla[len(nodos_p1) - 1 - j][j] for j in range(len(nodos_p1))]

    print("\n=== P1.2: ESTIMACION DE P(48) CON NEWTON REGRESIVO ===")
    print(f"Distancia a x0 (39 h): {abs(t_objetivo - nodos_p1[0]):.1f} h")
    print(f"Distancia a x4 (54 h): {abs(t_objetivo - nodos_p1[-1]):.1f} h")
    print("Coeficientes regresivos (orden 0 a 4):", [round(c, 4) for c in coef_regresivos])
    print(f"P(48) estimado = {p48_est:.4f} mm")

    # Pregunta 1.3: Estimacion del error agregando t = 57
    nodos_ext = [39.0, 42.0, 45.0, 51.0, 54.0, 57.0]
    valores_ext = [datos[t] for t in nodos_ext]
    tabla_ext = tabla_diferencias_divididas(nodos_ext, valores_ext)
    error_estimado = estimar_error_newton(t_objetivo, nodos_ext, tabla_ext)

    prod_nodos = 1.0
    for x_i in nodos_p1:
        prod_nodos *= (t_objetivo - x_i)

    print("\n=== P1.3: ESTIMACION DEL ERROR CON NODO t = 57 ===")
    print(f"f[x0,...,x5] = {tabla_ext[0][5]:.6f} (4 dec: {tabla_ext[0][5]:.4f})")
    print(f"Producto (48 - x0)...(48 - x4) = {prod_nodos:.4f} h^5")
    print(f"Error estimado E_4(48) = {error_estimado:.4f} mm")

    # Pregunta 1.4: Comparacion con el dato real P(48) = 82.4 mm
    p48_real = 82.4
    error_con_signo = p48_real - p48_est
    error_absoluto = abs(error_con_signo)
    error_relativo = (error_absoluto / p48_real) * 100.0

    print("\n=== P1.4: COMPARACION CON VALOR REAL (82.4 mm) ===")
    print(f"Error real (con signo, P_real - P_est) = {error_con_signo:.4f} mm")
    print(f"Error absoluto |P_real - P_est|        = {error_absoluto:.4f} mm")
    print(f"Error relativo                         = {error_relativo:.4f} %\n")

if __name__ == "__main__":
    main()