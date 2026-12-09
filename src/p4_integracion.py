import csv
from pathlib import Path

# Variables globales
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_PATH = BASE_DIR / "data" / "caudal_maule.csv"
RESULTS_DIR = BASE_DIR / "results"

SEGUNDOS_POR_DIA = 86400.0
CAUDAL_BASE_M3S = 268.15
CAPACIDAD_COLBUN_MM3 = 1544.0

# ============ FUNCIONES ============

def cargar_caudal(ruta):
    datos = {}
    with open(ruta, mode="r", encoding="utf-8") as archivo:
        lector = csv.DictReader(archivo)
        for fila in lector:
            t = int(float(fila["t_dias"]))
            datos[t] = float(fila["Q_m3s"])
    return datos

def guardar_resultados_csv(resultados, ruta_salida):
    ruta_salida.parent.mkdir(parents=True, exist_ok=True)
    encabezados = ["Metodo", "Bloques", "Orden_Error", "Volumen_m3", "Volumen_Mm3"]

    with open(ruta_salida, mode="w", newline="", encoding="utf-8") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezados)
        for fila in resultados:
            escritor.writerow([fila["metodo"], fila["bloques"], fila["orden_error"], f"{fila['vol_m3']:.4f}", f"{fila['vol_mm3']:.4f}"])

def trapecio_compuesto(y, h):
    #12 tramos de 1 paso: [0,1], [1,2], ..., [11,12]
    n_tramos = len(y) - 1
    suma_total = 0.0
    for i in range(n_tramos):
        suma_total += (h / 2.0) * (y[i] + y[i + 1])
    return suma_total

def simpson_1_3_compuesto(y, h):
    #6 bloques de 2 tramos: [0,2], [2,4], ..., [10,12]
    n_tramos = len(y) - 1
    suma_total = 0.0
    for i in range(0, n_tramos, 2):
        suma_total += (h / 3.0) * (y[i] + 4.0 * y[i + 1] + y[i + 2])
    return suma_total

def simpson_3_8_compuesto(y, h):
    #4 bloques de 3 tramos: [0,3], [3,6], [6,9], [9,12]
    n_tramos = len(y) - 1
    suma_total = 0.0
    for i in range(0, n_tramos, 3):
        suma_total += (3.0 * h / 8.0) * (y[i] + 3.0 * y[i + 1] + 3.0 * y[i + 2] + y[i + 3])
    return suma_total

def newton_cotes_n4_compuesto(y, h):
    #3 bloques de 4 tramos: [0,4], [4,8], [8,12]
    n_tramos = len(y) - 1
    suma_total = 0.0
    for i in range(0, n_tramos, 4):
        bloque = (7.0 * y[i] + 32.0 * y[i + 1] + 12.0 * y[i + 2] + 32.0 * y[i + 3] + 7.0 * y[i + 4])
        suma_total += (2.0 * h / 45.0) * bloque
    return suma_total

# ============ MAIN ============

def main():
    datos = cargar_caudal(DATA_PATH)

    #Extraer los 13 nodos desde t = 0 hasta t = 12
    t_nodos = list(range(0, 13))
    q_nodos = [datos[t] for t in t_nodos]
    h = SEGUNDOS_POR_DIA

    #Calcular volumenes en m^3 para cada regla
    vol_trap_m3 = trapecio_compuesto(q_nodos, h)
    vol_s13_m3 = simpson_1_3_compuesto(q_nodos, h)
    vol_s38_m3 = simpson_3_8_compuesto(q_nodos, h)
    vol_nc4_m3 = newton_cotes_n4_compuesto(q_nodos, h)

    #Convertir a millones de m^3 (1 Mm^3 = 10^6 m^3)
    vol_trap_mm3 = vol_trap_m3 / 1e6
    vol_s13_mm3 = vol_s13_m3 / 1e6
    vol_s38_mm3 = vol_s38_m3 / 1e6
    vol_nc4_mm3 = vol_nc4_m3 / 1e6

    print("=== PREGUNTA 4: INTEGRACION DE NEWTON-COTES (t = 0 a t = 12 dias) ===\n")
    print(f"4.1 Trapecio (12 tramos)        : {vol_trap_mm3:.4f} Mm^3 ({vol_trap_m3:.4f} m^3)")
    print(f"4.2 Simpson 1/3 (6 bloques)     : {vol_s13_mm3:.4f} Mm^3 ({vol_s13_m3:.4f} m^3)")
    print(f"4.3 Simpson 3/8 (4 bloques)     : {vol_s38_mm3:.4f} Mm^3 ({vol_s38_m3:.4f} m^3)")
    print(f"4.4 Newton-Cotes n=4 (3 bloques): {vol_nc4_mm3:.4f} Mm^3 ({vol_nc4_m3:.4f} m^3)")

    #Guardar tabla resumen en results/
    resultados_csv = [
        {"metodo": "Trapecio", "bloques": "12 tramos (n=1)", "orden_error": "O(h^2)", "vol_m3": vol_trap_m3, "vol_mm3": vol_trap_mm3},
        {"metodo": "Simpson 1/3", "bloques": "6 bloques (n=2)", "orden_error": "O(h^4)", "vol_m3": vol_s13_m3, "vol_mm3": vol_s13_mm3},
        {"metodo": "Simpson 3/8", "bloques": "4 bloques (n=3)", "orden_error": "O(h^4)", "vol_m3": vol_s38_m3, "vol_mm3": vol_s38_mm3},
        {"metodo": "Newton-Cotes n=4", "bloques": "3 bloques (n=4)", "orden_error": "O(h^6)", "vol_m3": vol_nc4_m3, "vol_mm3": vol_nc4_mm3},
    ]
    guardar_resultados_csv(resultados_csv, RESULTS_DIR / "p4_volumenes.csv")

    #Pregunta 4.5: Exceso respecto al caudal base y comparacion con Colbun
    dias_totales = 12.0
    vol_base_m3 = CAUDAL_BASE_M3S * dias_totales * SEGUNDOS_POR_DIA
    vol_base_mm3 = vol_base_m3 / 1e6

    exceso_mm3 = vol_s13_mm3 - vol_base_mm3
    porcentaje_colbun = (exceso_mm3 / CAPACIDAD_COLBUN_MM3) * 100.0

    print("\n=== P4.5: EXCESO POR TEMPORAL Y COMPARACION CON EMBALSE COLBUN ===")
    print(f"Volumen base sin temporal (12 dias) : {vol_base_mm3:.4f} Mm^3")
    print(f"Volumen exceso (Simpson 1/3 - base) : {exceso_mm3:.4f} Mm^3")
    print(f"Capacidad embalse Colbun            : {CAPACIDAD_COLBUN_MM3:.4f} Mm^3")
    print(f"Exceso respecto a Colbun            : {porcentaje_colbun:.4f} %")

if __name__ == "__main__":
    main()