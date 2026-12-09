import csv
from pathlib import Path

DATA_LLUVIA = Path(__file__).resolve().parent.parent / "data" / "lluvia_talca.csv"


def cargar_lluvia(ruta):
    datos = {}
    with open(ruta, mode="r", encoding="utf-8") as archivo:
        lector = csv.DictReader(archivo)
        for fila in lector:
            valor_p = fila["P_mm"].strip()
            if valor_p != "":
                t = float(fila["t_h"])
                datos[t] = float(valor_p)
    return datos


def estimar_p48_newton(lluvia):
    nodos = [39.0, 42.0, 45.0, 51.0, 54.0]
    n = len(nodos)
    tabla = []
    for i in range(n):
        fila = [0.0] * n
        fila[0] = lluvia[nodos[i]]
        tabla.append(fila)
    for j in range(1, n):
        for i in range(n - j):
            numerador = tabla[i + 1][j - 1] - tabla[i][j - 1]
            denominador = nodos[i + j] - nodos[i]
            tabla[i][j] = numerador / denominador
    t_obj = 48.0
    resultado = tabla[0][0]
    producto = 1.0
    for j in range(1, n):
        producto = producto * (t_obj - nodos[j - 1])
        resultado = resultado + tabla[0][j] * producto

    return resultado


def main():
    lluvia = cargar_lluvia(DATA_LLUVIA)
    print("=== PREGUNTA 5: VOLUMENES LLOVIDOS Y ANALISIS ===\n")
    # P5.1: Volumen total de agua caida sobre Talca y piscinas
    print("--- P5.1: Volumen total llovido en Talca (4 dias) ---")
    p_96_mm = lluvia[96.0]
    altura_m = p_96_mm * 0.001
    superficie_m2 = 232.0 * 1000000.0
    volumen_m3 = altura_m * superficie_m2
    capacidad_piscina = 2500.0
    piscinas_olimpicas = volumen_m3 / capacidad_piscina
    print(f"  Lluvia acumulada P(96): {p_96_mm:.4f} mm ({altura_m:.4f} m)")
    print(f"  Superficie comuna     : {superficie_m2:.0f} m^2")
    print(f"  Volumen total llovido : {volumen_m3:.4f} m^3")
    print(f"  Equivalente piscinas  : {piscinas_olimpicas:.4f} piscinas olimpicas\n")
    # P5.2: Lluvia del 23 y 24 de junio (estimado vs real)
    print("--- P5.2: Lluvia diaria del 23 y 24 de junio ---")
    p_24 = lluvia[24.0]
    p_72 = lluvia[72.0]
    p_48_estimado = estimar_p48_newton(lluvia)
    p_48_real = 82.4
    # Calculo con P(48) estimado
    lluvia_23_est = p_48_estimado - p_24
    lluvia_24_est = p_72 - p_48_estimado
    # Calculo con P(48) real
    lluvia_23_real = p_48_real - p_24
    lluvia_24_real = p_72 - p_48_real
    # Diferencias (Estimado - Real)
    diff_23 = lluvia_23_est - lluvia_23_real
    diff_24 = lluvia_24_est - lluvia_24_real
    print(f"  P(24) = {p_24:.4f} mm | P(72) = {p_72:.4f} mm")
    print(f"  P(48) estimado = {p_48_estimado:.4f} mm | P(48) real = {p_48_real:.4f} mm\n")
    print("  Con P(48) estimado:")
    print(f"    23 de junio (P(48) - P(24)): {lluvia_23_est:.4f} mm")
    print(f"    24 de junio (P(72) - P(48)): {lluvia_24_est:.4f} mm\n")
    print("  Con P(48) real:")
    print(f"    23 de junio (P(48) - P(24)): {lluvia_23_real:.4f} mm")
    print(f"    24 de junio (P(72) - P(48)): {lluvia_24_real:.4f} mm\n")
    print("  Cambio por dia (Estimado - Real):")
    print(f"    Cambio 23 de junio: {diff_23:+.4f} mm")
    print(f"    Cambio 24 de junio: {diff_24:+.4f} mm")


if __name__ == "__main__":
    main()