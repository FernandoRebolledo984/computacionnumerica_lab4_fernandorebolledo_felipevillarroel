import csv
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_LLUVIA = BASE_DIR / "data" / "lluvia_talca.csv"
DATA_CAUDAL = BASE_DIR / "data" / "caudal_maule.csv"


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


def cargar_caudal(ruta):
    caudales = {}
    fechas = {}
    with open(ruta, mode="r", encoding="utf-8") as archivo:
        lector = csv.DictReader(archivo)
        for fila in lector:
            t = float(fila["t_dias"])
            caudales[t] = float(fila["Q_m3s"])
            fechas[t] = fila["fecha"].strip()
    return caudales, fechas


def derivada_central(datos, t, h):
    return (datos[t + h] - datos[t - h]) / (2.0 * h)


def main():
    lluvia = cargar_lluvia(DATA_LLUVIA)
    caudales, fechas = cargar_caudal(DATA_CAUDAL)

    print("=== PREGUNTA 3: DIFERENCIACION NUMERICA ===\n")

    # ---------------------------------------------------------
    # P3.1: Intensidad de lluvia P'(t) con h = 3 h
    # ---------------------------------------------------------
    print("--- P3.1: Intensidad de lluvia P'(t) (h = 3 h) ---")
    tiempos_lluvia = [6.0, 18.0, 30.0, 54.0, 78.0]
    h_lluvia = 3.0

    resultados_p = {}
    max_intensidad = -1.0
    t_max_intensidad = 0.0

    print("  t [h] | P'(t) [mm/h]")
    print("  ------+-------------")
    for t in tiempos_lluvia:
        deriv = derivada_central(lluvia, t, h_lluvia)
        resultados_p[t] = deriv
        print(f"  {t:5.0f} | {deriv:11.4f}")

        if deriv > max_intensidad:
            max_intensidad = deriv
            t_max_intensidad = t

    print(f"\n  Mayor intensidad: {max_intensidad:.4f} mm/h en t = {t_max_intensidad:.0f} h\n")

    # ---------------------------------------------------------
    # P3.2: Comparacion en t = 78 h con h = 1 h
    # ---------------------------------------------------------
    print("--- P3.2: Intensidad en t = 78 h con h = 1 h vs h = 3 h ---")
    p_77 = 141.5
    p_79 = 148.7
    h_hora = 1.0

    deriv_78_h1 = (p_79 - p_77) / (2.0 * h_hora)
    deriv_78_h3 = resultados_p[78.0]
    diferencia = abs(deriv_78_h3 - deriv_78_h1)

    print(f"  P'(78) con h = 1 h: {deriv_78_h1:.4f} mm/h")
    print(f"  P'(78) con h = 3 h: {deriv_78_h3:.4f} mm/h")
    print(f"  Diferencia absoluta: {diferencia:.4f} mm/h\n")

    # ---------------------------------------------------------
    # P3.3: Conversion de mayor intensidad a m^3/h en Talca
    # ---------------------------------------------------------
    print("--- P3.3: Caudal de lluvia sobre la comuna de Talca ---")
    superficie_km2 = 232.0
    superficie_m2 = superficie_km2 * 1000000.0
    factor_mm_a_m = 0.001

    caudal_lluvia_m3h = max_intensidad * factor_mm_a_m * superficie_m2
    print(f"  Intensidad maxima: {max_intensidad:.4f} mm/h")
    print(f"  Superficie Talca : {superficie_m2:.0f} m^2")
    print(f"  Agua caida       : {caudal_lluvia_m3h:.4f} m^3/h\n")

    # ---------------------------------------------------------
    # P3.4: Tasa de variacion del caudal Q'(t) con h = 1 dia
    # ---------------------------------------------------------
    print("--- P3.4: Tasa de variacion del caudal Q'(t) (h = 1 dia) ---")
    dias_caudal = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]
    h_dia = 1.0

    resultados_q = {}
    max_subida = -999999.0
    dia_max_subida = 0.0

    max_bajada = 999999.0
    dia_max_bajada = 0.0

    print("  t [dias] | Fecha  | Q'(t) [(m^3/s)/dia]")
    print("  ---------+--------+--------------------")
    for t in dias_caudal:
        deriv_q = derivada_central(caudales, t, h_dia)
        resultados_q[t] = deriv_q
        print(f"  {t:8.0f} | {fechas[t]:6s} | {deriv_q:18.4f}")

        if deriv_q > max_subida:
            max_subida = deriv_q
            dia_max_subida = t

        if deriv_q < max_bajada:
            max_bajada = deriv_q
            dia_max_bajada = t

    print(f"\n  Subida mas rapida: t = {dia_max_subida:.0f} ({fechas[dia_max_subida]}) con {max_subida:.4f} (m^3/s)/dia")
    print(f"  Bajada mas rapida: t = {dia_max_bajada:.0f} ({fechas[dia_max_bajada]}) con {max_bajada:.4f} (m^3/s)/dia")

    # Detectar cambio de signo de positivo a negativo
    for i in range(len(dias_caudal) - 1):
        t_actual = dias_caudal[i]
        t_siguiente = dias_caudal[i + 1]
        if resultados_q[t_actual] > 0.0 and resultados_q[t_siguiente] < 0.0:
            print(f"  Cambio de signo  : Entre t = {t_actual:.0f} ({fechas[t_actual]}) y t = {t_siguiente:.0f} ({fechas[t_siguiente]})")


if __name__ == "__main__":
    main()