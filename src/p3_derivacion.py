"""P3. Intensidad de lluvia y tasa de cambio del caudal."""

from .datos import (
    AREA_TALCA_KM2,
    crear_grafico,
    escribir_tabla,
    guardar_grafico,
    leer_caudal,
    leer_lluvia,
    leer_lluvia_adicional,
)

HORAS_EVALUADAS = (6, 18, 30, 54, 78)
DIAS_EVALUADOS = tuple(range(1, 8))


def derivada_central(valor_izquierdo, valor_derecho, paso):
    if paso <= 0:
        raise ValueError("El tamaño de paso debe ser positivo.")
    return (valor_derecho - valor_izquierdo) / (2 * paso)


def tasas_centrales(registro, tiempos, paso):
    filas = []
    for tiempo in tiempos:
        izquierdo, derecho = registro[tiempo - paso], registro[tiempo + paso]
        filas.append((tiempo, izquierdo, derecho, derivada_central(izquierdo, derecho, paso)))
    return filas


def volumen_sobre_area(altura_mm, area_km2):
    """Convierte lámina (o tasa de lámina) en volumen (o tasa de volumen)."""
    return (altura_mm * 0.001) * (area_km2 * 1_000_000)


def analizar(lluvia, adicional, caudal):
    tasas_lluvia = tasas_centrales(lluvia, HORAS_EVALUADAS, 3)
    menor_paso = tasas_centrales(adicional, (78,), 1)[0]
    tasas_caudal = tasas_centrales(caudal, DIAS_EVALUADOS, 1)
    maximo_lluvia = max(tasas_lluvia, key=lambda fila: fila[-1])
    return {
        "tasas_lluvia": tasas_lluvia,
        "menor_paso": menor_paso,
        "tasas_caudal": tasas_caudal,
        "maximo_lluvia": maximo_lluvia,
        "volumen_maximo_m3_h": volumen_sobre_area(maximo_lluvia[-1], AREA_TALCA_KM2),
    }


def main():
    resultado = analizar(leer_lluvia(), leer_lluvia_adicional(),
                         {t: valor for t, (_, valor) in leer_caudal().items()})
    lluvia = resultado["tasas_lluvia"]
    caudal = resultado["tasas_caudal"]
    encabezados = ("t_h", "P_izquierda_mm", "P_derecha_mm", "intensidad_mm_h", "paso_h")
    escribir_tabla("p3_intensidad_lluvia.csv", encabezados,
                   [(*fila, 3) for fila in lluvia] + [(*resultado["menor_paso"], 1)])
    escribir_tabla("p3_variacion_caudal.csv", ("t_dias", "Q_izquierda_m3_s", "Q_derecha_m3_s", "tasa_m3_s_por_dia"),
                   caudal)
    escribir_tabla("p3_volumen_por_hora.csv", ("t_h", "intensidad_mm_h", "area_km2", "volumen_m3_h"),
                   [(resultado["maximo_lluvia"][0], resultado["maximo_lluvia"][-1], AREA_TALCA_KM2,
                     resultado["volumen_maximo_m3_h"])])

    figura, ejes = crear_grafico("Intensidad de precipitación en Talca", "Tiempo (h)", "Intensidad (mm/h)")
    ejes.scatter([fila[0] for fila in lluvia], [fila[-1] for fila in lluvia],
                 label="Diferencia central, h = 3 h", color="tab:blue")
    ejes.scatter(78, resultado["menor_paso"][-1], label="Diferencia central, h = 1 h",
                 color="tab:orange", marker="D")
    ejes.set_xticks(HORAS_EVALUADAS)
    ejes.legend()
    guardar_grafico(figura, "p3_intensidad_lluvia.png")

    figura, ejes = crear_grafico("Tasa central de variación del caudal del Maule",
                                 "Tiempo desde el 22 de junio (días, GMT)", "Tasa de cambio ((m³/s)/día)")
    ejes.axhline(0, color="0.25", linewidth=0.8)
    ejes.scatter(DIAS_EVALUADOS, [fila[-1] for fila in caudal], color="tab:blue")
    ejes.set_xticks(DIAS_EVALUADOS)
    guardar_grafico(figura, "p3_variacion_caudal.png")

    print(f"P3 | Intensidad máxima con h = 3 h: {resultado['maximo_lluvia'][-1]:.4f} mm/h "
          f"en t = {resultado['maximo_lluvia'][0]} h")
    print(f"En t = 78 h y h = 1 h: {resultado['menor_paso'][-1]:.4f} mm/h | "
          f"Volumen máximo por hora: {resultado['volumen_maximo_m3_h']:.4f} m³/h")
    intensidad_78 = lluvia[-1][-1]
    disminucion = intensidad_78 - resultado["menor_paso"][-1]
    print(f"Disminución al usar h = 1 h: {disminucion:.4f} mm/h ({100 * disminucion / intensidad_78:.4f} %)")


if __name__ == "__main__":
    main()
