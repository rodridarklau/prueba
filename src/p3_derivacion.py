"""P3. Intensidad de lluvia y tasa de cambio del caudal."""

from itertools import pairwise
from math import isfinite

from .datos import (
    AREA_TALCA_KM2,
    crear_grafico,
    escribir_tabla,
    guardar_grafico,
    leer_caudal,
    leer_lluvia,
    leer_lluvia_adicional,
)
from .validacion import positivo, real_finito, resultado_finito, valor_registro

HORAS_EVALUADAS = (6, 18, 30, 54, 78)
DIAS_EVALUADOS = tuple(range(1, 8))


def derivada_central(valor_izquierdo, valor_derecho, paso):
    """Aproxima f'(t) por (f(t+h) − f(t−h))/(2h) con h positivo y finito.

    Devuelve unidades de la muestra por unidad del paso. El error de
    truncamiento es O(h²) cuando la función es suficientemente suave.
    """
    positivo(paso, "El tamaño de paso")
    real_finito(valor_izquierdo, "La muestra izquierda")
    real_finito(valor_derecho, "La muestra derecha")
    diferencia = valor_derecho - valor_izquierdo
    ancho = 2 * paso
    if isfinite(diferencia) and isfinite(ancho):
        tasa = diferencia / ancho
    else:
        # Evita desbordar al formar la diferencia o el ancho completo.
        tasa = (valor_derecho / 2 - valor_izquierdo / 2) / paso
    return resultado_finito(tasa, "La derivada central")


def tasas_centrales(registro, tiempos, paso):
    """Devuelve (t, f(t−h), f(t+h), tasa) para cada instante solicitado.

    Exige ambas muestras finitas en el registro y una malla distinguible
    en la representación numérica del tiempo.
    """
    positivo(paso, "El tamaño de paso")
    filas = []
    for tiempo in tiempos:
        real_finito(tiempo, "El instante de evaluación")
        anterior = resultado_finito(tiempo - paso, "El instante izquierdo")
        siguiente = resultado_finito(tiempo + paso, "El instante derecho")
        if not anterior < tiempo < siguiente:
            raise ValueError(f"El paso es demasiado pequeño para distinguir muestras en t = {tiempo}.")
        izquierdo = valor_registro(registro, anterior, "la muestra izquierda")
        derecho = valor_registro(registro, siguiente, "la muestra derecha")
        filas.append((tiempo, izquierdo, derecho, derivada_central(izquierdo, derecho, paso)))
    return filas


def volumen_sobre_area(altura_mm, area_km2):
    """Convierte una lámina no negativa en mm sobre un área positiva en km² a m³.

    Si la entrada es una tasa en mm/h, el resultado conserva el denominador h.
    """
    positivo(area_km2, "La superficie")
    if real_finito(altura_mm, "La lámina") < 0:
        raise ValueError("La lámina debe ser no negativa.")
    # 10⁻³ m/mm × 10⁶ m²/km² = 1000 m³/(mm·km²).
    return resultado_finito(altura_mm * area_km2 * 1000, "El volumen")


def cambios_de_signo(filas) -> list[tuple[float, float]]:
    """Devuelve intervalos entre tasas no nulas de signo opuesto.

    Ordena las filas de tasas por tiempo. Una meseta de ceros solo delimita
    un cambio cuando las dos muestras no nulas que la rodean tienen signos opuestos.
    """
    no_nulas = sorted((t, tasa) for t, _, _, tasa in filas if tasa != 0)
    return [
        (t0, t1)
        for (t0, tasa0), (t1, tasa1) in pairwise(no_nulas)
        if (tasa0 > 0) != (tasa1 > 0)
    ]


def analizar(lluvia, adicional, caudal):
    """Calcula las tasas, sus extremos con signo y los intervalos de cambio."""
    tasas_lluvia = tasas_centrales(lluvia, HORAS_EVALUADAS, 3)
    menor_paso = tasas_centrales(adicional, (78,), 1)[0]
    tasas_caudal = tasas_centrales(caudal, DIAS_EVALUADOS, 1)
    maximo_lluvia = max(tasas_lluvia, key=lambda fila: fila[-1])
    return {
        "tasas_lluvia": tasas_lluvia,
        "menor_paso": menor_paso,
        "tasas_caudal": tasas_caudal,
        "maximo_lluvia": maximo_lluvia,
        "mayor_crecimiento": max((fila for fila in tasas_caudal if fila[-1] > 0),
                                 key=lambda fila: fila[-1], default=None),
        "mayor_descenso": min((fila for fila in tasas_caudal if fila[-1] < 0),
                             key=lambda fila: fila[-1], default=None),
        "cambios_de_signo": cambios_de_signo(tasas_caudal),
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
    encabezados_caudal = ("t_dias", "Q_izquierda_m3_s", "Q_derecha_m3_s", "tasa_m3_s_por_dia")
    escribir_tabla("p3_variacion_caudal.csv", encabezados_caudal, caudal)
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
    print(f"Diferencia al usar h = 1 h: {disminucion:.4f} mm/h")
    if intensidad_78:
        print(f"Diferencia respecto de h = 3 h: {100 * disminucion / intensidad_78:.4f} %")
    for etiqueta, extremo in (("Mayor crecimiento", resultado["mayor_crecimiento"]),
                             ("Mayor descenso", resultado["mayor_descenso"])):
        if extremo is not None:
            print(f"{etiqueta}: t = {extremo[0]} días | {extremo[-1]:.4f} (m³/s)/día")
    for inicio, fin in resultado["cambios_de_signo"]:
        print(f"Cambio de signo de Q': entre {inicio} y {fin} días")


if __name__ == "__main__":
    main()
