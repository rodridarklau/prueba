"""P4. Volumen del Maule por cuadraturas cerradas de Newton-Cotes."""

from math import fsum

from .datos import M3_POR_MM3, SEGUNDOS_DIA, crear_grafico, escribir_tabla, guardar_grafico, leer_caudal
from .validacion import positivo, real_finito, resultado_finito, valor_registro

DIAS = 12
CAPACIDAD_COLBUN_MM3 = 1_544
REGLAS = {
    "trapecio": (1 / 2, (1, 1)),
    "simpson_13": (1 / 3, (1, 4, 1)),
    "simpson_38": (3 / 8, (1, 3, 3, 1)),
    "boole": (2 / 45, (7, 32, 12, 32, 7)),
}
NOMBRES = {
    "trapecio": "Trapecio",
    "simpson_13": "Simpson 1/3",
    "simpson_38": "Simpson 3/8",
    "boole": "Boole",
}


def integrar_por_bloques(valores, paso, regla) -> list[tuple[int, int, float]]:
    """Integra muestras finitas en una malla uniforme de paso positivo.

    Devuelve (nodo inicial, nodo final, integral) de cada bloque. La regla
    selecciona los pesos cerrados de Newton-Cotes. Debe haber al menos un
    bloque completo y la integral tiene unidades de muestra multiplicadas
    por la unidad del paso.
    """
    positivo(paso, "El paso de integración")
    if regla not in REGLAS:
        raise ValueError(f"Regla de integración desconocida: {regla}.")
    factor, pesos = REGLAS[regla]
    ancho = len(pesos) - 1
    intervalos = len(valores) - 1
    if intervalos <= 0 or intervalos % ancho:
        raise ValueError("La malla debe cubrir bloques completos de la regla.")
    for valor in valores:
        real_finito(valor, "Cada muestra de integración")

    bloques = []
    for inicio in range(0, intervalos, ancho):
        fin = inicio + ancho
        # Las fronteras pueden compartir un nodo, pero cada subintervalo se cubre una sola vez.
        suma_ponderada = fsum(peso * valor for peso, valor in zip(pesos, valores[inicio:fin + 1], strict=True))
        volumen = resultado_finito((factor * suma_ponderada) * paso, f"La integral del bloque [{inicio},{fin}]")
        bloques.append((inicio, fin, volumen))
    return bloques


def analizar(caudal):
    """Calcula los volúmenes del Maule y el exceso sobre el caudal del día −1."""
    referencia = valor_registro(caudal, -1, "caudal basal")
    valores = [valor_registro(caudal, t, "caudal") for t in range(DIAS + 1)]
    if min(referencia, *valores) < 0:
        raise ValueError("Los caudales del Maule deben ser no negativos.")
    bloques = {regla: integrar_por_bloques(valores, SEGUNDOS_DIA, regla) for regla in REGLAS}
    totales = {regla: fsum(volumen for _, _, volumen in filas) for regla, filas in bloques.items()}
    basal = resultado_finito(referencia * DIAS * SEGUNDOS_DIA, "El volumen basal")
    exceso = totales["simpson_13"] - basal
    return {
        "bloques": bloques,
        "totales_m3": totales,
        "basal_m3": basal,
        "exceso_m3": exceso,
        "porcentaje_colbun": 100 * (exceso / M3_POR_MM3) / CAPACIDAD_COLBUN_MM3,
    }


def main():
    analisis = analizar({t: valor for t, (_, valor) in leer_caudal().items()})
    encabezados = ("desde_dia", "hasta_dia", "volumen_m3", "volumen_Mm3")
    for regla, filas in analisis["bloques"].items():
        escribir_tabla(f"p4_{regla}.csv", encabezados,
                       ((inicio, fin, volumen, volumen / M3_POR_MM3) for inicio, fin, volumen in filas))
    totales = analisis["totales_m3"]
    escribir_tabla("p4_totales.csv", ("regla", "volumen_m3", "volumen_Mm3"),
                   ((regla, volumen, volumen / M3_POR_MM3) for regla, volumen in totales.items()))
    escribir_tabla("p4_exceso.csv", ("magnitud", "valor", "unidad"), (
        ("basal", analisis["basal_m3"] / M3_POR_MM3, "Mm³"),
        ("exceso_simpson_13", analisis["exceso_m3"] / M3_POR_MM3, "Mm³"),
        ("capacidad_colbun", float(CAPACIDAD_COLBUN_MM3), "Mm³"),
        ("exceso_sobre_capacidad", analisis["porcentaje_colbun"], "%"),
    ))

    figura, ejes = crear_grafico("Volumen del Maule según la regla de cuadratura", "Volumen (Mm³)", "Regla")
    volumenes = [volumen / M3_POR_MM3 for volumen in totales.values()]
    posiciones = list(range(len(volumenes)))
    ejes.scatter(volumenes, posiciones, s=65, color="tab:blue")
    ejes.set_yticks(posiciones, [NOMBRES[regla] for regla in totales])
    ejes.set_ylim(-0.5, len(posiciones) - 0.5)
    ejes.invert_yaxis()
    ejes.margins(x=0.24)
    for posicion, volumen in zip(posiciones, volumenes, strict=True):
        ejes.annotate(f"{volumen:.4f}", (volumen, posicion), xytext=(7, 0),
                      textcoords="offset points", va="center")
    guardar_grafico(figura, "p4_comparacion_volumenes.png")

    for regla, volumen in totales.items():
        print(f"P4 | {NOMBRES[regla]}: {volumen / M3_POR_MM3:.4f} Mm³")
    amplitud = max(totales.values()) - min(totales.values())
    print(f"Diferencia entre extremos: {amplitud / M3_POR_MM3:.4f} Mm³")
    if totales["simpson_13"]:
        print(f"Diferencia respecto de Simpson 1/3: {100 * amplitud / totales['simpson_13']:.4f} %")
    print(f"Exceso Simpson 1/3: {analisis['exceso_m3'] / M3_POR_MM3:.4f} Mm³ | "
          f"{analisis['porcentaje_colbun']:.4f} % de la capacidad de Colbún")


if __name__ == "__main__":
    main()
