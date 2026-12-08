"""P5. Volumen precipitado en Talca y acumulación por día."""

from .datos import AREA_TALCA_KM2, escribir_tabla, leer_lluvia, leer_lluvia_adicional
from .p1_newton import TIEMPO_FALTANTE_H
from .p1_newton import analizar as analizar_newton
from .p3_derivacion import volumen_sobre_area
from .validacion import positivo, real_finito, resultado_finito, valor_registro

CAPACIDAD_PISCINA_M3 = 2_500


def analizar(lluvia, recuperado, *, area_km2=AREA_TALCA_KM2, capacidad_piscina_m3=CAPACIDAD_PISCINA_M3):
    """Calcula el volumen sobre Talca y los incrementos diarios de lluvia.

    Usa la estimación de P1 en 48 h. La acumulación debe ser físicamente
    coherente con ambas lecturas, y la capacidad y el área deben ser positivas.
    """
    positivo(capacidad_piscina_m3, "La capacidad de una piscina")
    real_finito(recuperado, "La lluvia recuperada")
    inicio, dia23, antes, despues, dia25, fin = (
        valor_registro(lluvia, t, "lluvia acumulada") for t in (0, 24, 45, 51, 72, 96)
    )
    estimado = analizar_newton(lluvia, recuperado)["estimacion_mm"]
    if not (0 <= inicio <= dia23 <= antes <= min(estimado, recuperado)
            <= max(estimado, recuperado) <= despues <= dia25 <= fin):
        raise ValueError("Las lecturas de lluvia acumulada, incluido t = 48 h, deben ser no decrecientes.")
    acumulada = fin - inicio
    volumen = volumen_sobre_area(acumulada, area_km2)
    estimaciones = (estimado - dia23, dia25 - estimado)
    recuperaciones = (recuperado - dia23, dia25 - recuperado)
    dias = [
        (fecha, inicio, fin, calculado, respaldo, respaldo - calculado)
        for (fecha, inicio, fin), calculado, respaldo in zip(
            (("2023-06-23", 24, 48), ("2023-06-24", 48, 72)),
            estimaciones, recuperaciones, strict=True
        )
    ]
    return {
        "acumulada_mm": acumulada,
        "volumen_m3": volumen,
        "piscinas": resultado_finito(volumen / capacidad_piscina_m3, "El equivalente en piscinas"),
        "dias": dias,
        "acumulada_dias_23_24_mm": dia25 - dia23,
    }


def main():
    resultado = analizar(leer_lluvia(), leer_lluvia_adicional()[TIEMPO_FALTANTE_H])
    escribir_tabla("p5_volumen_lluvia.csv", ("lluvia_mm", "area_km2", "volumen_m3", "piscinas_olimpicas"),
                   [(resultado["acumulada_mm"], AREA_TALCA_KM2, resultado["volumen_m3"], resultado["piscinas"])])
    escribir_tabla("p5_lluvia_diaria.csv",
                   ("fecha", "desde_h", "hasta_h", "con_estimacion_mm", "con_respaldo_mm", "cambio_mm"),
                   resultado["dias"])

    print(f"P5 | Volumen precipitado: {resultado['volumen_m3']:.4f} m³ | "
          f"Equivalencia: {resultado['piscinas']:.4f} piscinas")
    for fecha, _, _, estimado, respaldo, cambio in resultado["dias"]:
        print(f"{fecha} | Estimado: {estimado:.4f} mm | Respaldo: {respaldo:.4f} mm | Cambio: {cambio:+.4f} mm")
    print(f"Total de ambos días por cualquiera de los métodos: {resultado['acumulada_dias_23_24_mm']:.4f} mm")


if __name__ == "__main__":
    main()
