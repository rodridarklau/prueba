"""P5. Volumen precipitado en Talca y acumulación por día."""

from .datos import AREA_TALCA_KM2, escribir_tabla, leer_lluvia, leer_lluvia_adicional
from .p1_newton import TIEMPO_FALTANTE_H, analizar as analizar_newton
from .p3_derivacion import volumen_sobre_area

CAPACIDAD_PISCINA_M3 = 2_500


def analizar(lluvia, recuperado):
    estimado = analizar_newton(lluvia, recuperado)["estimacion_mm"]
    acumulada = lluvia[96] - lluvia[0]
    volumen = volumen_sobre_area(acumulada, AREA_TALCA_KM2)
    estimaciones = (estimado - lluvia[24], lluvia[72] - estimado)
    recuperaciones = (recuperado - lluvia[24], lluvia[72] - recuperado)
    dias = [
        (fecha, inicio, fin, calculado, respaldo, respaldo - calculado)
        for (fecha, inicio, fin), calculado, respaldo in zip(
            (("2023-06-23", 24, 48), ("2023-06-24", 48, 72)),
            estimaciones, recuperaciones
        )
    ]
    return {
        "acumulada_mm": acumulada,
        "volumen_m3": volumen,
        "piscinas": volumen / CAPACIDAD_PISCINA_M3,
        "dias": dias,
        "acumulada_dias_23_24_mm": lluvia[72] - lluvia[24],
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
