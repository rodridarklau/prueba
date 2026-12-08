"""P1. Interpolación de Newton de la lluvia acumulada en t = 48 h."""

from math import isclose, prod

from .datos import (
    crear_grafico,
    escribir_tabla,
    guardar_grafico,
    leer_lluvia,
    leer_lluvia_adicional,
)
from .validacion import muestras_validas, real_finito, resultado_finito, valor_registro

NODOS = (39, 42, 45, 51, 54)
TIEMPO_FALTANTE_H = 48
NODO_EXTRA = 57


def diferencias_divididas(nodos, valores):
    """Construye la tabla triangular de Newton para nodos distintos y finitos.

    Cada posición de valor corresponde al nodo de la misma posición. Las
    columnas de orden k dividen la diferencia previa por x[i+k] - x[i].
    Para un único nodo devuelve una fila con su valor, sin diferencias.
    """
    muestras_validas(nodos, valores)
    tabla = [[valor] for valor in valores]
    # La columna k usa los extremos x_i y x_(i+k), aunque el paso sea irregular.
    for orden in range(1, len(nodos)):
        for fila in range(len(nodos) - orden):
            numerador = tabla[fila + 1][orden - 1] - tabla[fila][orden - 1]
            intervalo = resultado_finito(nodos[fila + orden] - nodos[fila], "La distancia entre nodos")
            tabla[fila].append(resultado_finito(numerador / intervalo, "La diferencia dividida"))
    return tabla


def evaluar_newton(nodos, coeficientes, tiempo):
    """Evalúa por anidamiento usando un coeficiente finito por nodo distinto.

    El orden de los nodos es el de la tabla que originó los coeficientes.
    Los coeficientes de orden k provienen de la primera fila de la tabla.
    """
    muestras_validas(nodos, coeficientes, "coeficiente")
    real_finito(tiempo, "El tiempo de evaluación")
    valor = coeficientes[-1]
    for indice in range(len(coeficientes) - 2, -1, -1):
        valor = coeficientes[indice] + (tiempo - nodos[indice]) * valor
    return resultado_finito(valor, "La evaluación de Newton")


def analizar(lluvia, recuperado):
    """Calcula P(48), el cambio N5 − N4 y el error firmado respaldo − N4.

    Requiere las muestras de la tabla del laboratorio. El error relativo se
    representa con None si el valor de respaldo es cero.
    """
    real_finito(recuperado, "El valor recuperado")
    tiempo = TIEMPO_FALTANTE_H
    nodos_ampliados = (*NODOS, NODO_EXTRA)
    nodos_inversos = NODOS[::-1]
    valores = [valor_registro(lluvia, t, "lluvia") for t in nodos_ampliados]
    tabla = diferencias_divididas(NODOS, valores[:-1])
    inversa = diferencias_divididas(nodos_inversos, valores[-2::-1])
    ampliada = diferencias_divididas(nodos_ampliados, valores)

    estimacion = evaluar_newton(nodos_inversos, inversa[0], tiempo)
    progresiva = evaluar_newton(NODOS, tabla[0], tiempo)
    error_estimado = resultado_finito(
        ampliada[0][-1] * prod(tiempo - nodo for nodo in NODOS), "La estimación del error"
    )
    error_real = resultado_finito(recuperado - estimacion, "El error firmado")
    error_relativo = None
    if recuperado != 0:
        error_relativo = resultado_finito(abs(error_real) / abs(recuperado), "El error relativo")
    return {
        "tabla": tabla,
        "inversa": inversa,
        "ampliada": ampliada,
        "estimacion_mm": estimacion,
        "progresiva_mm": progresiva,
        "error_estimado_mm": error_estimado,
        "error_real_mm": error_real,
        "error_absoluto_mm": abs(error_real),
        "error_relativo": error_relativo,
    }


def main():
    lluvia = leer_lluvia()
    tiempo = TIEMPO_FALTANTE_H
    recuperado = leer_lluvia_adicional()[tiempo]
    resultado = analizar(lluvia, recuperado)
    coeficientes = resultado["tabla"][0]
    if not all(isclose(evaluar_newton(NODOS, coeficientes, t), lluvia[t], rel_tol=0, abs_tol=1e-10)
               for t in NODOS):
        raise ArithmeticError("El polinomio de Newton no reproduce los nodos.")
    if not isclose(resultado["estimacion_mm"], resultado["progresiva_mm"], rel_tol=0, abs_tol=1e-10):
        raise ArithmeticError("Las dos representaciones de Newton divergen.")

    for nombre, nodos, tabla in (
        ("p1_diferencias_divididas.csv", NODOS, resultado["tabla"]),
        ("p1_diferencias_regresivas.csv", NODOS[::-1], resultado["inversa"]),
        ("p1_diferencias_ampliadas.csv", (*NODOS, NODO_EXTRA), resultado["ampliada"]),
    ):
        encabezados = ["t_h", "orden_0_mm"] + [f"orden_{k}_mm_h{k}" for k in range(1, len(nodos))]
        filas = ((t, *fila, *([""] * (len(nodos) - len(fila)))) for t, fila in zip(nodos, tabla, strict=True))
        escribir_tabla(nombre, encabezados, filas)

    estimacion = resultado["estimacion_mm"]
    relativo = resultado["error_relativo"]
    escribir_tabla("p1_estimacion.csv", ("magnitud", "valor", "unidad"), (
        ("regresiva", estimacion, "mm"),
        ("progresiva", resultado["progresiva_mm"], "mm"),
        ("respaldo", recuperado, "mm"),
        ("ampliada", estimacion + resultado["error_estimado_mm"], "mm"),
        ("error_estimado", resultado["error_estimado_mm"], "mm"),
        ("error_real", resultado["error_real_mm"], "mm"),
        ("error_absoluto", resultado["error_absoluto_mm"], "mm"),
        ("error_relativo", relativo, "1"),
        ("error_porcentual", None if relativo is None else 100 * relativo, "%"),
    ))

    figura, ejes = crear_grafico(
        "Reconstrucción de la lluvia acumulada en Talca", "Tiempo (h)", "Lluvia acumulada (mm)"
    )
    tiempos = [NODOS[0] + (NODOS[-1] - NODOS[0]) * i / 240 for i in range(241)]
    ejes.plot(tiempos, [evaluar_newton(NODOS, coeficientes, t) for t in tiempos],
              color="tab:blue", label="Newton de grado 4")
    ejes.scatter(NODOS, [lluvia[t] for t in NODOS], color="tab:blue", label="Nodos usados", zorder=3)
    ejes.scatter(tiempo, estimacion, color="tab:orange", marker="D", s=58, label="Estimación", zorder=4)
    ejes.scatter(tiempo, recuperado, color="tab:green", marker="x", s=70, label="Dato recuperado", zorder=4)
    ejes.legend()
    guardar_grafico(figura, "p1_newton.png")

    print(f"P1 | P(48) = {estimacion:.4f} mm | "
          f"error estimado = {resultado['error_estimado_mm']:.4f} mm | "
          f"error real = {resultado['error_real_mm']:.4f} mm")


if __name__ == "__main__":
    main()
