"""P1. Interpolación de Newton de la lluvia acumulada en t = 48 h."""

from math import isclose, prod

from .datos import (
    crear_grafico,
    escribir_tabla,
    guardar_grafico,
    leer_lluvia,
    leer_lluvia_adicional,
)

NODOS = (39, 42, 45, 51, 54)
TIEMPO_FALTANTE_H = 48
NODO_EXTRA = 57


def diferencias_divididas(nodos, valores):
    if not nodos or len(nodos) != len(valores) or len(set(nodos)) != len(nodos):
        raise ValueError("Se requieren nodos distintos y un valor por nodo.")
    tabla = [[valor] for valor in valores]
    # La columna k usa los extremos x_i y x_(i+k), aunque el paso sea irregular.
    for orden in range(1, len(nodos)):
        for fila in range(len(nodos) - orden):
            numerador = tabla[fila + 1][orden - 1] - tabla[fila][orden - 1]
            tabla[fila].append(numerador / (nodos[fila + orden] - nodos[fila]))
    return tabla


def evaluar_newton(nodos, coeficientes, tiempo):
    valor = coeficientes[-1]
    for indice in range(len(coeficientes) - 2, -1, -1):
        valor = coeficientes[indice] + (tiempo - nodos[indice]) * valor
    return valor


def analizar(lluvia, recuperado):
    tiempo = TIEMPO_FALTANTE_H
    nodos_ampliados = (*NODOS, NODO_EXTRA)
    nodos_inversos = NODOS[::-1]
    tabla = diferencias_divididas(NODOS, [lluvia[t] for t in NODOS])
    inversa = diferencias_divididas(nodos_inversos, [lluvia[t] for t in nodos_inversos])
    ampliada = diferencias_divididas(nodos_ampliados, [lluvia[t] for t in nodos_ampliados])

    estimacion = evaluar_newton(nodos_inversos, inversa[0], tiempo)
    progresiva = evaluar_newton(NODOS, tabla[0], tiempo)
    error_estimado = ampliada[0][-1] * prod(tiempo - nodo for nodo in NODOS)
    error_real = recuperado - estimacion
    return {
        "tabla": tabla,
        "inversa": inversa,
        "ampliada": ampliada,
        "estimacion_mm": estimacion,
        "progresiva_mm": progresiva,
        "error_estimado_mm": error_estimado,
        "error_real_mm": error_real,
        "error_absoluto_mm": abs(error_real),
        "error_relativo": abs(error_real) / abs(recuperado),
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
        escribir_tabla(nombre, encabezados,
                       ((t, *fila, *([""] * (len(nodos) - len(fila)))) for t, fila in zip(nodos, tabla)))

    estimacion = resultado["estimacion_mm"]
    escribir_tabla("p1_estimacion.csv", ("magnitud", "valor", "unidad"), (
        ("regresiva", estimacion, "mm"),
        ("progresiva", resultado["progresiva_mm"], "mm"),
        ("respaldo", recuperado, "mm"),
        ("ampliada", estimacion + resultado["error_estimado_mm"], "mm"),
        ("error_estimado", resultado["error_estimado_mm"], "mm"),
        ("error_real", resultado["error_real_mm"], "mm"),
        ("error_absoluto", resultado["error_absoluto_mm"], "mm"),
        ("error_relativo", resultado["error_relativo"], "1"),
        ("error_porcentual", 100 * resultado["error_relativo"], "%"),
    ))

    figura, ejes = crear_grafico("Reconstrucción de la lluvia acumulada en Talca", "Tiempo (h)", "Lluvia acumulada (mm)")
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
