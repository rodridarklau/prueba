"""P2. Interpolación cúbica y cuadrática del caudal medio diario."""

from datetime import datetime, time, timedelta, timezone
from math import prod, sqrt

from .datos import SEGUNDOS_DIA, crear_grafico, escribir_tabla, guardar_grafico, leer_caudal

NODOS_CUBICO = (0, 1, 2, 3)
NODOS_CUADRATICO = (1, 2, 3)
TIEMPO_COMPARACION_DIAS = 2.5
TOLERANCIA = 1e-9


def vandermonde(nodos):
    return [[nodo**potencia for potencia in range(len(nodos) - 1, -1, -1)] for nodo in nodos]


def eliminacion_gaussiana(matriz, valores):
    dimension = len(valores)
    aumentada = [[*fila, valor] for fila, valor in zip(matriz, valores)]
    for columna in range(dimension):
        # El pivote de mayor magnitud reduce la amplificación de errores de redondeo.
        pivote = max(range(columna, dimension), key=lambda fila: abs(aumentada[fila][columna]))
        if aumentada[pivote][columna] == 0:
            raise ValueError("El sistema es singular.")
        aumentada[columna], aumentada[pivote] = aumentada[pivote], aumentada[columna]
        for fila in range(columna + 1, dimension):
            factor = aumentada[fila][columna] / aumentada[columna][columna]
            aumentada[fila][columna] = 0.0
            for indice in range(columna + 1, dimension + 1):
                aumentada[fila][indice] -= factor * aumentada[columna][indice]

    coeficientes = [0.0] * dimension
    for fila in range(dimension - 1, -1, -1):
        terminos_conocidos = sum(aumentada[fila][j] * coeficientes[j] for j in range(fila + 1, dimension))
        coeficientes[fila] = (aumentada[fila][-1] - terminos_conocidos) / aumentada[fila][fila]
    return coeficientes, aumentada


def evaluar_polinomio(coeficientes, tiempo):
    valor = 0.0
    for coeficiente in coeficientes:
        valor = valor * tiempo + coeficiente
    return valor


def evaluar_lagrange(nodos, valores, tiempo):
    return sum(
        valor * prod((tiempo - otro_nodo) / (nodo - otro_nodo)
                     for j, otro_nodo in enumerate(nodos) if j != i)
        for i, (nodo, valor) in enumerate(zip(nodos, valores))
    )


def derivar(coeficientes):
    grado = len(coeficientes) - 1
    return [coeficiente * (grado - indice) for indice, coeficiente in enumerate(coeficientes[:-1])]


def raices_reales(coeficientes):
    if len(coeficientes) == 2:
        lineal, constante = coeficientes
        return [-constante / lineal]
    cuadratico, lineal, constante = coeficientes
    discriminante = lineal**2 - 4 * cuadratico * constante
    if discriminante < 0:
        return []
    if discriminante == 0:
        return [-lineal / (2 * cuadratico)]
    raiz = sqrt(discriminante)
    return sorted([(-lineal + raiz) / (2 * cuadratico), (-lineal - raiz) / (2 * cuadratico)])


def analizar_polinomio(nodos, valores):
    matriz = vandermonde(nodos)
    coeficientes, triangular = eliminacion_gaussiana(matriz, valores)
    derivada = derivar(coeficientes)
    segunda = derivar(derivada)
    raices = raices_reales(derivada)
    candidatos = [nodos[0], *(t for t in raices if nodos[0] < t < nodos[-1]), nodos[-1]]
    puntos = [(t, evaluar_polinomio(coeficientes, t)) for t in candidatos]
    return {
        "matriz": matriz,
        "triangular": triangular,
        "coeficientes": coeficientes,
        "derivada": derivada,
        "segunda": segunda,
        "raices": raices,
        "puntos": puntos,
        "maximo": max(puntos, key=lambda punto: punto[1]),
    }


def fecha_gmt(fecha_origen, tiempo_dias):
    origen = datetime.combine(fecha_origen, time(), tzinfo=timezone.utc)
    return origen + timedelta(seconds=round(tiempo_dias * SEGUNDOS_DIA))


def main():
    from numpy import linalg, testing

    caudal = leer_caudal()
    valores = [caudal[t][1] for t in NODOS_CUBICO]
    cubico = analizar_polinomio(NODOS_CUBICO, valores)
    cuadratico = analizar_polinomio(NODOS_CUADRATICO, valores[1:])
    tiempo_comparacion = TIEMPO_COMPARACION_DIAS
    potencia = evaluar_polinomio(cubico["coeficientes"], tiempo_comparacion)
    lagrange = evaluar_lagrange(NODOS_CUBICO, valores, tiempo_comparacion)
    testing.assert_allclose(cubico["coeficientes"], linalg.solve(cubico["matriz"], valores),
                            rtol=0, atol=TOLERANCIA)
    testing.assert_allclose(potencia, lagrange, rtol=0, atol=TOLERANCIA)

    escribir_tabla("p2_vandermonde_triangular.csv", ("a3", "a2", "a1", "a0", "termino_m3_s"),
                   cubico["triangular"])
    escribir_tabla("p2_evaluacion.csv", ("t_dias", "vandermonde_m3_s", "lagrange_m3_s"),
                   [(tiempo_comparacion, potencia, lagrange)])
    escribir_tabla("p2_coeficientes.csv", ("grado", "a3", "a2", "a1", "a0"),
                   [(3, *cubico["coeficientes"]), (2, "", *cuadratico["coeficientes"])])
    escribir_tabla("p2_puntos_criticos.csv", ("grado", "t_dias", "segunda_derivada_m3_s_por_dia2", "en_intervalo"),
                   ((len(nodos) - 1, t, evaluar_polinomio(analisis["segunda"], t), nodos[0] <= t <= nodos[-1])
                    for nodos, analisis in ((NODOS_CUBICO, cubico), (NODOS_CUADRATICO, cuadratico))
                    for t in analisis["raices"]))
    origen = caudal[0][0]
    escribir_tabla("p2_maximos.csv", ("grado", "t_dias", "fecha_gmt_aprox", "caudal_m3_s"),
                   ((grado, t, fecha_gmt(origen, t).isoformat(), valor)
                    for grado, (t, valor) in ((3, cubico["maximo"]), (2, cuadratico["maximo"]))))
    delta_dias = cubico["maximo"][0] - cuadratico["maximo"][0]
    delta_caudal = cubico["maximo"][1] - cuadratico["maximo"][1]
    escribir_tabla("p2_comparacion_maximos.csv", ("delta_dias", "delta_h", "delta_m3_s"),
                   [(delta_dias, delta_dias * 24, delta_caudal)])

    figura, ejes = crear_grafico("Máximos estimados del caudal del Maule",
                                 "Tiempo desde el 22 de junio (días, GMT)", "Caudal (m³/s)")
    for nodos, analisis, color, marcador in (
        (NODOS_CUBICO, cubico, "tab:blue", "D"),
        (NODOS_CUADRATICO, cuadratico, "tab:orange", "^"),
    ):
        grado = len(nodos) - 1
        tiempos = [nodos[0] + (nodos[-1] - nodos[0]) * i / 240 for i in range(241)]
        ejes.plot(tiempos, [evaluar_polinomio(analisis["coeficientes"], t) for t in tiempos],
                  color=color, label=f"Polinomio de grado {grado}")
        ejes.scatter(*analisis["maximo"], marker=marcador, facecolors="white", edgecolors=color,
                     s=75, zorder=4, label=f"Máximo de grado {grado}")
    ejes.scatter(NODOS_CUBICO, valores, color="black", s=24, zorder=3, label="Promedios diarios")
    ejes.legend(loc="lower right")
    guardar_grafico(figura, "p2_picos_caudal.png")

    print(f"P2 | P3(2.5) = {potencia:.4f} m³/s por ambos métodos")
    for grado, (t, valor) in ((3, cubico["maximo"]), (2, cuadratico["maximo"])):
        print(f"Grado {grado} | t = {t:.4f} días | {valor:.4f} m³/s | {fecha_gmt(origen, t):%Y-%m-%d %H:%M:%S} GMT")
    print(f"Diferencia cúbico menos cuadrático: {delta_dias * 24:.4f} h | {delta_caudal:.4f} m³/s")


if __name__ == "__main__":
    main()
