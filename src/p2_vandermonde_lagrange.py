"""P2. Interpolación cúbica y cuadrática del caudal medio diario."""

from datetime import UTC, date, datetime, time, timedelta
from decimal import Decimal, localcontext
from fractions import Fraction
from math import fsum, prod
from sys import float_info

from .datos import SEGUNDOS_DIA, crear_grafico, escribir_tabla, guardar_grafico, leer_caudal
from .validacion import muestras_validas, nodos_validos, real_finito, resultado_finito

NODOS_CUBICO = (0, 1, 2, 3)
NODOS_CUADRATICO = (1, 2, 3)
TIEMPO_COMPARACION_DIAS = 2.5
TOLERANCIA = 1e-9
EPSILON = float_info.epsilon


def vandermonde(nodos):
    """Forma la matriz cuadrada de potencias descendentes de nodos finitos y distintos."""
    nodos_validos(nodos)
    potencias = range(len(nodos) - 1, -1, -1)
    try:
        return [[resultado_finito(nodo**k, "Potencia de Vandermonde") for k in potencias] for nodo in nodos]
    except OverflowError as error:
        raise ArithmeticError("Una potencia de Vandermonde excede el rango numérico.") from error


def _verificar_residuo(terminos, referencia, tolerancia, mensaje):
    """Comprueba el error hacia atrás contra la escala absoluta local."""
    escala = sum(map(abs, terminos)) + abs(referencia)
    if abs(sum(terminos) - referencia) > Fraction(tolerancia) * escala:
        raise ArithmeticError(mensaje)


def eliminacion_gaussiana(matriz, valores):
    """Resuelve Ax = b por pivoteo parcial y sustitución hacia atrás.

    A debe ser cuadrada y no vacía, con un b finito por fila. Devuelve la
    solución y una copia de la triangular ampliada. Un pivote nulo indica
    singularidad y uno del orden de n·eps respecto de su fila indica
    pérdida de rango numérico.
    """
    dimension = len(valores)
    if dimension == 0 or len(matriz) != dimension or any(len(fila) != dimension for fila in matriz):
        raise ValueError("Se requiere una matriz cuadrada no vacía y un término independiente por fila.")
    for fila in matriz:
        for elemento in fila:
            real_finito(elemento, "Cada elemento de A")
    for valor in valores:
        real_finito(valor, "Cada elemento de b")

    aumentada = [[*fila, valor] for fila, valor in zip(matriz, valores, strict=True)]
    escalas = [max(map(abs, fila)) for fila in matriz]
    umbral = dimension * EPSILON
    for columna in range(dimension):
        # El pivote de mayor magnitud reduce la amplificación de errores de redondeo.
        pivote = max(range(columna, dimension), key=lambda fila: abs(aumentada[fila][columna]))
        valor_pivote = aumentada[pivote][columna]
        if valor_pivote == 0:
            raise ValueError("El sistema es singular.")
        if abs(valor_pivote) / escalas[pivote] <= umbral:
            raise ArithmeticError("El pivote es demasiado pequeño respecto de la escala de su fila.")
        aumentada[columna], aumentada[pivote] = aumentada[pivote], aumentada[columna]
        escalas[columna], escalas[pivote] = escalas[pivote], escalas[columna]
        for fila in range(columna + 1, dimension):
            factor = aumentada[fila][columna] / valor_pivote
            aumentada[fila][columna] = 0.0
            for indice in range(columna + 1, dimension + 1):
                valor = aumentada[fila][indice] - factor * aumentada[columna][indice]
                aumentada[fila][indice] = resultado_finito(valor, "La matriz ampliada")

    coeficientes = [0.0] * dimension
    for fila in range(dimension - 1, -1, -1):
        conocidos = fsum(aumentada[fila][j] * coeficientes[j] for j in range(fila + 1, dimension))
        valor = (aumentada[fila][-1] - conocidos) / aumentada[fila][fila]
        coeficientes[fila] = resultado_finito(valor, "La solución del sistema")

    # El residuo exacto evita repetir los redondeos de la eliminación.
    # El margen de 16 veces n·eps admite redondeo acumulado en ambas sustituciones.
    solucion_racional = list(map(Fraction, coeficientes))
    for fila, referencia in zip(matriz, valores, strict=True):
        terminos = [Fraction(a) * x for a, x in zip(fila, solucion_racional, strict=True)]
        _verificar_residuo(terminos, Fraction(referencia), 16 * umbral, "El residuo Ax − b es excesivo.")
    return coeficientes, aumentada


def _coeficientes_validos(coeficientes):
    if len(coeficientes) == 0:
        raise ValueError("Se requiere al menos un coeficiente.")
    for coeficiente in coeficientes:
        real_finito(coeficiente, "Cada coeficiente")
    inicio = next((i for i, a in enumerate(coeficientes) if a != 0), len(coeficientes) - 1)
    return coeficientes[inicio:]


def evaluar_polinomio(coeficientes, tiempo):
    """Evalúa coeficientes descendentes por el método de Horner en un punto finito."""
    coeficientes = _coeficientes_validos(coeficientes)
    real_finito(tiempo, "El tiempo de evaluación")
    valor = coeficientes[0]
    for coeficiente in coeficientes[1:]:
        valor = valor * tiempo + coeficiente
    return resultado_finito(valor, "La evaluación del polinomio")


def evaluar_lagrange(nodos, valores, tiempo):
    """Evalúa la suma de las bases cardinales de nodos distintos y finitos."""
    muestras_validas(nodos, valores)
    real_finito(tiempo, "El tiempo de evaluación")
    for nodo, valor in zip(nodos, valores, strict=True):
        if tiempo == nodo:
            return valor
    terminos = (
        valor * prod((tiempo - otro_nodo) / (nodo - otro_nodo)
                     for j, otro_nodo in enumerate(nodos) if j != i)
        for i, (nodo, valor) in enumerate(zip(nodos, valores, strict=True))
    )
    return resultado_finito(fsum(terminos), "La evaluación de Lagrange")


def derivar(coeficientes):
    """Deriva coeficientes descendentes finitos. La derivada de una constante es [0]."""
    coeficientes = _coeficientes_validos(coeficientes)
    grado = len(coeficientes) - 1
    return [
        resultado_finito(coeficiente * (grado - i), "El coeficiente de la derivada")
        for i, coeficiente in enumerate(coeficientes[:-1])
    ] or [0.0]


def _raices_cuadraticas(a, b, c):
    # El signo exacto del discriminante conserva raíces cercanas sin umbrales.
    discriminante = b*b - 4*a*c
    if discriminante < 0:
        return []
    if discriminante == 0:
        return [-b / (2*a)]

    def decimal(fraccion):
        return Decimal(fraccion.numerator) / Decimal(fraccion.denominator)

    # Viète da la segunda raíz sin restar dos cantidades cercanas.
    with localcontext() as contexto:
        contexto.prec = 40
        decimal_b = decimal(b)
        raiz_d = decimal(discriminante).sqrt()
        q = -(decimal_b + raiz_d.copy_sign(decimal_b)) / 2
        return [q / decimal(a), decimal(c) / q]


def raices_reales(coeficientes) -> list[float] | None:
    """Devuelve raíces reales ordenadas para coeficientes finitos descendentes.

    Admite hasta grado 2 e ignora ceros iniciales. None indica que todo real
    es raíz y [] indica que no hay raíces reales. Una raíz doble se lista
    una vez. Lanza ArithmeticError si float no permite un residuo aceptable.
    """
    coeficientes = _coeficientes_validos(coeficientes)
    grado = len(coeficientes) - 1
    if grado == 0:
        return None if coeficientes[0] == 0 else []
    if grado > 2:
        raise ValueError("La resolución de raíces admite polinomios de grado hasta dos.")

    exactos = list(map(Fraction, coeficientes))
    aproximadas = _raices_cuadraticas(*exactos) if grado == 2 else [-exactos[1] / exactos[0]]
    raices = []
    for aproximada in aproximadas:
        try:
            raiz = resultado_finito(float(aproximada), "La raíz")
        except OverflowError as error:
            raise ArithmeticError("La raíz excede el rango de float.") from error
        x = Fraction(raiz)
        terminos = [a * x**(grado - i) for i, a in enumerate(exactos)]
        _verificar_residuo(terminos, 0, 16 * EPSILON, "La raíz no es representable con un residuo aceptable.")
        raices.append(raiz)
    return sorted(raices)


def _clasificar_criticos(derivada, raices, inicio, fin):
    # Los factores de la derivada dan el signo a ambos lados de sus raíces.
    if not raices:
        return []
    if len(derivada) == 2:
        clases = ["mínimo local" if derivada[0] > 0 else "máximo local"]
    elif len(raices) == 1:
        clases = ["estacionario sin extremo"]
    elif derivada[0] > 0:
        clases = ["máximo local", "mínimo local"]
    else:
        clases = ["mínimo local", "máximo local"]
    return [(t, clase, inicio < t < fin) for t, clase in zip(raices, clases, strict=True)]


def analizar_polinomio(nodos, valores):
    """Interpola hasta cuatro nodos y busca el máximo global en su intervalo.

    Clasifica todos los críticos, compara los interiores con ambos extremos
    y devuelve el primer instante en caso de empate.
    """
    if not 1 <= len(nodos) <= 4:
        raise ValueError("Se requiere entre uno y cuatro nodos para analizar el interpolante.")
    matriz = vandermonde(nodos)
    coeficientes, triangular = eliminacion_gaussiana(matriz, valores)
    if all(valor == valores[0] for valor in valores):
        # Con muestras iguales, la unicidad da la constante exacta. El redondeo
        # de Gauss puede dejar términos diminutos que crean extremos espurios.
        coeficientes = [0.0] * (len(nodos) - 1) + [valores[0]]
    derivada = derivar(coeficientes)
    segunda = derivar(derivada)
    raices = raices_reales(derivada)
    inicio, fin = min(nodos), max(nodos)
    criticos = _clasificar_criticos(derivada, raices, inicio, fin)
    candidatos = [inicio, *(t for t, _, interior in criticos if interior)]
    if fin != inicio:
        candidatos.append(fin)
    puntos = [(t, evaluar_polinomio(coeficientes, t)) for t in candidatos]
    return {
        "matriz": matriz,
        "triangular": triangular,
        "coeficientes": coeficientes,
        "derivada": derivada,
        "segunda": segunda,
        "raices": raices,
        "criticos": criticos,
        "puntos": puntos,
        "maximo": max(puntos, key=lambda punto: punto[1]),
    }


def fecha_gmt(fecha_origen: date, tiempo_dias: float) -> datetime:
    """Convierte días relativos a una fecha GMT y redondea al segundo."""
    real_finito(tiempo_dias, "El tiempo en días")
    origen = datetime.combine(fecha_origen, time(), tzinfo=UTC)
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
                    for t in analisis["raices"] or ()))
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
        fecha = fecha_gmt(origen, t)
        print(f"Grado {grado} | t = {t:.4f} días | {valor:.4f} m³/s | {fecha:%Y-%m-%d %H:%M:%S} GMT")
    print(f"Diferencia cúbico menos cuadrático: {delta_dias * 24:.4f} h | {delta_caudal:.4f} m³/s")


if __name__ == "__main__":
    main()
