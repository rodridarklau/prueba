"""Validaciones numéricas comunes de los métodos del laboratorio."""

from math import isfinite
from numbers import Real


def real_finito(valor, nombre):
    """Exige un número real representable y devuelve el valor sin convertirlo."""
    if isinstance(valor, Real) and not isinstance(valor, bool):
        try:
            if isfinite(valor):
                return valor
        except OverflowError:
            pass
    raise ValueError(f"{nombre} debe ser un número real finito.")


def positivo(valor, nombre):
    """Exige una magnitud real finita estrictamente positiva."""
    if real_finito(valor, nombre) <= 0:
        raise ValueError(f"{nombre} debe ser positivo.")
    return valor


def resultado_finito(valor, nombre):
    """Detecta el desbordamiento del cálculo en lugar de propagar NaN o infinito."""
    try:
        return real_finito(valor, nombre)
    except ValueError as error:
        raise ArithmeticError(f"{nombre} excede el rango numérico del cálculo.") from error


def nodos_validos(nodos):
    """Exige al menos un nodo real finito y que todos sean distintos."""
    if len(nodos) == 0:
        raise ValueError("Se requiere al menos un nodo.")
    for nodo in nodos:
        real_finito(nodo, "Cada nodo")
    if len(set(nodos)) != len(nodos):
        raise ValueError("Los nodos deben ser distintos.")


def muestras_validas(nodos, valores, nombre="ordenada"):
    """Comprueba que cada nodo válido tiene exactamente un valor finito."""
    nodos_validos(nodos)
    if len(nodos) != len(valores):
        raise ValueError(f"Se requiere un valor de {nombre} por nodo.")
    for valor in valores:
        real_finito(valor, f"Cada valor de {nombre}")


def valor_registro(registro, instante, magnitud):
    """Obtiene un dato finito e identifica el instante si falta o es inválido."""
    valor = registro.get(instante)
    if valor is None:
        raise ValueError(f"Falta el dato de {magnitud} en t = {instante}.")
    return real_finito(valor, f"{magnitud} en t = {instante}")
