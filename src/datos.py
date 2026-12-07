"""Lectura de datos y escritura de los resultados del laboratorio."""

import csv
from datetime import date
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
DATOS = RAIZ / "data"
RESULTADOS = RAIZ / "results"
AREA_TALCA_KM2 = 232
SEGUNDOS_DIA = 86_400
M3_POR_MM3 = 1_000_000


def _leer(nombre):
    with (DATOS / nombre).open(encoding="utf-8", newline="") as archivo:
        return list(csv.DictReader(archivo))


def leer_lluvia():
    return {
        int(fila["t_h"]): float(valor) if (valor := fila["precipitacion_acumulada_mm"]) else None
        for fila in _leer("lluvia_talca.csv")
    }


def leer_lluvia_adicional():
    return {
        int(fila["t_h"]): float(fila["precipitacion_acumulada_mm"])
        for fila in _leer("lluvia_talca_adicional.csv")
    }


def leer_caudal():
    return {
        int(fila["t_dias"]): (date.fromisoformat(fila["fecha_gmt"]), float(fila["caudal_m3_s"]))
        for fila in _leer("caudal_maule.csv")
    }


def escribir_tabla(nombre, encabezados, filas):
    ruta = RESULTADOS / "tablas" / nombre
    ruta.parent.mkdir(parents=True, exist_ok=True)
    with ruta.open("w", encoding="utf-8", newline="") as archivo:
        escritor = csv.writer(archivo, lineterminator="\n")
        escritor.writerow(encabezados)
        for fila in filas:
            escritor.writerow(f"{valor:.4f}" if isinstance(valor, float) else valor for valor in fila)


def crear_grafico(titulo, eje_x, eje_y):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figura, ejes = plt.subplots(figsize=(8, 4.6), layout="constrained")
    ejes.set(title=titulo, xlabel=eje_x, ylabel=eje_y)
    ejes.grid(alpha=0.25)
    ejes.set_axisbelow(True)
    return figura, ejes


def guardar_grafico(figura, nombre):
    import matplotlib.pyplot as plt

    ruta = RESULTADOS / "graficos" / nombre
    ruta.parent.mkdir(parents=True, exist_ok=True)
    figura.savefig(ruta, dpi=300)
    plt.close(figura)
