"""Lectura de datos y escritura de los resultados del laboratorio."""

import csv
from datetime import date, timedelta
from pathlib import Path

from .validacion import real_finito

RAIZ = Path(__file__).resolve().parents[1]
DATOS = RAIZ / "data"
RESULTADOS = RAIZ / "results"
AREA_TALCA_KM2 = 232
SEGUNDOS_DIA = 86_400
M3_POR_MM3 = 1_000_000
FECHA_ORIGEN_CAUDAL = date(2023, 6, 22)
HORAS_LLUVIA = tuple(range(0, 97, 3))
HORAS_ADICIONALES = (48, 77, 79)
DIAS_CAUDAL = tuple(range(-7, 24))


def _leer(nombre, columnas, columna_tiempo, tiempos):
    """Lee la tabla y comprueba su esquema y malla antes de devolver las filas."""
    ruta = DATOS / nombre
    if not ruta.is_file():
        raise FileNotFoundError(f"No existe el archivo de datos {ruta}.")
    filas = {}
    with ruta.open(encoding="utf-8-sig", newline="") as archivo:
        lector = csv.reader(archivo, strict=True)
        try:
            encabezado = next(lector, None)
            if encabezado != list(columnas):
                raise ValueError(f"{nombre}: se esperaban los encabezados {', '.join(columnas)}.")
            for campos in lector:
                ubicacion = f"{nombre}, línea {lector.line_num}"
                if len(campos) != len(columnas):
                    raise ValueError(f"{ubicacion}: se esperaban {len(columnas)} columnas.")
                fila = dict(zip(columnas, campos, strict=True))
                try:
                    tiempo = int(fila[columna_tiempo])
                except ValueError as error:
                    raise ValueError(f"{ubicacion}: {columna_tiempo} debe ser un entero.") from error
                if tiempo in filas:
                    raise ValueError(f"{ubicacion}: instante duplicado {tiempo}.")
                filas[tiempo] = (ubicacion, fila)
        except (csv.Error, UnicodeError) as error:
            raise ValueError(f"{nombre}, línea {lector.line_num}: CSV mal formado.") from error
    if tuple(filas) != tiempos:
        raise ValueError(f"{nombre}: los instantes deben corresponder a {tiempos} en ese orden.")
    return filas


def _magnitud(texto, ubicacion):
    if not texto.strip():
        raise ValueError(f"{ubicacion}: dato faltante.")
    try:
        valor = float(texto)
    except ValueError as error:
        raise ValueError(f"{ubicacion}: la magnitud debe ser numérica.") from error
    if real_finito(valor, ubicacion) < 0:
        raise ValueError(f"{ubicacion}: la magnitud debe ser no negativa.")
    return valor


def leer_lluvia() -> dict[int, float | None]:
    """Devuelve la malla de 3 h y conserva el único faltante, en 48 h."""
    columna_lluvia = "precipitacion_acumulada_mm"
    filas = _leer("lluvia_talca.csv", ("t_h", columna_lluvia), "t_h", HORAS_LLUVIA)
    lluvia = {}
    ultima_lectura = 0.0
    for tiempo, (ubicacion, fila) in filas.items():
        if tiempo == 48:
            if fila[columna_lluvia].strip():
                raise ValueError(f"{ubicacion}: el dato original de t = 48 h debe quedar vacío.")
            lluvia[tiempo] = None
        else:
            lectura = _magnitud(fila[columna_lluvia], ubicacion)
            if lectura < ultima_lectura:
                raise ValueError(f"{ubicacion}: la precipitación acumulada no puede disminuir.")
            lluvia[tiempo] = ultima_lectura = lectura
    return lluvia


def leer_lluvia_adicional() -> dict[int, float]:
    """Devuelve el respaldo y las dos lecturas horarias complementarias."""
    columna_lluvia = "precipitacion_acumulada_mm"
    filas = _leer(
        "lluvia_talca_adicional.csv", ("t_h", columna_lluvia, "origen"), "t_h", HORAS_ADICIONALES
    )
    return {t: _magnitud(fila[columna_lluvia], ubicacion) for t, (ubicacion, fila) in filas.items()}


def leer_caudal() -> dict[int, tuple[date, float]]:
    """Devuelve el caudal por día y coteja la fecha GMT contra el día relativo."""
    filas = _leer("caudal_maule.csv", ("fecha_gmt", "t_dias", "caudal_m3_s"), "t_dias", DIAS_CAUDAL)
    caudal = {}
    for tiempo, (ubicacion, fila) in filas.items():
        fecha = FECHA_ORIGEN_CAUDAL + timedelta(days=tiempo)
        if fila["fecha_gmt"] != fecha.isoformat():
            raise ValueError(f"{ubicacion}: para t = {tiempo} se esperaba la fecha GMT {fecha.isoformat()}.")
        caudal[tiempo] = (fecha, _magnitud(fila["caudal_m3_s"], ubicacion))
    return caudal


def escribir_tabla(nombre, encabezados, filas):
    """Guarda el CSV en UTF-8, con LF y redondeo a cuatro decimales al exportar."""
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
    """Guarda un PNG a 300 DPI y libera la figura incluso si falla la escritura."""
    import matplotlib.pyplot as plt

    ruta = RESULTADOS / "graficos" / nombre
    try:
        ruta.parent.mkdir(parents=True, exist_ok=True)
        figura.savefig(ruta, dpi=300)
    finally:
        plt.close(figura)
