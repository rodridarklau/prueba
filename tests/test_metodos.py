"""Pruebas con valores del PDF, polinomios conocidos y referencias independientes."""

import csv
import io
import unittest
from contextlib import redirect_stdout
from datetime import date, timedelta
from fractions import Fraction
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from PIL import Image

from src import datos, p1_newton, p2_vandermonde_lagrange, p3_derivacion, p4_integracion, p5_volumenes

# Referencias de las pp. 5–6, en el mismo formato decimal que el enunciado.
LLUVIA_PDF = """
0,0 1,4 9,9 23,6 29,6 36,7 51,6 53,0 54,6 55,8 62,6
70,7 72,2 74,4 77,1 78,4 - 90,6 96,8 102,2 108,7 113,4
114,0 114,0 114,8 122,7 148,2 149,7 150,6 152,1 154,9 155,5 155,8
"""
CAUDAL_PDF = """
351,37 330,13 313,05 298,92 287,40 276,97 268,15 1.072,99
3.442,50 5.481,77 5.210,95 3.530,83 2.414,46 1.980,53 1.658,59 1.457,81
1.329,45 1.376,21 1.533,62 1.488,36 1.447,77 1.338,68 1.229,27 1.314,22
1.332,52 1.192,99 1.090,44 1.212,39 1.272,50 1.126,20 1.012,91
"""


def fraccion_pdf(valor):
    return Fraction(valor.replace(".", "").replace(",", "."))


def caudal_pdf():
    return dict(zip(range(-7, 24), map(fraccion_pdf, CAUDAL_PDF.split()), strict=True))


def pesos_integrados(ancho):
    """Integra las bases cardinales con coeficientes racionales en [0, ancho]."""
    pesos = []
    for nodo in range(ancho + 1):
        polinomio = [Fraction(1)]
        for otro in range(ancho + 1):
            if otro != nodo:
                # Multiplicación por (x - otro) / (nodo - otro), potencias ascendentes.
                terminos = [coef / (nodo - otro) for coef in polinomio]
                polinomio = [a - otro * b for a, b in zip([0, *terminos], [*terminos, 0], strict=True)]
        pesos.append(sum(coef * ancho**k / k for k, coef in enumerate(polinomio, start=1)))
    return pesos


class DatosTest(unittest.TestCase):
    def test_lluvia_tabla_1_y_registros_adicionales(self):
        lluvia = datos.leer_lluvia()
        esperados = [None if token == "-" else float(fraccion_pdf(token)) for token in LLUVIA_PDF.split()]
        self.assertEqual(list(lluvia), list(range(0, 97, 3)))
        self.assertEqual(list(lluvia.values()), esperados)
        self.assertEqual(datos.leer_lluvia_adicional(), {48: 82.4, 77: 141.5, 79: 148.7})
        observaciones = [valor for valor in lluvia.values() if valor is not None]
        self.assertEqual(observaciones, sorted(observaciones))

    def test_caudal_tabla_2_fechas_y_unidades(self):
        caudal = datos.leer_caudal()
        esperado = caudal_pdf()
        self.assertEqual(list(caudal), list(esperado))
        for t, (fecha, valor) in caudal.items():
            self.assertEqual(fecha, date(2023, 6, 22) + timedelta(days=t))
            self.assertEqual(valor, float(esperado[t]))
            self.assertGreater(valor, 0)
        encabezados = {
            "lluvia_talca.csv": ["t_h", "precipitacion_acumulada_mm"],
            "caudal_maule.csv": ["fecha_gmt", "t_dias", "caudal_m3_s"],
        }
        for nombre, columnas in encabezados.items():
            with (datos.DATOS / nombre).open(encoding="utf-8", newline="") as archivo:
                self.assertEqual(next(csv.reader(archivo)), columnas)


class InterpolacionTest(unittest.TestCase):
    def test_newton_polinomio_conocido_y_orden_de_nodos(self):
        def funcion(t):
            return 2*t**4 - 3*t**3 + 5*t - 1

        nodos = (-2, 0, 1, 3, 6)
        for orden in (nodos, nodos[::-1]):
            tabla = p1_newton.diferencias_divididas(orden, [funcion(t) for t in orden])
            for t in (*nodos, -0.75, 0.5, 2.25):
                self.assertAlmostEqual(p1_newton.evaluar_newton(orden, tabla[0], t), funcion(t), places=10)

    def test_newton_reproduce_datos_y_concuerda_con_referencia_racional(self):
        lluvia = datos.leer_lluvia()
        resultado = p1_newton.analizar(lluvia, 82.4)
        tabla_1 = [None if x == "-" else fraccion_pdf(x) for x in LLUVIA_PDF.split()]
        for clave, nodos in (("tabla", p1_newton.NODOS), ("inversa", p1_newton.NODOS[::-1]),
                            ("ampliada", (*p1_newton.NODOS, 57))):
            for nodo in nodos:
                valor = p1_newton.evaluar_newton(nodos, resultado[clave][0], nodo)
                self.assertAlmostEqual(valor, lluvia[nodo], places=10)

            # La forma cardinal con fracciones evita la recurrencia de Newton.
            referencia = sum(tabla_1[t // 3] * prod(Fraction(48 - s, t - s) for s in nodos if s != t)
                             for t in nodos)
            interpolado = resultado["estimacion_mm"]
            if clave == "ampliada":
                interpolado += resultado["error_estimado_mm"]
            if clave == "inversa":
                interpolado = resultado["progresiva_mm"]
            self.assertAlmostEqual(interpolado, float(referencia), places=10)
        self.assertAlmostEqual(resultado["error_real_mm"], -0.51, places=10)
        self.assertAlmostEqual(resultado["error_relativo"], 0.51 / 82.4, places=12)

    def test_vandermonde_y_lagrange_reproducen_un_cubico(self):
        p2 = p2_vandermonde_lagrange
        nodos = (-3, -1, 2, 4)
        valores = [-2*t**3 + 3*t**2 - t + 4 for t in nodos]
        analisis = p2.analizar_polinomio(nodos, valores)
        np.testing.assert_allclose(analisis["coeficientes"], [-2, 3, -1, 4], rtol=0, atol=1e-10)
        for t in (*nodos, 0.5):
            esperado = -2*t**3 + 3*t**2 - t + 4
            self.assertAlmostEqual(p2.evaluar_lagrange(nodos, valores, t), esperado, places=10)

    def test_vandermonde_lagrange_picos_y_fecha_gmt(self):
        p2 = p2_vandermonde_lagrange
        caudal = caudal_pdf()
        for nodos, fecha_iso in (((0, 1, 2, 3), "2023-06-24T10:36:22+00:00"),
                                ((1, 2, 3), "2023-06-24T09:11:11+00:00")):
            valores = [float(caudal[t]) for t in nodos]
            analisis = p2.analizar_polinomio(nodos, valores)
            coeficientes = np.linalg.solve(np.vander(nodos), valores)
            np.testing.assert_allclose(analisis["coeficientes"], coeficientes, rtol=0, atol=p2.TOLERANCIA)
            np.testing.assert_allclose(np.polyval(analisis["coeficientes"], nodos), valores, rtol=0, atol=1e-9)
            lagrange = p2.evaluar_lagrange(nodos, valores, 2.5)
            self.assertAlmostEqual(lagrange, np.polyval(coeficientes, 2.5), places=9)
            derivada = np.polyder(coeficientes)
            np.testing.assert_allclose(analisis["raices"], sorted(np.roots(derivada)), rtol=0, atol=1e-12)
            t, valor = analisis["maximo"]
            self.assertTrue(nodos[0] < t < nodos[-1])
            self.assertLess(np.polyval(np.polyder(derivada), t), 0)
            self.assertGreater(valor, max(valores[0], valores[-1]))
            self.assertAlmostEqual(valor, np.polyval(coeficientes, t), places=9)
            self.assertEqual(p2.fecha_gmt(date(2023, 6, 22), t).isoformat(), fecha_iso)


class DiferenciacionTest(unittest.TestCase):
    def test_constante_lineal_cuadratica_y_paso(self):
        derivada = p3_derivacion.derivada_central
        t = 2.5
        for h in (0.125, 1, 3):
            self.assertAlmostEqual(derivada(4, 4, h), 0)
            self.assertAlmostEqual(derivada(5*(t-h)+2, 5*(t+h)+2, h), 5)
            self.assertAlmostEqual(derivada((t-h)**2, (t+h)**2, h), 2*t)
        with self.assertRaises(ValueError):
            derivada(0, 1, 0)

    def test_tasas_y_conversion_de_talca(self):
        caudal = {t: float(v) for t, v in caudal_pdf().items()}
        resultado = p3_derivacion.analizar(datos.leer_lluvia(), datos.leer_lluvia_adicional(), caudal)
        np.testing.assert_allclose([fila[-1] for fila in resultado["tasas_lluvia"]],
                                   [3.7, 163/60, 149/60, 116/60, 4.5], rtol=0, atol=1e-12)
        self.assertAlmostEqual(resultado["menor_paso"][-1], 3.6)
        self.assertEqual(resultado["maximo_lluvia"][0], 78)
        esperado = [2204.39, 884.225, -975.47, -1398.245, -775.15, -377.935, -261.36]
        np.testing.assert_allclose([fila[-1] for fila in resultado["tasas_caudal"]], esperado, rtol=0, atol=1e-12)
        self.assertAlmostEqual(resultado["volumen_maximo_m3_h"], 4.5 * 232_000)


class IntegracionTest(unittest.TestCase):
    def test_reglas_exactas_y_malla_incompatible(self):
        metodos = (("trapecio", 1, 1), ("simpson_13", 2, 3), ("simpson_38", 3, 3), ("boole", 4, 5))
        for regla, ancho, grado in metodos:
            for potencia in range(grado + 1):
                bloques = p4_integracion.integrar_por_bloques([(t/2)**potencia for t in range(13)], 0.5, regla)
                self.assertEqual([(a, b) for a, b, _ in bloques],
                                 [(i, i+ancho) for i in range(0, 12, ancho)])
                self.assertAlmostEqual(sum(v for _, _, v in bloques), 6**(potencia+1)/(potencia+1), places=9)
        with self.assertRaises(ValueError):
            p4_integracion.integrar_por_bloques([1, 2, 3, 4], 1, "boole")

    def test_bloques_y_volumenes_con_pesos_racionales_independientes(self):
        caudal = caudal_pdf()
        resultado = p4_integracion.analizar({t: float(v) for t, v in caudal.items()})
        segundos = 24 * 60 * 60
        self.assertEqual(datos.SEGUNDOS_DIA, segundos)
        self.assertEqual(datos.M3_POR_MM3, 10**6)
        for regla, ancho in zip(("trapecio", "simpson_13", "simpson_38", "boole"), (1, 2, 3, 4), strict=True):
            pesos = pesos_integrados(ancho)
            factor, enteros = p4_integracion.REGLAS[regla]
            np.testing.assert_allclose([factor * p for p in enteros], list(map(float, pesos)), rtol=0, atol=1e-14)
            esperados = [segundos * sum(peso * caudal[i+j] for j, peso in enumerate(pesos))
                         for i in range(0, 12, ancho)]
            volumenes = [v for _, _, v in resultado["bloques"][regla]]
            self.assertTrue(all(v > 0 for v in volumenes))
            np.testing.assert_allclose(volumenes, list(map(float, esperados)), rtol=0, atol=1e-6)
            self.assertAlmostEqual(
                resultado["totales_m3"][regla] / 10**6, float(sum(esperados) / 10**6), places=10
            )
        self.assertAlmostEqual(resultado["basal_m3"], float(caudal[-1] * 12 * segundos))
        self.assertAlmostEqual(resultado["exceso_m3"], 2_388_111_264.0, delta=1e-6)
        self.assertAlmostEqual(resultado["porcentaje_colbun"], 100 * 2_388_111_264 / 1_544_000_000)


class VolumenYReproducibilidadTest(unittest.TestCase):
    def test_piscinas_y_conservacion_de_lluvia_diaria(self):
        resultado = p5_volumenes.analizar(datos.leer_lluvia(), 82.4)
        self.assertAlmostEqual(resultado["volumen_m3"], 36_145_600, delta=1e-7)
        self.assertAlmostEqual(resultado["piscinas"], 14_458.24)
        filas = resultado["dias"]
        self.assertEqual([(fila[1], fila[2]) for fila in filas], [(24, 48), (48, 72)])
        for indice in (3, 4):
            self.assertAlmostEqual(sum(fila[indice] for fila in filas), 60.2)
        self.assertAlmostEqual(filas[0][-1], -0.51)
        self.assertAlmostEqual(filas[1][-1], 0.51)

    def test_cinco_scripts_regeneran_csv_y_png(self):
        tablas_originales = sorted((datos.RESULTADOS / "tablas").glob("*.csv"))
        graficos_originales = sorted((datos.RESULTADOS / "graficos").glob("*.png"))
        self.assertEqual(len(tablas_originales), 21)
        self.assertEqual(len(graficos_originales), 5)
        modulos = (p1_newton, p2_vandermonde_lagrange, p3_derivacion, p4_integracion, p5_volumenes)
        with TemporaryDirectory(dir=datos.RAIZ) as temporal:
            destino = Path(temporal)
            with patch.object(datos, "RESULTADOS", destino), redirect_stdout(io.StringIO()):
                for modulo in modulos:
                    modulo.main()
            for original in tablas_originales:
                copia = destino / "tablas" / original.name
                self.assertEqual(copia.read_text(encoding="utf-8"), original.read_text(encoding="utf-8"),
                                 original.name)
            for original in graficos_originales:
                ruta = destino / "graficos" / original.name
                copia = ruta.read_bytes()
                self.assertTrue(copia.startswith(b"\x89PNG\r\n\x1a\n"), original.name)
                self.assertEqual(copia[16:24], original.read_bytes()[16:24], original.name)
                with Image.open(ruta) as imagen:
                    self.assertEqual(imagen.format, "PNG")
                    self.assertEqual(imagen.size, (2400, 1380))
                    for dpi in imagen.info["dpi"]:
                        self.assertAlmostEqual(dpi, 300, delta=0.01)
                    imagen.verify()


if __name__ == "__main__":
    unittest.main()
