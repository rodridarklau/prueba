"""Casos límite y referencias analíticas para los métodos del laboratorio."""

import io
import math
import unittest
from contextlib import redirect_stdout
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from src import datos, p1_newton, p3_derivacion, p4_integracion, p5_volumenes
from src import p2_vandermonde_lagrange as p2


class NewtonRobustezTest(unittest.TestCase):
    def test_rechaza_nodos_duplicados_y_muestras_invalidas(self):
        casos = (
            ([], []), ([1, 1], [2, 3]), ([1, 2], [2]),
            ([1, math.nan], [2, 3]), ([1], [math.inf]), ([1], [None]),
        )
        for nodos, valores in casos:
            with self.subTest(nodos=nodos, valores=valores), self.assertRaises(ValueError):
                p1_newton.diferencias_divididas(nodos, valores)

    def test_valida_coeficientes_y_punto_de_evaluacion(self):
        for caso in (([], [], 1), ([0], [], 1), ([0], [1, 2], 1),
                     ([0, 0], [1, 2], 1), ([0], [math.nan], 1), ([0], [2], math.inf)):
            with self.subTest(caso=caso), self.assertRaises(ValueError):
                p1_newton.evaluar_newton(*caso)

    def test_polinomios_de_grado_cero_a_cuatro_con_aritmetica_racional(self):
        base = (-3, 0, 1, 4, 8)
        for grado in range(5):
            def funcion(t, grado=grado):
                return sum((k + 2) * (-1)**k * t**k for k in range(grado + 1))

            for nodos in (base[:grado + 1], base[:grado + 1][::-1]):
                valores = [funcion(Fraction(x)) for x in nodos]
                tabla = p1_newton.diferencias_divididas(nodos, valores)
                self.assertEqual(list(map(len, tabla)), list(range(len(nodos), 0, -1)))
                coeficientes = tabla[0]
                self.assertEqual(p1_newton.evaluar_newton(nodos, coeficientes, Fraction(2, 3)),
                                 funcion(Fraction(2, 3)))

    def test_registro_faltante_y_error_relativo_con_referencia_cero(self):
        lluvia = datos.leer_lluvia()
        lluvia.pop(57)
        with self.assertRaisesRegex(ValueError, '57'):
            p1_newton.analizar(lluvia, 82.4)
        resultado = p1_newton.analizar(datos.leer_lluvia(), 0)
        self.assertIsNone(resultado["error_relativo"])
        self.assertAlmostEqual(resultado["error_real_mm"], -82.91)

    def test_rechaza_entradas_fuera_de_rango_y_detecta_desbordamiento(self):
        with self.assertRaises(ValueError):
            p1_newton.diferencias_divididas([10**400], [1])
        with self.assertRaises(ArithmeticError):
            p1_newton.evaluar_newton([0, 1], [1e308, 1e308], 2)

    def test_main_detecta_inconsistencias_de_interpolacion(self):
        with patch.object(p1_newton, "evaluar_newton", return_value=0):
            with self.assertRaisesRegex(ArithmeticError, "reproduce"):
                p1_newton.main()
        analizar = p1_newton.analizar

        def alterar_progresiva(*argumentos):
            resultado = analizar(*argumentos)
            resultado["progresiva_mm"] += 1
            return resultado

        with patch.object(p1_newton, "analizar", side_effect=alterar_progresiva):
            with self.assertRaisesRegex(ArithmeticError, "divergen"):
                p1_newton.main()


class VandermondeRobustezTest(unittest.TestCase):
    def test_validaciones_de_vandermonde_y_lagrange(self):
        for nodos in ([], [1, 1], [math.inf]):
            with self.subTest(nodos=nodos), self.assertRaises(ValueError):
                p2.vandermonde(nodos)
        for caso in (([0, 1], [2], 0), ([], [], 0), ([1, 1], [2, 3], 0),
                     ([0], [math.nan], 0), ([0], [2], math.inf)):
            with self.subTest(caso=caso), self.assertRaises(ValueError):
                p2.evaluar_lagrange(*caso)

    def test_lagrange_y_vandermonde_en_orden_arbitrario(self):
        for grado in range(4):
            nodos = (2, -3, 4, 0)[:grado + 1]

            def polinomio(t, grado=grado):
                return sum((k + 1) * t**k for k in range(grado + 1))

            valores = [polinomio(t) for t in nodos]
            coeficientes, _ = p2.eliminacion_gaussiana(p2.vandermonde(nodos), valores)
            for t in (*nodos, -0.125, 1.5):
                self.assertAlmostEqual(p2.evaluar_lagrange(nodos, valores, t), polinomio(t))
                self.assertAlmostEqual(p2.evaluar_polinomio(coeficientes, t), polinomio(t))

    def test_gauss_valida_dimensiones_y_finitud(self):
        for matriz, vector in (([], []), ([[1, 2]], [1]), ([[1], [2]], [1]),
                               ([[math.nan]], [1]), ([[1]], [math.inf])):
            with self.subTest(matriz=matriz, vector=vector), self.assertRaises(ValueError):
                p2.eliminacion_gaussiana(matriz, vector)

    def test_gauss_pivoteo_escala_y_entradas_intactas(self):
        for escala in (1, 1e-180, 1e180):
            matriz = [[0, 2 * escala], [escala, -escala]]
            vector = [6 * escala, -escala]
            originales = deepcopy((matriz, vector))
            solucion, triangular = p2.eliminacion_gaussiana(matriz, vector)
            self.assertAlmostEqual(solucion[0], 2)
            self.assertAlmostEqual(solucion[1], 3)
            self.assertEqual((matriz, vector), originales)
            self.assertNotEqual(triangular[0][0], 0)

    def test_gauss_detecta_singularidad_y_perdida_de_rango(self):
        with self.assertRaisesRegex(ValueError, 'singular'):
            p2.eliminacion_gaussiana([[1, 2], [2, 4]], [1, 2])
        with self.assertRaisesRegex(ArithmeticError, 'pivote'):
            p2.eliminacion_gaussiana([[1, 1], [1, math.nextafter(1.0, 2.0)]], [1, 2])

    def test_rechaza_desbordamiento_y_residuo_de_solucion_no_representable(self):
        with self.assertRaisesRegex(ArithmeticError, 'Potencia|potencia'):
            p2.vandermonde([0, 1, 1e308])
        with self.assertRaisesRegex(ArithmeticError, 'raíz'):
            p2.raices_reales([1e-308, 1e308])
        with self.assertRaisesRegex(ArithmeticError, 'residuo Ax'):
            p2.eliminacion_gaussiana([[1e308]], [math.ulp(0.0)])

    def test_derivadas_y_evaluacion_constante_cero(self):
        casos = (([7], [0]), ([0, 7], [0]), ([2, 5], [2]), ([3, -2, 0], [6, -2]),
                 ([1, 2, 3, 4], [3, 4, 3]), ([0, 1, 2, 3, 4], [3, 4, 3]))
        for coeficientes, esperado in casos:
            with self.subTest(coeficientes=coeficientes):
                self.assertEqual(p2.derivar(coeficientes), esperado)
        for valores in ([], [math.nan], [None]):
            with self.assertRaises(ValueError):
                p2.derivar(valores)
        with self.assertRaises(ValueError):
            p2.evaluar_polinomio([2], math.inf)

    def test_ecuaciones_degeneradas_y_raices_repetidas(self):
        casos = (([3], []), ([0, 0], None), ([0, 0, 0], None), ([0, 0, 4], []),
                 ([0, 2, -6], [3]), ([1, 0, 1], []), ([1, -2, 1], [1]),
                 ([1, 0, 0], [0]), ([1, 0, -4], [-2, 2]))
        for coeficientes, esperado in casos:
            with self.subTest(coeficientes=coeficientes):
                self.assertEqual(p2.raices_reales(coeficientes), esperado)
        for valores in ([], [math.inf, 1], [1, 0, 0, 0]):
            with self.assertRaises(ValueError):
                p2.raices_reales(valores)

    def test_raices_resistentes_a_cancelacion_y_escalas_extremas(self):
        for a, b, c in ((1, 1e16, 1), (1e-250, 1e-234, 1e-250), (1e280, 1e296, 1e280)):
            with self.subTest(a=a, b=b, c=c):
                raices = p2.raices_reales([a, b, c])
                self.assertTrue(math.isclose(raices[1], -1e-16, rel_tol=1e-15))
                with localcontext() as contexto:
                    contexto.prec = 70
                    for raiz in raices:
                        x = Decimal(raiz)
                        sumandos = (Decimal(a) * x*x, Decimal(b) * x, Decimal(c))
                        self.assertLess(abs(sum(sumandos)) / sum(map(abs, sumandos)), Decimal("1e-15"))
        self.assertEqual(p2.raices_reales([1e308, -1e308, 0]), [0, 1])
        with self.assertRaises(ArithmeticError):
            p2.raices_reales([1e308, 1e308, 1e-308])
        self.assertEqual(len(p2.raices_reales([1, 2, math.nextafter(1.0, 0.0)])), 2)
        self.assertEqual(p2.raices_reales([1, 2, math.nextafter(1.0, 2.0)]), [])

    def test_maximo_en_intervalo_desordenado_y_casos_degenerados(self):
        casos = (
            ((3, 0, 2, 1), lambda t: -(t-1)**2, (1, 0)),
            ((3, 0, 2, 1), lambda t: t - 1, (3, 2)),
            ((1, 2, 0), lambda t: t*t, (2, 4)),
            ((7, -3), lambda t: 4, (-3, 4)),
            ((7,), lambda t: 4, (7, 4)),
        )
        for nodos, f, esperado in casos:
            with self.subTest(nodos=nodos, esperado=esperado):
                t, valor = p2.analizar_polinomio(nodos, [f(x) for x in nodos])["maximo"]
                self.assertAlmostEqual(t, esperado[0])
                self.assertAlmostEqual(valor, esperado[1])
        for nodos in ((), (1, 2, 3, 4, 5)):
            with self.assertRaises(ValueError):
                p2.analizar_polinomio(nodos, [t for t in nodos])

    def test_muestras_constantes_no_crean_extremos_por_redondeo(self):
        resultado = p2.analizar_polinomio((9, 100, 7, 1), [0.1] * 4)
        self.assertEqual(resultado['coeficientes'], [0, 0, 0, 0.1])
        self.assertIsNone(resultado['raices'])
        self.assertEqual(resultado['criticos'], [])
        self.assertEqual(resultado['maximo'], (1, 0.1))

    def test_clasifica_extremos_locales_y_punto_estacionario(self):
        nodos = (2, -2, 1, -1)
        resultado = p2.analizar_polinomio(nodos, [t**3 - 3*t for t in nodos])
        self.assertEqual([tipo for _, tipo, _ in resultado["criticos"]],
                         ["máximo local", "mínimo local"])
        inflexion = p2.analizar_polinomio(nodos, [t**3 for t in nodos])
        self.assertEqual(inflexion["criticos"], [(0, "estacionario sin extremo", True)])
        fuera = p2.analizar_polinomio((3, 4, 5), [4, 9, 16])
        raiz, clase, interior = fuera["criticos"][0]
        self.assertAlmostEqual(raiz, 1)
        self.assertEqual((clase, interior), ("mínimo local", False))
        self.assertEqual(fuera["maximo"][0], 5)
        self.assertAlmostEqual(fuera["maximo"][1], 16)


class DerivacionRobustezTest(unittest.TestCase):
    def test_valida_pasos_muestras_y_superficie(self):
        for paso in (0, -1, math.inf, math.nan):
            with self.subTest(paso=paso), self.assertRaises(ValueError):
                p3_derivacion.derivada_central(1, 3, paso)
        for valor in (None, math.inf, math.nan):
            with self.assertRaises(ValueError):
                p3_derivacion.derivada_central(valor, 3, 1)
        for area in (0, -2, math.inf):
            with self.assertRaises(ValueError):
                p3_derivacion.volumen_sobre_area(1, area)
        with self.assertRaisesRegex(ValueError, '2'):
            p3_derivacion.tasas_centrales({0: 0}, (1,), 1)

    def test_cubica_y_convergencia_central(self):
        errores = []
        for h in (0.2, 0.1, 0.05):
            self.assertAlmostEqual(p3_derivacion.derivada_central((-h)**3, h**3, h), h*h)
            aproximada = p3_derivacion.derivada_central(math.sin(-h), math.sin(h), h)
            errores.append(abs(1 - aproximada))
        for anterior, actual in pairwise(errores):
            self.assertAlmostEqual(math.log2(anterior / actual), 2, delta=0.01)

    def test_diferencia_extrema_y_malla_indistinguible(self):
        self.assertEqual(p3_derivacion.derivada_central(-1e308, 1e308, 1e308), 1)
        with self.assertRaisesRegex(ValueError, 'distinguir'):
            p3_derivacion.tasas_centrales({1e20: 0}, (1e20,), 1)
        with self.assertRaisesRegex(ValueError, 'no negativa'):
            p3_derivacion.volumen_sobre_area(-1, 2)
        self.assertEqual(p3_derivacion.volumen_sobre_area(0, 1e308), 0)
        self.assertAlmostEqual(p3_derivacion.volumen_sobre_area(1e-308, 1e308), 1000)

    def test_cambios_de_signo_con_ceros_y_extremos_del_laboratorio(self):
        serie = [(t, 0, 0, tasa) for t, tasa in enumerate((0, 2, 0, 0, -1, 0, -2, 3, 0))]
        self.assertEqual(p3_derivacion.cambios_de_signo(serie[::-1]), [(1, 4), (6, 7)])
        self.assertEqual(p3_derivacion.cambios_de_signo(serie[:1]), [])
        caudal = {t: q for t, (_, q) in datos.leer_caudal().items()}
        analisis = p3_derivacion.analizar(datos.leer_lluvia(), datos.leer_lluvia_adicional(), caudal)
        self.assertEqual(analisis['maximo_lluvia'][0], 78)
        self.assertEqual(analisis['mayor_crecimiento'][0], 1)
        self.assertEqual(analisis['mayor_descenso'][0], 4)
        self.assertEqual(analisis['cambios_de_signo'], [(2, 3)])


class IntegracionRobustezTest(unittest.TestCase):
    def test_rechaza_regla_malla_y_muestras_invalidas(self):
        casos = (([0, 1], 1, "desconocida"), ([], 1, "trapecio"), ([1], 1, "trapecio"),
                 ([0, 1], math.inf, "trapecio"), ([0, 1], -1, "trapecio"),
                 ([0, math.nan], 1, "trapecio"), ([0, 1], 1, "simpson_13"))
        for caso in casos:
            with self.subTest(caso=caso), self.assertRaises(ValueError):
                p4_integracion.integrar_por_bloques(*caso)

    def test_convergencia_global_y_limite_del_grado_de_exactitud(self):
        for regla, grado, orden in (("trapecio", 1, 2), ("simpson_13", 3, 4),
                                    ("simpson_38", 3, 4), ("boole", 5, 6)):
            errores = []
            for n in (12, 24, 48):
                valores = [math.exp(t/n) for t in range(n + 1)]
                bloques = p4_integracion.integrar_por_bloques(valores, 1/n, regla)
                errores.append(abs(math.expm1(1) - math.fsum(v for _, _, v in bloques)))
            for anterior, actual in pairwise(errores):
                with self.subTest(regla=regla):
                    self.assertAlmostEqual(math.log2(anterior/actual), orden, delta=0.03)

            valores = [Fraction(t, 12)**(grado + 1) for t in range(13)]
            bloques = p4_integracion.integrar_por_bloques(valores, Fraction(1, 12), regla)
            self.assertNotAlmostEqual(math.fsum(v for _, _, v in bloques), float(Fraction(1, grado + 2)),
                                      delta=1e-12)

    def test_cuadratura_con_signo_y_caudal_fisico(self):
        self.assertEqual(p4_integracion.integrar_por_bloques([-2, -2], 1, 'trapecio'), [(0, 1, -2)])
        paso = math.ulp(0.0)
        self.assertEqual(p4_integracion.integrar_por_bloques([1, 1], paso, 'trapecio'), [(0, 1, paso)])
        with self.assertRaisesRegex(ValueError, 'caudal basal'):
            p4_integracion.analizar({})
        with self.assertRaisesRegex(ValueError, 'no negativos'):
            p4_integracion.analizar({t: -2 for t in range(-1, 13)})


class VolumenRobustezTest(unittest.TestCase):
    def test_rechaza_superficie_capacidad_y_lluvia_incoherentes(self):
        lluvia = datos.leer_lluvia()
        for argumentos in ({"area_km2": 0}, {"capacidad_piscina_m3": 0}, {"capacidad_piscina_m3": math.nan}):
            with self.subTest(argumentos=argumentos), self.assertRaises(ValueError):
                p5_volumenes.analizar(lluvia, 82.4, **argumentos)
        for recuperado in (50, 95, 120, math.inf):
            with self.assertRaises(ValueError):
                p5_volumenes.analizar(lluvia, recuperado)

    def test_reutiliza_newton_y_escala_fisica(self):
        lluvia = datos.leer_lluvia()
        with patch.object(p5_volumenes, "analizar_newton", return_value={"estimacion_mm": 80}) as newton:
            resultado = p5_volumenes.analizar(lluvia, 82.4, area_km2=2, capacidad_piscina_m3=1000)
        newton.assert_called_once_with(lluvia, 82.4)
        self.assertAlmostEqual(resultado["volumen_m3"], 311600)
        self.assertAlmostEqual(resultado["piscinas"], 311.6)
        self.assertAlmostEqual(resultado["dias"][0][3], 25.4)
        self.assertAlmostEqual(resultado["dias"][1][3], 34.8)


class DatosRobustezTest(unittest.TestCase):
    def setUp(self):
        temporal = self.enterContext(TemporaryDirectory(dir=datos.RAIZ))
        self.directorio = Path(temporal)
        self.enterContext(patch.object(datos, "DATOS", self.directorio))

    def test_archivo_inexistente_y_csv_malformados(self):
        with self.assertRaisesRegex(FileNotFoundError, "lluvia_talca.csv"):
            datos.leer_lluvia()
        archivo = self.directorio / 'lluvia_talca.csv'
        encabezado = 't_h,precipitacion_acumulada_mm\n'
        for texto in ('', 'incorrecto,precipitacion_acumulada_mm\n0,0\n', encabezado,
                      encabezado+'0,0,extra\n', encabezado+'0\n', encabezado+'0,"0\n',
                      encabezado+'error,0\n', encabezado+'0,error\n'):
            archivo.write_text(texto, encoding='utf-8')
            with self.subTest(texto=texto), self.assertRaisesRegex(ValueError, 'lluvia_talca.csv'):
                datos.leer_lluvia()

    def test_nodos_y_faltantes_inesperados(self):
        nombre = 'lluvia_talca.csv'
        original = (datos.RAIZ / 'data' / nombre).read_text(encoding='utf-8')
        casos = ((original+'96,155.8\n', 'duplicado'),
                 (original.replace('3,1.4\n', ''), 'instantes'),
                 (original.replace('3,1.4\n', '4,1.4\n'), 'instantes'),
                 (original.replace('3,1.4\n', '3,\n'), 'faltante'),
                 (original.replace('48,\n', '48,82.4\n'), '48'),
                 (original.replace('3,1.4\n', '3,error\n'), 'numérica'),
                 (original.replace('3,1.4\n', '3,-1\n'), 'no negativa'),
                 (original.replace('6,9.9\n', '6,0\n'), 'disminuir'),
                 (original.replace('3,1.4\n', '3,nan\n'), 'finito'))
        for texto, mensaje in casos:
            (self.directorio / nombre).write_text(texto, encoding='utf-8')
            with self.subTest(mensaje=mensaje), self.assertRaisesRegex(ValueError, mensaje):
                datos.leer_lluvia()

    def test_fecha_gmt_incompatible(self):
        nombre = 'caudal_maule.csv'
        original = (datos.RAIZ / 'data' / nombre).read_text(encoding='utf-8')
        (self.directorio / nombre).write_text(original.replace('2023-06-22,0', '2023-06-23,0'),
                                             encoding='utf-8')
        with self.assertRaisesRegex(ValueError, '2023-06-22'):
            datos.leer_caudal()


class SalidasRobustezTest(unittest.TestCase):
    def test_guarda_y_cierra_la_figura_ante_fallo_de_escritura(self):
        figura, _ = datos.crear_grafico("Prueba de cierre", "x", "y")
        from matplotlib import pyplot

        directorio = self.enterContext(TemporaryDirectory(dir=datos.RAIZ))
        with patch.object(datos, "RESULTADOS", Path(directorio)):
            with patch.object(figura, "savefig", side_effect=OSError("fallo simulado")):
                with self.assertRaises(OSError):
                    datos.guardar_grafico(figura, "prueba.png")
        self.assertFalse(pyplot.fignum_exists(figura.number))

    def test_ejecucion_con_series_cero_y_porcentajes_indefinidos(self):
        temporal = self.enterContext(TemporaryDirectory(dir=datos.RAIZ))
        self.enterContext(patch.object(datos, "RESULTADOS", Path(temporal)))
        salida = self.enterContext(redirect_stdout(io.StringIO()))
        lluvia = {t: None if t == 48 else 0.0 for t in datos.HORAS_LLUVIA}
        caudal = {t: (fecha, 0.0) for t, (fecha, _) in datos.leer_caudal().items()}
        parser_lluvia = patch.object(p3_derivacion, "leer_lluvia", return_value=lluvia)
        parser_adicional = patch.object(p3_derivacion, "leer_lluvia_adicional", return_value={77: 0, 79: 0})
        parser_caudal = patch.object(p3_derivacion, "leer_caudal", return_value=caudal)
        with parser_lluvia, parser_adicional, parser_caudal:
            p3_derivacion.main()
        with patch.object(p4_integracion, "leer_caudal", return_value=caudal):
            p4_integracion.main()
        with patch.object(p1_newton, "leer_lluvia_adicional", return_value={48: 0}):
            p1_newton.main()
        self.assertNotIn('Mayor crecimiento', salida.getvalue())
        self.assertNotIn('Mayor descenso', salida.getvalue())
        self.assertNotIn('Diferencia respecto de Simpson 1/3', salida.getvalue())
        estimacion = Path(temporal) / 'tablas' / 'p1_estimacion.csv'
        self.assertIn('error_relativo,,1', estimacion.read_text(encoding='utf-8'))
