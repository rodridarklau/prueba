"""Cotejo de la presentación publicada con las salidas de los cinco scripts."""

import csv
import re
import unittest
from decimal import Decimal

from src.datos import RAIZ, RESULTADOS


def leer_tabla(nombre):
    with (RESULTADOS / "tablas" / nombre).open(encoding="utf-8", newline="") as archivo:
        return list(csv.reader(archivo))[1:]


def filas_markdown(texto):
    filas = []
    for linea in texto.splitlines():
        if linea.startswith("| ") and not re.fullmatch(r"[\s|:\-]+", linea):
            filas.append([valor.strip().replace("**", "") for valor in linea.split("|")[1:-1]])
    return filas[1:]


class InformeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.informe = (RAIZ / "informe.md").read_text(encoding="utf-8")
        desarrollo = cls.informe.split("\n## Prompts utilizados\n", 1)[0]
        partes = re.split(r"(?m)^### (P[1-5]\.[1-5])\. ", desarrollo)
        cls.incisos = dict(zip(partes[1::2], partes[2::2], strict=True))
        cls.desarrollo = desarrollo

    def test_21_incisos_en_orden_y_referencias_locales(self):
        self.assertEqual(list(self.incisos), [f"P{p}.{i}" for p in range(1, 6)
                                              for i in range(1, 6 if p == 4 else 5)])
        self.assertEqual(len(self.incisos["P5.4"].split("\n\n")[1].splitlines()), 5)
        for documento in (self.desarrollo, (RAIZ / "README.md").read_text(encoding="utf-8")):
            for vinculo in re.findall(r"\]\(([^)]+)\)", documento):
                ruta = vinculo.split("#", 1)[0]
                if ruta:
                    self.assertTrue((RAIZ / ruta).exists(), vinculo)

    def test_informe_newton(self):
        self.assertEqual(filas_markdown(self.incisos["P1.1"]), leer_tabla("p1_diferencias_divididas.csv"))
        self.assertEqual(filas_markdown(self.incisos["P1.3"]), leer_tabla("p1_diferencias_ampliadas.csv"))
        valores = {clave: valor for clave, valor, _ in leer_tabla("p1_estimacion.csv")}
        for inciso, claves in {
            "P1.2": ("regresiva", "progresiva"),
            "P1.3": ("ampliada", "error_estimado"),
            "P1.4": ("respaldo", "error_real", "error_absoluto", "error_relativo", "error_porcentual"),
        }.items():
            for clave in claves:
                self.assertIn(valores[clave], self.incisos[inciso])

    def test_informe_vandermonde_y_peaks(self):
        for grado, *coeficientes in leer_tabla("p2_coeficientes.csv"):
            inciso = "P2.1" if grado == "3" else "P2.4"
            for coeficiente in filter(None, coeficientes):
                self.assertIn(coeficiente, self.incisos[inciso])
        for valor in leer_tabla("p2_evaluacion.csv")[0][1:]:
            self.assertIn(valor, self.incisos["P2.2"])
        cubico, cuadratico = leer_tabla("p2_maximos.csv")
        for datos, fila in zip((cubico, cuadratico), filas_markdown(self.incisos["P2.4"]), strict=True):
            _, tiempo, fecha, caudal = datos
            self.assertEqual(fila[2:], [tiempo, caudal, fecha[11:19]])
        for valor in leer_tabla("p2_comparacion_maximos.csv")[0]:
            self.assertIn(valor, self.incisos["P2.4"])

    def test_informe_diferenciacion(self):
        lluvia = leer_tabla("p3_intensidad_lluvia.csv")
        for fila, esperado in zip(filas_markdown(self.incisos["P3.1"]), lluvia[:-1], strict=True):
            self.assertEqual(fila[:3] + [fila[-1]], esperado[:-1])
        self.assertIn(lluvia[-1][-2], self.incisos["P3.2"])
        self.assertIn(leer_tabla("p3_volumen_por_hora.csv")[0][-1], self.incisos["P3.3"])
        for fila, esperado in zip(filas_markdown(self.incisos["P3.4"]), leer_tabla("p3_variacion_caudal.csv"),
                                  strict=True):
            self.assertEqual(fila[:3] + [fila[-1]], esperado)

    def test_informe_integracion(self):
        for i, (regla, _, total) in enumerate(leer_tabla("p4_totales.csv"), start=1):
            filas = filas_markdown(self.incisos[f"P4.{i}"])
            parciales = leer_tabla(f"p4_{regla}.csv")
            for fila, (inicio, fin, _, volumen) in zip(filas[:-1], parciales, strict=True):
                self.assertEqual((fila[0], fila[-1]), (f"$[{inicio},{fin}]$", volumen))
            self.assertEqual(filas[-1][-1], total)
        for _, volumen, _ in leer_tabla("p4_exceso.csv"):
            self.assertIn(volumen, self.incisos["P4.5"])

    def test_informe_volumen_y_conservacion(self):
        for valor in leer_tabla("p5_volumen_lluvia.csv")[0]:
            self.assertIn(valor, self.incisos["P5.1"])
        filas = filas_markdown(self.incisos["P5.2"])
        lluvia = leer_tabla("p5_lluvia_diaria.csv")
        for fila, esperado in zip(filas[:-1], lluvia, strict=True):
            self.assertEqual(list(map(Decimal, fila[1:])), list(map(Decimal, esperado[3:])))
        totales = [sum(map(Decimal, columna)) for columna in zip(*(fila[3:] for fila in lluvia), strict=True)]
        self.assertEqual(list(map(Decimal, filas[-1][1:])), totales)

    def test_tabla_de_prompts_resumidos(self):
        seccion = self.informe.split("\n## Prompts utilizados\n", 1)[1]
        filas = filas_markdown(seccion)
        for numero, fila in enumerate(filas, start=1):
            self.assertEqual(len(fila), 6)
            self.assertEqual(fila[0], str(numero))
        prompts_codex = [fila[3] for fila in filas if fila[2].startswith("Codex")]
        self.assertEqual(len(prompts_codex), 4)
        for prompt in prompts_codex:
            self.assertTrue(20 <= len(prompt.split()) <= 50, prompt)

    def test_declaracion_de_resumen_y_t9(self):
        _, titulo, contenido = self.informe.partition("\n## Prompts utilizados\n")
        self.assertTrue(titulo, "Falta el apartado Prompts utilizados")
        seccion = contenido.split("\n## ", 1)[0]

        lineas_tabla = [linea for linea in seccion.splitlines() if linea.startswith("|")]
        self.assertGreaterEqual(len(lineas_tabla), 3, "Falta la tabla de prompts")
        columnas = [celda.strip() for celda in lineas_tabla[0].split("|")[1:-1]]
        self.assertEqual(len(columnas), 6)
        self.assertEqual(columnas[:3], ["N°", "Pregunta e inciso", "Herramienta y modelo"])
        self.assertIn(columnas[3], ("Prompt", "Prompt resumido"))
        self.assertEqual(columnas[4:], ["Qué se utilizó de la respuesta", "Cómo se verificó"])
        self.assertRegex(lineas_tabla[1], r"^\|(?:\s*:?-+:?\s*\|){6}$")

        filas = filas_markdown(seccion)
        self.assertTrue(filas, "La tabla de prompts debe incluir consultas")
        for fila in filas:
            self.assertEqual(len(fila), 6)
            self.assertTrue(all(fila[:5]), f"Faltan datos del prompt {fila[0]}")
            self.assertRegex(fila[5], r"\w", f"Falta describir la verificación del prompt {fila[0]}")

        herramientas = {fila[2].split(" (", 1)[0] for fila in filas}
        for herramienta in ("Codex", "ChatGPT", "Claude Code"):
            self.assertIn(herramienta, herramientas)

        _, titulo, contenido = self.informe.partition("\n## Uso responsable de la inteligencia artificial\n")
        self.assertTrue(titulo, "Falta el apartado Uso responsable de la inteligencia artificial")
        self.assertTrue(contenido.split("\n## ", 1)[0].strip(), "Falta la reflexión sobre el uso de IA")
