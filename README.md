# Laboratorio 4 de Computación Numérica

**Integrantes:** Rodrigo Retamal y Kevin Villarroel<br>
**Asignatura:** Computación Numérica<br>
**Sección:** 2<br>
**Universidad:** Universidad Católica del Maule

Analizamos el sistema frontal de junio de 2023 en la Región del Maule, Chile. La lluvia acumulada permite reconstruir una lectura faltante y estimar intensidades y volúmenes. El caudal medio diario permite estimar el máximo de la crecida y comparar el volumen que pasó por el río con cuatro reglas de integración.

[Informe con los 21 incisos](informe.md) · [Tablas](results/tablas/) · [Gráficos](results/graficos/) · [Verificaciones manuscritas](verificaciones/README.md)

## Datos y objetivos

- **Talca.** Tabla 1 del enunciado, basada en precipitación estimada por ERA5 y distribuida por Open-Meteo. Contiene 33 posiciones cada 3 h entre 0 y 96 h, con un valor vacío en `t = 48 h`. Un CSV separado contiene el valor de respaldo y las dos lecturas horarias adicionales.
- **Maule cerca de Constitución.** Tabla 2 del enunciado, con 31 caudales medios diarios modelados por GloFAS y distribuidos por Open-Meteo. Fechas del 15 de junio al 15 de julio de 2023 en GMT.
- **Objetivos.** Reconstruir la lluvia faltante mediante diferencias divididas, estimar el peak con Vandermonde y Lagrange, aplicar diferencias centrales de tres puntos, integrar caudal con reglas de Newton-Cotes y convertir láminas de lluvia a volúmenes.

## Estructura

```text
prototipo/
├── README.md
├── informe.md
├── requirements.txt
├── requirements-dev.txt # Pruebas, cobertura y análisis estático
├── pyproject.toml       # Configuración de Ruff y Coverage.py
├── .github/workflows/   # Validación en Windows y Linux
├── .gitignore
├── .gitattributes       # Finales LF en los CSV generados
├── data/                 # Tablas del PDF y lluvia adicional
├── src/
│   ├── __init__.py
│   ├── p1_newton.py
│   ├── p2_vandermonde_lagrange.py
│   ├── p3_derivacion.py
│   ├── p4_integracion.py
│   ├── p5_volumenes.py
│   ├── datos.py          # Lectura, unidades y salida
│   └── validacion.py     # Validación numérica compartida
├── results/
│   ├── tablas/           # CSV con unidades y cuatro decimales
│   └── graficos/         # PNG de 300 DPI
├── verificaciones/       # PDF manuscrito y cotejo con Python
└── tests/                # Métodos, unidades, regeneración e informe
```

## Ejecución

Se comprobó con **Python 3.14.8 en Windows**, NumPy 2.5.5 y Matplotlib 3.11.2. Los algoritmos están implementados en Python. NumPy verifica la solución de Vandermonde y Matplotlib genera los gráficos.

Desde la raíz del repositorio, estos comandos de PowerShell crean un entorno local y ejecutan las cinco preguntas.

```powershell
python --version
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt

$env:MPLCONFIGDIR = Join-Path (Get-Location).Path '.mplconfig'
.\.venv\Scripts\python.exe -X utf8 -m src.p1_newton
.\.venv\Scripts\python.exe -X utf8 -m src.p2_vandermonde_lagrange
.\.venv\Scripts\python.exe -X utf8 -m src.p3_derivacion
.\.venv\Scripts\python.exe -X utf8 -m src.p4_integracion
.\.venv\Scripts\python.exe -X utf8 -m src.p5_volumenes
```

Si ya están instaladas las versiones indicadas, se puede usar `python` en lugar de `.\.venv\Scripts\python.exe`. Los módulos sobrescriben las tablas y los gráficos correspondientes en [results/](results/). Cada tabla usa punto decimal y tiene las unidades en su encabezado o en una columna dedicada. Los CSV generados usan finales de línea LF también al clonarse en Windows.

## Validación de desarrollo

El archivo de desarrollo añade Ruff, Coverage.py y Pillow para verificar los gráficos. Ejecuta estos comandos desde la raíz después de crear el entorno virtual.

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements-dev.txt
.\.venv\Scripts\python.exe -m pip check
$env:MPLCONFIGDIR = Join-Path (Get-Location).Path '.mplconfig'
.\.venv\Scripts\python.exe -m ruff check --no-cache src tests
.\.venv\Scripts\python.exe -X utf8 -m coverage run -m unittest discover -s tests -v
.\.venv\Scripts\python.exe -m coverage report
git diff --exit-code -- results/tablas
```

La suite coteja las tablas con el informe y con referencias independientes. Mide líneas y ramas del código en `src/` y valida formato, tamaño y resolución de los PNG regenerados. La matriz de GitHub Actions repite las comprobaciones en Windows y Linux. [Workflow de validación](.github/workflows/validacion.yml)

## Herramientas de IA

- **OpenAI Codex (GPT-6).** Apoyó el desarrollo, la documentación, la preparación de la publicación, la validación técnica y el cotejo del anexo manuscrito.
- **ChatGPT.** Se consultó para aplicar fórmulas, resolver ejercicios, interpretar resultados y revisar cálculos manuales.
- **Claude Code.** Apoyó la implementación inicial en Python, la revisión de fórmulas y resultados, la detección de errores, el cotejo del código con el informe y la revisión del cumplimiento de la rúbrica.

La declaración del informe vincula cada consulta resumida con sus incisos, su aporte y su verificación. T9 exige prompts textuales y la versión resumida no satisface íntegramente ese requisito. [Prompts utilizados](informe.md#prompts-utilizados) · [Uso responsable de la inteligencia artificial](informe.md#uso-responsable-de-la-inteligencia-artificial)

El enunciado establece una entrega individual. Queda pendiente confirmar la autorización docente para presentar este trabajo en pareja.

## Respaldo matemático manuscrito

Comparamos los resultados de Python con cálculos manuales representativos, realizados en una tablet con apoyo de una calculadora. El anexo documenta las coincidencias, las discrepancias y el alcance de cada comprobación para H2. [PDF manuscrito](verificaciones/verificaciones_manuales_rodrigo_kevin.pdf) · [Metodología y tabla comparativa](verificaciones/README.md#comparación-de-resultados)
