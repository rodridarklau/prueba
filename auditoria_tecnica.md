# Auditoría técnica del Laboratorio 4

Se revisaron las ocho páginas del PDF, los módulos, las pruebas, los CSV de entrada y los resultados publicados. La referencia es el commit `c42f1784b47e541c6aa3966c678c074c4d4790bf`, rama principal del repositorio de prueba al iniciar esta fase. Las 19 pruebas originales pasaron y los cinco módulos reprodujeron el árbol `cceab2a59f1013e0d032b68685db025bfc06eeba` de `results/` antes de editar.

La columna de impacto identifica resultados incorrectos o datos corruptos como **alto**, entradas inválidas y casos límite como **medio**, y verificaciones de salida o mantenimiento como **bajo**. Las comprobaciones y las medidas las ejecutó Codex.

## Hallazgos, correcciones y pruebas

| Componente y función | Caso reproducible y problema anterior | Impacto | Corrección | Prueba incorporada y resultado |
|---|---|---|---|---|
| [P1](src/p1_newton.py) · `diferencias_divididas`, `evaluar_newton` | Un nodo `NaN`, una ordenada `None` o más coeficientes que nodos podían propagarse o provocar una excepción de índices. | Alto | Se validan mallas, dimensión, finitud y rango de los resultados. Se conserva la evaluación anidada y la aritmética racional cuando se le pasan fracciones. | `NewtonRobustezTest` verificó tablas triangulares y polinomios de grados 0–4 con nodos no equiespaciados en ambos órdenes. El intervalo, los datos y el resultado no finitos se rechazan. |
| P1 · `analizar` y `main` | Eliminar la muestra de 57 h causaba `KeyError` sin contexto. Un respaldo cero causaba división por cero. | Medio | Se identifica el instante ausente y se deja vacío el error relativo si el denominador es cero. Se mantienen `respaldo − N4` y `N5 − N4` como convenciones de signo. | Se comprobó el mensaje para 57 h, la salida CSV vacía en el caso cero y las dos verificaciones de consistencia de `main`. La referencia de Lagrange racional del caso real sigue aprobada. |
| [P2](src/p2_vandermonde_lagrange.py) · `vandermonde`, `evaluar_lagrange` | Nodos duplicados, vectores desiguales y valores no finitos podían producir una división por cero, truncar `zip` o contaminar la evaluación. | Alto | Se exige un valor finito por nodo distinto, se devuelve la ordenada exacta en un nodo y se suman expresamente los productos fundamentales con `fsum`. | Polinomios de grados 0–3, mallas desordenadas y evaluaciones dentro y fuera de nodo coinciden con sus expresiones analíticas. |
| P2 · `eliminacion_gaussiana` | Una matriz rectangular podía producir `IndexError`. En `[[1,1],[1,nextafter(1,2)]]` el pivote del orden de precisión de máquina se aceptaba sin advertencia. | Alto | Validación de dimensiones y finitud, copia de entradas y pivoteo parcial. Se detecta pérdida de rango con un umbral relativo a la fila original y se verifica `Ax − b`. | Pasaron sistemas singulares, casi singulares, con intercambio de filas y escalamientos uniformes de $10^{-180}$ y $10^{180}$. Se verificó que las entradas permanecen intactas y que se rechaza una solución sin residuo representable. |
| P2 · `derivar`, `raices_reales` | `derivar([7])` daba una lista vacía. La ecuación lineal degenerada podía dividir por cero. Para $x^2+10^{16}x+1$, la raíz pequeña se redondeaba a cero por cancelación. | Alto | Derivada nula representada por `[0]`. Se eliminan ceros iniciales exactos, se determina el signo exacto del discriminante y se usa Viète para la raíz pequeña. `None` representa todos los reales y `[]` el conjunto vacío. | Se comprobaron ecuaciones degeneradas, raíces dobles, discriminantes separados por una ULP y coeficientes de escala extrema. La raíz pequeña es aproximadamente $-10^{-16}$ y la referencia decimal independiente confirma el residuo. |
| P2 · `analizar_polinomio` | Para nodos desordenados, usar el primero y el último podía omitir el máximo. Con nodos `(1, 7, 9, 100)` y ordenadas `0.1`, el redondeo de Gauss podía crear un máximo interior espurio. | Alto | El intervalo usa `min` y `max`. Se clasifica mediante el signo de la derivada, se comparan puntos interiores y fronteras, y con ordenadas idénticas se usa la constante que determina la unicidad. | Pasaron cúbicos con máximo y mínimo, un estacionario sin extremo, máximos en la frontera, un punto crítico externo y el empate de un interpolante constante. Se conservaron los peaks GMT. |
| [P3](src/p3_derivacion.py) · `derivada_central` y `tasas_centrales` | Un paso infinito podía producir cero. Una muestra ausente generaba `KeyError` y el paso podía ser demasiado pequeño para distinguir las muestras. | Alto | Se exigen paso y muestras finitas, se identifica el dato ausente y se comprueba que los dos extremos sean distinguibles. Se divide en mitades si la diferencia o el ancho completo se desbordan. | Pasaron mallas inválidas, cúbica con error exacto $h^2$, prueba con seno y ejemplo de extremos ±$10^{308}$ con resultado finito. |
| P3 · `analizar`, `cambios_de_signo`, `volumen_sobre_area` | Los extremos del caudal y el intervalo de signo solo se declaraban en el informe. Un área negativa daba volumen negativo y el cálculo del área por separado podía desbordar. | Medio | Se detectan extremos del signo correspondiente y se agrupan ceros entre signos opuestos. Se exige lámina no negativa y área positiva, y se combinan los factores de unidad. | Se comprobó el crecimiento en día 1, el descenso en día 4 y el cambio entre 2 y 3. Pasaron secuencias con ceros, alturas inválidas y una lámina de $10^{-308}$ mm sobre $10^{308}$ km². |
| [P4](src/p4_integracion.py) · `integrar_por_bloques` y `analizar` | Una regla desconocida emitía `KeyError`. `NaN` podía propagarse y aplicar el factor a un paso subnormal podía redondear antes de tiempo a cero. | Alto | Validación de regla, malla y finitud, suma con `fsum` y aplicación del paso después del factor. La cuadratura general conserva el signo. El análisis físico exige caudales no negativos e identifica el día faltante. | Pasaron pesos racionales, exactitud 1/3/3/5, órdenes globales 2/4/4/6, cobertura de bloques, muestra signada, malla inválida, caudales cero y paso subnormal. |
| [P5](src/p5_volumenes.py) · `analizar` | Un respaldo entre los límites diarios pero mayor que `P(51)`, como 95 mm, podía aceptarse. El área y la capacidad carecían de comprobación. | Medio | Se cotejan las dos estimaciones de `P(48)` con sus vecinos y se exige área y capacidad positivas. El cálculo sigue llamando a Newton. | La prueba con una estimación controlada demuestra que P5 consume la salida de P1. Las pruebas verifican la conversión de unidades y que la masa de ambos días se conserve. |
| [Datos](src/datos.py) · lectores y `guardar_grafico` | Un CSV con un nodo repetido sobrescribía un valor. Una fecha distinta para `t=0` se aceptaba. Un fallo de escritura podía dejar abierta una figura. | Alto | Se valida esquema, sintaxis, cantidad, unicidad, malla, finitud, fecha y coherencia física. El único dato vacío permitido es `P(48)` en la tabla original. La figura se cierra en `finally`. | Archivos ausentes, CSV corruptos, datos faltantes, nodos repetidos, malla inválida y fecha incompatible se rechazaron con mensajes localizados. Una prueba simuló el fallo de escritura y confirmó el cierre. |
| [Reproducibilidad](tests/test_metodos.py) y [CI](.github/workflows/validacion.yml) | La regeneración se comprobaba con cabecera y dimensiones PNG. El repositorio carecía de comprobación automática por sistema operativo. | Bajo | Se verifica también el formato, la integridad y el valor de 300 DPI. CI instala las dependencias, analiza el código, mide cobertura y coteja el CSV regenerado con Git. | Pasaron la validación local de resultados y la comprobación estática del workflow. La ejecución hospedada queda pendiente. |

## Criterios numéricos de P2

- En Gauss se prueba $\lvert p\rvert/s \leq n\varepsilon$, con $s$ igual al máximo absoluto original de la fila. Un escalamiento uniforme preserva el cociente. La señal identifica pivotes incapaces de separar el resultado del redondeo a escala local. El residuo se mide por fila con $\left|\sum_j a_{ij}x_j-b_i\right|/(\sum_j|a_{ij}x_j|+|b_i|)$ y tolerancia $16n\varepsilon$. La verificación usa fracciones de los números representados y, por tanto, evita repetir el redondeo de la eliminación. El condicionamiento de la base monomial puede amplificar el error hacia adelante aun con un residuo pequeño.
- Para $D>0$ se calcula $q=-\tfrac12(b+\operatorname{sgn}(b)\sqrt D)$, tomando signo positivo para $b=0$. Las raíces se obtienen como $q/a$ y $c/q$. El signo de $D$ se calcula en aritmética racional y la raíz cuadrada en decimal con 40 cifras antes de convertir a `float`. El residuo de cada raíz se normaliza por $\sum_i|a_ix^i|$ y se compara con $16\varepsilon$. El criterio rechaza casos en los que el redondeo a `float` deja un residuo excesivo.

## Convergencia observada

Se estimó $p=\log_2(E_h/E_{h/2})$ comparando cada refinamiento con una referencia analítica. Para la diferencia central se usó $\sin'(0)=1$ con $h=0.2,0.1,0.05$. Para cuadratura se usó $\int_0^1 e^t\,dt=e-1$ con 12, 24 y 48 subintervalos. Los órdenes corresponden a funciones suaves de prueba. Los registros de junio son observaciones discretas de series modeladas.

| Método | Orden esperado | Primer refinamiento | Segundo refinamiento |
|---|---:|---:|---:|
| Diferencia central | 2 | 1.99784 | 1.99946 |
| Trapecio | 2 | 1.99987 | 1.99997 |
| Simpson 1/3 | 4 | 3.99911 | 3.99978 |
| Simpson 3/8 | 4 | 3.99821 | 3.99955 |
| Boole | 6 | 5.99604 | 5.99879 |

Los grados de exactitud 1, 3, 3 y 5 se comprobaban ya contra integrales polinómicas exactas. Las nuevas pruebas verifican el primer grado para el cual cada regla deja de ser exacta y, por separado, la convergencia del método compuesto.

## Comparación antes y después

Se regeneraron los 21 CSV y los cinco PNG en Windows. Todos coinciden con sus versiones en el commit de referencia. El cotejo también cubre coeficientes, tablas triangulares, raíces, fechas GMT, bloque de integración y magnitudes físicas. Los tres CSV de entrada coinciden con los originales. [Tablas de resultados](results/tablas/) · [Informe](informe.md)

| Magnitud | Referencia | Regenerado |
|---|---:|---:|
| $P(48)$ estimada (mm) | 82.9100 | 82.9100 |
| Error firmado (mm) | −0.5100 | −0.5100 |
| Término adicional (mm) | +0.5000 | +0.5000 |
| Peak cúbico (m³/s) | 5764.2986 | 5764.2986 |
| Peak cuadrático (m³/s) | 5650.9958 | 5650.9958 |
| Intensidad máxima, $h=3$ h (mm/h) | 4.5000 | 4.5000 |
| Intensidad en 78 h, $h=1$ h (mm/h) | 3.6000 | 3.6000 |
| Trapecio (Mm³) | 2652.2549 | 2652.2549 |
| Simpson 1/3 (Mm³) | 2666.1292 | 2666.1292 |
| Simpson 3/8 (Mm³) | 2666.2148 | 2666.2148 |
| Boole (Mm³) | 2659.9633 | 2659.9633 |
| Exceso respecto de Colbún (%) | 154.6704 | 154.6704 |
| Volumen de lluvia (m³) | 36145600.0000 | 36145600.0000 |
| Equivalente en piscinas | 14458.2400 | 14458.2400 |

## Pruebas y herramientas

| Métrica | Referencia | Fase 3 |
|---|---:|---:|
| Pruebas aprobadas | 19 | 52 |
| Pruebas fallidas | 0 | 0 |
| Líneas ejecutables cubiertas en `src/` | 298/304 (98.03 %) | 555/555 (100 %) |
| Ramas cubiertas en `src/` | 48/54 (88.89 %) | 162/162 (100 %) |

La medición comparable excluye los bloques de despacho `if __name__ == "__main__"`. Esos bloques se verificaron al ejecutar cada módulo por separado. Hay 32 pruebas nuevas de robustez y convergencia y una comprobación nueva del prompt. Se mantuvieron las 19 pruebas originales y se reforzó la comprobación de PNG. La cobertura describe los caminos ejecutados. La evidencia de exactitud proviene además de los polinomios conocidos, las referencias racionales y las soluciones analíticas.

Ruff 0.17.6 aprobó los perfiles E, F, W, I y B, y Coverage.py 7.18.0 midió líneas y ramas en Python 3.14.8. Se usó un límite de 115 caracteres para conservar las etiquetas académicas y reducir cambios de formato. actionlint 1.7.12 aprobó el workflow. Se instaló el conjunto de dependencias runtime y de desarrollo desde PyPI en un entorno virtual limpio de Windows, y `pip check` aprobó. En Linux x86-64 se verificó la disponibilidad de ruedas compatibles con CPython 3.14. La ejecución de esa matriz queda pendiente de publicar la rama. [Dependencias de desarrollo](requirements-dev.txt) · [Configuración](pyproject.toml) · [actionlint](https://github.com/rhysd/actionlint/releases/tag/v1.7.12)

## Evaluación técnica

| Componente | Nota | Evidencia y alcance |
|---|---:|---|
| P1 Newton | 9/10 | Verificación exacta de grados 0–4, mallas ascendentes y descendentes, tabla triangular y comparación independiente. La representabilidad limita cálculos de escala extrema. |
| P2 Vandermonde y Lagrange | 9/10 | Pivoteo y residuo por fila, raíces estables y máximos correctos en los casos ensayados. La base monomial conserva sus límites de condicionamiento. El análisis de extremos está acotado a interpolantes de grado hasta tres. |
| P3 Diferenciación | 9/10 | Valida la malla, trata ceros y detecta extremos automáticamente. El orden se confirma sobre una función suave y la aplicación al episodio queda limitada por el muestreo. |
| P4 Integración | 9/10 | Se verificaron pesos exactos, bloques y cuatro órdenes globales. Las reglas requieren una malla uniforme. |
| P5 Volúmenes | 9/10 | Reutiliza Newton, valida unidades y acumulación, y conserva los incrementos diarios. El total físico depende de la hipótesis de uniformidad espacial. |
| Datos | 9/10 | Se comprueban esquema, malla, duplicados, faltantes, finitud e ISO GMT. Los lectores están diseñados para las tres tablas del laboratorio. |
| Pruebas | 9/10 | 52 aprobadas, 100 % de ramas medidas y referencias independientes. Los casos cubren las escalas ensayadas y los contratos documentados. |
| Reproducibilidad | 9/10 | Entorno limpio en Windows y artefactos idénticos al regenerar. Falta validar una ejecución completa en Linux. |
| Integración continua | 8/10 | Workflow validado estáticamente, comandos probados en Windows y ruedas disponibles para Linux. Falta la primera ejecución en los runners de GitHub. |
| Calidad y mantenibilidad | 9/10 | Operaciones principales manuales, validación compartida y Ruff limpio. La resolución de raíces concentra la complejidad adicional necesaria para controlar cancelación, discriminante y residuo. |

Los cambios se entregan en `refactor/technical-hardening`. Los experimentos de convergencia, el cotejo y las pruebas automatizadas corresponden a esta auditoría técnica. Los aportes y verificaciones personales quedan bajo la responsabilidad de los integrantes.
