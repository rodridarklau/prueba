# Laboratorio 4 de Computación Numérica

**Sistema frontal de junio de 2023 en la Región del Maule, Chile**<br>
**Integrantes:** Rodrigo Retamal y Kevin Villarroel<br>
**Asignatura:** Computación Numérica<br>
**Sección:** 2<br>
**Universidad:** Universidad Católica del Maule<br>
**Carrera informada por Rodrigo Retamal:** Ingeniería Civil Informática

Codex asistió en la transcripción, la implementación, la redacción y las verificaciones computacionales que se detallan en la declaración de IA. Queda pendiente la autorización docente para presentar este trabajo en pareja.

## Introducción

Se estudia el sistema frontal que afectó al Maule entre el 22 y el 26 de junio de 2023. Se reconstruye una lectura faltante de lluvia acumulada en Talca, se estiman el máximo de la crecida y las tasas de cambio, y se calculan los volúmenes de precipitación y de agua que pasó por el Maule. Los cálculos retienen la precisión interna. Las tablas presentan cuatro decimales y usan punto decimal.

## Contexto y datos

La Tabla 1 del enunciado contiene $P(t)$, precipitación acumulada en mm, cada 3 h desde las 00:00 del 22 de junio de 2023. En [lluvia_talca.csv](data/lluvia_talca.csv) se conservaron las 33 posiciones, con el campo de 48 h vacío. [lluvia_talca_adicional.csv](data/lluvia_talca_adicional.csv) guarda por separado el respaldo de 48 h y los registros de 77 y 79 h.

La Tabla 2 contiene $Q(t)$, caudal medio diario en m³/s cerca de Constitución. [caudal_maule.csv](data/caudal_maule.csv) conserva 31 valores para $`t=-7,\ldots,23`$, con origen el 22 de junio y fechas GMT. Se interpretó, por ejemplo, `5.481,77` como 5481.77 m³/s. Se cotejaron los CSV con las tablas completas del PDF. El enunciado presenta la ausencia en $t=48$ como una falla de sensor. Su nota de fuentes identifica la serie de lluvia como un reanálisis ERA5 y la serie de caudal como una estimación GloFAS. Ambas se interpretan como series modeladas.

## Pregunta 1. Interpolación de Newton

### P1.1. Diferencias divididas

Con $`x_0,\ldots,x_4=(39,42,45,51,54)`$ h y $f=P$, la recurrencia es

```math
f[x_i]=P(x_i),\qquad
f[x_i,\ldots,x_{i+k}]
=\frac{f[x_{i+1},\ldots,x_{i+k}]-f[x_i,\ldots,x_{i+k-1}]}{x_{i+k}-x_i}.
```

El paso entre 45 y 51 es 6 h y los otros pasos consecutivos son de 3 h. Cada denominador se obtiene de los nodos extremos correspondientes. Con fracciones exactas, la diagonal superior se desarrolla como sigue.

```math
\begin{aligned}
f[39,42]&=(77.1-74.4)/(42-39)=9/10,\\
f[39,42,45]&=(13/30-9/10)/(45-39)=-7/90,\\
f[39,42,45,51]&=(8/45+7/90)/(51-39)=23/1080,\\
f[39,42,45,51,54]&=(-47/3240-23/1080)/(54-39)=-29/12150.
\end{aligned}
```

| $x_i$ (h) | Orden 0 (mm) | Orden 1 (mm/h) | Orden 2 (mm/h²) | Orden 3 (mm/h³) | Orden 4 (mm/h⁴) |
|---:|---:|---:|---:|---:|---:|
| 39 | 74.4000 | 0.9000 | -0.0778 | 0.0213 | -0.0024 |
| 42 | 77.1000 | 0.4333 | 0.1778 | -0.0145 | |
| 45 | 78.4000 | 2.0333 | 0.0037 | | |
| 51 | 90.6000 | 2.0667 | | | |
| 54 | 96.8000 | | | | |

### P1.2. Polinomio y estimación

La distancia a $x_0=39$ es 9 h y al extremo final $x_4=54$ es 6 h. Se elige la forma regresiva en nodos descendentes. Los coeficientes se toman de la tabla en ese orden y se conservan como fracciones en el desarrollo.

```math
\begin{aligned}
N_4(t)={}&96.8+\frac{31}{15}(t-54)+\frac{1}{270}(t-54)(t-51)\\
&-\frac{47}{3240}(t-54)(t-51)(t-45)\\
&-\frac{29}{12150}(t-54)(t-51)(t-45)(t-42).\\
N_4(48)={}&96.8+\frac{31}{15}(-6)+\frac{1}{270}(-6)(-3)\\
&-\frac{47}{3240}(-6)(-3)(3)-\frac{29}{12150}(-6)(-3)(3)(6)\\
={}&82.9100\ \mathrm{mm}.
\end{aligned}
```

La forma progresiva es

```math
\begin{aligned}
N_4(t)={}&74.4+\frac{9}{10}(t-39)-\frac{7}{90}(t-39)(t-42)\\
&+\frac{23}{1080}(t-39)(t-42)(t-45)\\
&-\frac{29}{12150}(t-39)(t-42)(t-45)(t-51).
\end{aligned}
```

También da **82.9100 mm** al usar los factores $(9,6,3,-3)$. Ambas formas reproducen los cinco nodos. Si los polinomios fueran distintos en aritmética exacta, su diferencia tendría cinco raíces y grado a lo sumo cuatro, lo que es imposible para un polinomio no nulo. Los programas comprueban ambas evaluaciones y la reproducción de los nodos con tolerancia absoluta de $10^{-10}$ mm.

### P1.3. Término adicional de orden cinco

Se anexa $x_5=57$ h con $P(57)=102.2000$ mm. Se amplía la última diagonal por la misma recurrencia.

| $x_i$ (h) | Orden 0 (mm) | Orden 1 (mm/h) | Orden 2 (mm/h²) | Orden 3 (mm/h³) | Orden 4 (mm/h⁴) | Orden 5 (mm/h⁵) |
|---:|---:|---:|---:|---:|---:|---:|
| 39 | 74.4000 | 0.9000 | -0.0778 | 0.0213 | -0.0024 | 0.0002 |
| 42 | 77.1000 | 0.4333 | 0.1778 | -0.0145 | 0.0007 | |
| 45 | 78.4000 | 2.0333 | 0.0037 | -0.0040 | | |
| 51 | 90.6000 | 2.0667 | -0.0444 | | | |
| 54 | 96.8000 | 1.8000 | | | | |
| 57 | 102.2000 | | | | | |

A partir de $f[54,57]=(102.2-96.8)/3=9/5$ se obtienen $f[51,54,57]=-2/45$ y $f[45,51,54,57]=-13/3240$. Entonces

```math
\begin{aligned}
f[42,45,51,54,57]&=\frac{-13/3240-(-47/3240)}{57-42}
=\frac{17}{24300},\\
f[39,\ldots,57]&=\frac{17/24300-(-29/12150)}{57-39}
=\frac{1}{5832},\\
E_{\mathrm{est}}(48)&=\frac{(48-39)(48-42)(48-45)(48-51)(48-54)}{5832}\\
&=\frac{(9)(6)(3)(-3)(-6)}{5832}=+0.5000\ \mathrm{mm}.
\end{aligned}
```

Este término es $N_5(48)-N_4(48)$ y daría $N_5(48)=83.4100$ mm. Estima una corrección a partir del sexto nodo.

### P1.4. Comparación con el respaldo

Se define el error firmado como valor de respaldo menos estimación. El error relativo usa el valor absoluto del error y el valor de respaldo como referencia.

```math
\begin{aligned}
E_{\mathrm{real}}&=82.4000-82.9100=-0.5100\ \mathrm{mm},\\
|E_{\mathrm{real}}|&=0.5100\ \mathrm{mm},\\
e_{\mathrm{rel}}&=\frac{0.5100}{82.4000}\approx0.0062,\qquad
100e_{\mathrm{rel}}=0.6189\,\%.
\end{aligned}
```

La magnitud estimada difiere de la real en $0.0100$ mm. Los signos son opuestos. La corrección estimada aumenta el valor reconstruido y el respaldo indica que este ya excedía la lectura recuperada. Al usar $N_5$, el error absoluto sube a $1.0100$ mm. El resto clásico $`P^{(5)}(\xi)\prod_{i=0}^4(t-x_i)/5!`$ requiere regularidad de quinto orden para garantizar la fórmula usual. La intensidad cambia durante el evento y una serie discreta de precipitación acumulada no permite establecer esa regularidad ni acotar $P^{(5)}$. Por tanto, la diferencia entre polinomios es una estimación empírica del error.

![Nodos de Newton, interpolante, estimación y respaldo a las 48 horas](results/graficos/p1_newton.png)

## Pregunta 2. Vandermonde y Lagrange

En esta pregunta $P_3$ y $P_2$ designan interpolantes del **caudal** en m³/s. La variable $t$ se mide en días desde el 22 de junio a las 00:00 GMT.

### P2.1. Sistema y eliminación gaussiana

En el orden $`X=(a_3,a_2,a_1,a_0)^\mathsf{T}`$, cada fila es $(t^3,t^2,t,1)$, por lo que $AX=B$ es

```math
\begin{bmatrix}
0 & 0 & 0 & 1 \\
1 & 1 & 1 & 1 \\
8 & 4 & 2 & 1 \\
27 & 9 & 3 & 1
\end{bmatrix}
\begin{bmatrix}
a_3 \\
a_2 \\
a_1 \\
a_0
\end{bmatrix}
=
\begin{bmatrix}
1072.99 \\
3442.50 \\
5481.77 \\
5210.95
\end{bmatrix}.
```

Con pivoteo parcial se intercambian $F_1$ y $F_4$ para usar 27. Se restan $F_1/27$ de $F_2$ y $8F_1/27$ de $F_3$. Se intercambian $F_2$ y $F_3$ para usar $4/3$, y se resta $F_2/2$ de $F_3$. El arreglo aumentado triangular es

```math
\left[
\begin{array}{rrrr|r}
27 & 9   & 3    & 1     & 5210.9500 \\
0  & 4/3 & 10/9 & 19/27 & 3937.7848 \\
0  & 0   & 1/3  & 11/18 & 1280.6094 \\
0  & 0   & 0    & 1     & 1072.9900
\end{array}
\right].
```

Por sustitución hacia atrás se obtiene

```math
\begin{aligned}
a_0 &= 1072.9900,\\
a_1 &= 3[1280.609444\ldots-(11/18)a_0]\\
    &= 1874.6800,\\
a_2 &= [3937.784814\ldots-(10/9)a_1\\
    &\quad -(19/27)a_0]/(4/3)\\
    &= 824.8050,\\
a_3 &= (5210.95-9a_2-3a_1-a_0)/27\\
    &= -329.9750.
\end{aligned}
```

Así,

```math
\begin{aligned}
P_3(t) &= -329.9750t^3+824.8050t^2\\
       &\quad +1874.6800t+1072.9900.
\end{aligned}
```

El término $a_k$ tiene unidades $`(\mathrm{m^3/s})/\mathrm{d\acute{\imath}a}^k`$. La sustitución reproduce los cuatro caudales y la solución coincide con la obtenida independientemente mediante NumPy.

### P2.2. Bases y evaluación

Para los cuatro nodos, $`L_i(t)=\prod_{j\ne i}(t-t_j)/(t_i-t_j)`$. Las bases son

```math
\begin{aligned}
L_0(t)&=-\frac{(t-1)(t-2)(t-3)}{6},&
L_1(t)&=\frac{t(t-2)(t-3)}{2},\\
L_2(t)&=-\frac{t(t-1)(t-3)}{2},&
L_3(t)&=\frac{t(t-1)(t-2)}{6}.
\end{aligned}
```

El interpolante en esta base es $1072.99L_0+3442.50L_1+5481.77L_2+5210.95L_3$. En $t=2.5$ días se obtiene

```math
\begin{aligned}
P_{3,\mathrm{L}}(2.5)
 &=1072.99(0.0625)+3442.50(-0.3125)+5481.77(0.9375)+5210.95(0.3125)\\
 &\approx5758.8619\ \mathrm{m^3/s},\\
P_{3,\mathrm{V}}(2.5)
 &=-329.975(2.5)^3+824.805(2.5)^2+1874.68(2.5)+1072.99\\
 &\approx5758.8619\ \mathrm{m^3/s}.
\end{aligned}
```

La diferencia se mantiene por debajo de $10^{-9}$ m³/s. Esa tolerancia permite el redondeo de punto flotante de ambas evaluaciones, con margen frente a las cuatro cifras decimales publicadas. La unicidad del interpolante asegura la equivalencia en aritmética exacta.

### P2.3. Peak del cúbico

```math
\begin{aligned}
P_3'(t)&=-989.9250t^2+1649.6100t+1874.6800,\\
P_3''(t)&=-1979.8500t+1649.6100.
\end{aligned}
```

Las unidades son $`(\mathrm{m^3/s})/\mathrm{d\acute{\imath}a}`$ y $`(\mathrm{m^3/s})/\mathrm{d\acute{\imath}a}^2`$, respectivamente. Con $a=-989.925$, $b=1649.61$ y $c=1874.68$, el discriminante es $b^2-4ac=10144383.5481$ y la fórmula cuadrática da

```math
t=\frac{-1649.61\pm\sqrt{10144383.5481}}{-1979.85}.
```

| Raíz (días) | $P_3''$ ((m³/s)/día²) | Clasificación | Intervalo |
|---:|---:|---|---|
| -0.7755 | 3185.0249 | Mínimo local del polinomio | Fuera de $[0,3]$ |
| 2.4419 | -3185.0249 | Máximo local del polinomio | Dentro de $[0,3]$ |

Los extremos dan $P_3(0)=1072.9900$ m³/s y $P_3(3)=5210.9500$ m³/s. Con la raíz interior en el cúbico se obtiene **5764.2986 m³/s**, máximo en $[0,3]$. El tiempo se convierte sumando 2 días y $`(t^*-2)\cdot86400`$ s al origen. El resultado aproximado es **24 de junio de 2023 a las 10:36:22 GMT**. Los segundos reflejan la conversión matemática de un modelo basado en promedios diarios. La resolución observacional sigue siendo diaria.

### P2.4. Peak del cuadrático y comparación

Para $P_2(t)=at^2+bt+c$, los nodos $1,2,3$ dan $a+b+c=3442.50$, $4a+2b+c=5481.77$ y $9a+3b+c=5210.95$. Las diferencias son $3a+b=2039.27$ y $5a+b=-270.82$. Resulta

```math
\begin{aligned}
P_2(t)&=-1155.0450t^2+5504.4050t-906.8600,\\
P_2'(t)&=-2310.0900t+5504.4050,\qquad P_2''(t)=-2310.0900,\\
t^*&=\frac{5504.4050}{2310.0900}\approx2.3828\ \mathrm{d\acute{\imath}as}.
\end{aligned}
```

La segunda derivada negativa y $P_2(1)=3442.5000$ m³/s y $P_2(3)=5210.9500$ m³/s confirman que $`P_2(t^*)=5650.9958`$ m³/s es el máximo en $[1,3]$. La conversión temporal da **24 de junio de 2023 a las 09:11:11 GMT** aproximadamente.

| Modelo | Intervalo (días) | Peak (días) | Caudal (m³/s) | Hora GMT del 24 de junio |
|---|---|---:|---:|---|
| Cúbico | $[0,3]$ | 2.4419 | 5764.2986 | 10:36:22 |
| Cuadrático | $[1,3]$ | 2.3828 | 5650.9958 | 09:11:11 |

El cúbico ubica el peak **0.0592 días** (**1.4197 h**) después y **113.3027 m³/s** por encima del cuadrático, calculando las diferencias antes de redondear. Ambos son interpolaciones, pues los instantes están entre el primer y el último nodo de su respectivo conjunto. La diferencia cuantifica la sensibilidad de la estimación al cambio de grado y de nodos.

![Interpolantes de caudal, registros diarios y máximos](results/graficos/p2_picos_caudal.png)

## Pregunta 3. Diferenciación numérica

### P3.1. Intensidades con paso de tres horas

La fórmula central de tres puntos usa los valores $P(t-h)$ y $P(t+h)$, con coeficiente cero en el punto central.

```math
P'(t)\approx\frac{P(t+h)-P(t-h)}{2h},\qquad h=3\ \mathrm{h}.
```

| $t$ (h) | $P(t-3)$ (mm) | $P(t+3)$ (mm) | Sustitución (mm/h) | $P'(t)$ (mm/h) |
|---:|---:|---:|---|---:|
| 6 | 1.4000 | 23.6000 | $(23.6-1.4)/6$ | 3.7000 |
| 18 | 36.7000 | 53.0000 | $(53.0-36.7)/6$ | 2.7167 |
| 30 | 55.8000 | 70.7000 | $(70.7-55.8)/6$ | 2.4833 |
| 54 | 90.6000 | 102.2000 | $(102.2-90.6)/6$ | 1.9333 |
| 78 | 122.7000 | 149.7000 | $(149.7-122.7)/6$ | 4.5000 |

El máximo entre los cinco instantes evaluados es **4.5000 mm/h** en $t=78$ h, el 25 de junio a las 06:00 en la referencia temporal de la Tabla 1.

### P3.2. Intensidad con paso de una hora

Con $P(77)=141.5000$ mm y $P(79)=148.7000$ mm,

```math
P'(78)\approx\frac{148.7000-141.5000}{2(1\ \mathrm{h})}
=3.6000\ \mathrm{mm/h}.
```

La estimación de 1 h es **0.9000 mm/h** inferior a la de 3 h, una reducción del **20.0000 %** respecto de esta última. La ventana de 77 a 79 h capta un promedio sobre 2 h centrado en las 06:00, frente a las 6 h de la ventana de 75 a 81 h. Por ello representa mejor la escala temporal de esa hora. Con suficiente suavidad, Taylor da una diferencia central de orden $O(h^2)$, con término principal $h^2P'''(t)/6$. Si la tercera derivada y la precisión de los registros fueran comparables, reducir el paso de 3 h a 1 h reduciría ese término a un noveno. La resta y la división por $2h$ también pueden amplificar la incertidumbre de las lecturas al reducir el paso. Sin una referencia instantánea, la mejora de resolución temporal no establece una mejora de exactitud.

![Intensidades estimadas y comparación de los pasos](results/graficos/p3_intensidad_lluvia.png)

### P3.3. Volumen por hora sobre Talca

Se aplica la mayor intensidad de P3.1 a la superficie completa de Talca, suponiendo que la intensidad en el punto de referencia es uniforme sobre toda la comuna.

```math
\begin{aligned}
4.5000\ \mathrm{mm/h}\cdot10^{-3}\ \mathrm{m/mm}&=0.0045\ \mathrm{m/h},\\
232\ \mathrm{km^2}\cdot10^6\ \mathrm{m^2/km^2}&=232000000\ \mathrm{m^2},\\
0.0045\ \mathrm{m/h}\cdot232000000\ \mathrm{m^2}&=1044000.0000\ \mathrm{m^3/h}.
\end{aligned}
```

### P3.4. Variación del caudal

Se aplica la fórmula central a $Q$ con $h=1$ día. El denominador es $2$ días y por ello las tasas se expresan en $`(\mathrm{m^3/s})/\mathrm{d\acute{\imath}a}`$.

| $t$ (días) | $Q(t-1)$ (m³/s) | $Q(t+1)$ (m³/s) | Sustitución ((m³/s)/día) | $Q'(t)$ ((m³/s)/día) |
|---:|---:|---:|---|---:|
| 1 | 1072.9900 | 5481.7700 | $(5481.77-1072.99)/2$ | 2204.3900 |
| 2 | 3442.5000 | 5210.9500 | $(5210.95-3442.50)/2$ | 884.2250 |
| 3 | 5481.7700 | 3530.8300 | $(3530.83-5481.77)/2$ | -975.4700 |
| 4 | 5210.9500 | 2414.4600 | $(2414.46-5210.95)/2$ | -1398.2450 |
| 5 | 3530.8300 | 1980.5300 | $(1980.53-3530.83)/2$ | -775.1500 |
| 6 | 2414.4600 | 1658.5900 | $(1658.59-2414.46)/2$ | -377.9350 |
| 7 | 1980.5300 | 1457.8100 | $(1457.81-1980.53)/2$ | -261.3600 |

Entre los días evaluados, el mayor crecimiento fue el 23 de junio ($t=1$, **2204.3900 (m³/s)/día**) y el mayor descenso el 26 de junio ($t=4$, **-1398.2450 (m³/s)/día**). El cambio de signo ocurre entre $t=2$ y $t=3$ (24 y 25 de junio), intervalo que contiene los dos máximos de P2. Las tasas diarias respaldan la ubicación entre esos días. Su resolución temporal es insuficiente para determinar la hora del peak.

![Tasas centrales del caudal con referencia de cero](results/graficos/p3_variacion_caudal.png)


## Pregunta 4. Integración de Newton-Cotes

Sea $q_j=Q(j)$ el caudal en m³/s del nodo $j$. Se usan los 13 nodos desde $t=0$ (22 de junio) hasta $t=12$ (4 de julio), lo que da 12 subintervalos. En todas las fórmulas se usa $h_s=86400$ s. La integral se aproxima por bloques contiguos y el resultado en m³ se divide por $10^6$ para expresarlo en Mm³. En las tablas, las sumas entre paréntesis se multiplican por el factor indicado, que ya incorpora ambas conversiones.

### P4.1. Trapecio compuesto

Cada tramo integra el segmento lineal entre dos nodos. Su volumen en m³ es $V_j=h_s(q_j+q_{j+1})/2$. Para obtener Mm³, se multiplica cada suma de la tabla por $`86400/(2\cdot10^6)=0.0432`$.

| Tramo (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
| $[0,1]$ | $1072.99+3442.50$ | 195.0692 |
| $[1,2]$ | $3442.50+5481.77$ | 385.5285 |
| $[2,3]$ | $5481.77+5210.95$ | 461.9255 |
| $[3,4]$ | $5210.95+3530.83$ | 377.6449 |
| $[4,5]$ | $3530.83+2414.46$ | 256.8365 |
| $[5,6]$ | $2414.46+1980.53$ | 189.8636 |
| $[6,7]$ | $1980.53+1658.59$ | 157.2100 |
| $[7,8]$ | $1658.59+1457.81$ | 134.6285 |
| $[8,9]$ | $1457.81+1329.45$ | 120.4096 |
| $[9,10]$ | $1329.45+1376.21$ | 116.8845 |
| $[10,11]$ | $1376.21+1533.62$ | 125.7047 |
| $[11,12]$ | $1533.62+1488.36$ | 130.5495 |
| **Total** | | **2652.2549** |

El tramo $[2,3]$ aporta el mayor volumen con esta regla, en línea con los dos valores diarios altos que contiene.

### P4.2. Simpson 1/3 compuesto

Por bloque $[j,j+2]$, $V_j=(h_s/3)(q_j+4q_{j+1}+q_{j+2})$. El factor en Mm³ es $`86400/(3\cdot10^6)=0.0288`$.

| Bloque (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
| $[0,2]$ | $1072.99+4(3442.50)+5481.77$ | 585.3531 |
| $[2,4]$ | $5481.77+4(5210.95)+3530.83$ | 859.8643 |
| $[4,6]$ | $3530.83+4(2414.46)+1980.53$ | 436.8730 |
| $[6,8]$ | $1980.53+4(1658.59)+1457.81$ | 290.0938 |
| $[8,10]$ | $1457.81+4(1329.45)+1376.21$ | 234.7724 |
| $[10,12]$ | $1376.21+4(1533.62)+1488.36$ | 259.1726 |
| **Total** | | **2666.1292** |

El bloque $[2,4]$ aporta el mayor volumen y contiene el nodo interior de caudal alto $q_3$. Este total se usa en P4.5.

### P4.3. Simpson 3/8 compuesto

Por bloque $[j,j+3]$,

```math
V_j=\frac{3h_s}{8}\bigl(q_j+3q_{j+1}+3q_{j+2}+q_{j+3}\bigr).
```

El factor en Mm³ es $`3(86400)/(8\cdot10^6)=0.0324`$. Los pesos $(1,3,3,1)$ suman 8, lo que devuelve $3h_sQ$ para un caudal constante $Q$.

| Bloque (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
| $[0,3]$ | $1072.99+3(3442.50)+3(5481.77)+5210.95$ | 1071.0387 |
| $[3,6]$ | $5210.95+3(3530.83)+3(2414.46)+1980.53$ | 810.8861 |
| $[6,9]$ | $1980.53+3(1658.59)+3(1457.81)+1329.45$ | 410.1574 |
| $[9,12]$ | $1329.45+3(1376.21)+3(1533.62)+1488.36$ | 374.1325 |
| **Total** | | **2666.2148** |

El total está **0.0856 Mm³** por encima del de Simpson 1/3, aun cuando se agrupan los nodos de forma distinta.

### P4.4. Regla cerrada de orden cuatro (Boole)

Cada bloque $[j,j+4]$ requiere cinco nodos. Integrar en ese bloque las bases de interpolación de Lagrange de grado cuatro da

```math
V_j=\frac{2h_s}{45}\bigl(7q_j+32q_{j+1}+12q_{j+2}+32q_{j+3}+7q_{j+4}\bigr).
```

El factor en Mm³ es $`2(86400)/(45\cdot10^6)=0.00384`$. Los pesos suman 90, de modo que el volumen para un caudal constante $Q$ es $4h_sQ$.

| Bloque (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
| $[0,4]$ | $7(1072.99)+32(3442.50)+12(5481.77)+32(5210.95)+7(3530.83)$ | 1439.6866 |
| $[4,8]$ | $7(3530.83)+32(2414.46)+12(1980.53)+32(1658.59)+7(1457.81)$ | 725.8538 |
| $[8,12]$ | $7(1457.81)+32(1329.45)+12(1376.21)+32(1533.62)+7(1488.36)$ | 494.4228 |
| **Total** | | **2659.9633** |

En cada regla, los bloques cubren consecutivamente los 12 subintervalos. Dos bloques pueden compartir su nodo frontera, pero su duración se cuenta una sola vez. Los totales se calculan antes de redondear las filas. La diferencia entre el mayor y el menor de los cuatro totales es **13.9599 Mm³**, alrededor del **0.5236 %** del total de Simpson 1/3.

![Comparación de los cuatro volúmenes integrados en millones de metros cúbicos](results/graficos/p4_comparacion_volumenes.png)

### P4.5. Exceso y comparación con Colbún

Se usa como caudal basal el del día previo, $Q(-1)=268.1500$ m³/s, constante por 12 días ($1036800$ s).

```math
\begin{aligned}
V_{\mathrm{basal}}&=\frac{(268.15)(12)(86400)}{10^6}=278.0179\ \mathrm{Mm^3},\\
V_{\mathrm{exceso}}&=V_{\mathrm{Simpson}\,1/3}-V_{\mathrm{basal}}\\
&\approx2666.1292-278.0179=2388.1113\ \mathrm{Mm^3},\\
\frac{V_{\mathrm{exceso}}}{V_{\mathrm{Colb\acute{u}n}}}\,100
&\approx\frac{2388.1113}{1544.0000}\,100=154.6704\,\%.
\end{aligned}
```

El exceso equivale al **154.6704 %** de la capacidad indicada para Colbún y la supera en **844.1113 Mm³**. La comparación expresa la escala del evento. La resta usa como contrafactual un caudal constante y la comparación no describe una operación del embalse.

## Pregunta 5. Volúmenes de lluvia y análisis crítico

### P5.1. Volumen sobre Talca

Se supone que la lámina del punto de referencia representa toda el área comunal. En cuatro días la lámina es $155.8000-0.0000=155.8000$ mm.

```math
\begin{aligned}
155.8000\ \mathrm{mm}\cdot10^{-3}\ \mathrm{m/mm}&=0.1558\ \mathrm{m},\\
232\ \mathrm{km^2}\cdot10^6\ \mathrm{m^2/km^2}&=232000000\ \mathrm{m^2},\\
V&=0.1558\ \mathrm{m}\cdot232000000\ \mathrm{m^2}
=36145600.0000\ \mathrm{m^3},\\
V/(2500\ \mathrm{m^3/piscina})&=14458.2400\ \mathrm{piscinas}.
\end{aligned}
```

La equivalencia en piscinas olímpicas expresa el tamaño del volumen y comparte el supuesto de uniformidad espacial.

### P5.2. Lluvia del 23 y 24 de junio

El 23 de junio cubre $`t\in[24,48]`$ h y el 24 cubre $`t\in[48,72]`$ h. La lluvia diaria es $`P(t_{\mathrm{fin}})-P(t_{\mathrm{inicio}})`$. Se usa $P(24)=54.6000$ mm, $P(72)=114.8000$ mm y se cambia únicamente $P(48)$.

| Fecha | Con estimación (mm) | Con respaldo (mm) | Cambio respaldo menos estimación (mm) |
|---|---:|---:|---:|
| 23 de junio | 28.3100 | 27.8000 | -0.5100 |
| 24 de junio | 31.8900 | 32.4000 | +0.5100 |
| **Total** | **60.2000** | **60.2000** | **0.0000** |

Las sustituciones son $82.9100-54.6000$ y $114.8000-82.9100$ con Newton, y $82.4000-54.6000$ y $114.8000-82.4000$ con el respaldo. La suma se conserva porque $P(48)$ aparece con signo opuesto en ambos días. El cambio reasigna $0.5100$ mm del primero al segundo.

### P5.3. Teorema Fundamental del Cálculo

Si $P$ es absolutamente continua y $i(t)=P'(t)$ donde existe la derivada, integrar $i$ recupera el cambio en la acumulación.

```math
\int_0^{96\ \mathrm{h}}i(t)\,dt=P(96)-P(0)=155.8000\ \mathrm{mm}.
```

En P3 la diferencia central estima una intensidad en mm/h a partir de incrementos de lluvia acumulada. Integrar dicha intensidad en horas devuelve mm. En P4, integrar la tasa de flujo $Q$ en m³/s respecto del tiempo en segundos devuelve el cambio del volumen que ha pasado por una sección del río, en m³. Cada cálculo acumula una tasa con la unidad temporal que figura en su denominador.

### P5.4. Comparación crítica

Elegiría Simpson 1/3 como aproximación de trabajo con los nodos y la convención temporal de P4.<br>
Para un caudal suficientemente suave, el trapecio compuesto es de orden global $O(h^2)$, las dos reglas de Simpson de $O(h^4)$ y Boole de $O(h^6)$.<br>
Durante la crecida, Simpson 1/3 ajusta por bloques de dos días. Simpson 3/8 y Boole abarcan tres y cuatro días, respectivamente.<br>
Cada nodo es un promedio diario modelado, así que la incertidumbre intradiaria puede dominar la diferencia de **0.0856 Mm³** entre los dos Simpson.<br>
La concordancia entre reglas es una comprobación de sensibilidad. La superioridad frente al volumen real requeriría una referencia independiente.

## Conclusiones

El interpolante de lluvia reprodujo sus nodos y estimó $P(48)=82.9100$ mm, con un error absoluto de $0.5100$ mm. El término de orden cinco estimó una corrección del signo opuesto a la que exigía el respaldo. Para el Maule, los interpolantes ubicaron el máximo dentro del cambio de signo de la derivada entre los días 2 y 3. La separación de **1.4197 h** entre peaks da una medida de sensibilidad al modelo.

El exceso de caudal integrado por Simpson 1/3 equivale a **2388.1113 Mm³**. Bajo la hipótesis de lluvia uniforme, Talca recibió **36145600.0000 m³** en cuatro días. El primero corresponde a flujo en una sección del río y el segundo a precipitación sobre la superficie de una comuna. Sus dominios espaciales y temporales son distintos.

## Verificaciones matemáticas personales

Desarrollamos juntos los métodos numéricos, implementamos y revisamos el código Python, realizamos cálculos manuales y comprobamos los resultados. El anexo reúne cálculos representativos hechos con los datos del enunciado en una tablet con apoyo de una calculadora. [PDF de las verificaciones manuscritas](verificaciones/verificaciones_manuales_rodrigo_kevin.pdf)

Los cálculos manuscritos de la estimación regresiva de Newton (**82.9100 mm**), las intensidades a las 78 h (**4.5000 y 3.6000 mm/h**) y el volumen de lluvia (**36145600.0000 m³**) coinciden con Python a la precisión mostrada. También coinciden la variación de caudal del día 1, el primer tramo o bloque de cada regla de Newton-Cotes y el exceso de **2388.1113 Mm³**, equivalente al **154.6704 %** de la capacidad de Colbún.

El manuscrito registra los cuatro órdenes de convergencia y elige Simpson 1/3, en concordancia con el informe. El cotejo conserva las observaciones vigentes, entre ellas un numerador inconsistente en Vandermonde, el rótulo del volumen basal y los desarrollos que siguen parciales. [Tabla comparativa](verificaciones/README.md#comparación-de-resultados)

Al contrastar los resultados obtenidos con apoyo de la IA con nuestros cálculos manuales, encontramos una alta concordancia numérica. Atribuimos algunas diferencias menores al redondeo de valores intermedios y, durante la revisión, también identificamos discrepancias de transcripción y de unidades. Nuestra confianza se basa en los resultados que pudimos comprobar matemáticamente.

## Fuentes de datos

- **Fuente de cálculo.** *Evaluación Cálculo Numérico — Sistema frontal de junio 2023 en el Maule*, archivo `Laboratorio 4 (alumnos)-1.pdf` facilitado para este trabajo. Tablas 1 y 2, pp. 5–6. Enunciados, pp. 6–8. Rúbrica, pp. 2–5.
- **Lluvia según el PDF.** Reanálisis ERA5 distribuido por la API histórica de Open-Meteo en el punto de referencia de Talca ($-35.40,-71.68$).
- **Caudal según el PDF.** GloFAS distribuido por la API de crecidas de Open-Meteo cerca de Constitución ($-35.375,-72.325$), con fechas GMT.
- **Referencias recogidas en el PDF.** Reporte Comunal BCN para la superficie de Talca y boletín hidrometeorológico DGA para la capacidad de Colbún.

## Prompts utilizados

Los cuatro prompts de Codex se presentan en versiones resumidas. Los originales se conservan en el historial de `informe.md` (`0871ecf`). Los resúmenes de ChatGPT y Claude Code recogen las consultas reportadas para este trabajo.

**Advertencia sobre T9.** La pauta exige los prompts textuales. Esta presentación resumida no cumple íntegramente ese requisito.

| N° | Pregunta e inciso | Herramienta y modelo | Prompt  | Qué se utilizó de la respuesta | Cómo se verificó |
|---:|---|---|---|---|---|
| 1 | P1–P5 (21 incisos) | Codex (GPT-6) | Desarrolla los 21 incisos del Laboratorio 4 según la pauta. Transcribe los datos, implementa los métodos, genera tablas y gráficos, verifica los resultados con cálculos independientes y documenta la ejecución, las pruebas y el uso de IA. Audita el cumplimiento de la rúbrica y conserva el historial. | Datos transcritos, código, resultados, gráficos y redacción del informe. | Cotejo con el PDF, cálculos independientes y pruebas automatizadas. |
| 2 | Preparación de la publicación | Codex (GPT-6) | Prepara y publica el laboratorio en el repositorio de GitHub indicado. Actualiza la identificación y las referencias, conserva los commits, revisa los archivos y el historial antes de publicar, ejecuta los módulos y las pruebas, y comprueba la reproducción desde una clonación. | Actualización de la identificación y las referencias. Revisión del historial y del remoto. | Se ejecutaron los módulos y las pruebas y se cotejaron las salidas con el informe. La publicación se detuvo por un correo personal en el historial. |
| 3 | P1–P5, robustez y reproducibilidad | Codex (GPT-6) | Audita P1 a P5 y refuerza la estabilidad numérica, la validación de datos y el manejo de casos límite. Preserva los resultados, amplía las pruebas con referencias independientes, añade integración continua y documenta las mejoras en `refactor/technical-hardening`. | Validación de entradas, mejoras numéricas, pruebas de convergencia e integración continua. | Se compararon las salidas antes y después de los cambios. Se ejecutaron las pruebas, se midió la cobertura y se usó Ruff para el análisis estático. |
| 4 | P1–P5, anexo manuscrito y H2 | Codex (GPT-6) | Incorpora el PDF de cálculos manuales para respaldar H2. Compara sus cifras, fórmulas y unidades con Python y el informe. Registra coincidencias, discrepancias y comprobaciones parciales. Conserva el manuscrito, revisa el cumplimiento de H2, repite las pruebas y publica el anexo en la rama de trabajo. | Cotejo del manuscrito, tabla comparativa y revisión de H2. | Se revisaron las cinco páginas, los CSV, la copia del PDF, los enlaces y las pruebas. |
| 5 | P1.1–P1.4 y P2.1–P2.4 | ChatGPT (modelo sin registrar) | Cómo aplicar diferencias divididas, Newton y Lagrange, calcular e interpretar el error de interpolación, resolver el sistema de Vandermonde y determinar los máximos de los polinomios. | Orientación para aplicar las fórmulas e interpretar el error y los máximos. | Se contrastaron los interpolantes con referencias independientes y se cotejaron las cifras disponibles con el manuscrito. |
| 6 | P3.1–P3.4, P4.1–P4.5 y P5.1 | ChatGPT (modelo sin registrar) | Cómo aplicar la diferencia central de tres puntos, interpretar el efecto del paso, usar trapecio, Simpson 1/3, Simpson 3/8 y Boole, convertir unidades y calcular volúmenes. | Orientación para las sustituciones, el análisis del paso y las conversiones de unidades. | Se cotejaron los resultados con las tablas de Python y con ejemplos manuales de derivadas, integración y volumen. |
| 7 | P1–P4 y P5.1–P5.3, cotejo manuscrito | ChatGPT (modelo sin registrar) | Cómo comprobar manualmente los resultados obtenidos con Python y corregir las discrepancias detectadas en los cálculos manuscritos. | Orientación para revisar las operaciones, las unidades y la notación del manuscrito. | Se compararon los resultados de Python con cálculos manuales representativos, hechos en una tablet con calculadora. [Comparación de resultados](verificaciones/README.md#comparación-de-resultados) |
| 8 | P1–P5 y revisión de la rúbrica | Claude Code (modelo sin registrar) | Implementación inicial de los métodos en Python, revisión de fórmulas y resultados, detección de errores, comprobación de la concordancia entre código e informe y revisión independiente del cumplimiento de la rúbrica. | Apoyo en la implementación inicial y la revisión de fórmulas, resultados y requisitos. | Se cotejaron los resultados del informe con los CSV generados por el código y se ejecutaron las pruebas automatizadas. |
