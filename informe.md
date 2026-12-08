# Laboratorio 4 de Computación Numérica

**Sistema frontal de junio de 2023 en la Región del Maule, Chile**<br>
**Integrantes:** Rodrigo Retamal y Kevin Villarroel<br>
**Asignatura:** Computación Numérica<br>
**Universidad:** Universidad Católica del Maule<br>
**Carrera informada por Rodrigo Retamal:** Ingeniería Civil Informática

La identificación conjunta indica los integrantes declarados para la entrega. Codex asistió en la transcripción, la implementación, la redacción y las verificaciones computacionales que se detallan en la declaración de IA. El informe incorpora las comprobaciones manuscritas aportadas por quien confirmó haberlas realizado. Quedan pendientes la confirmación de los aportes individuales y el permiso docente para una entrega en pareja.

## Introducción

Se estudia el sistema frontal que afectó al Maule entre el 22 y el 26 de junio de 2023. Se reconstruye una lectura faltante de lluvia acumulada en Talca, se estiman el máximo de la crecida y las tasas de cambio, y se calculan los volúmenes de precipitación y de agua que pasó por el Maule. Los cálculos retienen la precisión interna. Las tablas presentan cuatro decimales y usan punto decimal.

## Contexto y datos

La Tabla 1 del enunciado contiene $P(t)$, precipitación acumulada en mm, cada 3 h desde las 00:00 del 22 de junio de 2023. En [lluvia_talca.csv](data/lluvia_talca.csv) se conservaron las 33 posiciones, con el campo de 48 h vacío. [lluvia_talca_adicional.csv](data/lluvia_talca_adicional.csv) guarda por separado el respaldo de 48 h y los registros de 77 y 79 h.

La Tabla 2 contiene $Q(t)$, caudal medio diario en m³/s cerca de Constitución. [caudal_maule.csv](data/caudal_maule.csv) conserva 31 valores para $t=-7,\ldots,23$, con origen el 22 de junio y fechas GMT. Se interpretó, por ejemplo, `5.481,77` como 5481.77 m³/s. Se cotejaron los CSV con las tablas completas del PDF. El enunciado presenta la ausencia en $t=48$ como una falla de sensor. Su nota de fuentes identifica la serie de lluvia como un reanálisis ERA5 y la serie de caudal como una estimación GloFAS. Ambas se interpretan como series modeladas.

## Pregunta 1. Interpolación de Newton

### P1.1. Diferencias divididas

Con $x_0,\ldots,x_4=(39,42,45,51,54)$ h y $f=P$, la recurrencia es

$$
f[x_i]=P(x_i),\qquad
f[x_i,\ldots,x_{i+k}]
=\frac{f[x_{i+1},\ldots,x_{i+k}]-f[x_i,\ldots,x_{i+k-1}]}{x_{i+k}-x_i}.
$$

El paso entre 45 y 51 es 6 h y los otros pasos consecutivos son de 3 h. Cada denominador se obtiene de los nodos extremos correspondientes. Con fracciones exactas, la diagonal superior se desarrolla como sigue.

$$
\begin{aligned}
f[39,42]&=(77.1-74.4)/(42-39)=9/10,\\
f[39,42,45]&=(13/30-9/10)/(45-39)=-7/90,\\
f[39,42,45,51]&=(8/45+7/90)/(51-39)=23/1080,\\
f[39,42,45,51,54]&=(-47/3240-23/1080)/(54-39)=-29/12150.
\end{aligned}
$$

| $x_i$ (h) | Orden 0 (mm) | Orden 1 (mm/h) | Orden 2 (mm/h²) | Orden 3 (mm/h³) | Orden 4 (mm/h⁴) |
|---:|---:|---:|---:|---:|---:|
| 39 | 74.4000 | 0.9000 | -0.0778 | 0.0213 | -0.0024 |
| 42 | 77.1000 | 0.4333 | 0.1778 | -0.0145 | |
| 45 | 78.4000 | 2.0333 | 0.0037 | | |
| 51 | 90.6000 | 2.0667 | | | |
| 54 | 96.8000 | | | | |

### P1.2. Polinomio y estimación

La distancia a $x_0=39$ es 9 h y al extremo final $x_4=54$ es 6 h. Se elige la forma regresiva en nodos descendentes. Los coeficientes se toman de la tabla en ese orden y se conservan como fracciones en el desarrollo.

$$
\begin{aligned}
N_4(t)={}&96.8+\frac{31}{15}(t-54)+\frac{1}{270}(t-54)(t-51)\\
&-\frac{47}{3240}(t-54)(t-51)(t-45)\\
&-\frac{29}{12150}(t-54)(t-51)(t-45)(t-42).\\
N_4(48)={}&96.8+\frac{31}{15}(-6)+\frac{1}{270}(-6)(-3)\\
&-\frac{47}{3240}(-6)(-3)(3)-\frac{29}{12150}(-6)(-3)(3)(6)\\
={}&82.9100\ \mathrm{mm}.
\end{aligned}
$$

La forma progresiva es

$$
\begin{aligned}
N_4(t)={}&74.4+\frac{9}{10}(t-39)-\frac{7}{90}(t-39)(t-42)\\
&+\frac{23}{1080}(t-39)(t-42)(t-45)\\
&-\frac{29}{12150}(t-39)(t-42)(t-45)(t-51).
\end{aligned}
$$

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

$$
\begin{aligned}
f[42,45,51,54,57]&=\frac{-13/3240-(-47/3240)}{57-42}
=\frac{17}{24300},\\
f[39,\ldots,57]&=\frac{17/24300-(-29/12150)}{57-39}
=\frac{1}{5832},\\
E_{\mathrm{est}}(48)&=\frac{(48-39)(48-42)(48-45)(48-51)(48-54)}{5832}\\
&=\frac{(9)(6)(3)(-3)(-6)}{5832}=+0.5000\ \mathrm{mm}.
\end{aligned}
$$

Este término es $N_5(48)-N_4(48)$ y daría $N_5(48)=83.4100$ mm. Estima una corrección a partir del sexto nodo.

### P1.4. Comparación con el respaldo

Se define el error firmado como valor de respaldo menos estimación. El error relativo usa el valor absoluto del error y el valor de respaldo como referencia.

$$
\begin{aligned}
E_{\mathrm{real}}&=82.4000-82.9100=-0.5100\ \mathrm{mm},\\
|E_{\mathrm{real}}|&=0.5100\ \mathrm{mm},\\
e_{\mathrm{rel}}&=\frac{0.5100}{82.4000}\approx0.0062,\qquad
100e_{\mathrm{rel}}=0.6189\,\%.
\end{aligned}
$$

La magnitud estimada difiere de la real en $0.0100$ mm. Los signos son opuestos. La corrección estimada aumenta el valor reconstruido y el respaldo indica que este ya excedía la lectura recuperada. Al usar $N_5$, el error absoluto sube a $1.0100$ mm. El resto clásico $P^{(5)}(\xi)\prod_{i=0}^4(t-x_i)/5!$ requiere regularidad de quinto orden para garantizar la fórmula usual. La intensidad cambia durante el evento y una serie discreta de precipitación acumulada no permite establecer esa regularidad ni acotar $P^{(5)}$. Por tanto, la diferencia entre polinomios es una estimación empírica del error.

![Nodos de Newton, interpolante, estimación y respaldo a las 48 horas](results/graficos/p1_newton.png)

## Pregunta 2. Vandermonde y Lagrange

En esta pregunta $P_3$ y $P_2$ designan interpolantes del **caudal** en m³/s. La variable $t$ se mide en días desde el 22 de junio a las 00:00 GMT.

### P2.1. Sistema y eliminación gaussiana

En el orden $X=(a_3,a_2,a_1,a_0)^\mathsf{T}$, cada fila es $(t^3,t^2,t,1)$, por lo que $AX=B$ es

$$
\begin{bmatrix}
0&0&0&1\\
1&1&1&1\\
8&4&2&1\\
27&9&3&1
\end{bmatrix}
\begin{bmatrix}a_3\\a_2\\a_1\\a_0\end{bmatrix}
=
\begin{bmatrix}1072.99\\3442.50\\5481.77\\5210.95\end{bmatrix}.
$$

Con pivoteo parcial se intercambian $F_1$ y $F_4$ para usar 27. Se restan $F_1/27$ de $F_2$ y $8F_1/27$ de $F_3$. Se intercambian $F_2$ y $F_3$ para usar $4/3$, y se resta $F_2/2$ de $F_3$. El arreglo aumentado triangular es

$$
\left[\begin{array}{rrrr|r}
27&9&3&1&5210.9500\\
0&4/3&10/9&19/27&3937.7848\\
0&0&1/3&11/18&1280.6094\\
0&0&0&1&1072.9900
\end{array}\right].
$$

Por sustitución hacia atrás, $a_0=1072.9900$, $a_1=3[1280.609444\ldots-(11/18)a_0]=1874.6800$, $a_2=[3937.784814\ldots-(10/9)a_1-(19/27)a_0]/(4/3)=824.8050$ y $a_3=(5210.95-9a_2-3a_1-a_0)/27=-329.9750$. Así,

$$
P_3(t)=-329.9750t^3+824.8050t^2+1874.6800t+1072.9900.
$$

El término $a_k$ tiene unidades $(\mathrm{m^3/s})/\mathrm{día}^k$. La sustitución reproduce los cuatro caudales y la solución coincide con la obtenida independientemente mediante NumPy.

### P2.2. Bases y evaluación

Para los cuatro nodos, $L_i(t)=\prod_{j\ne i}(t-t_j)/(t_i-t_j)$. Las bases son

$$
\begin{aligned}
L_0(t)&=-\frac{(t-1)(t-2)(t-3)}{6},&
L_1(t)&=\frac{t(t-2)(t-3)}{2},\\
L_2(t)&=-\frac{t(t-1)(t-3)}{2},&
L_3(t)&=\frac{t(t-1)(t-2)}{6}.
\end{aligned}
$$

El interpolante en esta base es $1072.99L_0+3442.50L_1+5481.77L_2+5210.95L_3$. En $t=2.5$ días se obtiene

$$
\begin{aligned}
P_{3,\mathrm{L}}(2.5)
 &=1072.99(0.0625)+3442.50(-0.3125)+5481.77(0.9375)+5210.95(0.3125)\\
 &\approx5758.8619\ \mathrm{m^3/s},\\
P_{3,\mathrm{V}}(2.5)
 &=-329.975(2.5)^3+824.805(2.5)^2+1874.68(2.5)+1072.99\\
 &\approx5758.8619\ \mathrm{m^3/s}.
\end{aligned}
$$

La diferencia se mantiene por debajo de $10^{-9}$ m³/s. Esa tolerancia permite el redondeo de punto flotante de ambas evaluaciones, con margen frente a las cuatro cifras decimales publicadas. La unicidad del interpolante asegura la equivalencia en aritmética exacta.

### P2.3. Peak del cúbico

$$
\begin{aligned}
P_3'(t)&=-989.9250t^2+1649.6100t+1874.6800,\\
P_3''(t)&=-1979.8500t+1649.6100.
\end{aligned}
$$

Las unidades son $(\mathrm{m^3/s})/\mathrm{día}$ y $(\mathrm{m^3/s})/\mathrm{día}^2$, respectivamente. Con $a=-989.925$, $b=1649.61$ y $c=1874.68$, el discriminante es $b^2-4ac=10144383.5481$ y la fórmula cuadrática da

$$
t=\frac{-1649.61\pm\sqrt{10144383.5481}}{-1979.85}.
$$

| Raíz (días) | $P_3''$ ((m³/s)/día²) | Clasificación | Intervalo |
|---:|---:|---|---|
| -0.7755 | 3185.0249 | Mínimo local del polinomio | Fuera de $[0,3]$ |
| 2.4419 | -3185.0249 | Máximo local del polinomio | Dentro de $[0,3]$ |

Los extremos dan $P_3(0)=1072.9900$ m³/s y $P_3(3)=5210.9500$ m³/s. Con la raíz interior en el cúbico se obtiene **5764.2986 m³/s**, máximo en $[0,3]$. El tiempo se convierte sumando 2 días y $(t^*-2)\cdot86400$ s al origen. El resultado aproximado es **24 de junio de 2023 a las 10:36:22 GMT**. Los segundos reflejan la conversión matemática de un modelo basado en promedios diarios. La resolución observacional sigue siendo diaria.

### P2.4. Peak del cuadrático y comparación

Para $P_2(t)=at^2+bt+c$, los nodos $1,2,3$ dan $a+b+c=3442.50$, $4a+2b+c=5481.77$ y $9a+3b+c=5210.95$. Las diferencias son $3a+b=2039.27$ y $5a+b=-270.82$. Resulta

$$
\begin{aligned}
P_2(t)&=-1155.0450t^2+5504.4050t-906.8600,\\
P_2'(t)&=-2310.0900t+5504.4050,\qquad P_2''(t)=-2310.0900,\\
t^*&=\frac{5504.4050}{2310.0900}\approx2.3828\ \mathrm{días}.
\end{aligned}
$$

La segunda derivada negativa y $P_2(1)=3442.5000$ m³/s y $P_2(3)=5210.9500$ m³/s confirman que $P_2(t^*)=5650.9958$ m³/s es el máximo en $[1,3]$. La conversión temporal da **24 de junio de 2023 a las 09:11:11 GMT** aproximadamente.

| Modelo | Intervalo (días) | Peak (días) | Caudal (m³/s) | Hora GMT del 24 de junio |
|---|---|---:|---:|---|
| Cúbico | $[0,3]$ | 2.4419 | 5764.2986 | 10:36:22 |
| Cuadrático | $[1,3]$ | 2.3828 | 5650.9958 | 09:11:11 |

El cúbico ubica el peak **0.0592 días** (**1.4197 h**) después y **113.3027 m³/s** por encima del cuadrático, calculando las diferencias antes de redondear. Ambos son interpolaciones, pues los instantes están entre el primer y el último nodo de su respectivo conjunto. La diferencia cuantifica la sensibilidad de la estimación al cambio de grado y de nodos.

![Interpolantes de caudal, registros diarios y máximos](results/graficos/p2_picos_caudal.png)

## Pregunta 3. Diferenciación numérica

### P3.1. Intensidades con paso de tres horas

La fórmula central de tres puntos usa los valores $P(t-h)$ y $P(t+h)$, con coeficiente cero en el punto central.

$$
P'(t)\approx\frac{P(t+h)-P(t-h)}{2h},\qquad h=3\ \mathrm{h}.
$$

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

$$
P'(78)\approx\frac{148.7000-141.5000}{2(1\ \mathrm{h})}
=3.6000\ \mathrm{mm/h}.
$$

La estimación de 1 h es **0.9000 mm/h** inferior a la de 3 h, una reducción del **20.0000 %** respecto de esta última. La ventana de 77 a 79 h capta un promedio sobre 2 h centrado en las 06:00, frente a las 6 h de la ventana de 75 a 81 h. Por ello representa mejor la escala temporal de esa hora. Con suficiente suavidad, Taylor da una diferencia central de orden $O(h^2)$, con término principal $h^2P'''(t)/6$. Si la tercera derivada y la precisión de los registros fueran comparables, reducir el paso de 3 h a 1 h reduciría ese término a un noveno. La resta y la división por $2h$ también pueden amplificar la incertidumbre de las lecturas al reducir el paso. Sin una referencia instantánea, la mejora de resolución temporal no establece una mejora de exactitud.

![Intensidades estimadas y comparación de los pasos](results/graficos/p3_intensidad_lluvia.png)

### P3.3. Volumen por hora sobre Talca

Se aplica la mayor intensidad de P3.1 a la superficie completa de Talca, suponiendo que la intensidad en el punto de referencia es uniforme sobre toda la comuna.

$$
\begin{aligned}
4.5000\ \mathrm{mm/h}\cdot10^{-3}\ \mathrm{m/mm}&=0.0045\ \mathrm{m/h},\\
232\ \mathrm{km^2}\cdot10^6\ \mathrm{m^2/km^2}&=232000000\ \mathrm{m^2},\\
0.0045\ \mathrm{m/h}\cdot232000000\ \mathrm{m^2}&=1044000.0000\ \mathrm{m^3/h}.
\end{aligned}
$$

### P3.4. Variación del caudal

Se aplica la fórmula central a $Q$ con $h=1$ día. El denominador es $2$ días y por ello las tasas se expresan en $(\mathrm{m^3/s})/\mathrm{día}$.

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

Cada tramo integra el segmento lineal entre dos nodos. Su volumen en m³ es $V_j=h_s(q_j+q_{j+1})/2$. Para obtener Mm³, se multiplica cada suma de la tabla por $86400/(2\cdot10^6)=0.0432$.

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

Por bloque $[j,j+2]$, $V_j=(h_s/3)(q_j+4q_{j+1}+q_{j+2})$. El factor en Mm³ es $86400/(3\cdot10^6)=0.0288$.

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

$$
V_j=\frac{3h_s}{8}\bigl(q_j+3q_{j+1}+3q_{j+2}+q_{j+3}\bigr).
$$

El factor en Mm³ es $3(86400)/(8\cdot10^6)=0.0324$. Los pesos $(1,3,3,1)$ suman 8, lo que devuelve $3h_sQ$ para un caudal constante $Q$.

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

$$
V_j=\frac{2h_s}{45}\bigl(7q_j+32q_{j+1}+12q_{j+2}+32q_{j+3}+7q_{j+4}\bigr).
$$

El factor en Mm³ es $2(86400)/(45\cdot10^6)=0.00384$. Los pesos suman 90, de modo que el volumen para un caudal constante $Q$ es $4h_sQ$.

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

$$
\begin{aligned}
V_{\mathrm{basal}}&=\frac{(268.15)(12)(86400)}{10^6}=278.0179\ \mathrm{Mm^3},\\
V_{\mathrm{exceso}}&=V_{\mathrm{Simpson}\,1/3}-V_{\mathrm{basal}}\\
&\approx2666.1292-278.0179=2388.1113\ \mathrm{Mm^3},\\
\frac{V_{\mathrm{exceso}}}{V_{\mathrm{Colbún}}}\,100
&\approx\frac{2388.1113}{1544.0000}\,100=154.6704\,\%.
\end{aligned}
$$

El exceso equivale al **154.6704 %** de la capacidad indicada para Colbún y la supera en **844.1113 Mm³**. La comparación expresa la escala del evento. La resta usa como contrafactual un caudal constante y la comparación no describe una operación del embalse.

## Pregunta 5. Volúmenes de lluvia y análisis crítico

### P5.1. Volumen sobre Talca

Se supone que la lámina del punto de referencia representa toda el área comunal. En cuatro días la lámina es $155.8000-0.0000=155.8000$ mm.

$$
\begin{aligned}
155.8000\ \mathrm{mm}\cdot10^{-3}\ \mathrm{m/mm}&=0.1558\ \mathrm{m},\\
232\ \mathrm{km^2}\cdot10^6\ \mathrm{m^2/km^2}&=232000000\ \mathrm{m^2},\\
V&=0.1558\ \mathrm{m}\cdot232000000\ \mathrm{m^2}
=36145600.0000\ \mathrm{m^3},\\
V/(2500\ \mathrm{m^3/piscina})&=14458.2400\ \mathrm{piscinas}.
\end{aligned}
$$

La equivalencia en piscinas olímpicas expresa el tamaño del volumen y comparte el supuesto de uniformidad espacial.

### P5.2. Lluvia del 23 y 24 de junio

El 23 de junio cubre $t\in[24,48]$ h y el 24 cubre $t\in[48,72]$ h. La lluvia diaria es $P(t_{\mathrm{fin}})-P(t_{\mathrm{inicio}})$. Se usa $P(24)=54.6000$ mm, $P(72)=114.8000$ mm y se cambia únicamente $P(48)$.

| Fecha | Con estimación (mm) | Con respaldo (mm) | Cambio respaldo menos estimación (mm) |
|---|---:|---:|---:|
| 23 de junio | 28.3100 | 27.8000 | -0.5100 |
| 24 de junio | 31.8900 | 32.4000 | +0.5100 |
| **Total** | **60.2000** | **60.2000** | **0.0000** |

Las sustituciones son $82.9100-54.6000$ y $114.8000-82.9100$ con Newton, y $82.4000-54.6000$ y $114.8000-82.4000$ con el respaldo. La suma se conserva porque $P(48)$ aparece con signo opuesto en ambos días. El cambio reasigna $0.5100$ mm del primero al segundo.

### P5.3. Teorema Fundamental del Cálculo

Si $P$ es absolutamente continua y $i(t)=P'(t)$ donde existe la derivada, integrar $i$ recupera el cambio en la acumulación.

$$
\int_0^{96\ \mathrm{h}}i(t)\,dt=P(96)-P(0)=155.8000\ \mathrm{mm}.
$$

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

La persona que aportó el anexo confirmó haber realizado los cálculos manuscritos en una tablet con apoyo de una calculadora. Las notas identifican a los dos integrantes y declaran el uso de los datos del enunciado. La distribución de los cálculos entre integrantes queda pendiente de confirmación. [PDF de las verificaciones manuscritas](verificaciones/verificaciones_manuales_rodrigo_kevin.pdf)

Entre los cálculos que coinciden con Python figuran la estimación regresiva de Newton de **82.9100 mm**, las intensidades de **4.5000 y 3.6000 mm/h** a las 78 h y el volumen de lluvia de **36145600.0000 m³**. Las anotaciones de Newton-Cotes desarrollan el primer tramo o bloque de cada regla. En el exceso basal, la cifra final coincide y la resta escrita omite un dígito en el total de Simpson 1/3. El cotejo de Codex registra ese paso, las diferencias de unidades y el alcance de cada comprobación. [Tabla comparativa](verificaciones/README.md#comparación-de-resultados)

## Fuentes de datos

- **Fuente de cálculo.** *Evaluación Cálculo Numérico — Sistema frontal de junio 2023 en el Maule*, archivo `Laboratorio 4 (alumnos)-1.pdf` facilitado para este trabajo. Tablas 1 y 2, pp. 5–6. Enunciados, pp. 6–8. Rúbrica, pp. 2–5.
- **Lluvia según el PDF.** Reanálisis ERA5 distribuido por la API histórica de Open-Meteo en el punto de referencia de Talca ($-35.40,-71.68$).
- **Caudal según el PDF.** GloFAS distribuido por la API de crecidas de Open-Meteo cerca de Constitución ($-35.375,-72.325$), con fechas GMT.
- **Referencias recogidas en el PDF.** Reporte Comunal BCN para la superficie de Talca y boletín hidrometeorológico DGA para la capacidad de Colbún.

## Prompts utilizados

| N° | Pregunta e inciso | Herramienta y modelo | Prompt textual | Qué se utilizó de la respuesta | Cómo se verificó |
|---|---|---|---|---|---|
| 1 | P1.1–P1.4, P2.1–P2.4, P3.1–P3.4, P4.1–P4.5, P5.1–P5.4 y documentación, datos, pruebas e historial | OpenAI Codex, GPT-6 | [Texto íntegro del prompt 1](#prompt-1-texto-íntegro) | Transcripción, implementación, cálculos, gráficos, análisis de las limitaciones y redacción | Codex contrastó las tablas con el PDF, comparó Newton con Lagrange racional, verificó Vandermonde con NumPy, integró bases cardinales con fracciones exactas para comprobar los pesos y regeneró los resultados con pruebas automatizadas. |
| 2 | Preparación de la publicación, documentación y verificación del repositorio | OpenAI Codex, GPT-6 | [Solicitud de publicación](#prompt-2-solicitud-de-publicación) | Actualización del nombre de destino y de la identificación, revisión de exclusiones y del historial, configuración del remoto y validación previa | Codex ejecutó los cinco módulos y las pruebas, cotejó las salidas con el informe y consultó las referencias de GitHub. La publicación quedó detenida al encontrar un correo directo en los metadatos de los commits que no figura en el perfil público. |
| 3 | Validación científica y robustez de P1 a P5, datos, pruebas e integración continua | OpenAI Codex, GPT-6 | [Texto íntegro del prompt 3](#prompt-3-validación-científica) | Validación de entradas, pivoteo con control de residuo, raíces estables, extremos y cambios de signo, pruebas de convergencia y workflow de CI | Codex reprodujo los fallos, ejecutó la suite anterior y la ampliada, instaló las dependencias en un entorno limpio, midió la cobertura de líneas y ramas, ejecutó Ruff y comparó las salidas con el commit de referencia. Los hallazgos, el alcance y las limitaciones se detallan en la [auditoría técnica](auditoria_tecnica.md). |
| 4 | Incorporación del anexo manuscrito y reevaluación de H2 | OpenAI Codex, GPT-6 | [Solicitud de incorporación](#prompt-4-incorporación-de-las-verificaciones-manuales) | Inspección de las cinco páginas, cotejo de cifras, desarrollos y unidades, documentación y preparación del commit | Codex comparó el manuscrito con el informe y los CSV, cotejó la huella SHA-256 de la copia, ejecutó las 52 pruebas y revisó los enlaces internos. La autoría de los cálculos se registra según la declaración de quien aportó el PDF. |

**Límite observado.** Una interpretación asistida que usara el término adicional de Newton como garantía de mejora sería engañosa con estos datos. La comprobación contra $82.4000$ mm muestra que añadirlo eleva el error absoluto de $0.5100$ a $1.0100$ mm. En este caso, el nodo adicional cambia el interpolante y empeora la estimación. La regularidad necesaria para convertir el término en un control del error requiere información adicional de la función.

El [apartado de verificaciones matemáticas personales](#verificaciones-matemáticas-personales) describe los cálculos aportados. Los cotejos computacionales y la revisión documental se atribuyen a Codex.

### Prompt 1. Texto íntegro

````text
# MISIÓN: DESARROLLO INTEGRAL DEL LABORATORIO 4 DE COMPUTACIÓN NUMÉRICA

Actúa como un ingeniero de software sénior, especialista en métodos numéricos, académico universitario de matemáticas aplicadas y auditor de calidad de software científico.

Tu objetivo es desarrollar, implementar, documentar y verificar integralmente el Laboratorio 4 de Computación Numérica, correspondiente al análisis del sistema frontal de junio de 2023 en la Región del Maule, Chile.

El objetivo es alcanzar el máximo cumplimiento posible de los 100 puntos de la rúbrica, priorizando la exactitud matemática, la reproducibilidad, la claridad académica, la comprensión del estudiante y el uso responsable de inteligencia artificial.

No quiero únicamente respuestas numéricas ni código que aparentemente funcione. Necesito un proyecto completo, coherente, verificable y que pueda comprender y defender ante el docente.

## 1. Análisis inicial obligatorio

Antes de modificar cualquier archivo:

- Localiza y lee completamente el documento `Laboratorio 4 (alumnos)-1(1).pdf`.
- Analiza sus ocho páginas, instrucciones, tablas, preguntas, incisos y rúbrica.
- Inspecciona todos los archivos existentes en el directorio de trabajo.
- Comprueba el estado actual del repositorio mediante Git.
- Identifica si existe código previo desarrollado mediante otras herramientas de IA.
- Audita ese código antes de reutilizarlo.
- Identifica las dependencias entre las preguntas.
- Construye una lista interna de todos los requisitos de evaluación.
- Establece un plan de implementación por etapas.
- Considera el PDF como fuente principal de verdad.

No supongas que los cálculos existentes son correctos. Verifica cada uno de manera independiente.

No inventes información, datos, resultados, fuentes, verificaciones ni requisitos.

## 2. Identificación académica y repositorio

Considera los siguientes datos:

- Estudiante: Rodrigo Retamal.
- Universidad: Universidad Católica del Maule.
- Carrera: Ingeniería Civil Informática.
- Asignatura: Computación Numérica.
- Evaluación: Laboratorio 4.
- Idioma de entrega: español.
- Nombre normado del repositorio individual: `computacionnumerica_lab4_rodrigoretamal`.

Si el repositorio existente tiene otro nombre o contiene más integrantes, no lo renombres ni elimines información automáticamente. Advierte que el documento establece una entrega individual y deja pendiente confirmar con el estudiante si existe autorización para trabajar en parejas.

No inventes la sección, el RUT, el nombre completo del docente ni otros datos académicos que no estén confirmados.

## 3. Estructura obligatoria del proyecto

Respeta, como mínimo, la siguiente estructura:

```text
computacionnumerica_lab4_rodrigoretamal/
├── README.md
├── informe.md
├── requirements.txt
├── .gitignore
├── data/
│   ├── lluvia_talca.csv
│   └── caudal_maule.csv
├── src/
│   ├── p1_newton.py
│   ├── p2_vandermonde_lagrange.py
│   ├── p3_derivacion.py
│   ├── p4_integracion.py
│   └── p5_volumenes.py
├── results/
│   ├── tablas/
│   └── graficos/
└── tests/
```

La carpeta `tests/` es una mejora adicional destinada a verificar científicamente los resultados.

Puedes incorporar archivos auxiliares cuando sean estrictamente necesarios, pero evita sobreingeniería, arquitecturas innecesariamente complejas y dependencias excesivas.

## 4. Reglas de implementación

Cumple estrictamente estas condiciones:

1. Implementa los algoritmos numéricos explícitamente mediante Python.
2. No utilices funciones de bibliotecas que resuelvan directamente el método principal solicitado.
3. NumPy podrá utilizarse como mecanismo independiente de verificación.
4. Implementa diferencias divididas, Newton, Lagrange, eliminación gaussiana, diferenciación central y reglas de Newton-Cotes mediante sus fundamentos matemáticos.
5. Evita utilizar como implementación principal funciones como `numpy.polyfit`, `numpy.linalg.solve`, `numpy.gradient`, `numpy.trapezoid` o `scipy.integrate.simpson`.
6. Utiliza nombres de variables descriptivos y coherentes.
7. Comenta las partes matemáticamente relevantes del código.
8. Prioriza funciones sencillas que un estudiante de Ingeniería Civil Informática pueda comprender y explicar.
9. Conserva la máxima precisión disponible durante los cálculos.
10. Presenta los resultados finales con cuatro decimales.
11. Indica las unidades físicas correspondientes.
12. Evita valores precalculados escritos directamente en el código como sustituto de un cálculo.
13. Todos los resultados del informe deben poder reproducirse ejecutando los scripts.
14. Utiliza rutas relativas robustas mediante `pathlib`.
15. Garantiza compatibilidad con Windows y ejecución desde la raíz del repositorio.
16. Comprueba la versión de Python realmente disponible antes de instalar dependencias.
17. Evita modificar archivos externos al proyecto o realizar cambios globales en el sistema.

## 5. Preparación y validación de los datos

Transcribe las tablas 1 y 2 del PDF a sus respectivos archivos CSV.

### Datos de lluvia

- Conserva las 33 posiciones temporales comprendidas entre 0 y 96 horas.
- Respeta los intervalos originales de tres horas.
- Mantén el valor de t = 48 como dato faltante en el CSV original.
- No sustituyas el dato faltante por el valor recuperado antes de realizar la interpolación.
- Conserva por separado el valor recuperado de 82,4 mm.
- Considera también los registros horarios adicionales P(77) y P(79).

### Datos de caudal

- Transcribe los 31 registros correspondientes al período indicado en el PDF.
- Conserva los días desde t = -7 hasta t = 23.
- Interpreta correctamente los separadores decimales y de miles utilizados en el documento.
- Verifica la correspondencia entre fechas, valores temporales y caudales.

Antes de continuar, compara todos los datos transcritos con las tablas originales.

Comprueba cantidad de registros, encabezados, unidades, intervalos, valores faltantes y coherencia de los datos.

No descargues otros registros para reemplazar los proporcionados en la evaluación.

# 6. Desarrollo matemático de las preguntas

## PREGUNTA 1: Interpolación de Newton — 14 puntos

Desarrolla íntegramente los cuatro incisos.

### P1.1

- Implementa el algoritmo general de diferencias divididas.
- Utiliza los nodos 39, 42, 45, 51 y 54.
- Construye la tabla triangular completa hasta orden cuatro.
- Explica la fórmula general y muestra sustituciones numéricas.
- Considera que los nodos no son equiespaciados.
- No confundas diferencias divididas con diferencias finitas para nodos equidistantes.

### P1.2

- Determina la cercanía de t = 48 respecto de los extremos.
- Justifica la elección de la representación progresiva o regresiva de Newton.
- Construye el polinomio de cuarto grado.
- Evalúa el polinomio en t = 48.
- Implementa ambas representaciones como comprobación.
- Explica por qué, utilizando los mismos nodos y aritmética exacta, ambas representan el mismo polinomio interpolante.

### P1.3

- Incorpora el nodo adicional t = 57.
- Amplía la tabla de diferencias divididas hasta orden cinco.
- Calcula el término adicional solicitado para estimar el error.
- Muestra la sustitución numérica completa.
- Diferencia el error estimado del error real.
- No presentes la estimación como una cota rigurosa si no se cumplen las hipótesis necesarias.

### P1.4

- Compara la estimación con el valor recuperado de 82,4 mm.
- Calcula el error absoluto.
- Calcula el error relativo y porcentual.
- Define explícitamente la convención de signo del error.
- Compara magnitud y signo del error real con el estimado.
- Analiza las condiciones de regularidad de la función y las limitaciones asociadas a los cambios de intensidad de la lluvia.

Genera la tabla de diferencias divididas y un gráfico que distinga los nodos originales, el polinomio interpolante, la estimación y el valor recuperado.

Verifica que el polinomio reproduce todos los nodos empleados para construirlo.

## PREGUNTA 2: Vandermonde y Lagrange — 12 puntos

### P2.1

- Construye explícitamente la matriz de Vandermonde de dimensión 4 × 4.
- Utiliza los nodos t = 0, 1, 2 y 3.
- Define el vector de incógnitas con un orden coherente de coeficientes.
- Plantea el sistema AX = B.
- Resuelve mediante eliminación gaussiana implementada manualmente, preferiblemente con pivoteo parcial.
- Muestra las operaciones relevantes del desarrollo.
- Obtén el polinomio cúbico.
- Verifica el sistema mediante NumPy de manera independiente.

### P2.2

- Implementa la interpolación de Lagrange mediante sus productos fundamentales.
- Escribe las bases de Lagrange.
- Construye el polinomio correspondiente.
- Evalúa ambos métodos en t = 2,5.
- Comprueba su equivalencia dentro de una tolerancia numérica justificada.

### P2.3

- Deriva analíticamente el polinomio cúbico.
- Resuelve la ecuación cuadrática de su primera derivada.
- Muestra todas las raíces reales encontradas.
- Analiza cuáles pertenecen al intervalo de interpolación.
- Clasifica los puntos críticos mediante la segunda derivada.
- Comprueba los valores en los extremos del intervalo.
- Determina el instante y el caudal máximo estimados.
- Convierte el instante temporal a fecha y hora.
- Respeta la referencia temporal y GMT indicada en la fuente de los datos.
- Explica que el peak horario es una estimación obtenida a partir de promedios diarios, no una medición instantánea.

### P2.4

- Construye un polinomio de segundo grado mediante los nodos t = 1, 2 y 3.
- Determina su máximo mediante diferenciación analítica.
- Compara ambos peaks en tiempo y caudal.
- Cuantifica sus diferencias.
- Justifica si cada resultado corresponde a interpolación o extrapolación.

Genera un gráfico comparativo de los polinomios, los registros originales y sus máximos estimados.

## PREGUNTA 3: Diferenciación numérica — 12 puntos

### P3.1

- Implementa la fórmula central de tres puntos.
- Utiliza h = 3 horas.
- Evalúa los instantes 6, 18, 30, 54 y 78.
- Muestra los reemplazos numéricos de cada cálculo.
- Construye la tabla completa de intensidades en mm/h.
- Identifica el máximo entre los instantes evaluados.

### P3.2

- Calcula nuevamente P′(78), utilizando h = 1 hora y los registros adicionales.
- Compara cuantitativamente los resultados obtenidos con ambos tamaños de paso.
- Explica el orden de error de la fórmula central.
- Analiza el efecto de reducir h.
- Diferencia resolución temporal, error de truncamiento e incertidumbre de los datos.
- No afirmes que disminuir h garantiza automáticamente una estimación más exacta para datos reales.

### P3.3

- Convierte la mayor intensidad obtenida en un volumen de agua por hora sobre Talca.
- Desarrolla explícitamente las conversiones de milímetros a metros y kilómetros cuadrados a metros cuadrados.
- Utiliza la superficie indicada en el PDF.
- Expresa el resultado en m³/h.
- Señala el supuesto de distribuir uniformemente sobre la comuna la precipitación del punto de referencia.

### P3.4

- Aplica diferencias centrales con h = 1 día.
- Evalúa los días t = 1 hasta t = 7.
- Construye la tabla completa de Q′(t).
- Conserva las unidades (m³/s)/día.
- Identifica las mayores tasas de crecimiento y descenso.
- Determina entre qué días ocurre el cambio de signo.
- Relaciona el resultado con el peak interpolado de la pregunta 2.

Genera gráficos de las intensidades de precipitación y de la variación del caudal.

## PREGUNTA 4: Integración numérica de Newton-Cotes — 14 puntos

Implementa manualmente las cuatro reglas solicitadas.

Utiliza exactamente los 13 nodos comprendidos entre t = 0 y t = 12.

Considera que el paso temporal para obtener volúmenes físicos es de 86.400 segundos.

### P4.1: Regla del trapecio

- Aplica la fórmula en los 12 tramos individuales.
- Muestra el volumen obtenido por cada tramo.
- Calcula la suma total.

### P4.2: Regla de Simpson 1/3

- Aplica la fórmula en seis bloques de dos subintervalos.
- Muestra el desarrollo y resultado de cada bloque.
- Calcula el volumen total.

### P4.3: Regla de Simpson 3/8

- Aplica la fórmula en cuatro bloques de tres subintervalos.
- Comprueba los coeficientes y el factor multiplicativo.
- Muestra los resultados por bloque y el total.

### P4.4: Newton-Cotes cerrada de orden n = 4

- Implementa correctamente la regla de Boole.
- Aplica la fórmula en tres bloques de cuatro subintervalos.
- Verifica cuidadosamente sus pesos y su factor multiplicativo.
- No confundas esta fórmula con Simpson 3/8.
- Muestra los resultados individuales y el volumen total.

### P4.5: Exceso de volumen

- Utiliza el resultado de Simpson 1/3.
- Calcula el volumen basal correspondiente a 268,15 m³/s durante 12 días.
- Resta ese volumen del resultado de Simpson 1/3.
- Compara el exceso con la capacidad del embalse Colbún indicada en el documento.
- Calcula el porcentaje correspondiente.

Presenta todos los volúmenes solicitados en millones de metros cúbicos (Mm³).

Comprueba que:

- Se utilizan exactamente 12 subintervalos.
- No se duplican ni se omiten tramos.
- Las conversiones temporales se aplican una sola vez.
- Los resultados en m³ y Mm³ son coherentes.
- Los pesos de cada fórmula son correctos.

Genera tablas por método y una comparación gráfica de los cuatro volúmenes.

## PREGUNTA 5: Volúmenes de lluvia y análisis crítico — 8 puntos

### P5.1

- Calcula el volumen total de lluvia sobre la comuna.
- Utiliza P(96) y la superficie de 232 km².
- Convierte las unidades explícitamente.
- Expresa el resultado en m³.
- Calcula el equivalente en piscinas olímpicas de 2.500 m³.

### P5.2

- Calcula la precipitación de los días 23 y 24 de junio mediante diferencias de lluvia acumulada.
- Utiliza primero el valor estimado de P(48) obtenido en la pregunta 1.
- Repite los cálculos con el valor recuperado.
- Cuantifica las diferencias para ambos días.
- Comprueba que la suma de precipitación de ambos días se conserva.

No dupliques ni escribas manualmente la estimación de P(48): reutiliza el cálculo implementado en la pregunta 1.

### P5.3

- Explica el Teorema Fundamental del Cálculo aplicado a la precipitación acumulada y su intensidad.
- Relaciona diferenciación e integración.
- Conecta explícitamente las preguntas 3 y 4.
- Explica las unidades de las cantidades involucradas.

### P5.4

Redacta una respuesta de máximo seis líneas que analice cuál de las aproximaciones de volumen resulta más defendible.

Considera:

- El orden global de error de cada método.
- La regularidad necesaria de la función.
- La variabilidad del caudal durante la crecida.
- Que los registros son promedios diarios.
- Las limitaciones de elegir una regla únicamente por su orden teórico.

Evita afirmar que existe una aproximación experimentalmente superior si no se dispone del volumen real de referencia.

# 7. Elaboración de informe.md

El informe constituye una parte fundamental de la evaluación.

Redacta un informe académico en español, con lenguaje formal, natural, claro y técnicamente correcto.

Debe poder comprenderse completamente sin necesidad de abrir el código.

Estructura:

1. Título e identificación académica.
2. Introducción breve.
3. Contexto y descripción de los datos.
4. Pregunta 1, con sus cuatro incisos.
5. Pregunta 2, con sus cuatro incisos.
6. Pregunta 3, con sus cuatro incisos.
7. Pregunta 4, con sus cinco incisos.
8. Pregunta 5, con sus cuatro incisos.
9. Conclusiones.
10. Fuentes de datos.
11. Prompts utilizados.

En cada uno de los 21 incisos incluye, cuando corresponda:

- Fundamento matemático.
- Fórmula general.
- Desarrollo y sustitución de valores.
- Operaciones intermedias relevantes.
- Resultado final con cuatro decimales.
- Unidades.
- Interpretación contextual.
- Limitaciones o supuestos relevantes.

Utiliza notación matemática LaTeX compatible con GitHub Markdown.

Incluye las tablas de diferencias divididas, derivadas, volúmenes parciales y comparaciones directamente en Markdown.

Los gráficos deben complementar el desarrollo, no reemplazarlo.

Asegúrate de que las tablas, ecuaciones y referencias a archivos se visualicen correctamente en GitHub.

No redactes interpretaciones genéricas que podrían aplicarse a cualquier ejercicio. Deben relacionarse con los resultados obtenidos en este laboratorio.

# 8. README.md profesional

Crea un README visualmente cuidado, académico y funcional.

Debe incluir obligatoriamente:

- Título del laboratorio.
- Identificación del estudiante y sección, si está confirmada.
- Descripción del problema.
- Descripción y procedencia de los datos.
- Objetivos.
- Métodos numéricos implementados.
- Estructura del repositorio.
- Requisitos de ejecución.
- Versión de Python realmente comprobada.
- Instalación de dependencias.
- Comandos individuales para ejecutar los cinco scripts.
- Instrucciones para ejecutar las pruebas.
- Ubicación de los resultados.
- Herramientas de IA efectivamente utilizadas.

Incluye enlaces relativos al informe y los resultados.

Puedes utilizar badges informativos que representen características reales del proyecto, pero evita elementos decorativos excesivos, certificaciones inventadas o afirmaciones de calidad que no hayan sido comprobadas.

# 9. Gráficos y visualización

Genera gráficos científicos mediante Matplotlib.

Todos deben contar con:

- Título descriptivo.
- Ejes correctamente identificados.
- Unidades.
- Leyenda cuando corresponda.
- Cuadrícula discreta.
- Colores distinguibles y consistentes.
- Resolución adecuada, preferiblemente 300 DPI.
- Buena legibilidad.

Guárdalos en `results/graficos/`.

Genera solamente visualizaciones útiles para comprender y verificar los resultados.

No utilices imágenes decorativas ni gráficos que induzcan a interpretaciones incorrectas.

Distingue claramente los datos originales de las cantidades interpoladas.

# 10. Pruebas y validación científica

Implementa pruebas automatizadas utilizando pytest o unittest.

Verifica como mínimo:

### Datos

- Cantidad de registros.
- Correspondencia con las tablas originales.
- Existencia del dato faltante.
- Orden temporal y unidades.

### Interpolación

- Reproducción de los nodos originales.
- Equivalencia entre Newton progresivo y regresivo.
- Equivalencia entre Vandermonde y Lagrange.
- Exactitud sobre polinomios conocidos.

### Diferenciación

- Derivación de funciones constantes.
- Derivación de funciones lineales.
- Derivación de funciones cuadráticas.
- Aplicación correcta del tamaño de paso.

### Integración

- Integración de funciones constantes.
- Exactitud para polinomios dentro del grado correspondiente a cada regla.
- Validación de los bloques.
- Validación de los coeficientes.
- Conversión de días a segundos.
- Conversión de m³ a Mm³.

### Resultados físicos

- Coherencia dimensional.
- Volúmenes positivos.
- Intervalos temporales válidos.
- Clasificación matemática de los máximos.
- Conservación de las diferencias de precipitación en P5.2.

### Reproducibilidad

- Los cinco scripts deben ejecutarse correctamente.
- Los resultados deben regenerarse.
- Los valores del informe deben coincidir con los obtenidos mediante código.
- La diferencia numérica respecto del informe no debe superar la tolerancia indicada en la rúbrica.
- Las verificaciones deben utilizar resultados de referencia independientes, no limitarse a comprobar que una función coincide consigo misma.

Utiliza NumPy y, cuando resulte conveniente, aritmética de mayor precisión como mecanismos de comprobación independientes.

No confundas precisión de presentación con precisión interna de cálculo.

Si detectas un error, investiga su origen, corrígelo y vuelve a ejecutar las pruebas.

No declares ninguna prueba como superada si no fue ejecutada realmente.

# 11. Uso ético y declaración de inteligencia artificial

Este apartado es obligatorio y tiene consecuencias directas sobre la calificación.

Incorpora al final de `informe.md` una sección titulada `Prompts utilizados`.

La tabla debe contener:

| N° | Pregunta e inciso | Herramienta y modelo | Prompt textual | Qué se utilizó de la respuesta | Cómo se verificó |
|---|---|---|---|---|---|

Registra este prompt maestro completo y textualmente.

Identifica los incisos en los que se utilizó.

Si se utilizan nuevos prompts, incorpóralos también.

Si existe código desarrollado previamente mediante Claude Code, ChatGPT, Codex u otra herramienta, identifica su procedencia cuando sea posible y deja pendiente recuperar los prompts originales que no estén disponibles.

No inventes prompts históricos ni nombres de modelos.

No afirmes que la IA se utilizó solamente para estructurar el informe si también intervino en el código, las matemáticas o las interpretaciones.

Distingue las comprobaciones automatizadas realizadas por Codex de las verificaciones personales efectuadas por el estudiante.

Incluye una explicación de al menos una limitación concreta del uso de IA en este laboratorio, o un error realmente detectado y corregido, con evidencia verificable.

No inventes errores para satisfacer la rúbrica.

Prepara una lista de cálculos que el estudiante pueda comprobar personalmente antes de entregar el trabajo.

El estudiante debe poder explicar los métodos, revisar los resultados y asumir responsabilidad por la entrega final.

# 12. Control de versiones con Git

Inspecciona el historial existente.

Organiza el desarrollo en etapas reales y verificables. Realiza commits descriptivos después de completar y comprobar cada etapa.

Una planificación posible es:

1. `chore: initialize lab structure and validate datasets`
2. `feat: implement Newton interpolation and error analysis`
3. `feat: implement Vandermonde and Lagrange interpolation`
4. `feat: implement numerical differentiation`
5. `feat: implement composite Newton-Cotes integration`
6. `feat: calculate rainfall volumes and critical analysis`
7. `test: validate numerical methods and physical units`
8. `docs: complete academic report and execution guide`

El documento exige como mínimo cinco commits que reflejen trabajo progresivo.

No generes commits vacíos, no alteres artificialmente sus fechas y no falsifiques el historial.

Respeta el trabajo previo del estudiante.

No utilices `git reset --hard`, `git push --force` ni comandos destructivos.

No publiques el repositorio, cambies su visibilidad o ejecutes un push remoto sin autorización expresa del estudiante.

# 13. Auditoría final según la rúbrica

Antes de finalizar, audita individualmente los siguientes criterios:

| Criterio | Aspecto | Puntaje máximo |
|---|---|---:|
| T1 | Repositorio y estructura | 6 |
| T2 | README.md | 4 |
| T3 | Interpolación de Newton | 14 |
| T4 | Vandermonde y Lagrange | 12 |
| T5 | Diferenciación numérica | 12 |
| T6 | Integración de Newton-Cotes | 14 |
| T7 | Volúmenes y unidades | 8 |
| T8 | Código y reproducibilidad | 8 |
| T9 | Declaración de prompts | 4 |
| H1 | Comunicación y pensamiento crítico | 9 |
| H2 | Uso ético y responsable de IA | 9 |
| Total | | 100 |

Para cada criterio indica:

- Estado: logrado, parcial, no logrado o pendiente de revisión humana.
- Evidencia concreta.
- Archivos relacionados.
- Problemas encontrados.
- Correcciones realizadas.
- Requisitos pendientes.
- Puntaje potencial justificado, sin garantizar la nota del docente.

Comprueba explícitamente que los 21 incisos fueron desarrollados.

No finalices dejando resultados ficticios, instrucciones de ejecución incorrectas, código incompleto o marcadores TODO que puedan resolverse con la información disponible.

# 14. Entrega final

Al finalizar el trabajo, proporciona un resumen que incluya:

1. Archivos creados.
2. Archivos modificados.
3. Métodos numéricos implementados.
4. Principales resultados de cada pregunta.
5. Pruebas ejecutadas y resultados reales.
6. Errores detectados y corregidos.
7. Estado del repositorio.
8. Commits realizados.
9. Evaluación estimada según los 11 criterios.
10. Aspectos pendientes de revisión personal.
11. Comandos exactos para ejecutar todo el proyecto.
12. Explicación de qué debo estudiar para defender el laboratorio ante el docente.

# 15. Directriz final de ejecución

No te limites a darme recomendaciones o fragmentos de código.

Trabaja directamente sobre los archivos del proyecto, ejecuta los scripts, realiza verificaciones independientes, corrige errores y documenta los resultados.

Desarrolla el proyecto por etapas, comprobando cada etapa antes de avanzar.

Prioriza, en este orden:

1. Exactitud matemática.
2. Cumplimiento de la rúbrica.
3. Reproducibilidad.
4. Transparencia académica.
5. Comprensión del código.
6. Calidad de la documentación.
7. Presentación visual.

No sacrifiques la comprensión del estudiante por utilizar código más sofisticado.

Si encuentras una inconsistencia en el PDF, documéntala y justifica la interpretación adoptada, sin modificar arbitrariamente el enunciado.

El objetivo no es aparentar que el trabajo está terminado, sino obtener un laboratorio matemáticamente correcto, reproducible, comprensible y verificable.

Comienza ahora inspeccionando el documento y el estado actual del proyecto. Después ejecuta el plan completo de desarrollo y validación dentro de los permisos disponibles.
````

### Prompt 2. Solicitud de publicación

La transcripción omite la ruta absoluta del equipo para la versión compartible.

~~~~text
Quiero que ejecutes la fase de publicación del Laboratorio 4 de Computación Numérica en GitHub.



Te autorizo expresamente a configurar el remoto y realizar el push del proyecto al siguiente repositorio existente:



[https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel](https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel)



URL remota Git:



[https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel.git](https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel.git)



El proyecto local que desarrollaste se encuentra en:



[ruta local omitida de la declaración pública]

## 1. Preparación del proyecto

- Localiza el repositorio local correcto.
- Verifica que estás trabajando sobre la carpeta que contiene el laboratorio completo y su historial Git.
- Conserva los nueve commits existentes y cualquier commit posterior legítimo.
- No inicialices nuevamente Git.
- No crees otro repositorio.
- No modifiques los algoritmos ni los resultados matemáticos previamente validados.
- Actualiza las referencias al nombre del repositorio para que coincidan con el destino indicado.
- Considera que los integrantes del proyecto son Rodrigo Retamal y Kevin Villarroel. Actualiza la identificación del README y del informe conforme a las contribuciones reales, sin inventar información académica ni atribuir trabajo que no se haya realizado.
- No inventes la autorización docente para una entrega en pareja.

## 2. Verificación previa a la publicación

Antes de realizar el push:

- Ejecuta los cinco scripts.
- Ejecuta todas las pruebas automatizadas.
- Comprueba que el informe coincide con los resultados generados.
- Verifica que los gráficos y las tablas estén incluidos.
- Comprueba que las referencias Markdown utilicen rutas relativas.
- Revisa el README y sus instrucciones de ejecución.
- Conserva la declaración completa y transparente del uso de inteligencia artificial.
- Registra este prompt de publicación en la declaración de IA cuando corresponda.

Revisa todos los archivos y el historial que serán publicados para evitar exponer:

- Credenciales y tokens.
- Contraseñas.
- Datos personales sensibles.
- Archivos .env.
- Entornos virtuales.
- Archivos temporales.
- Cachés de Python.
- Configuraciones privadas del computador.

Comprueba que el archivo .gitignore funcione correctamente.



Si detectas información sensible en el historial, detén la publicación e informa del problema.

## 3. Configuración de GitHub

Ejecuta las siguientes comprobaciones:
```lua
git rev-parse --show-toplevel
git status
git remote -v
git branch
git log --oneline
```

Si no existe un remoto origin, configúralo mediante:
```csharp
git remote add origin https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel.git
```

Si ya existe un origin, comprueba su destino antes de modificarlo y conserva cualquier configuración anterior que sea relevante.



Verifica el estado remoto mediante:
```
git ls-remote origin
git fetch origin
```

Si el repositorio remoto está vacío, publica directamente la rama main.



Si contiene commits o archivos inesperados, no sobrescribas su contenido ni fuerces el push. Informa del conflicto antes de continuar.



Realiza un commit descriptivo para las modificaciones de documentación que sean necesarias.



Finalmente, ejecuta:
```
git push -u origin main
```

No utilices force push, squash de los commits existentes, reset destructivo ni modificaciones artificiales del historial.

## 4. Verificación posterior al push

Comprueba que:

- El proyecto se encuentra en el repositorio remoto correcto.
- La rama principal es main.
- Todos los commits originales se conservan.
- El SHA remoto coincide con el último commit local.
- Los archivos del laboratorio están directamente en la raíz del repositorio, sin una carpeta contenedora innecesaria.
- El README se visualiza correctamente.
- El informe académico está disponible.
- Los datos CSV, scripts, gráficos, resultados y pruebas están publicados.
- No existen cambios locales pendientes de subir.

Realiza una clonación temporal del repositorio remoto y comprueba que las instrucciones del README permiten reproducir el laboratorio.

## 5. Entrega del reporte final

Al terminar, entrégame:

- URL definitiva del repositorio.
- URL del README.
- URL del informe académico.
- Cantidad de archivos publicados.
- Cantidad de commits.
- SHA del último commit.
- Resultados de las pruebas.
- Estado de sincronización entre Git local y GitHub.
- Problemas encontrados y soluciones aplicadas.
- Requisitos académicos que todavía dependan de mi revisión personal.

No te limites a explicarme los comandos. Ejecútalos directamente utilizando la terminal y verifica que la publicación se haya realizado correctamente.



No declares que el push fue exitoso sin comprobarlo.



No modifiques la visibilidad ni los permisos del repositorio.



Comienza ahora.
~~~~


### Prompt 3. Validación científica

~~~~~text
# FASE 3 — PERFECCIONAMIENTO TÉCNICO Y VALIDACIÓN CIENTÍFICA DEL LABORATORIO 4

Actúa como un ingeniero de software científico sénior, especialista en análisis numérico, estabilidad numérica, aritmética de punto flotante, arquitectura de software, Python y pruebas automatizadas.

El Laboratorio 4 ya está desarrollado y sus resultados principales fueron revisados. Ahora quiero llevar exclusivamente su componente técnico al máximo nivel de calidad posible.

Repositorio:

https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel

Este es un repositorio de prueba que posteriormente utilizaré como referencia para desarrollar la entrega oficial con mi compañero.

## 1. Objetivo fundamental

Quiero que todos los módulos alcancen un estándar técnico de 10/10 en:

- Exactitud matemática.
- Correctitud algorítmica.
- Estabilidad numérica.
- Robustez.
- Validación de entradas.
- Manejo de casos límite.
- Legibilidad.
- Mantenibilidad.
- Reproducibilidad.
- Cobertura de pruebas.
- Coherencia dimensional.
- Cumplimiento de la rúbrica técnica.

No quiero sobreingeniería. El código debe continuar siendo apropiado para un estudiante universitario y permitir explicar claramente cómo se implementa cada método numérico.

No agregues complejidad que no genere una mejora demostrable.

Por ahora, no te concentres en resolver asuntos administrativos, sección académica, autorización docente o distribución de contribuciones entre integrantes.

## 2. Auditoría inicial

Antes de modificar el proyecto:

1. Lee completamente el PDF original.
2. Inspecciona todos los archivos Python.
3. Revisa todas las pruebas existentes.
4. Inspecciona los archivos CSV originales y generados.
5. Comprueba el estado de Git y el remoto.
6. Ejecuta las 19 pruebas actuales.
7. Ejecuta los cinco módulos.
8. Guarda una referencia de los resultados originales.
9. Identifica problemas reales mediante inspección y pruebas.
10. Clasifica los problemas según su impacto.

No asumas que aprobar las pruebas existentes significa que todos los algoritmos son robustos.

## 3. Perfeccionamiento de P1 — Interpolación de Newton

Audita `src/p1_newton.py`.

Comprueba y mejora:

- Validación de nodos vacíos.
- Validación de nodos repetidos.
- Correspondencia entre cantidad de nodos y valores.
- Rechazo de valores NaN e infinitos.
- Manejo adecuado de datos faltantes.
- Validación de dimensiones de la tabla y sus coeficientes.
- Manejo de un único nodo.
- Evaluación de polinomios constantes.
- Correctitud con nodos no equiespaciados.
- Correctitud con nodos ascendentes y descendentes.
- Equivalencia entre Newton progresivo y regresivo.
- Correctitud del término adicional de estimación del error.
- Convención de signo del error.
- Precisión interna y redondeo final.

Conserva la evaluación anidada del polinomio cuando sea apropiada.

Comprueba el algoritmo con polinomios conocidos de grados cero a cuatro.

Contrasta los resultados mediante aritmética racional y Lagrange como referencias independientes.

No utilices bibliotecas de interpolación para sustituir el método implementado.

## 4. Perfeccionamiento de P2 — Vandermonde y Lagrange

Este módulo tiene máxima prioridad, porque se identificaron limitaciones concretas de robustez.

Audita `src/p2_vandermonde_lagrange.py`.

### 4.1. Matriz de Vandermonde

Comprueba:

- Orden de coeficientes.
- Dimensiones.
- Nodos repetidos.
- Nodos vacíos.
- Correspondencia entre nodos y valores.
- Entradas no finitas.

### 4.2. Eliminación gaussiana

Conserva la implementación manual mediante pivoteo parcial.

Mejora:

- Validación de matrices cuadradas.
- Correspondencia entre dimensiones de A y B.
- Manejo de matrices singulares.
- Manejo de pivotes nulos.
- Detección de problemas de condicionamiento numérico.
- Validación del resultado mediante el residuo AX - B.
- Protección de las estructuras originales frente a modificaciones involuntarias.

Utiliza tolerancias justificadas según la escala del problema. No utilices un umbral absoluto arbitrario que pueda rechazar sistemas válidos únicamente por tener coeficientes pequeños.

Comprueba el método mediante sistemas conocidos, sistemas singulares y sistemas que requieren intercambio de filas.

NumPy podrá utilizarse únicamente como referencia independiente.

### 4.3. Interpolación de Lagrange

Comprueba:

- Rechazo de nodos duplicados.
- Validación de dimensiones.
- Evaluación en los propios nodos.
- Equivalencia con Vandermonde.
- Correctitud con nodos desordenados.
- Correctitud con polinomios de grado cero, uno, dos y tres.

Conserva la implementación explícita de las bases fundamentales de Lagrange.

### 4.4. Derivación de polinomios

Audita la función `derivar()`.

Define un comportamiento matemáticamente correcto para:

- Polinomios constantes.
- Polinomios lineales.
- Polinomios cuadráticos.
- Polinomios cúbicos.
- Coeficientes iniciales iguales a cero.
- Entradas vacías o inválidas.

La derivada de un polinomio constante debe representar correctamente el polinomio cero.

### 4.5. Resolución robusta de raíces reales

Audita especialmente la función `raices_reales()`.

Actualmente existen casos degenerados que pueden producir divisiones por cero.

Implementa correctamente:

- Ecuaciones constantes.
- Ecuaciones lineales.
- Ecuaciones cuadráticas.
- Coeficientes principales iguales a cero.
- Ecuaciones sin raíces reales.
- Raíces reales distintas.
- Raíces reales repetidas.
- Polinomio idénticamente cero.
- Coeficientes no finitos.

Para el polinomio idénticamente cero, define y documenta explícitamente cómo representar que todos los valores son raíces, sin confundirlo con la ausencia de raíces.

Evalúa una implementación numéricamente estable de la fórmula cuadrática que reduzca la cancelación catastrófica.

Si utilizas tolerancias para tratar discriminantes cercanos a cero, justifícalas según la escala de los coeficientes y evita eliminar raíces reales válidas.

No utilices NumPy.roots como implementación principal.

Comprueba cada raíz mediante su sustitución en el polinomio y un criterio de residuo apropiado.

### 4.6. Determinación de máximos

Comprueba que la función de análisis:

- Evalúe correctamente los puntos críticos.
- Determine el intervalo mediante los extremos reales de los nodos.
- Funcione con nodos desordenados.
- Considere los extremos del intervalo.
- Maneje polinomios constantes y monótonos.
- Descarte puntos críticos fuera del intervalo.
- Clasifique correctamente los puntos críticos.
- Distinga máximos locales de máximos globales en el intervalo.

Preserva las fechas GMT y los resultados originales del laboratorio.

## 5. Perfeccionamiento de P3 — Diferenciación numérica

Audita `src/p3_derivacion.py`.

Mejora:

- Validación de pasos positivos y finitos.
- Manejo de registros faltantes.
- Validación de los puntos necesarios para aplicar diferencias centrales.
- Rechazo de valores no finitos.
- Correctitud de las conversiones de unidades.
- Manejo de superficies inválidas.

Además, implementa explícitamente el cálculo automático de:

- Mayor intensidad de lluvia.
- Instante de máxima intensidad.
- Mayor tasa de crecimiento del caudal.
- Mayor tasa de descenso del caudal.
- Intervalos donde la derivada cambia de signo.

Estos resultados deben obtenerse mediante el código y no depender exclusivamente de interpretaciones escritas manualmente en el informe.

Considera correctamente los casos donde alguna derivada sea exactamente cero al detectar cambios de signo.

Comprueba la diferenciación con funciones constantes, lineales, cuadráticas y cúbicas.

Utiliza una función suave conocida para comprobar experimentalmente el comportamiento de orden O(h²) en un rango de pasos donde no domine el error de redondeo.

Diferencia esta validación teórica de los datos reales del laboratorio.

## 6. Perfeccionamiento de P4 — Integración numérica

Audita `src/p4_integracion.py`.

Conserva las implementaciones explícitas de:

- Trapecio.
- Simpson 1/3.
- Simpson 3/8.
- Boole.

Comprueba:

- Factores multiplicativos.
- Pesos.
- Cantidad de nodos.
- Ancho de cada bloque.
- Compatibilidad entre número de subintervalos y regla.
- Validación de reglas inexistentes.
- Pasos positivos y finitos.
- Entradas vacías.
- Valores no finitos.
- Correctitud de los resultados parciales.
- Suma numéricamente estable.
- Conversión de días a segundos.
- Conversión de m³ a Mm³.
- Ausencia de tramos omitidos o duplicados.

Mantén `math.fsum` cuando resulte adecuado.

Comprueba independientemente los grados de exactitud:

- Trapecio: grado 1.
- Simpson 1/3: grado 3.
- Simpson 3/8: grado 3.
- Boole: grado 5.

Comprueba también los órdenes globales de convergencia esperados con funciones suficientemente suaves y mallas compatibles.

No confundas el grado de exactitud con el orden de convergencia.

Verifica los resultados mediante integración exacta de polinomios y aritmética racional.

No utilices SciPy ni funciones de integración de NumPy para reemplazar los algoritmos.

## 7. Perfeccionamiento de P5 — Volúmenes

Audita `src/p5_volumenes.py`.

Comprueba:

- Reutilización correcta de la estimación de Newton.
- Ausencia de resultados escritos directamente como constantes.
- Validación de superficies.
- Validación de capacidades.
- Conversión de mm a m.
- Conversión de km² a m².
- Conversión de volumen a piscinas.
- Conservación de la lluvia acumulada.
- Coherencia entre valores estimados y recuperados.

Distingue las validaciones que corresponden a los datos físicos de aquellas que pertenecen a las funciones matemáticas generales.

Comprueba que P5 continúe utilizando el cálculo real de P1.

## 8. Robustez de datos.py

Audita el módulo compartido de entrada y salida.

Incorpora validaciones proporcionadas al tamaño del proyecto para detectar:

- Archivos inexistentes.
- CSV vacíos.
- Encabezados incorrectos.
- Filas mal formadas.
- Valores que no puedan convertirse a números.
- Nodos temporales duplicados.
- Registros faltantes inesperados.
- Valores NaN o infinitos.
- Fechas incompatibles con los valores temporales.
- Intervalos incorrectos.

El dato faltante de t = 48 debe continuar siendo válido y mantenerse separado del valor recuperado.

Evita que la conversión de filas a diccionarios sobrescriba silenciosamente registros duplicados.

Los mensajes de error deben ser claros, descriptivos y útiles para el estudiante.

Comprueba que la generación de tablas y gráficos sea reproducible, que utilice rutas relativas robustas y que cierre correctamente los recursos.

No modifiques arbitrariamente los datos originales.

## 9. Calidad general de software

Aplica criterios de calidad coherentes en todo el proyecto:

- PEP 8.
- Nombres descriptivos.
- Docstrings en funciones matemáticas relevantes.
- Tipado cuando aporte claridad.
- Separación entre cálculos, entrada y salida.
- Funciones sencillas y reutilizables.
- Ausencia de código muerto.
- Ausencia de imports innecesarios.
- Ausencia de duplicación injustificada.
- Mensajes de error comprensibles.
- Constantes identificables.
- Tolerancias numéricas justificadas.

Los docstrings de los métodos numéricos deben explicar su propósito, parámetros, retorno, restricciones y fundamento matemático cuando corresponda.

No conviertas este laboratorio en un framework genérico. Conserva una arquitectura pequeña, académica y fácil de defender.

## 10. Ampliación de las pruebas automatizadas

Conserva las pruebas válidas existentes.

Agrega pruebas que cubran:

- Casos normales.
- Casos límite.
- Entradas inválidas.
- Excepciones esperadas.
- Polinomios conocidos.
- Sistemas singulares.
- Raíces repetidas.
- Ecuaciones degeneradas.
- Cancelación numérica.
- Nodos duplicados y desordenados.
- Datos faltantes.
- Valores no finitos.
- Conversión de unidades.
- Convergencia numérica.
- Regeneración de los resultados.
- Concordancia con el informe.

Cuando sea posible, reproduce primero el problema mediante una prueba que falle y posteriormente corrige la implementación.

No elimines ni debilites pruebas existentes para conseguir que el código apruebe.

No diseñes pruebas que simplemente repitan el algoritmo de producción.

Utiliza referencias independientes.

Mide la cobertura de líneas y ramas de los módulos matemáticos. Prioriza alcanzar el 100 % de las ramas relevantes de los algoritmos, justificando cualquier excepción.

No confundas el porcentaje de cobertura con una demostración de correctitud.

Las herramientas de cobertura y análisis estático deben ser dependencias de desarrollo separadas de las dependencias necesarias para ejecutar el laboratorio.

## 11. Análisis estático y calidad del código

Utiliza herramientas apropiadas, como Ruff y Coverage.py, cuando sean compatibles con el entorno.

Comprueba:

- Errores estáticos.
- Imports innecesarios.
- Variables no utilizadas.
- Problemas de estilo.
- Errores de sintaxis.
- Ramas relevantes sin probar.

Corrige los problemas reales sin aplicar formateos masivos que dificulten comprender los cambios.

Comprueba que las dependencias declaradas puedan instalarse realmente en un entorno virtual limpio.

No declares como realizadas las verificaciones que no puedas ejecutar.

## 12. Preservación de los resultados matemáticos

Los siguientes resultados constituyen referencias de regresión del laboratorio:

| Magnitud | Referencia |
|---|---:|
| P(48) estimado | 82.9100 mm |
| Error real firmado | -0.5100 mm |
| Término adicional de Newton | +0.5000 mm |
| Peak cúbico | 5764.2986 m³/s |
| Peak cuadrático | 5650.9958 m³/s |
| Intensidad máxima h = 3 | 4.5000 mm/h |
| Intensidad en t = 78, h = 1 | 3.6000 mm/h |
| Trapecio | 2652.2549 Mm³ |
| Simpson 1/3 | 2666.1292 Mm³ |
| Simpson 3/8 | 2666.2148 Mm³ |
| Boole | 2659.9633 Mm³ |
| Exceso respecto de Colbún | 154.6704 % |
| Volumen de lluvia | 36145600.0000 m³ |
| Piscinas olímpicas | 14458.2400 |

Los cambios técnicos no deberían modificar estos resultados, salvo que encuentres un error matemático real y puedas demostrarlo independientemente.

No fuerces el código para producir estas cifras.

Verifica también los resultados intermedios, tablas, coeficientes, raíces, fechas, errores y volúmenes por bloque.

## 13. Integración continua

Incorpora un workflow sencillo de GitHub Actions para verificar automáticamente el proyecto.

Debe:

- Configurar una versión de Python compatible.
- Instalar las dependencias.
- Ejecutar el análisis estático.
- Ejecutar las pruebas.
- Comprobar la cobertura.
- Ejecutar los cinco módulos.
- Verificar la concordancia de los CSV generados con los resultados publicados.

Utiliza Windows y Linux cuando resulte viable.

No exijas igualdad binaria de PNG generados en sistemas operativos diferentes, ya que las fuentes y versiones gráficas pueden introducir diferencias visuales menores.

Comprueba las propiedades esenciales de los gráficos y la reproducibilidad numérica.

No utilices secretos, credenciales o servicios externos innecesarios.

## 14. Documentación técnica de las mejoras

Crea un archivo `auditoria_tecnica.md`.

Para cada problema detectado registra:

- Archivo y función.
- Descripción del problema.
- Caso que permite reproducirlo.
- Impacto.
- Corrección aplicada.
- Prueba incorporada.
- Resultado de la verificación.

Incluye una comparación entre el estado anterior y el posterior.

Actualiza la documentación técnica que haya quedado obsoleta.

Declara este prompt textualmente en el apartado de uso de IA, indicando las modificaciones realmente realizadas y sus verificaciones.

No atribuyas al estudiante comprobaciones que solamente haya realizado Codex.

## 15. Control de versiones

Conserva el historial existente.

Realiza commits únicamente después de completar y verificar mejoras reales.

Utiliza mensajes descriptivos.

No reescribas los commits anteriores, no falsifiques autores ni fechas y no generes commits artificiales.

Este sigue siendo un repositorio de prueba.

No modifiques su visibilidad ni sus permisos.

Deja los cambios en una rama `refactor/technical-hardening` para facilitar su revisión antes de incorporarlos a main.

No realices merge ni push sin mi autorización posterior.

## 16. Criterios de aceptación final

No consideres terminada esta fase hasta comprobar:

- Los cinco módulos funcionan.
- Las pruebas originales continúan aprobadas.
- Las nuevas pruebas cubren los problemas detectados.
- Los resultados numéricos permanecen correctos.
- Los algoritmos siguen implementados manualmente.
- Las entradas inválidas relevantes se detectan.
- Las dependencias son reproducibles.
- No existen errores de análisis estático pendientes sin justificar.
- Las tablas y gráficos se regeneran correctamente.
- El informe sigue siendo coherente con el código.
- La estructura continúa cumpliendo la rúbrica.
- El código sigue siendo comprensible para un estudiante.

## 17. Informe final obligatorio

Entrégame una evaluación técnica individual de:

- p1_newton.py.
- p2_vandermonde_lagrange.py.
- p3_derivacion.py.
- p4_integracion.py.
- p5_volumenes.py.
- datos.py.
- Pruebas automatizadas.
- Reproducibilidad.
- Integración continua.
- Calidad y mantenibilidad general.

Califica cada componente del 1 al 10, justificando cada puntuación mediante evidencia concreta.

Incluye:

1. Problemas originales detectados.
2. Correcciones realizadas.
3. Pruebas anteriores y nuevas.
4. Cantidad de pruebas aprobadas y fallidas.
5. Cobertura de líneas y ramas.
6. Resultados del análisis estático.
7. Comparación de resultados matemáticos.
8. Archivos modificados.
9. Commits realizados.
10. Estado de Git.
11. Limitaciones técnicas restantes.

No asignes automáticamente una calificación de 10/10 para satisfacer mi solicitud. Si algún componente todavía presenta problemas, identifícalos, corrígelos y vuelve a verificarlo.

El objetivo es alcanzar la máxima calidad técnica demostrable, no aparentar perfección.

Comienza ahora con la auditoría y ejecuta todas las mejoras justificadas.
~~~~~

### Prompt 4. Incorporación de las verificaciones manuales

~~~text
Quiero incorporar mis verificaciones matemáticas manuales al Laboratorio 4 para respaldar el criterio H2 de la rúbrica, correspondiente al uso ético y responsable de la inteligencia artificial.

He realizado cálculos representativos en mi tablet  y utilizando una calculadora para comprobar los resultados obtenidos mediante Python.

Localiza el archivo `verificaciones_manuales.pdf` dentro del directorio de trabajo.

Realiza las siguientes acciones:

1. Inspecciona visualmente todas las páginas del PDF.
2. Identifica los incisos que efectivamente fueron comprobados.
3. Compara los cálculos manuscritos con los resultados del informe y del código Python.
4. Identifica cualquier discrepancia, omisión o problema de unidades.
5. Conserva el PDF original sin modificar los cálculos manuscritos.
6. Crea una carpeta `verificaciones/` dentro del repositorio.
7. Incorpora el archivo bajo el nombre `verificaciones_manuales_rodrigo_kevin.pdf`.
8. Crea un archivo `verificaciones/README.md` que explique el propósito de estas comprobaciones, su autoría confirmada, metodología, alcance y limitaciones.
9. Genera una tabla comparativa que contenga:

- Pregunta e inciso.
- Magnitud comprobada.
- Resultado obtenido mediante Python.
- Resultado observado en el PDF manuscrito.
- Diferencia absoluta, cuando corresponda.
- Estado de la comprobación.
- Observaciones.

No inventes cálculos manuscritos que no aparezcan en el documento. No marques como comprobados los incisos incompletos.

Actualiza `informe.md` incorporando un apartado de verificaciones matemáticas personales y un enlace relativo al PDF.

Actualiza el apartado de prompts utilizados, incorporando las solicitudes reales relacionadas

Actualiza el README principal para incluir una sección dedicada al respaldo matemático manuscrito.

Actualiza `auditoria.md` considerando la nueva evidencia disponible. Evalúa nuevamente el criterio H2, sin garantizar una puntuación máxima si todavía existen requisitos pendientes.

Conserva las implementaciones matemáticas actuales. No modifiques los algoritmos, datos originales, resultados ni pruebas salvo que detectes un error concreto y me informes de él.

Ejecuta nuevamente las 52 pruebas automatizadas reportadas en la última auditoría y verifica que los enlaces internos sean correctos.

Comprueba que el PDF no contenga información personal innecesaria antes de publicarlo.

Realiza un commit descriptivo:

docs: add handwritten numerical verification evidence

Publica los cambios en la rama correspondiente del repositorio de prueba:

[https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel](https://github.com/rodridarklau/computacionnumerica_lab4_rodrigoretamal_kevinvillarroel)

No reescribas el historial, no modifiques la autoría de los commits y no cambies los permisos ni la visibilidad del repositorio.

Al finalizar, entrégame la tabla de comparación de resultados, el estado actualizado de la rúbrica, las pruebas ejecutadas y el enlace directo al PDF publicado.
~~~
