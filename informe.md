# Informe Laboratorio 4: Sistema frontal de junio 2023 en el Maule

**Nombres y RUT:** Fernando Rebolledo Norambuena 21.663.248-6, Felipe Villarroel Ramos 21.553.287-9


**Sección:** Sección 2

---

## Pregunta 1: Recuperar el dato perdido (Interpolación de Newton)

### 1.1 Tabla de diferencias divididas de orden 4

Fórmula usada:
$$f[x_i, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}$$

| $i$ | $t_i$ [h] | $P(t_i)$ [mm] | Orden 1 | Orden 2 | Orden 3 | Orden 4 |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 0 | 39,0 | 74,4000 | 0,9000 | -0,0778 | 0,0213 | -0,0024 |
| 1 | 42,0 | 77,1000 | 0,4333 | 0,1778 | -0,0145 | |
| 2 | 45,0 | 78,4000 | 2,0333 | 0,0037 | | |
| 3 | 51,0 | 90,6000 | 2,0667 | | | |
| 4 | 54,0 | 96,8000 | | | | |

Se nota que después de las 45 horas la lluvia empieza a acumularse mucho más rápido (pasa de $0,4333$ a más de $2,03\text{ mm/h}$), lo que hace que las diferencias de orden mayor vayan cambiando de signo.

### 1.2 Elección de fórmula y estimación de $P(48)$

Como $t = 48\text{ h}$ está a $6\text{ h}$ del último nodo ($x_4 = 54\text{ h}$) y a $9\text{ h}$ del primero ($x_0 = 39\text{ h}$), está más cerca de $x_4$ y corresponde usar la fórmula regresiva. Si se usara la progresiva el resultado no cambiaría, porque el polinomio interpolante de grado $\le 4$ que pasa por los 5 puntos es único; solo cambia la forma en que se ordenan los términos.

Fórmula regresiva:
$$N_4(t) = f[x_4] + f[x_3, x_4](t - x_4) + f[x_2, x_3, x_4](t - x_4)(t - x_3) + f[x_1, \dots, x_4](t - x_4)(t - x_3)(t - x_2) + f[x_0, \dots, x_4](t - x_4)(t - x_3)(t - x_2)(t - x_1)$$

Reemplazando en $t = 48\text{ h}$:
$$P(48) \approx 96,8000 + 2,0667(48 - 54) + 0,0037(48 - 54)(48 - 51) - 0,0145(48 - 54)(48 - 51)(48 - 45) - 0,0024(48 - 54)(48 - 51)(48 - 45)(48 - 42)$$
$$P(48) \approx 96,8000 + 2,0667(-6) + 0,0037(18) - 0,0145(54) - 0,0024(324) = 82,9100\text{ mm}$$

**Resultado:** $P(48) \approx 82,9100\text{ mm}$.

A las 00:00 del 24 de junio deberían haberse acumulado unos $82,9100\text{ mm}$ en Talca, un valor razonable considerando que a las 45 h había $78,4\text{ mm}$ y a las 51 h ya iban $90,6\text{ mm}$.

### 1.3 Estimación del error con nodo adicional $t = 57$

Fórmula del error:
$$E_4(t) \approx f[x_0, x_1, x_2, x_3, x_4, x_5]\prod_{i=0}^{4}(t - x_i)$$

Agregando $x_5 = 57\text{ h}$ ($P(57) = 102,2\text{ mm}$), la diferencia de orden 5 da $0,000175\text{ mm/h}^5$ ($0,0002$ a 4 decimales) y el producto de distancias es $(48-39)(48-42)(48-45)(48-51)(48-54) = 2.916\text{ h}^5$:
$$E_4(48) \approx 0,000175 \times 2.916 = 0,5103\text{ mm}$$

**Resultado:** $E_4(48) \approx 0,5103\text{ mm}$.

Según el término de orden 5, la estimación tiene un margen de error de alrededor de medio milímetro.

### 1.4 Comparación con el valor real ($P(48) = 82,4\text{ mm}$) y análisis de hipótesis

Fórmulas:
$$E_{\text{real}} = P_{\text{real}}(48) - P_{\text{est}}(48), \qquad E_{\text{abs}} = |E_{\text{real}}|, \qquad E_{\text{rel}} = \frac{E_{\text{abs}}}{|P_{\text{real}}(48)|} \times 100\%$$

Reemplazo:
$$E_{\text{real}} = 82,4000 - 82,9100 = -0,5100\text{ mm}, \qquad E_{\text{abs}} = 0,5100\text{ mm}, \qquad E_{\text{rel}} = \frac{0,5100}{82,4000} \times 100\% = 0,6189\%$$

En magnitud el error real ($0,5100\text{ mm}$) y el estimado ($0,5103\text{ mm}$) son casi idénticos ($0,0003\text{ mm}$ de diferencia), pero tienen el signo cambiado: el estimador dio positivo ($+0,5103\text{ mm}$) y el error real negativo ($-0,5100\text{ mm}$) porque el polinomio quedó un poco por encima del dato real.

Esto pasa porque la fórmula teórica del error exige que la función sea suave y derivable hasta orden 5 ($C^5$) y que su quinta derivada no cambie de signo en el intervalo. Con datos reales de lluvia eso no se cumple del todo, ya que la precipitación cae por ráfagas irregulares y no como una curva lisa, haciendo que las derivadas de orden alto cambien de signo de un tramo a otro.

---

## Pregunta 2: ¿Cuándo y cuánto fue el peak de la crecida? (Vandermonde y Lagrange)

### 2.1 Sistema de Vandermonde de $4 \times 4$

Para encontrar el polinomio cúbico de la forma $P_3(t) = a_3t^3 + a_2t^2 + a_1t + a_0$ que pasa por los días $S = \{0, 1, 2, 3\}$ (del 22 al 25 de junio), tomamos los caudales de la Tabla 2:
* $t = 0\text{ días} \rightarrow Q(0) = 1.072,9900\text{ m}^3/\text{s}$
* $t = 1\text{ día} \rightarrow Q(1) = 3.442,5000\text{ m}^3/\text{s}$
* $t = 2\text{ días} \rightarrow Q(2) = 5.481,7700\text{ m}^3/\text{s}$
* $t = 3\text{ días} \rightarrow Q(3) = 5.210,9500\text{ m}^3/\text{s}$

Al evaluar cada nodo en el polinomio, planteamos el sistema matricial $AX = B$:

$$\begin{pmatrix} 0^3 & 0^2 & 0 & 1 \\ 1^3 & 1^2 & 1 & 1 \\ 2^3 & 2^2 & 2 & 1 \\ 3^3 & 3^2 & 3 & 1 \end{pmatrix} \begin{pmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{pmatrix} = \begin{pmatrix} 1.072,9900 \\ 3.442,5000 \\ 5.481,7700 \\ 5.210,9500 \end{pmatrix} \implies \begin{pmatrix} 0 & 0 & 0 & 1 \\ 1 & 1 & 1 & 1 \\ 8 & 4 & 2 & 1 \\ 27 & 9 & 3 & 1 \end{pmatrix} \begin{pmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{pmatrix} = \begin{pmatrix} 1.072,9900 \\ 3.442,5000 \\ 5.481,7700 \\ 5.210,9500 \end{pmatrix}$$

Resolviendo el sistema mediante eliminación gaussiana en `p2_vandermonde_lagrange.py`, obtenemos los coeficientes:
* $a_3 = -329,9750$
* $a_2 = 824,8050$
* $a_1 = 1.874,6800$
* $a_0 = 1.072,9900$

Por lo tanto, el polinomio interpolante es:
$$P_3(t) = -329,9750t^3 + 824,8050t^2 + 1.874,6800t + 1.072,9900\text{ m}^3/\text{s}$$

Este polinomio modela de forma continua cómo fue subiendo y bajando el caudal del río Maule entre el 22 y el 25 de junio a partir de los promedios diarios.

### 2.2 Polinomio en forma de Lagrange y verificación en $t = 2,5\text{ días}$

La fórmula de interpolación de Lagrange para 4 nodos es $L_3(t) = \sum_{i=0}^{3} Q(t_i) L_i(t)$, donde cada polinomio base es $L_i(t) = \prod_{j \neq i} \frac{t - t_j}{t_i - t_j}$:

$$L_3(t) = 1.072,9900 \frac{(t-1)(t-2)(t-3)}{(0-1)(0-2)(0-3)} + 3.442,5000 \frac{t(t-2)(t-3)}{(1-0)(1-2)(1-3)} + 5.481,7700 \frac{t(t-1)(t-3)}{(2-0)(2-1)(2-3)} + 5.210,9500 \frac{t(t-1)(t-2)}{(3-0)(3-1)(3-2)}$$

Simplificando los denominadores:

$$L_3(t) = -\frac{1.072,9900}{6}(t-1)(t-2)(t-3) + \frac{3.442,5000}{2}t(t-2)(t-3) - \frac{5.481,7700}{2}t(t-1)(t-3) + \frac{5.210,9500}{6}t(t-1)(t-2)$$

Ahora evaluamos ambas expresiones en $t = 2,5\text{ días}$ (mediodía del 24 de junio):

1. **Con Lagrange:**
   $$L_3(2,5) = 1.072,9900(0,0625) + 3.442,5000(-0,3125) + 5.481,7700(0,9375) + 5.210,9500(0,3125) = 5.758,8619\text{ m}^3/\text{s}$$

2. **Con Vandermonde:**
   $$P_3(2,5) = -329,9750(2,5)^3 + 824,8050(2,5)^2 + 1.874,6800(2,5) + 1.072,9900 = 5.758,8619\text{ m}^3/\text{s}$$

Ambas formas entregan exactamente el mismo caudal de $5.758,8619\text{ m}^3/\text{s}$ en $t = 2,5\text{ días}$ (diferencia de $0,0000\text{ m}^3/\text{s}$), confirmando la unicidad del polinomio interpolante.

### 2.3 Cálculo del peak de la crecida ($P_3'(t) = 0$)

Derivamos $P_3(t)$ e igualamos a cero:

$$P_3'(t) = 3(-329,9750)t^2 + 2(824,8050)t + 1.874,6800 = 0$$
$$-989,9250t^2 + 1.649,6100t + 1.874,6800 = 0$$

Aplicando la fórmula general $t = \frac{-B \pm \sqrt{B^2 - 4AC}}{2A}$ con $A = -989,9250$, $B = 1.649,6100$ y $C = 1.874,6800$:

$$t = \frac{-1.649,6100 \pm \sqrt{(1.649,6100)^2 - 4(-989,9250)(1.874,6800)}}{2(-989,9250)} = \frac{-1.649,6100 \pm 3.185,0256}{-1.979,8500}$$

Esto entrega dos raíces:
* $t_1 = -0,7755\text{ días}$
* $t_2 = 2,4419\text{ días}$

**Elección de la raíz:** Elegimos $t^* = 2,4419\text{ días}$ porque es la única que cae dentro del intervalo del temporal $[0, 3]\text{ días}$ (la raíz $t_1 = -0,7755\text{ días}$ corresponde al 21 de junio, antes de la crecida, y representa un mínimo local de la curva cúbica sin sentido físico para este evento).

Evaluamos el polinomio en $t^* = 2,4419\text{ días}$ para obtener el caudal máximo:
$$P_3(2,4419) = -329,9750(2,4419)^3 + 824,8050(2,4419)^2 + 1.874,6800(2,4419) + 1.072,9900 = 5.764,2980\text{ m}^3/\text{s}$$

Para convertir $t^* = 2,4419\text{ días}$ a fecha y hora (sabiendo que $t = 0$ es el 22 de junio a las 00:00 hrs):
* Parte entera: $2\text{ días} \rightarrow$ **24 de junio**.
* Parte decimal: $0,4419 \times 24\text{ h} = 10,6061\text{ h} \rightarrow 10\text{ horas}$ y $0,6061 \times 60 \approx 36\text{ minutos}$.

**Resultado:** El peak ocurrió aproximadamente el **24 de junio a las 10:36 hrs**, alcanzando un caudal máximo estimado de **$5.764,2980\text{ m}^3/\text{s}$**.

El peak instantáneo estimado supera en $282,5280\text{ m}^3/\text{s}$ al promedio diario registrado el 24 de junio ($5.481,7700\text{ m}^3/\text{s}$), mostrando la magnitud real de la crecida durante la mañana de ese día.

### 2.4 Comparación con polinomio de grado 2 en $S = \{1, 2, 3\}$

Usando solo los nodos $t = 1, 2, 3$, planteamos el sistema de $3 \times 3$ para $P_2(t) = b_2t^2 + b_1t + b_0$:

$$\begin{pmatrix} 1 & 1 & 1 \\ 4 & 2 & 1 \\ 9 & 3 & 1 \end{pmatrix} \begin{pmatrix} b_2 \\ b_1 \\ b_0 \end{pmatrix} = \begin{pmatrix} 3.442,5000 \\ 5.481,7700 \\ 5.210,9500 \end{pmatrix} \implies P_2(t) = -1.155,0450t^2 + 5.504,4050t - 906,8600\text{ m}^3/\text{s}$$

Derivamos e igualamos a cero para hallar el vértice de la parábola:
$$P_2'(t) = 2(-1.155,0450)t + 5.504,4050 = 0 \implies t^*_2 = \frac{5.504,4050}{2.310,0900} = 2,3828\text{ días}$$

Convirtiendo a fecha y hora ($0,3828 \times 24 = 9,1864\text{ h}$), el peak cuadrático ocurre el **24 de junio a las 09:11 hrs**, con un caudal máximo de:
$$P_2(2,3828) = -1.155,0450(2,3828)^2 + 5.504,4050(2,3828) - 906,8600 = 5.650,9959\text{ m}^3/\text{s}$$

| Modelo | Nodos usados | Instante del peak ($t^*$) | Fecha y hora aprox. | Caudal máximo ($\text{m}^3/\text{s}$) | Tipo de cálculo |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Grado 3 ($P_3$)** | $\{0, 1, 2, 3\}$ | $2,4419\text{ días}$ | 24 jun, 10:36 hrs | $5.764,2980\text{ m}^3/\text{s}$ | Interpolación |
| **Grado 2 ($P_2$)** | $\{1, 2, 3\}$ | $2,3828\text{ días}$ | 24 jun, 09:11 hrs | $5.650,9959\text{ m}^3/\text{s}$ | Interpolación |

Ambos cálculos son **interpolaciones**, ya que los dos tiempos máximos ($2,4419\text{ días}$ y $2,3828\text{ días}$) caen dentro de los rangos de datos utilizados ($[0, 3]$ y $[1, 3]$, respectivamente). El polinomio cúbico estima un peak $113,3021\text{ m}^3/\text{s}$ mayor y cerca de 1 hora y 25 minutos más tarde que el cuadrático, porque incorpora la brusca subida desde el 22 de junio ($t=0$).

---

## Pregunta 3: Tasas de variación (Diferenciación numérica)

### 3.1 Intensidad de la lluvia $P'(t)$ con $h = 3\text{ h}$

Para calcular la intensidad de la lluvia $i(t) = P'(t)$, utilizamos la fórmula de diferencia finita centrada de 3 puntos:

$$P'(t) \approx \frac{P(t + h) - P(t - h)}{2h}$$

Con paso $h = 3\text{ h}$ ($2h = 6\text{ h}$) y los datos acumulados de la Tabla 1, reemplazamos en cada instante solicitado:

* **Para $t = 6\text{ h}$:** $P'(6) \approx \frac{P(9) - P(3)}{2(3)} = \frac{23,6000 - 1,4000}{6} = \frac{22,2000}{6} = 3,7000\text{ mm/h}$
* **Para $t = 18\text{ h}$:** $P'(18) \approx \frac{P(21) - P(15)}{2(3)} = \frac{53,0000 - 36,7000}{6} = \frac{16,3000}{6} = 2,7167\text{ mm/h}$
* **Para $t = 30\text{ h}$:** $P'(30) \approx \frac{P(33) - P(27)}{2(3)} = \frac{70,7000 - 55,8000}{6} = \frac{14,9000}{6} = 2,4833\text{ mm/h}$
* **Para $t = 54\text{ h}$:** $P'(54) \approx \frac{P(57) - P(51)}{2(3)} = \frac{102,2000 - 90,6000}{6} = \frac{11,6000}{6} = 1,9333\text{ mm/h}$
* **Para $t = 78\text{ h}$:** $P'(78) \approx \frac{P(81) - P(75)}{2(3)} = \frac{149,7000 - 122,7000}{6} = \frac{27,0000}{6} = 4,5000\text{ mm/h}$

| $t$ [h] | 6 | 18 | 30 | 54 | 78 |
| :-: | :-: | :-: | :-: | :-: | :-: |
| $P'(t)$ [$\text{mm/h}$] | 3,7000 | 2,7167 | 2,4833 | 1,9333 | 4,5000 |

**Resultado:** La lluvia fue más intensa en **$t = 78\text{ h}$** (25 de junio a las 06:00 hrs), alcanzando **$4,5000\text{ mm/h}$**.

Aunque el sistema frontal duró cuatro días con lluvias constantes, el pulso más fuerte sobre Talca ocurrió durante la madrugada del 25 de junio.

### 3.2 Comparación de $P'(78)$ usando $h = 1\text{ h}$ vs $h = 3\text{ h}$

Con los datos horarios adicionales $P(77) = 141,5000\text{ mm}$ y $P(79) = 148,7000\text{ mm}$, aplicamos la fórmula centrada con paso $h = 1\text{ h}$:

$$P'(78) \approx \frac{P(79) - P(77)}{2(1)} = \frac{148,7000 - 141,5000}{2} = \frac{7,2000}{2} = 3,6000\text{ mm/h}$$

Al comparar ambos resultados en $t = 78\text{ h}$:
* Con $h = 3\text{ h}$: $4,5000\text{ mm/h}$
* Con $h = 1\text{ h}$: $3,6000\text{ mm/h}$
* Diferencia absoluta: $|4,5000 - 3,6000| = 0,9000\text{ mm/h}$

El valor con **$h = 1\text{ h}$ ($3,6000\text{ mm/h}$)** representa mejor la intensidad a las 06:00 del 25 de junio, primero porque el error de truncamiento de la fórmula centrada es de orden $O(h^2)$ (al reducir $h$ a un tercio, el error teórico baja 9 veces), y segundo porque entre $t = 75\text{ h}$ y $t = 77\text{ h}$ cayó un chaparrón muy brusco ($18,8000\text{ mm}$ en 2 horas) que infla el promedio de 6 horas usado por $h = 3\text{ h}$.

### 3.3 Caudal de lluvia sobre la comuna de Talca

Tomamos la mayor intensidad del inciso 1 ($4,5000\text{ mm/h}$), la pasamos a metros por hora ($1\text{ mm} = 0,001\text{ m}$) y la multiplicamos por la superficie de Talca ($232\text{ km}^2 = 232.000.000\text{ m}^2$):

$$\text{Caudal de lluvia} = 4,5000\frac{\text{mm}}{\text{h}} \times 0,001\frac{\text{m}}{\text{mm}} \times 232.000.000\text{ m}^2 = 1.044.000,0000\text{ m}^3/\text{h}$$

**Resultado:** Caían **$1.044.000,0000\text{ m}^3/\text{h}$** de agua sobre la comuna de Talca (equivalente a $290,0000\text{ m}^3/\text{s}$).

En el momento más intenso del temporal caía sobre toda la superficie de Talca más de un millón de metros cúbicos de agua cada hora, lo que explica la rápida saturación del suelo y el aumento de los caudales.

### 3.4 Tasa de variación del caudal $Q'(t)$ del río Maule ($h = 1\text{ día}$)

Aplicamos la fórmula central $Q'(t) \approx \frac{Q(t+1) - Q(t-1)}{2(1)}$ con los datos de la Tabla 2 para los días $t \in \{1, 2, 3, 4, 5, 6, 7\}$:

* **$t = 1$ (23 jun):** $Q'(1) \approx \frac{5.481,7700 - 1.072,9900}{2} = 2.204,3900\text{ (m}^3/\text{s})/\text{día}$
* **$t = 2$ (24 jun):** $Q'(2) \approx \frac{5.210,9500 - 3.442,5000}{2} = 884,2250\text{ (m}^3/\text{s})/\text{día}$
* **$t = 3$ (25 jun):** $Q'(3) \approx \frac{3.530,8300 - 5.481,7700}{2} = -975,4700\text{ (m}^3/\text{s})/\text{día}$
* **$t = 4$ (26 jun):** $Q'(4) \approx \frac{2.414,4600 - 5.210,9500}{2} = -1.398,2450\text{ (m}^3/\text{s})/\text{día}$
* **$t = 5$ (27 jun):** $Q'(5) \approx \frac{1.980,5300 - 3.530,8300}{2} = -775,1500\text{ (m}^3/\text{s})/\text{día}$
* **$t = 6$ (28 jun):** $Q'(6) \approx \frac{1.658,5900 - 2.414,4600}{2} = -377,9350\text{ (m}^3/\text{s})/\text{día}$
* **$t = 7$ (29 jun):** $Q'(7) \approx \frac{1.457,8100 - 1.980,5300}{2} = -261,3600\text{ (m}^3/\text{s})/\text{día}$

| $t$ [días] | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| $Q'(t)$ [$(\text{m}^3/\text{s})/\text{día}$] | 2.204,3900 | 884,2250 | -975,4700 | -1.398,2450 | -775,1500 | -377,9350 | -261,3600 |

**Análisis y relación con la Pregunta 2:**
* **Día en que subió más rápido:** El **23 de junio ($t = 1$)**, con una tasa de $+2.204,3900\text{ (m}^3/\text{s})/\text{día}$.
* **Día en que bajó más rápido:** El **26 de junio ($t = 4$)**, con una tasa de $-1.398,2450\text{ (m}^3/\text{s})/\text{día}$.
* **Cambio de signo:** $Q'(t)$ cambia de positivo a negativo entre **$t = 2$ (24 de junio)** y **$t = 3$ (25 de junio)**.

Como la derivada $Q'(t)$ pasa de positiva (caudal en aumento) a negativa (caudal en descenso) entre los días $2$ y $3$, necesariamente existe un punto entre ambos días donde $Q'(t) = 0$, lo que confirma matemáticamente que el peak de la crecida ocurrió dentro de ese intervalo, coincidiendo con el $t^* = 2,4419\text{ días}$ (24 de junio a las 10:36 hrs) obtenido en la Pregunta 2.

---

## Pregunta 4: ¿Cuántos metros cúbicos evacuó el Maule? (Integración de Newton-Cotes)

Para los 12 días comprendidos entre el 22 de junio ($t = 0$) y el 4 de julio ($t = 12$), se usa un paso $h = 1\text{ día} = 86.400\text{ s}$ y se dividen los resultados en $\text{m}^3$ por $10^6$ para expresarlos en millones de metros cúbicos ($\text{Mm}^3$).

### 4.1 Regla del Trapecio compuesta (12 tramos)

Fórmula aplicada por tramo $[t_i, t_{i+1}]$ y sumada en los 12 tramos:
$$V_T = \sum_{i=0}^{11} \frac{h}{2}\left[Q(t_i) + Q(t_{i+1})\right] = \frac{h}{2}\left[Q(0) + 2\sum_{i=1}^{11} Q(i) + Q(12)\right]$$

Reemplazo:
$$V_T = \frac{86.400}{2}\left[1.072,99 + 2(3.442,50 + 5.481,77 + \dots + 1.533,62) + 1.488,36\right] = 2.652.254.928,0000\text{ m}^3$$

**Resultado:** $V_T = 2.652,2549\text{ Mm}^3$.

Con aproximación lineal por tramos se estima que el Maule evacuó unos $2.652,2549\text{ Mm}^3$ en 12 días, aunque este método tiende a subestimar ligeramente la crecida al cortar la curvatura del peak con rectas.

### 4.2 Regla de Simpson $1/3$ compuesta (6 bloques)

Fórmula aplicada en 6 bloques de 2 tramos ($[0,2], [2,4], \dots, [10,12]$):
$$V_{S1/3} = \sum_{k=0}^{5} \frac{h}{3}\left[Q(2k) + 4Q(2k+1) + Q(2k+2)\right]$$

Reemplazo:
$$V_{S1/3} = \frac{86.400}{3}\left[(1.072,99 + 4(3.442,50) + 5.481,77) + \dots + (1.376,21 + 4(1.533,62) + 1.488,36)\right] = 2.666.129.184,0000\text{ m}^3$$

**Resultado:** $V_{S1/3} = 2.666,1292\text{ Mm}^3$.

Al ajustar parábolas por bloques de dos días, se captura mejor la concavidad de la crecida y el volumen sube cerca de $13,87\text{ Mm}^3$ respecto al trapecio.

### 4.3 Regla de Simpson $3/8$ compuesta (4 bloques)

Fórmula aplicada en 4 bloques de 3 tramos ($[0,3], [3,6], [6,9], [9,12]$):
$$V_{S3/8} = \sum_{k=0}^{3} \frac{3h}{8}\left[Q(3k) + 3Q(3k+1) + 3Q(3k+2) + Q(3k+3)\right]$$

Reemplazo:
$$V_{S3/8} = \frac{3(86.400)}{8}\left[(1.072,99 + 3(3.442,50) + 3(5.481,77) + 5.210,95) + \dots + (1.329,45 + 3(1.376,21) + 3(1.533,62) + 1.488,36)\right] = 2.666.214.792,0000\text{ m}^3$$

**Resultado:** $V_{S3/8} = 2.666,2148\text{ Mm}^3$.

El resultado con polinomios cúbicos por tramos coincide prácticamente con Simpson $1/3$ (difieren en menos de $0,09\text{ Mm}^3$), ya que ambas reglas tienen orden de error $O(h^4)$.

### 4.4 Fórmula cerrada de Newton-Cotes $n = 4$ (3 bloques)

Fórmula de Boole aplicada en 3 bloques de 4 tramos ($[0,4], [4,8], [8,12]$):
$$V_{NC4} = \sum_{k=0}^{2} \frac{2h}{45}\left[7Q(4k) + 32Q(4k+1) + 12Q(4k+2) + 32Q(4k+3) + 7Q(4k+4)\right]$$

Reemplazo:
$$V_{NC4} = \frac{2(86.400)}{45}\left[(7(1.072,99) + 32(3.442,50) + 12(5.481,77) + 32(5.210,95) + 7(3.530,83)) + \dots + (7(1.457,81) + \dots + 7(1.488,36))\right] = 2.659.963.276,8000\text{ m}^3$$

**Resultado:** $V_{NC4} = 2.659,9633\text{ Mm}^3$.

El ajuste de grado 4 entrega un valor intermedio entre el trapecio y las reglas de Simpson, ya que en el primer bloque $[0,4]$ el polinomio de cuarto grado oscila un poco más ante el salto brusco del caudal.

**Tabla resumen de volúmenes integrados:**

| Método | Bloques | Orden del error | Volumen [$\text{m}^3$] | Volumen [$\text{Mm}^3$] |
| :--- | :--- | :---: | :---: | :---: |
| Trapecio | 12 tramos ($n=1$) | $O(h^2)$ | $2.652.254.928,0000$ | $2.652,2549$ |
| Simpson $1/3$ | 6 bloques ($n=2$) | $O(h^4)$ | $2.666.129.184,0000$ | $2.666,1292$ |
| Simpson $3/8$ | 4 bloques ($n=3$) | $O(h^4)$ | $2.666.214.792,0000$ | $2.666,2148$ |
| Newton-Cotes $n=4$ | 3 bloques ($n=4$) | $O(h^6)$ | $2.659.963.276,8000$ | $2.659,9633$ |

### 4.5 Exceso de volumen respecto al caudal base y comparación con embalse Colbún

Fórmulas:
$$V_{\text{base}} = Q_{\text{base}} \cdot \Delta t, \qquad V_{\text{exceso}} = V_{S1/3} - V_{\text{base}}, \qquad \%_{\text{Colbún}} = \frac{V_{\text{exceso}}}{V_{\text{Colbún}}} \times 100\%$$

Reemplazo:
$$V_{\text{base}} = 268,15\text{ m}^3/\text{s} \times (12 \times 86.400\text{ s}) = 278.017.920,0000\text{ m}^3 = 278,0179\text{ Mm}^3$$
$$V_{\text{exceso}} = 2.666,1292 - 278,0179 = 2.388,1113\text{ Mm}^3$$
$$\%_{\text{Colbún}} = \frac{2.388,1113}{1.544,0000} \times 100\% = 154,6704\%$$

**Resultados:** El volumen exceso provocado por el temporal fue de $2.388,1113\text{ Mm}^3$, lo que equivale al $154,6704\%$ de la capacidad total del embalse Colbún.

Solo el agua adicional arrastrada por el sistema frontal en 12 días habría llenado más de una vez y media el embalse Colbún completo, explicando la magnitud de las crecidas e inundaciones registradas aguas abajo.

---

## Pregunta 5: Metros cúbicos llovidos sobre Talca y análisis crítico

### 5.1 Volumen total de agua caída sobre la comuna de Talca

Para calcular cuánta agua cayó en total durante los 4 días, tomamos la lluvia acumulada al final del registro ($P(96) = 155,8000\text{ mm}$), la pasamos a metros ($1\text{ mm} = 0,001\text{ m}$) y la multiplicamos por la superficie de Talca ($232\text{ km}^2 = 232.000.000\text{ m}^2$):

$$V_{\text{total}} = P(96) \times 0,001\frac{\text{m}}{\text{mm}} \times A_{\text{Talca}}$$

Reemplazando:
$$V_{\text{total}} = 155,8000 \times 0,001\text{ m} \times 232.000.000\text{ m}^2 = 36.145.600,0000\text{ m}^3$$

Dividiendo por la capacidad de una piscina olímpica ($2.500\text{ m}^3$):
$$N_{\text{piscinas}} = \frac{36.145.600,0000\text{ m}^3}{2.500\text{ m}^3} = 14.458,2400\text{ piscinas olímpicas}$$

**Resultados:** Cayeron **$36.145.600,0000\text{ m}^3$** de agua sobre Talca en los 4 días, lo que equivale a **$14.458,2400$ piscinas olímpicas**.

Aunque $155,8\text{ mm}$ puede sonar como una altura pequeña vista en una regla, al repartirse sobre los $232\text{ km}^2$ de la comuna representa más de 36 millones de metros cúbicos de agua.

### 5.2 Precipitación diaria del 23 y 24 de junio (estimado vs. real)

Como $P(t)$ es lluvia acumulada desde $t = 0$, la lluvia caída en cada jornada se obtiene restando el acumulado al inicio y al final del día ($P(24) = 54,6000\text{ mm}$ y $P(72) = 114,8000\text{ mm}$):

* **Con $P(48) = 82,9100\text{ mm}$ (estimado en P1):**
  * **23 de junio:** $P(48) - P(24) = 82,9100 - 54,6000 = 28,3100\text{ mm}$
  * **24 de junio:** $P(72) - P(48) = 114,8000 - 82,9100 = 31,8900\text{ mm}$

* **Con $P(48) = 82,4000\text{ mm}$ (dato real):**
  * **23 de junio:** $P(48) - P(24) = 82,4000 - 54,6000 = 27,8000\text{ mm}$
  * **24 de junio:** $P(72) - P(48) = 114,8000 - 82,4000 = 32,4000\text{ mm}$

* **Cambio por día ($\text{Estimado} - \text{Real}$):**
  * **23 de junio:** $28,3100 - 27,8000 = +0,5100\text{ mm}$ (la estimación sobreestimó ese día en $0,5100\text{ mm}$).
  * **24 de junio:** $31,8900 - 32,4000 = -0,5100\text{ mm}$ (la estimación subestimó ese día en $0,5100\text{ mm}$).

Como $P(48)$ es el punto frontera entre ambos días, el error de $0,5100\text{ mm}$ se traslada con signos opuestos de un día al otro, sin afectar el acumulado total de los dos días ($60,2000\text{ mm}$ en ambos casos).

### 5.3 Relación con el Teorema Fundamental del Cálculo (Preguntas 3 y 4)

En la Pregunta 3 definimos la intensidad de la lluvia como la derivada de la lluvia acumulada, es decir, $i(t) = P'(t)$. Por el Teorema Fundamental del Cálculo, al integrar la tasa de cambio entre $t = 0$ y $t = 96\text{ h}$ recuperamos exactamente la acumulación neta en ese intervalo:

$$\int_{0}^{96} i(t)\,dt = \int_{0}^{96} P'(t)\,dt = P(96) - P(0) = 155,8000 - 0,0000 = 155,8000\text{ mm}$$

Esto muestra que la diferenciación numérica de la **Pregunta 3** (pasar de acumulado $P(t)$ a tasa $P'(t)$) y la integración numérica de la **Pregunta 4** (pasar de tasa de flujo $Q(t)$ en $\text{m}^3/\text{s}$ a volumen acumulado $V$ en $\text{m}^3$) son operaciones inversas entre sí.

### 5.4 Confiabilidad de los volúmenes de la Pregunta 4

Los resultados más confiables son los obtenidos con **Simpson $1/3$ ($2.666,1292\text{ Mm}^3$)** y **Simpson $3/8$ ($2.666,2148\text{ Mm}^3$)**. Aunque la regla de Newton-Cotes $n = 4$ tiene un orden de error teórico más alto ($O(h^6)$ frente a $O(h^4)$), los datos de la Tabla 2 son promedios diarios discretos de un evento con saltos bruscos y no mediciones instantáneas de una función suave $C^6$, lo que hace que el polinomio de grado 4 oscile más en el tramo inicial $[0,4]$, mientras que los ajustes parabólicos y cúbicos de Simpson resultan más estables.

---

## Prompts utilizados

| $N^{\circ}$ | Pregunta e inciso | Herramienta y modelo | Prompt (textual) | Qué usó de la respuesta | Cómo lo verificó |
| :-: | :-: | :-: | :-: | :-: | :-: |
| 1 | P1, P2, P3, P4, P5 (Carga de datos) | Gemini (Google) | "Necesito funciones en Python usando únicamente las librerías estándar `csv` y `pathlib` para leer los archivos `data/lluvia_talca.csv` y `data/caudal_maule.csv` y guardar los datos en diccionarios (`t: valor`), omitiendo las filas donde el dato de lluvia esté vacío (como en $t = 48\text{ h}$)." | Las funciones `cargar_lluvia` y `cargar_caudal` para leer los archivos CSV y cargar los diccionarios de trabajo en los 5 scripts. | Imprimiendo en consola la variable `datos` / `lluvia` y comprobando que se cargaran los 32 registros válidos de lluvia (saltando $t = 48$) y los 31 de caudal. |
| 2 | P1, P2, P3, P4, P5 (Salida en consola y CSV) | Gemini (Google) | "A partir de las variables y resultados ya calculados en mis scripts (`p1_newton.py` a `p5_volumenes.py`), genera las funciones para exportar las tablas resumen a archivos `.csv` dentro de la carpeta `results/` y los bloques de `print()` formateados a 4 decimales con sus unidades respectivas." | Las funciones `imprimir_tabla`, `guardar_tabla_csv`, `guardar_resultados_csv` y los `print()` formateados con los datos ya calculados en cada script. | Ejecutando cada script en terminal y verificando en pantalla y en los archivos CSV de `results/` que los valores mostrados coincidieran con los cálculos hechos a mano y en calculadora. |
| 3 | P1, P2, P3, P4, P5 (Redacción de fórmulas en `informe.md`) | Gemini (Google) | "Con los valores numéricos ya calculados por los códigos, redacta en formato Markdown y sintaxis LaTeX las fórmulas utilizadas, el reemplazo paso a paso de los valores y las tablas solicitadas para cada inciso de `informe.md`." | La estructura en Markdown y el código LaTeX de las fórmulas, reemplazos numéricos y tablas de resultados del informe. | Comprobando que cada número reemplazado coincidiera con las tablas y salidas de los códigos; además se detectó y corrigió un error de sintaxis LaTeX en las matrices de P2.1 y P2.4 donde un salto de línea con `=` rompía la visualización en Markdown. |