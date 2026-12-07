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

Se nota que después de las 45 horas la lluvia empieza a acumularse mucho más rápido (pasa de 0,4333 a más de 2,03 mm/h), lo que hace que las diferencias de orden mayor cambien de signo.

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