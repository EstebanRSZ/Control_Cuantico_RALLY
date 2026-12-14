# Arquitectura, fases y decisiones metodológicas

## Arquitectura

`physics.py` concentra las matrices de Pauli, las dos exponenciales, la composición cronológica, los productos acumulados y las métricas. `methods.py` transforma el vector real de cada método en una secuencia y aplica la regla de la cadena al gradiente por pulso. `optimize.py` llama a SciPy y conserva la traza sin filtrar. `validation.py` contrasta los métodos analíticos con la exponencial y su derivada de Fréchet. `experiments.py` arma las corridas, calcula estadísticos y conserva los datos. `plots.py` consume esas tablas. `__main__.py` es la entrada para repetir el estudio y `control_cuantico_rally.ipynb` recorre sus etapas con teoría y figuras.

## Fases verificadas

1. Lectura de la guía académica, capítulos 2–4, ecuaciones (1), (2), (6), apéndice K y repositorio de referencia.
2. Núcleo de un qubit y comparación de las dos exponenciales. Pruebas de normas, hermiticidad, unitariedad, orden y duración cero. Verificación simbólica y numérica del máximo de un pulso.
3. Parametrizaciones, límites e inicializaciones. Gradientes independientes por diferencias centrales de un costo calculado con `expm`. Prueba direccional sobre $\sum_\ell \delta\tau_\ell=0$.
4. Síntesis principal de Hadamard. Validación de cotas, fase, tiempos y contadores de evaluación.
5. Barridos con veinte semillas por configuración y presupuesto. Cálculo de medianas, cuartiles, IQR y éxitos sobre todas las corridas.
6. Reconstrucción visual de Bloch con una capa, y robustez ante error de amplitud después de optimizar. Ejecución de perfiles y de celdas del cuaderno.

## Registro de decisiones

| Decisión | Justificación e implicación |
| --- | --- |
| Usar el propagador analítico en todos los métodos y `expm` como referencia | Facilita un costo comparable por pulso y una comprobación independiente. La derivada de amplitud también se verifica con Fréchet. |
| Reiniciar el RNG por método, configuración y semilla | Cada llamada sortea primero la misma matriz $(N_L,N_P)$ para un bloque dado. Después sortea las variables propias. En GRAPE se consume la matriz base y se descarta para el problema físico. Así un mismo número total de variables de GRAPE en geometrías RALLY distintas puede tener otra inicialización, porque cambia cuántos números se consumen primero. |
| Usar semillas 42–61 en D y sus dos primeras en el modo rápido | Semillas consecutivas predefinidas, incluidas sin selección por desempeño. C mantiene 42–46. Las dos familias de barridos comparten el punto $(6,5)$ y sus semillas. Sus filas reproducidas se leen por separado al comparar los barridos. |
| Fijar la amplitud base de Bloch con semilla 42 | Se toma el prefijo de longitud 1, 2 y 3 de una sola secuencia. Se evalúa otra vez $|0\rangle$ en cada punto de la malla. |
| Comparar GRAPE por grados libres y por pulsos simultáneamente | Para RALLY-T y RALLY-A el primer GRAPE tiene $M=N_L$. Para RALLY-T fijo tiene $M=N_L-1$ cuando es positivo. El segundo GRAPE tiene $M=N_LN_P$. Si coinciden dentro del mismo bloque, se ejecuta una vez y se guardan ambos roles. El barrido con una capa evalúa RALLY-T fijo en su único punto. |
| Aplicar L-BFGS-B salvo en la variante de tiempo fijo | Conserva cotas y gradientes iguales en la comparación principal. SLSQP maneja la igualdad y usa el mismo `maxiter` y `ftol`, con su propio criterio de terminación. `gtol` corresponde solo a L-BFGS-B. El caso fijo sin grados de libertad registra una evaluación y cero iteraciones. |
| Medir éxito físico y retorno del optimizador por separado | Éxito físico significa $J\le10^{-3}$ dentro de restricciones, usando tolerancia de factibilidad de $10^{-8}$. Un punto óptimo local puede quedar lejos del objetivo y una búsqueda de línea puede fallar cerca de precisión máquina. El punto devuelto por SciPy es el resultado final. La menor $J$ factible observada se usa solo para las curvas de convergencia. |
| Medir el tiempo con `perf_counter` | Tiempo de pared para la llamada de optimización y sus evaluaciones, con registro en memoria. La generación de la base, los CSV y las figuras quedan fuera de esa medida. |
| Guardar el valor original $J$ | En escala logarítmica se eleva a $10^{-15}$ únicamente para dibujar. Cuartiles y medianas se calculan en escala lineal antes de esa transformación. |
| Medir robustez sin reajustar | Se usan todas las soluciones nominales de C, incluidas las que quedaron lejos del objetivo. Se conserva el tiempo físico. El sesgo común se simula sin saturar el control para representar exactamente $u_\epsilon=(1+\epsilon)u$. |
| Mostrar pulsos y matrices con la primera semilla de C | Ilustración fijada por el orden del perfil. Los estadísticos y CSV incluyen todas las semillas, por separado del ejemplo mostrado. |

La auditoría final reconstruyó las secuencias desde los CSV mediante la exponencial matricial. Al alternar pulsos largos y cortos, la llamada por lotes a `expm` de la instalación local presentó discrepancias con las llamadas individuales. La ruta de referencia usa una llamada escalar por pulso. Se agregó una comprobación de regresión para duraciones con escalados distintos. La optimización utiliza el propagador de Pauli en forma cerrada.

[Perfiles](../configs/) · [CSV completos](../results/full/) · [Referencia de los autores](https://github.com/marcodallara/RALLY).
