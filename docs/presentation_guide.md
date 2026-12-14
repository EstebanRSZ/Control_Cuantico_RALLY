# Guía para la sustentación oral

La guía de proyectos plantea diez minutos de exposición y cinco minutos de preguntas. La secuencia siguiente adapta ese tiempo a un problema, dos comparaciones y sus límites. [Guía del curso](../references/guia_proyectos.pdf).

| Minuto | Contenido | Evidencia para mostrar |
| --- | --- | --- |
| 0:00–1:00 | Enunciar el objetivo de síntesis de Hadamard y la señal limitada de un qubit. | $H=5Z+uX$, $G=(X+Z)/\sqrt2$, ec. (6). |
| 1:00–2:30 | Explicar propagación cronológica, fidelidad de operadores y fase. Derivar el máximo de un solo pulso. | $U_M\cdots U_1$ y $49/58$. |
| 2:30–4:00 | Contrastar las variables físicas de los métodos y mostrar dónde entra el gradiente. | Pulsos de la semilla 42 y la tabla de variables. |
| 4:00–5:30 | Mostrar síntesis y diferencia entre tiempo físico y tiempo de cálculo. | Tabla de resultados, matrices alineadas, curva de convergencia. |
| 5:30–8:00 | Desarrollar el aporte comparando por parámetros y por pulsos. Discutir tres grados, la variante fija y las configuraciones que no alcanzan el objetivo. | Tasa de éxito por parámetros, éxito frente a $N_P$ e infidelidad a igualdad de pulsos. |
| 8:00–9:00 | Presentar el alcance geométrico de la figura de Bloch. | Tres esferas con semilla 42 y el mismo barrido temporal. |
| 9:00–10:00 | Distinguir el estudio reducido del artículo y mencionar la extensión de calibración. | Comparación con el artículo y gráfica de robustez. |

## Respuestas que conviene preparar con los datos a la vista

- **¿Cuál fue tu aporte?** Aplicar un estudio controlado por presupuesto al problema reducido. A tres parámetros, RALLY-T libre acertó 9/20 y GRAPE 0/20. Con 15 pulsos, GRAPE acertó 20/20 usando 15 amplitudes libres. El criterio de comparación modifica qué recurso está igualado. [Datos de D](../results/full/sweeps/runs.csv).
- **¿El tiempo libre explica parte de la ventaja?** Al imponer $T=30$ cambian las soluciones accesibles y el problema numérico pasa a SLSQP. En C, el éxito de RALLY-T pasó de 5/5 con tiempo libre a 2/5 para la variante fija. El contraste incluye ambas decisiones. [Datos de C](../results/full/synthesis/runs.csv).
- **¿Las veinte semillas prueban una tendencia universal?** Las fracciones describen las semillas y geometrías evaluadas. En el barrido de pulsos, la tasa de RALLY-A baja de 8/20 a 3/20 al pasar de cinco a diez pulsos por capa. La conclusión se acota a este Hamiltoniano y esta configuración. [Datos de D](../results/full/sweeps/summary.csv).
- **¿Qué significa una parada anómala?** Indica la salida interna del optimizador. En C, las tres paradas anómalas conservadas alcanzaron $J\le10^{-3}$, mientras que algunas paradas normales quedaron lejos del umbral. [Paradas de C](../results/full/synthesis/optimizer_failures.csv).
- **¿El gradiente se aproxima con diferencias finitas?** La optimización usa la derivada analítica. Las diferencias finitas centrales son una comprobación independiente. La derivada local también coincide con Fréchet. [Validación](../results/full/validation/checks.csv).

Para practicar una demostración en el tablero, escribe primero $H^2=\Omega^2I$, deduce $U$ y evalúa $\operatorname{Tr}(G^\dagger U)$. Después explica el paso de un pulso a un producto ordenado y la sustitución de un único factor para obtener el gradiente. [Teoría](theory.md) · [30 preguntas con respuestas](../STUDY_GUIDE.md).
