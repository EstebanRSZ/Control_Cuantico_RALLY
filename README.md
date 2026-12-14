# Control cuántico óptimo con RALLY y GRAPE

Proyecto 4 de Computación Cuántica, Ingeniería Física, Universidad Nacional de Colombia, sede Medellín. Se sintetiza Hadamard para un qubit con $H(t)=5Z+u(t)X$, $\hbar=1$ y $|u|\le2$. Se implementan RALLY-T, RALLY-A y GRAPE con gradientes exactos, más una variante RALLY-T con tiempo total fijo. Las definiciones de RALLY y el modelo de la esfera de Bloch provienen de [Dall’Ara et al., arXiv:2603.08948v2](https://arxiv.org/html/2603.08948v2).

## Instalación desde cero

Instala Python 3.12 y Git. Si ya tienes este repositorio, abre una terminal en su raíz. Para obtenerlo desde GitHub, usa la URL de tu repositorio o del fork con acceso.

```sh
git clone https://github.com/EstebanRSZ/Control_Cuantico_RALLY.git
cd Control_Cuantico_RALLY
```

**Linux**

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pytest -q
.venv/bin/python -m rally_control --profile quick
.venv/bin/python -m rally_control --profile full
.venv/bin/python -m jupyterlab control_cuantico_rally.ipynb
```

En distribuciones Debian o Ubuntu, instala `python3.12-venv` desde el gestor de paquetes si falta el módulo `venv`.

**Windows (PowerShell)**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m rally_control --profile quick
.\.venv\Scripts\python.exe -m rally_control --profile full
.\.venv\Scripts\python.exe -m jupyterlab control_cuantico_rally.ipynb
```

En JupyterLab selecciona el kernel de Python del entorno y ejecuta todas las celdas. El [cuaderno](control_cuantico_rally.ipynb) usa el perfil rápido por defecto y genera sus propias salidas en `results/notebook/`. Cambia `profile` a `"full"` en la primera celda de código para repetir el estudio completo. Las simulaciones son locales.

## Configuraciones y comandos

| Perfil | Semillas de síntesis | Semillas por configuración del barrido |
| --- | --- | --- |
| [Rápido](configs/quick.toml) | 42–43 | 42–43 |
| [Completo](configs/full.toml) | 42–46 | 42–61 |

Los perfiles conservan la misma geometría y tolerancias. La versión rápida reduce el número de semillas y de muestras de Bloch y robustez. Los resultados del comando se escriben en `results/<perfil>/`. Para ejecutar una etapa o crear una salida independiente, puedes añadir `--stage` y `--output`.

```sh
python -m rally_control --profile full --stage validation
python -m rally_control --profile full --stage synthesis
python -m rally_control --profile full --stage robustness
python -m rally_control --profile full --output results/reproduccion
```

También se admiten las etapas `bloch` y `sweeps`. `robustness` recupera los pulsos de síntesis del mismo directorio y perfil. Para comparar tiempos entre máquinas registra el equipo y la configuración de hilos de BLAS. La ejecución entregada usó un hilo de OpenBLAS y midió el tiempo de pared de cada optimización.

## Archivos y datos

| Ruta | Contenido |
| --- | --- |
| [rally_control/](rally_control/) | Física, gradientes, optimización, experimentos, gráficas y CLI |
| [tests/](tests/) | Pytest para el modelo, los gradientes, las restricciones y el protocolo |
| [results/full/](results/full/) | Datos completos, gráficos PNG a 320 dpi y PDF vectoriales |
| [control_cuantico_rally.ipynb](control_cuantico_rally.ipynb) | Cuaderno con teoría y ejecución de los experimentos |
| [STUDY_GUIDE.md](STUDY_GUIDE.md) | Guía desde cero, ejemplos y preguntas de sustentación |
| [docs/](docs/) | [Teoría](docs/theory.md), [arquitectura y decisiones](docs/implementation_plan.md), [análisis](docs/results_analysis.md), [comparación con el artículo](docs/paper_comparison.md) y [guía oral](docs/presentation_guide.md) |

Los CSV de `synthesis/` y `sweeps/` se conectan por `run_id`. `runs.csv` guarda el resultado de cada corrida. `history.csv` guarda todas las evaluaciones conjuntas y el mejor valor factible hasta cada evaluación. `pulses.csv` guarda amplitudes y duraciones iniciales y finales en orden cronológico. `parameters.csv` guarda las variables del optimizador y `matrices.csv` las entradas complejas originales y alineadas con el objetivo. `summary.csv` contiene medianas, cuartiles, IQR y éxitos. `optimizer_failures.csv` conserva las salidas con señal de falla de SciPy. `comparisons.csv` asocia cada GRAPE de referencia con el presupuesto por el que se lo compara. Para RALLY-T fijo con una capa existe un único punto factible, con cero grados de libertad.

`objective_evaluations` y `gradient_evaluations` son los contadores devueltos por SciPy. `joint_evaluations` cuenta las llamadas efectivas a la función que calcula ambos. SLSQP puede pedir un valor del objetivo sin consumir el gradiente calculado en esa llamada. `target_success` exige una solución factible y $J\le10^{-3}$, mientras que `optimizer_success` refleja la salida del algoritmo. El CSV conserva el valor crudo de $1-F$, incluidos los negativos diminutos de redondeo. El piso positivo se aplica al graficar en escala logarítmica.

Los datos de los otros experimentos están en [validation](results/full/validation/checks.csv), [bloch](results/full/bloch/) y [robustness](results/full/robustness/sensitivity.csv). Los parámetros y las versiones usadas para los datos entregados constan en [metadata.json](results/full/metadata.json).
