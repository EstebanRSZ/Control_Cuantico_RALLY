# Fundamentación física y matemática

## Qubit y control

La base computacional es $\lvert 0\rangle=(1,0)^\mathsf T$ y $\lvert 1\rangle=(0,1)^\mathsf T$. Un estado puro es $\alpha\lvert0\rangle+\beta\lvert1\rangle$, con $|\alpha|^2+|\beta|^2=1$. Las amplitudes se combinan de forma lineal. Las probabilidades de una medición en esta base son los módulos al cuadrado. El control cuántico óptimo elige una señal física $u(t)$ para que la transformación inducida se acerque a una meta bajo límites de tiempo o de amplitud. En este proyecto el sistema es cerrado, la deriva es $H_0=5Z$ y el campo acopla mediante $H_c=X$. Un tramo de área $u_j\Delta t_j$ también acumula deriva y los dos términos actúan simultáneamente.

$$
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
Y=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad
Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},\quad
H(u)=\begin{pmatrix}5&u\\ u&-5\end{pmatrix}.
$$

Como $H^\dagger=H$ para todo $u$ real, sus autovalores son reales. La ecuación $i\hbar\,\partial_t|\psi\rangle=H|\psi\rangle$ se resuelve por tramos con $|\psi(t+\Delta t)\rangle=U|\psi(t)\rangle$ y $U=\exp(-iH\Delta t)$ en unidades $\hbar=1$. La exponencial está definida por una serie de potencias. La hermiticidad implica $U^\dagger U=I$, de modo que el producto de propagadores conserva normas y productos internos.

## Exponencial exacta y orden temporal

Como $X^2=Z^2=I$ y $XZ+ZX=0$, $H^2=(25+u^2)I=\Omega^2 I$. Las potencias pares de $-iH\Delta t$ suman un coseno y las impares un seno. Con $N=H/\Omega$ y $\theta=\Omega\Delta t$,

$$U(u,\Delta t)=\cos\theta\,I-i\sin\theta\,N.$$

La referencia numérica calcula la exponencial de la matriz compleja con `scipy.linalg.expm`. El pulso de duración cero devuelve $I$. Como $\Omega\ge5$, la solución cerrada se mantiene definida incluso para $u=0$.

Con dos pulsos se obtiene $|\psi_2\rangle=U_2(U_1|\psi_0\rangle)$. Para $M$ pulsos cronológicos, $U_{\rm tot}=U_M\cdots U_1$. En general $[H(u_1),H(u_2)]=10i(u_2-u_1)Y$ y la matriz total depende del orden. Los generadores $iX,iZ$ y su conmutador generan $\mathfrak{su}(2)$. Esa propiedad corresponde al sistema controlable con secuencias generales y tiempo libre. Una familia finita con pulsos ligados y tiempo fijado puede cubrir solo una parte del grupo.

## Fidelidad unitaria y fase global

Para $d=2$ y $G=(X+Z)/\sqrt 2$, definimos $z=\operatorname{Tr}(G^\dagger U_{\rm tot})/d$, $F=|z|^2$ y $J=1-F$ según la ecuación (6). La traza mide el solapamiento entre operadores sobre toda la base. Por Cauchy–Schwarz para el producto de Hilbert–Schmidt, $0\le F\le1$ en aritmética exacta y se alcanza uno para $U=e^{i\phi}G$. El Hamiltoniano es sin traza, así que cada $U$ tiene determinante uno. Hadamard tiene determinante $-1$ y $-iG$ sí está en $SU(2)$.

Multiplicar por $e^{i\phi}$ rota $z$ sin alterar su módulo. La fase que minimiza la distancia de Frobenius se elimina con $U_{\rm al}=e^{-i\arg z}U$. La identidad $\|G-U_{\rm al}\|_F^2=2d(1-|z|)$ conecta la comparación de matrices con la fidelidad. Si $z=0$, todas las fases dan la misma distancia.

## Demostración del límite de un pulso

Se cumple $\operatorname{Tr}G=0$ y $\operatorname{Tr}(G^\dagger H)=\sqrt{2}(5+u)$. Por tanto,

$$F(u,\Delta t)=\frac{(5+u)^2}{2(25+u^2)}\sin^2(\Omega\Delta t).$$

Para todo $u$ se alcanza $\sin^2(\Omega\Delta t)=1$ con $\Delta t=(\pi/2+k\pi)/\Omega$, $k$ entero no negativo. La envolvente tiene derivada

$$
\frac{d}{du}\frac{(5+u)^2}{2(25+u^2)}
=\frac{5(u+5)(5-u)}{(25+u^2)^2}>0\qquad (-2\le u\le2).
$$

El extremo físico es $u=2$, con $\Delta t=\pi/(2\sqrt{29})$ como primer tiempo óptimo. El máximo exacto es $F_{\max}=49/58=0.844827586206\ldots$ y $J_{\min}=9/58$. Este cálculo permite elegir amplitud y duración. Un único pulso con tiempo predeterminado puede quedar por debajo de la cota.

## Parametrizaciones

| Método | Amplitud del pulso $(\ell,p)$ o $j$ | Duración | Grados libres |
| --- | --- | --- | --- |
| RALLY-T | $u_{\ell p}$ sorteada una vez | $\tau_\ell/N_P$ | $N_L$ |
| RALLY-A | $\xi_\ell u_{\ell p}$ con $\xi_\ell\in[0,1]$ | $T/(N_LN_P)$ | $N_L$ |
| GRAPE | $u_j\in[-2,2]$ independiente | $T/M$ | $M$ |
| RALLY-T fijo | $u_{\ell p}$ sorteada una vez | $\tau_\ell/N_P$ con $\sum_\ell\tau_\ell=T$ | $N_L-1$ |

La duración fija impone un hiperplano dentro de las cotas. El caso $N_L=1$ fija $\tau_1=T$ y se evalúa directamente. En $SU(d)$ la dimensión real es $d^2-1$. Para $d=2$ se necesitan tres direcciones locales independientes para cubrir una región abierta con un mapa suave. Tener tres variables ofrece la dimensión potencial. El Jacobiano puede tener rango menor o la imagen puede omitir el objetivo. Un objetivo específico también puede coincidir por azar o construcción con una familia de menor dimensión.

## Derivadas y minimización

Sea $P_j=U_j\cdots U_1$ y $S_j=U_M\cdots U_j$. Para un parámetro que afecte solo un pulso,

$$\partial U_{\rm tot}=S_{j+1}(\partial U_j)P_{j-1},\qquad
\partial J=-2\operatorname{Re}\!\left[z^*\frac{\operatorname{Tr}(G^\dagger\partial U_{\rm tot})}{d}\right].$$

Los extremos vacíos de prefijos y sufijos valen $I$. Calcular y reutilizar esas dos listas evita volver a multiplicar la cadena completa para cada derivada. Con matrices $2\times2$, el tiempo y la memoria por evaluación del objetivo y gradiente son lineales en $M$.

Al derivar respecto a $\Delta t$ se obtiene $\partial_{\Delta t} U=-iHU$. Para la amplitud, $\Omega'=u/\Omega$, $\theta'=\Delta t\,\Omega'$ y $N'=(X-N\Omega')/\Omega$. Entonces

$$\partial_u U=-\sin\theta\,\theta'I-i(\cos\theta\,\theta'N+\sin\theta\,N').$$

Para RALLY-T se suman derivadas de duración en una capa con factor $1/N_P$. Para RALLY-A se suman derivadas de amplitud con peso $u_{\ell p}$. En GRAPE cada variable tiene solo una contribución local, pero depende del estado de toda la secuencia mediante prefijo y sufijo. La derivada local de amplitud se valida con la derivada de Fréchet de la exponencial. Las derivadas de $J$ se comparan con diferencias centrales tomando la exponencial matricial como referencia independiente. [Resultados de validación](../results/full/validation/checks.csv).

L-BFGS-B aplica una aproximación de memoria limitada de segundo orden y descensos compatibles con cotas. Su gradiente proyectado puede anularse en una frontera aun con gradiente libre distinto de cero. SLSQP resuelve subproblemas cuadráticos que incorporan la igualdad de tiempos y usa la derivada exacta de esa igualdad, el vector de unos. Ambos son procedimientos locales. [L-BFGS-B](https://docs.scipy.org/doc/scipy-1.18.0/reference/optimize.minimize-lbfgsb.html) · [SLSQP](https://docs.scipy.org/doc/scipy-1.18.0/reference/optimize.minimize-slsqp.html).

## Esfera de Bloch y alcance de la visualización

Con $|\psi\rangle=(\alpha,\beta)$, las coordenadas son $(2\operatorname{Re}(\alpha^*\beta),\,2\operatorname{Im}(\alpha^*\beta),\,|\alpha|^2-|\beta|^2)$. Un pulso rota el vector de Bloch por $2\Omega\Delta t$ alrededor del eje $(u,0,5)/\Omega$. Para un pulso su trayectoria es circular y queda cerca del polo norte cuando domina la deriva. Con varios pulsos se componen rotaciones sobre distintos ejes. El barrido en $\tau$ da una curva de estados finales desde un solo estado inicial. Una prueba de convergencia a Haar exige una distribución sobre operadores y un criterio estadístico sobre ese conjunto, como los momentos utilizados en el artículo. [Dall’Ara et al., secciones II y apéndices A, C–E y K](https://arxiv.org/html/2603.08948v2).

Las referencias del curso desarrollan el álgebra lineal, la dinámica y la interpretación de Bloch. [Capítulo 2](../references/cap02_fundamentos.pdf) · [Capítulo 3](../references/cap03_mecanica_cuantica.pdf) · [Capítulo 4](../references/cap04_informacion_cuantica.pdf) · [Guía de proyectos](../references/guia_proyectos.pdf).
