# 03. Estimación Iterativa de Pose: Algoritmo POSIT y Caso Coplanar

Los métodos clásicos de calibración y estimación de pose mediante DLT requieren un conjunto amplio de correspondencias bien distribuidas. En escenarios reales con **disponibilidad limitada de puntos** —por ejemplo, un drone que debe aterrizar sobre un helipuerto identificando únicamente las 4 esquinas coplanares de una marca en el suelo— resulta necesario un enfoque distinto.

El algoritmo **POSIT** (*Pose from Orthography and Scaling with Iterations*) resuelve la orientación y posición de una cámara calibrada respecto de un objeto conocido a partir de 4 o más correspondencias 3D–2D, convirtiendo un problema originalmente no lineal en una sucesión de sistemas lineales.

---

## 1. Planteo Geométrico

Se asume conocido el modelo pinhole de la cámara, en particular su distancia focal $f$ y el centro óptico $C = (c_u, c_v)$. Las coordenadas observadas en la imagen se trabajan centradas respecto del punto principal:

$$
x_i = u_i - c_u, \qquad y_i = v_i - c_v
$$

Dado un conjunto de puntos 3D del objeto $M_0, M_1, \dots, M_n$, se elige $M_0$ como **punto de referencia** (con coordenadas desconocidas $[X_0, Y_0, Z_0]^T$ en el sistema de la cámara) y se expresa cada punto restante como un vector relativo en el sistema del objeto:

$$
a_i = \overrightarrow{M_0 M_i} = \begin{bmatrix} U_i \\ V_i \\ W_i \end{bmatrix}
$$

![Geometría del método POSIT](assets/posit_geometry.png)

La relación entre el sistema del objeto y el sistema de la cámara se escribe como:

$$
\begin{bmatrix} X_i \\ Y_i \\ Z_i \end{bmatrix} = \begin{bmatrix} i^T \\ j^T \\ k^T \end{bmatrix} \begin{bmatrix} U_i \\ V_i \\ W_i \end{bmatrix} + \begin{bmatrix} X_0 \\ Y_0 \\ Z_0 \end{bmatrix}
$$

donde $i, j, k \in \mathbb{R}^3$ son los versores de los ejes de la cámara expresados en el sistema del objeto (las filas de la matriz de rotación $R$), y $T = \overrightarrow{OM_0} = \begin{bmatrix} X_0 & Y_0 & Z_0 \end{bmatrix}^T$ es el vector de traslación.

---

## 2. Proyección Ortográfica Escalada y el Paso Lineal (POS)

La proyección perspectiva es no lineal porque divide por la profundidad $Z_i$ de cada punto:

$$
x_0 = f \frac{X_0}{Z_0}, \qquad x_i = f \frac{X_i}{Z_i} = f \frac{a_i^T i + X_0}{a_i^T k + Z_0} = \frac{a_i^T \left(\frac{f}{Z_0} i\right) + x_0}{\frac{1}{Z_0} a_i^T k + 1}
$$

(y de manera análoga para la coordenada $y_i$). Para linealizar estas ecuaciones, definimos los vectores escalados $I, J$ y los **factores de corrección de perspectiva** $\epsilon_i$:

$$
I = \frac{f}{Z_0} i, \qquad J = \frac{f}{Z_0} j, \qquad \epsilon_i = \frac{1}{Z_0} a_i^T k
$$

donde $k = i \times j$ y $Z_i = Z_0 (1 + \epsilon_i)$. Con estas definiciones, las ecuaciones de proyección se reescriben como:

$$
a_i^T I = x_i (1 + \epsilon_i) - x_0, \qquad a_i^T J = y_i (1 + \epsilon_i) - y_0
$$

Si los valores de $\epsilon_i$ se fijan en una iteración dada, el problema se reduce a dos sistemas lineales en las incógnitas $I$ y $J$. Apilando los vectores $a_i^T$ en la matriz $A \in \mathbb{R}^{n \times 3}$ y los términos independientes en $b^{(u)}, b^{(v)} \in \mathbb{R}^n$:

$$
A = \begin{bmatrix} a_1^T \\ a_2^T \\ \vdots \\ a_n^T \end{bmatrix}, \qquad
b_i^{(u)} = x_i(1 + \epsilon_i) - x_0, \qquad
b_i^{(v)} = y_i(1 + \epsilon_i) - y_0
$$

el paso **POS** (*Pose from Orthography and Scaling*) resuelve:

$$
A I = b^{(u)}, \qquad A J = b^{(v)}
$$

mediante mínimos cuadrados utilizando la pseudoinversa de Moore–Penrose $A^+$ (calculada vía SVD):

$$
I_0 = A^+ b^{(u)}, \qquad J_0 = A^+ b^{(v)}
$$

---

## 3. Extensión al Caso Coplanar

Cuando todos los puntos del objeto pertenecen a un mismo plano, la matriz $A$ tiene **rango 2** y los sistemas anteriores resultan indeterminados. Sea $n \in \mathbb{R}^3$ un vector unitario normal al plano del objeto ($A n = 0$, perteneciente al núcleo de $A$). La solución general de los sistemas lineales tiene la forma:

$$
I = I_0 + \lambda n, \qquad J = J_0 + \mu n
$$

Como $I$ y $J$ son versiones escaladas por un mismo factor ($f/Z_0$) de dos ejes ortonormales de rotación, deben satisfacer dos restricciones geométricas:

1. **Ortogonalidad:** $I^T J = 0$
2. **Igualdad de normas:** $\|I\|_2^2 = \|J\|_2^2$

Dado que $I_0$ y $J_0$ son soluciones de norma mínima (ortogonales al núcleo de $A$, por lo que $I_0 \cdot n = J_0 \cdot n = 0$) y $\|n\|_2 = 1$, estas restricciones equivalen a:

$$
\lambda \mu = - I_0 \cdot J_0, \qquad \lambda^2 - \mu^2 = \|J_0\|_2^2 - \|I_0\|_2^2
$$

Siguiendo a Oberkampf et al. (1996), definimos el número complejo $C = \lambda + i\mu$. Al elevarlo al cuadrado obtenemos:

$$
C^2 = (\lambda^2 - \mu^2) + 2i \lambda \mu = \left(\|J_0\|_2^2 - \|I_0\|_2^2\right) - 2i (I_0 \cdot J_0)
$$

Las dos raíces cuadradas complejas de $C^2$ determinan dos pares $(\lambda, \mu)$ (parte real e imaginaria), lo que produce **dos poses simétricas candidatas** compatibles con la proyección ortográfica escalada.

---

## 4. Recuperación de la Pose e Iteración POSIT

Una vez obtenidos $I$ y $J$ (para cada rama candidata en el caso coplanar), se recuperan la rotación $R$ y la traslación $T$:

$$
Z_0 = \frac{f}{\|I\|_2} = \frac{f}{\|J\|_2}
$$

$$
i = \frac{I}{\|I\|_2}, \qquad j = \frac{J}{\|J\|_2}, \qquad k = i \times j \quad \Longrightarrow \quad R = \begin{bmatrix} i^T \\ j^T \\ k^T \end{bmatrix}
$$

$$
T = \begin{bmatrix} X_0 \\ Y_0 \\ Z_0 \end{bmatrix} = \begin{bmatrix} \frac{Z_0}{f} x_0 \\ \frac{Z_0}{f} y_0 \\ Z_0 \end{bmatrix}
$$

### Bucle iterativo

El algoritmo parte de $\epsilon_i^{(0)} = 0$ (asumiendo inicialmente $Z_i \approx Z_0$, es decir, proyección ortográfica escalada pura). En cada iteración $k$:

1. Construir $b^{(u)}$ y $b^{(v)}$ utilizando los factores actuales $\epsilon_i^{(k)}$.
2. Resolver $I_0 = A^+ b^{(u)}$ y $J_0 = A^+ b^{(v)}$.
3. *(Caso coplanar)* Calcular los dos pares $(\lambda, \mu)$ a partir de las raíces de $C^2$ para obtener las dos soluciones candidatas $(I, J)$.
4. Recuperar $(R, T)$ para cada solución y filtrar/seleccionar la mejor pose.
5. Actualizar los factores de perspectiva:
   $$\epsilon_i^{(k+1)} = \frac{1}{Z_0} a_i^T k$$
6. Evaluar el criterio de convergencia:
   $$\max_i \left| \epsilon_i^{(k+1)} - \epsilon_i^{(k)} \right| < \tau$$
   (o detener cuando la mejora en el error de reproyección RMSE entre iteraciones consecutivas sea menor que una tolerancia dada, o al alcanzar un máximo de iteraciones).

---

## 5. Factibilidad Geométrica y Selección de Soluciones

Debido a la bifurcación en el caso coplanar, en cada iteración se evalúan las dos poses candidatas bajo dos criterios:

1. **Factibilidad física:** Todos los puntos del objeto proyectados mediante la pose deben quedar delante de la cámara:
   $$Z_i > 0 \qquad \forall i$$
   Si una pose ubica puntos detrás de la cámara ($Z_i \le 0$), se descarta inmediatamente.
2. **Error de reproyección:** Cuando ambas poses son factibles, se reproyectan los puntos 3D del objeto al plano imagen ($\hat{m}_i$) y se selecciona la pose que minimiza el error respecto de los puntos observados $m_i$, medido mediante el error medio o el **RMSE**:
   $$E_{\text{RMSE}} = \sqrt{\frac{1}{n} \sum_{i=1}^{n} \|m_i - \hat{m}_i\|_2^2}$$

En la práctica, podar el árbol de poses conservando la solución factible de menor error permite converger de forma rápida y robusta sin explorar las $2^k$ ramas teóricas.

---

## Referencias

* **Oberkampf, D., DeMenthon, D. F., & Davis, L. S. (1996).** *Iterative Pose Estimation Using Coplanar Feature Points.* Computer Vision and Image Understanding, 63(3), 495–511.
* **Lee, S., Jo, D., & Kwon, Y. J. (2022).** *Camera-Based Automatic Landing of Drones Using Artificial Intelligence Image Recognition.*

---

*Anterior: [02. Calibración de Cámara](02_camera_calibration.md) | Inicio: [01. Modelo de Cámara Pinhole](01_pinhole_model.md)*