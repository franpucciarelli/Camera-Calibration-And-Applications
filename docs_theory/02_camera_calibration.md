# 02. Calibración de Cámara: DLT 3D, Método de Zhang y Normalización de Hartley

Para estimar los parámetros intrínsecos ($K$) y extrínsecos ($R, t$) de una cámara a partir de correspondencias entre puntos del mundo y su proyección en la imagen, se utilizan técnicas basadas en la **Transformación Lineal Directa (DLT)**:

* **Calibración con objetos 3D (Método de Tsai):** requiere una mira tridimensional con puntos de control de coordenadas conocidas.
* **Calibración con grillas planas (Método de Zhang):** utiliza múltiples vistas de una plantilla coplanar (como un tablero de ajedrez), evitando la necesidad de construir un objeto 3D de alta precisión.

---

## 1. DLT en 3 Dimensiones (Método de Tsai)

Propuesto por Tsai (1987), este enfoque reescribe las ecuaciones de proyección perspectiva como un sistema lineal homogéneo. Partiendo de la ecuación de proyección para un punto 3D homogéneo $P_i = \begin{bmatrix} U_i & V_i & W_i & 1 \end{bmatrix}^T$:

$$
\lambda \begin{bmatrix} u_i \\ v_i \\ 1 \end{bmatrix} = K \begin{bmatrix} R & t \end{bmatrix} P_i = M P_i
$$

donde la matriz de proyección $M \in \mathbb{R}^{3 \times 4}$ se expresa por filas como:

$$
M = K \begin{bmatrix} R & t \end{bmatrix} = \begin{bmatrix}
m_{11} & m_{12} & m_{13} & m_{14} \\
m_{21} & m_{22} & m_{23} & m_{24} \\
m_{31} & m_{32} & m_{33} & m_{34}
\end{bmatrix} = \begin{bmatrix} m_1^T \\ m_2^T \\ m_3^T \end{bmatrix}
$$

### 1.1. Planteo del sistema homogéneo

Eliminando el factor de escala $\lambda$ mediante el cociente de coordenadas homogéneas:

$$
u_i = \frac{m_1^T P_i}{m_3^T P_i}, \qquad v_i = \frac{m_2^T P_i}{m_3^T P_i}
$$

Reordenando los términos, cada correspondencia 3D–2D aporta dos ecuaciones lineales homogéneas:

$$
(m_1^T - u_i m_3^T) P_i = 0, \qquad (m_2^T - v_i m_3^T) P_i = 0
$$

Si vectorizamos la matriz $M$ apilando sus filas en un vector columna $m = \begin{bmatrix} m_1^T & m_2^T & m_3^T \end{bmatrix}^T \in \mathbb{R}^{12}$, el par de ecuaciones para el punto $i$ se escribe matricialmente como:

$$
\begin{bmatrix}
P_i^T & \mathbf{0}^T & -u_i P_i^T \\
\mathbf{0}^T & P_i^T & -v_i P_i^T
\end{bmatrix} m = \begin{bmatrix} 0 \\ 0 \end{bmatrix}
$$

Apilando las ecuaciones de $n$ puntos de referencia obtenemos el sistema homogéneo:

$$
Q m = 0, \qquad Q \in \mathbb{R}^{2n \times 12}
$$

donde la matriz $Q$ se construye íntegramente a partir de los datos conocidos $(U_i, V_i, W_i)$ y $(u_i, v_i)$:

$$
Q = \begin{bmatrix}
U_1 & V_1 & W_1 & 1 & 0 & 0 & 0 & 0 & -u_1 U_1 & -u_1 V_1 & -u_1 W_1 & -u_1 \\
0 & 0 & 0 & 0 & U_1 & V_1 & W_1 & 1 & -v_1 U_1 & -v_1 V_1 & -v_1 W_1 & -v_1 \\
\vdots & \vdots & \vdots & \vdots & \vdots & \vdots & \vdots & \vdots & \vdots & \vdots & \vdots & \vdots \\
U_n & V_n & W_n & 1 & 0 & 0 & 0 & 0 & -u_n U_n & -u_n V_n & -u_n W_n & -u_n \\
0 & 0 & 0 & 0 & U_n & V_n & W_n & 1 & -v_n U_n & -v_n V_n & -v_n W_n & -v_n
\end{bmatrix}
$$

### 1.2. Resolución por mínimos cuadrados homogéneos

En ausencia de ruido, $m \neq 0$ pertenece exactamente al núcleo de $Q$. Con datos reales (ruido de medición y errores de localización en píxeles), no existe una solución no nula exacta y se resuelve el problema de optimización con restricción de norma unitaria:

$$
\min_{m} \|Q m\|_2^2 \quad \text{sujeto a} \quad \|m\|_2 = 1 \quad \Longleftrightarrow \quad \min_{\|m\|_2 = 1} m^T Q^T Q m
$$

La solución corresponde al autovector asociado al menor autovalor de $Q^T Q$ (o equivalentemente, al último vector singular derecho de $Q$ mediante SVD).

### 1.3. Recuperación de $K$, $R$ y $t$

Una vez reconstruida la matriz $M \in \mathbb{R}^{3 \times 4}$, su desarrollo explícito vincula sus entradas con los parámetros intrínsecos y extrínsecos:

$$
M = \begin{bmatrix}
\alpha_u r_{11} + \gamma r_{21} + u_0 r_{31} & \alpha_u r_{12} + \gamma r_{22} + u_0 r_{32} & \alpha_u r_{13} + \gamma r_{23} + u_0 r_{33} & \alpha_u t_1 + \gamma t_2 + u_0 t_3 \\
\alpha_v r_{21} + v_0 r_{31} & \alpha_v r_{22} + v_0 r_{32} & \alpha_v r_{23} + v_0 r_{33} & \alpha_v t_2 + v_0 t_3 \\
r_{31} & r_{32} & r_{33} & t_3
\end{bmatrix}
$$

Imponiendo que $K$ sea triangular superior (con diagonal positiva y $K_{33} = 1$) y que $R$ sea ortonormal ($R R^T = I$), el bloque izquierdo $3 \times 3$ de $M$ se descompone en $K R$ y el vector de traslación se recupera como $t = K^{-1} m_4$ (salvo factor de escala). Opcionalmente, pueden imponerse restricciones adicionales del sensor como sesgo nulo ($\gamma = K_{12} = 0$) o píxeles cuadrados ($\alpha_u = \alpha_v$).

---

## 2. Calibración desde Puntos Coplanares (Algoritmo de Zhang)

Cuando los puntos de control se ubican sobre un mismo plano —sin pérdida de generalidad, $W_i = 0$—, la proyección perspectiva se reduce a una **homografía** $H \in \mathbb{R}^{3 \times 3}$:

$$
\lambda \begin{bmatrix} u_i \\ v_i \\ 1 \end{bmatrix} = K \begin{bmatrix} r_1 & r_2 & r_3 & t \end{bmatrix} \begin{bmatrix} U_i \\ V_i \\ 0 \\ 1 \end{bmatrix} = K \begin{bmatrix} r_1 & r_2 & t \end{bmatrix} \begin{bmatrix} U_i \\ V_i \\ 1 \end{bmatrix} = H \begin{bmatrix} U_i \\ V_i \\ 1 \end{bmatrix}
$$

donde $H = K \begin{bmatrix} r_1 & r_2 & t \end{bmatrix} = \begin{bmatrix} h_1^T \\ h_2^T \\ h_3^T \end{bmatrix}$.

### 2.1. Estimación de la homografía por vista (DLT 2D)

Para cada punto del plano $P_i = \begin{bmatrix} U_i & V_i & 1 \end{bmatrix}^T$ proyectado en $m_i = \begin{bmatrix} u_i & v_i & 1 \end{bmatrix}^T$:

$$
(h_1^T - u_i h_3^T) P_i = 0, \qquad (h_2^T - v_i h_3^T) P_i = 0
$$

Apilando las $N$ correspondencias de una vista con $h = \begin{bmatrix} h_1^T & h_2^T & h_3^T \end{bmatrix}^T \in \mathbb{R}^9$:

$$
\begin{bmatrix}
P_1^T & \mathbf{0}^T & -u_1 P_1^T \\
\mathbf{0}^T & P_1^T & -v_1 P_1^T \\
\vdots & \vdots & \vdots \\
P_N^T & \mathbf{0}^T & -u_N P_N^T \\
\mathbf{0}^T & P_N^T & -v_N P_N^T
\end{bmatrix} h = 0 \quad \Longrightarrow \quad Q h = 0, \qquad Q \in \mathbb{R}^{2N \times 9}
$$

que se resuelve análogamente mediante mínimos cuadrados homogéneos con $\|h\|_2 = 1$.

### 2.2. Algoritmo completo de Zhang (múltiples vistas)

Al capturar $M$ fotografías de la misma plantilla plana desde diferentes poses, cada vista $j$ genera una homografía distinta $H_j$ (y distintos $R_j, t_j$), pero todas comparten la misma matriz de intrínsecos $K$.

1. **Estimar las homografías:** Calcular $H_j$ para cada vista $j = 1, \dots, M$ mediante DLT 2D.
2. **Expresar las columnas de $H$:** Escribiendo $H = \begin{bmatrix} c_1 & c_2 & c_3 \end{bmatrix}$, existe un factor de escala $s$ tal que:
   $$c_1 = s K r_1, \qquad c_2 = s K r_2$$
3. **Imponer restricciones de ortonormalidad:** Definimos la matriz simétrica $B = K^{-T} K^{-1}$. Como $r_1$ y $r_2$ son columnas de una matriz de rotación ($r_1^T r_2 = 0$ y $r_1^T r_1 = r_2^T r_2 = 1$), obtenemos dos ecuaciones lineales en las entradas de $B$ independientes de $r_1$ y $r_2$:
   $$c_1^T B c_2 = 0, \qquad c_1^T B c_1 - c_2^T B c_2 = 0$$
4. **Vectorizar $B$:** Al ser simétrica, $B$ posee 6 incógnitas independientes que agrupamos en el vector:
   $$b = \begin{bmatrix} B_{11} & B_{12} & B_{22} & B_{13} & B_{23} & B_{33} \end{bmatrix}^T$$
5. **Construir el sistema lineal $A b = 0$:** Para dos columnas $c_i, c_j$ de $H$, se define el vector $v_{ij} \in \mathbb{R}^6$ (ver Ricolfe Viala y Sánchez Salmerón, 2008) tal que $c_i^T B c_j = v_{ij}^T b$. Cada vista aporta dos filas a la matriz $A$:
   $$v_{12}^T b = 0, \qquad (v_{11} - v_{22})^T b = 0$$
6. **Resolver para $B$:** Apilando las ecuaciones de $M$ vistas obtenemos $A \in \mathbb{R}^{2M \times 6}$ y resolvemos $Ab = 0$ por mínimos cuadrados homogéneos ($\|b\|_2 = 1$). Como $K$ tiene 5 grados de libertad (4 si $\gamma = 0$), se requieren al menos $M \ge 3$ vistas no degeneradas ($M \ge 2$ si $\gamma = 0$). Al reconstruir $B$ desde $b$, se elige el signo que garantiza que $B$ sea **definida positiva**.
7. **Recuperar $K$ mediante Cholesky:** Factorizando $B = L L^T$ con $L$ triangular inferior, y sabiendo que $B = K^{-T} K^{-1}$ con $K^{-1}$ triangular superior, se identifica $L = K^{-T}$, de donde:
   $$K = (L^T)^{-1}$$
   Finalmente, se normaliza $K$ dividiéndola por $K_{33}$ para imponer $K_{33} = 1$.
8. **Recuperar la pose $(R_j, t_j)$ de cada vista:** Con $K$ y $H_j = \begin{bmatrix} c_1 & c_2 & c_3 \end{bmatrix}$:
   $$\lambda = \frac{1}{\|K^{-1} c_1\|_2}$$
   $$r_1 = \lambda K^{-1} c_1, \qquad r_2 = \lambda K^{-1} c_2, \qquad r_3 = r_1 \times r_2$$
   $$R_j = \begin{bmatrix} r_1 & r_2 & r_3 \end{bmatrix}, \qquad t_j = \lambda K^{-1} c_3$$
   (Proyectando $R_j$ sobre el grupo de rotaciones ortogonales para corregir eventuales desviaciones numéricas).

---

## 3. Normalización Isotrópica (Escalamiento de Hartley)

En la práctica, las coordenadas en píxeles (orden de $10^2$–$10^3$) y las coordenadas reales (milímetros o metros) suelen tener escalas muy dispares, lo que degrada severamente el **número de condición** de $Q^T Q$ y vuelve inestable la solución DLT.

Hartley (1997) demostró que precondicionar las coordenadas homogéneas mejora drásticamente la estabilidad numérica. El procedimiento consiste en aplicar dos transformaciones de similitud $\mathcal{T}_{\text{img}}$ y $\mathcal{T}_{\text{world}}$:

$$
\tilde{m}_i = \mathcal{T}_{\text{img}} m_i, \qquad \tilde{P}_i = \mathcal{T}_{\text{world}} P_i
$$

Cada transformación $\mathcal{T}$ se construye en dos pasos:
1. **Traslación:** desplazar los puntos para que su centroide coincida con el origen de coordenadas.
2. **Escalamiento isotrópico:** escalar uniformemente todos los puntos para que la distancia promedio al origen sea exactamente $\sqrt{2}$.

Una vez estimada la homografía $\tilde{H}$ por DLT sobre los puntos normalizados ($\tilde{m}_i \sim \tilde{H} \tilde{P}_i$), se recupera la homografía en coordenadas originales mediante desnormalización:

$$
H = \mathcal{T}_{\text{img}}^{-1} \tilde{H} \mathcal{T}_{\text{world}}
$$

---

## Referencias

* **Tsai, R. Y. (1987).** *A Versatile Camera Calibration Technique for High-Accuracy 3D Machine Vision Metrology Using Off-the-Shelf TV Cameras and Lenses.* IEEE Journal of Robotics and Automation.
* **Hartley, R. I. (1997).** *In Defense of the Eight-Point Algorithm.* IEEE Transactions on Pattern Analysis and Machine Intelligence, 19(6), 580–593.
* **Zhang, Z. (2000).** *A Flexible New Technique for Camera Calibration.* IEEE Transactions on Pattern Analysis and Machine Intelligence, 22(11), 1330–1334.
* **Ricolfe Viala, C., & Sánchez Salmerón, A. J. (2008).** *Procedimiento completo para el calibrado de cámaras utilizando una plantilla plana.* Revista Iberoamericana de Automática e Informática Industrial (RIAI), 5(1), 93–101.

---

*Anterior: [01. Modelo de Cámara Pinhole](01_pinhole_model.md) | Siguiente: [03. Estimación de Pose con POSIT](03_posit_pose_estimation.md)*