# 01. Modelo de Cámara Pinhole y Geometría Proyectiva

Capturar una imagen consiste en proyectar información continua del espacio tridimensional ($\mathbb{R}^3$) sobre un plano bidimensional ($\mathbb{R}^2$) y discretizarla en una grilla rectangular de píxeles. Para recuperar información métrica del mundo real a partir de una imagen —como distancias, velocidades o la orientación de un objeto— es necesario modelar matemáticamente esta transformación mediante el **modelo de cámara pinhole**.

---

## 1. Sistemas de Coordenadas

El modelo pinhole vincula tres sistemas de referencia:

1. **Sistema de coordenadas del mundo $(U, V, W)$:** Representa las coordenadas físicas reales en 3D de los puntos de la escena. El origen de referencia del objeto se denota como $M_0$.
2. **Sistema de coordenadas de la cámara $(X, Y, Z)$:** Tiene su origen en el centro de proyección (centro óptico) $F$. El eje $Z$, denominado **eje óptico**, es perpendicular al plano imagen $G$, el cual se ubica paralelo al plano $XY$ a una distancia focal $f$.
3. **Plano imagen $(u, v)$:** Es la grilla discreta de píxeles sobre el plano $G$, con punto principal (centro óptico proyectado) en $(u_0, v_0)$.

![Modelo de cámara pinhole](assets/pinhole_model.png)

Un punto del espacio real $M_i = (U_i, V_i, W_i)$ se proyecta en el plano imagen en el punto $m_i = (u_i, v_i)$, definido por la intersección entre el plano $G$ y la recta que une a $M_i$ con el centro de proyección $F$. En el sistema de la cámara, $M_i$ tiene coordenadas $(X_i, Y_i, Z_i)$ y el punto de referencia $M_0$ tiene coordenadas $(X_0, Y_0, Z_0)$.

---

## 2. Ecuaciones de Proyección

El pasaje desde las coordenadas 3D del mundo hasta los píxeles de la imagen se descompone en dos transformaciones sucesivas:

### 2.1. Del mundo real a la cámara (Parámetros Extrínsecos)

Mediante un movimiento rígido (rotación y traslación), las coordenadas del punto $M_i$ en el sistema de la cámara se expresan en coordenadas homogéneas como:

$$
\begin{bmatrix} X_i \\ Y_i \\ Z_i \end{bmatrix} = \begin{bmatrix} R & t \end{bmatrix} \begin{bmatrix} U_i \\ V_i \\ W_i \\ 1 \end{bmatrix}
$$

donde:
* $R \in \mathbb{R}^{3 \times 3}$ es una matriz de rotación ortonormal ($R^T R = I$, $\det(R) = 1$).
* $t \in \mathbb{R}^3$ es el vector de traslación.

En conjunto, $[R \mid t]$ conforma los **parámetros extrínsecos** y define completamente la **pose** (posición y orientación) de la cámara respecto del mundo.

### 2.2. De la cámara al plano imagen (Parámetros Intrínsecos)

La proyección perspectiva desde el sistema de la cámara hacia la grilla de píxeles queda definida salvo un factor de escala $\lambda$ (asociado a la profundidad $Z_i$) por:

$$
\lambda \begin{bmatrix} u_i \\ v_i \\ 1 \end{bmatrix} = K \begin{bmatrix} X_i \\ Y_i \\ Z_i \end{bmatrix}
$$

donde $K \in \mathbb{R}^{3 \times 3}$ es la matriz triangular superior de **parámetros intrínsecos**, que modela la geometría interna de la lente y la discretización del sensor:

$$
K = \begin{bmatrix}
\alpha_u & \gamma & u_0 \\
0 & \alpha_v & v_0 \\
0 & 0 & 1
\end{bmatrix}
$$

* $\alpha_u, \alpha_v$: distancias focales escaladas en píxeles a lo largo de los ejes $u$ y $v$.
* $(u_0, v_0)$: coordenadas del punto principal en la imagen.
* $\gamma$: factor de sesgo (*skew*) entre los ejes del sensor (en sensores modernos suele asumirse $\gamma \approx 0$).

### 2.3. Ecuación Completa de Proyección

Combinando ambas transformaciones, obtenemos el modelo completo que relaciona un punto 3D del mundo con su proyección 2D en la imagen:

$$
\lambda \begin{bmatrix} u_i \\ v_i \\ 1 \end{bmatrix} = K \begin{bmatrix} R & t \end{bmatrix} \begin{bmatrix} U_i \\ V_i \\ W_i \\ 1 \end{bmatrix} = M \begin{bmatrix} U_i \\ V_i \\ W_i \\ 1 \end{bmatrix}
$$

donde $M = K[R \mid t] \in \mathbb{R}^{3 \times 4}$ es la **matriz de proyección** de la cámara.

---

## 3. Definición del Problema de Calibración

Calibrar una cámara consiste en estimar sus parámetros intrínsecos ($K$) y extrínsecos ($R$ y $t$) a partir de imágenes de objetos con geometría conocida:

* **Datos conocidos:** Las coordenadas 3D reales $(U_i, V_i, W_i)$ de un conjunto de puntos de control $M_i$ y sus respectivas proyecciones 2D observadas $(u_i, v_i)$ en la imagen.
* **Incógnitas:** Las matrices $K$, $R$ y el vector $t$ (ya que las coordenadas $(X_i, Y_i, Z_i)$ en el sistema de la cámara no se conocen de antemano).

---

*Siguiente: [02. Calibración de Cámara: DLT 3D, Método de Zhang y Normalización de Hartley](02_camera_calibration.md)*