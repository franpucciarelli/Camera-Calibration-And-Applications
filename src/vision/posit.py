"""Estimación iterativa de pose para puntos coplanares mediante el algoritmo POSIT."""

import numpy as np

from src.linalg import (
    multiplicar_matriz_vector,
    norma,
    producto_interno,
    producto_vectorial,
    pseudoinversa,
)


def calcular_lambda_mu(I0: np.ndarray, J0: np.ndarray) -> tuple[float, float]:
    """Resuelve los escalares (lambda, mu) del caso coplanar mediante raíces complejas."""
    d = producto_interno(J0, J0) - producto_interno(I0, I0)
    p = -producto_interno(I0, J0)

    if p != 0.0:
        lam = float(np.sqrt((d + np.sqrt(d**2 + 4.0 * (p**2))) / 2.0))
        mu = float(p / lam)
    elif d > 0.0:
        lam = float(np.sqrt(d))
        mu = 0.0
    elif d < 0.0:
        lam = 0.0
        mu = float(np.sqrt(-d))
    else:
        lam = 0.0
        mu = 0.0

    return lam, mu


def calcular_pose_posit(Is: np.ndarray, Js: np.ndarray, fx: float, m0: np.ndarray, M0: np.ndarray,) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
    """Recupera los ejes (i, j, k), profundidad Z0 y la pose (R, t) desde una solución (I, J)."""
    norma_i = norma(Is, 2)
    Z0 = fx / norma_i

    i = Is / norma_i
    j = Js / norma(Js, 2)
    k = producto_vectorial(i, j)

    R = np.array([i, j, k], dtype=np.float64)
    T0 = np.array([Z0 * m0[0] / fx, Z0 * m0[1] / fx, Z0], dtype=np.float64)
    t = T0 - multiplicar_matriz_vector(R, M0)

    return i, j, k, Z0, R, t


def evaluar_pose(R: np.ndarray, t: np.ndarray, puntos_obj: np.ndarray, puntos_img: np.ndarray, K: np.ndarray) -> tuple[int, float]:
    """Evalúa factibilidad (Z > 0) y error de reproyección RMSE de una pose candidata."""
    validas = 0
    suma_errores = 0.0

    for i in range(len(puntos_obj)):
        P_cam = multiplicar_matriz_vector(R, puntos_obj[i]) + t
        if P_cam[2] > 0:
            proy = multiplicar_matriz_vector(K, P_cam)
            u_hat = proy[0] / proy[2]
            v_hat = proy[1] / proy[2]

            suma_errores += (u_hat - puntos_img[i, 0]) ** 2 + (v_hat - puntos_img[i, 1]) ** 2
            validas += 1

    if validas == 0:
        return 0, float("inf")

    rmse = float(np.sqrt(suma_errores / validas))
    return validas, rmse


def aplicar_posit(puntos_obj: np.ndarray, puntos_img: np.ndarray, K: np.ndarray, max_iter: int = 100, atol: float = 1e-6) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Ejecuta POSIT coplanar iterativo podando en cada paso por factibilidad y menor RMSE."""
    n_puntos = len(puntos_obj)
    fx, fy = K[0, 0], K[1, 1]
    cu, cv = K[0, 2], K[1, 2]

    # 1. Centramos y ajustamos escala vertical respecto del punto principal
    img_centradas = np.zeros((n_puntos, 2), dtype=np.float64)
    for i in range(n_puntos):
        img_centradas[i, 0] = puntos_img[i, 0] - cu
        img_centradas[i, 1] = (puntos_img[i, 1] - cv) * fx / fy

    M0 = puntos_obj[0]
    m0 = img_centradas[0]

    # 2. Construimos A con los vectores relativos Mi - M0 y su pseudoinversa
    A = np.zeros((n_puntos - 1, 3), dtype=np.float64)
    for i in range(1, n_puntos):
        A[i - 1, :] = puntos_obj[i] - M0

    A_pseudo = pseudoinversa(A)

    # 3. Vector normal unitario al plano del objeto
    n = producto_vectorial(A[0], A[1])
    n = n / norma(n, 2)

    eps = np.zeros(n_puntos - 1, dtype=np.float64)
    rms_anterior = float("inf")
    mejor_rms = float("inf")
    mejor_R = None
    mejor_t = None

    # 4. Bucle iterativo POSIT
    for _ in range(max_iter):
        bu = np.zeros(n_puntos - 1, dtype=np.float64)
        bv = np.zeros(n_puntos - 1, dtype=np.float64)

        for i in range(n_puntos - 1):
            bu[i] = img_centradas[i + 1, 0] * (1.0 + eps[i]) - m0[0]
            bv[i] = img_centradas[i + 1, 1] * (1.0 + eps[i]) - m0[1]

        I0 = multiplicar_matriz_vector(A_pseudo, bu)
        J0 = multiplicar_matriz_vector(A_pseudo, bv)

        lam, mu = calcular_lambda_mu(I0, J0)

        # Evaluamos las dos ramas simétricas del caso coplanar
        _, _, k1, Z01, R1, t1 = calcular_pose_posit(I0 + lam * n, J0 + mu * n, fx, m0, M0)
        _, _, k2, Z02, R2, t2 = calcular_pose_posit(I0 - lam * n, J0 - mu * n, fx, m0, M0)

        validas1, rms1 = evaluar_pose(R1, t1, puntos_obj, puntos_img, K)
        validas2, rms2 = evaluar_pose(R2, t2, puntos_obj, puntos_img, K)

        candidatas = []
        if validas1 == n_puntos:
            candidatas.append((rms1, R1, t1, k1, Z01))
        if validas2 == n_puntos:
            candidatas.append((rms2, R2, t2, k2, Z02))

        if not candidatas:
            break

        rms_iter, R_iter, t_iter, k_iter, Z0_iter = min(candidatas, key=lambda c: c[0])

        if rms_iter < mejor_rms:
            mejor_rms = rms_iter
            mejor_R = R_iter
            mejor_t = t_iter

        if np.abs(rms_anterior - rms_iter) < atol:
            break

        for i in range(n_puntos - 1):
            eps[i] = producto_interno(A[i], k_iter) / Z0_iter

        rms_anterior = rms_iter

    return mejor_R, mejor_t


# Fin.