"""Calibración de cámara con puntos de control 3D mediante DLT (Método de Tsai)."""

import numpy as np

from src.linalg import (
    determinante_3x3,
    multiplicar_matriz_vector,
    multiplicar_matrices,
    qr_householder,
    resolver_triangular,
    svd_reducida,
    traspuesta,
)


def obtener_q_3d(puntos_img: np.ndarray, puntos_obj: np.ndarray) -> np.ndarray:
    """Construye la matriz homogénea Q (2n x 12) del sistema DLT 3D (Q * m = 0)."""
    n = puntos_obj.shape[0]
    Q = np.zeros((2 * n, 12), dtype=np.float64)

    for i in range(n):
        U, V, W = puntos_obj[i]
        u, v = puntos_img[i]
        P = np.array([U, V, W, 1.0], dtype=np.float64)

        Q[2 * i, 0:4] = P
        Q[2 * i, 8:12] = -u * P

        Q[2 * i + 1, 4:8] = P
        Q[2 * i + 1, 8:12] = -v * P

    return Q


def resolver_dlt_3d(Q: np.ndarray) -> np.ndarray:
    """Resuelve min ||Q * m||_2 sujeto a ||m||_2 = 1 vía SVD y retorna M (3x4)."""
    _, _, V = svd_reducida(Q)
    m = V[:, -1]
    return np.reshape(m, (3, 4))


def _corregir_signos(K: np.ndarray, R: np.ndarray, t: np.ndarray,) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Asegura diagonal positiva en K y rotación propia (det(R) = +1) conservando M."""
    p = 1.0 if K[0, 0] > 0 else -1.0
    q = 1.0 if K[1, 1] > 0 else -1.0
    r = 1.0 if K[2, 2] > 0 else -1.0

    D = np.array([
        [p, 0.0, 0.0],
        [0.0, q, 0.0],
        [0.0, 0.0, r],
    ], dtype=np.float64)

    K = multiplicar_matrices(K, D)
    R = multiplicar_matrices(D, R)
    t = multiplicar_matriz_vector(D, t)

    if determinante_3x3(R) < 0:
        R = -R
        t = -t

    return K, R, t


def obtener_matrices_calibracion_3d(M: np.ndarray, alphas_iguales: bool = False, skew_cero: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Descompone la matriz de proyección M = K[R|t] en R, t y K mediante QR."""
    A = M[:, 0:3]
    b = M[:, 3]

    # Matriz de permutación para transformar la descomposición RQ en QR
    J = np.array([
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    ], dtype=np.float64)

    B = multiplicar_matrices(traspuesta(A), J)
    Q, T = qr_householder(B)

    K = multiplicar_matrices(J, multiplicar_matrices(traspuesta(T), J))
    R = multiplicar_matrices(J, traspuesta(Q))
    t = resolver_triangular(K, b, inferior=False)

    K, R, t = _corregir_signos(K, R, t)
    K = K / K[2, 2]

    if alphas_iguales:
        f = (K[0, 0] + K[1, 1]) / 2.0
        K[0, 0] = f
        K[1, 1] = f

    if skew_cero:
        K[0, 1] = 0.0

    return R, t, K


# Fin.