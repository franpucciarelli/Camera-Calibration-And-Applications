"""Calibración de cámara desde puntos coplanares mediante homografías (Algoritmo de Zhang)."""

import numpy as np

from src.linalg import (
    calcular_cholesky,
    diagonalizar_householder,
    inversa,
    multiplicar_matriz_vector,
    multiplicar_matrices,
    norma,
    producto_interno,
    producto_vectorial,
    qr_householder,
    resolver_triangular,
    traspuesta,
)


def obtener_q_2d(puntos_img: np.ndarray, puntos_obj: np.ndarray) -> np.ndarray:
    """Construye la matriz homogénea Q (2n x 9) para la estimación de homografía (Q * h = 0)."""
    n = puntos_obj.shape[0]
    Q = np.zeros((2 * n, 9), dtype=np.float64)

    for i in range(n):
        U, V = puntos_obj[i]
        u, v = puntos_img[i]
        P = np.array([U, V, 1.0], dtype=np.float64)

        Q[2 * i, 0:3] = P
        Q[2 * i, 6:9] = -u * P

        Q[2 * i + 1, 3:6] = P
        Q[2 * i + 1, 6:9] = -v * P

    return Q


def resolver_homografia_4pts(Q: np.ndarray) -> np.ndarray:
    """Estima la homografía H (3x3) para exactamente 4 puntos fijando h_33 = 1."""
    A = Q[:, :8]
    b = -Q[:, 8]

    Q_ort, R = qr_householder(A)
    y = multiplicar_matriz_vector(traspuesta(Q_ort), b)
    x = resolver_triangular(R, y, inferior=False)

    h = np.zeros(9, dtype=np.float64)
    h[:8] = x
    h[8] = 1.0
    return np.reshape(h, (3, 3))


def resolver_homografia_dlt(Q: np.ndarray) -> np.ndarray:
    """Estima la homografía H (3x3) para n >= 4 puntos por mínimos cuadrados homogéneos."""
    B = multiplicar_matrices(traspuesta(Q), Q)
    V, D = diagonalizar_householder(B)

    indice_min = 0
    for i in range(1, 9):
        if D[i, i] < D[indice_min, indice_min]:
            indice_min = i

    h = V[:, indice_min]
    H = np.reshape(h, (3, 3))
    return H / H[2, 2]


def _armar_vij(ci: np.ndarray, cj: np.ndarray) -> np.ndarray:
    """Construye el vector v_ij (6,) tal que ci^T * B * cj = v_ij^T * b."""
    return np.array([
        ci[0] * cj[0],
        ci[0] * cj[1] + ci[1] * cj[0],
        ci[1] * cj[1],
        ci[0] * cj[2] + ci[2] * cj[0],
        ci[1] * cj[2] + ci[2] * cj[1],
        ci[2] * cj[2],
    ], dtype=np.float64)


def armar_matriz_a(homografias: list[np.ndarray]) -> np.ndarray:
    """Apila las restricciones de ortonormalidad de N vistas en la matriz A (2N x 6)."""
    n_vistas = len(homografias)
    A = np.zeros((2 * n_vistas, 6), dtype=np.float64)

    for j, H in enumerate(homografias):
        c1 = H[:, 0]
        c2 = H[:, 1]

        v12 = _armar_vij(c1, c2)
        v11 = _armar_vij(c1, c1)
        v22 = _armar_vij(c2, c2)

        A[2 * j, :] = v12
        A[2 * j + 1, :] = v11 - v22

    return A


def calcular_matriz_k_2d(A: np.ndarray) -> np.ndarray | None:
    """Recupera la matriz de intrínsecos K (3x3) desde A * b = 0 vía Cholesky sobre B."""
    C = multiplicar_matrices(traspuesta(A), A)
    V, D = diagonalizar_householder(C)

    indice_min = 0
    for i in range(1, 6):
        if D[i, i] < D[indice_min, indice_min]:
            indice_min = i

    b = V[:, indice_min]
    B = np.array([
        [b[0], b[1], b[3]],
        [b[1], b[2], b[4]],
        [b[3], b[4], b[5]],
    ], dtype=np.float64)

    # B se determina salvo escala y signo: elegimos el signo que la hace definida positiva
    L = calcular_cholesky(B)
    if L is None:
        L = calcular_cholesky(-B)
    if L is None:
        return None

    K = inversa(traspuesta(L))
    return K / K[2, 2]


def obtener_pose_2d(H: np.ndarray, K: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Recupera la pose (R, t) de una vista coplanar a partir de su homografía H y de K."""
    c1, c2, c3 = H[:, 0], H[:, 1], H[:, 2]

    a1 = resolver_triangular(K, c1, inferior=False)
    a2 = resolver_triangular(K, c2, inferior=False)
    a3 = resolver_triangular(K, c3, inferior=False)

    lam = 1.0 / norma(a1, 2)
    r1 = lam * a1
    r2 = lam * a2

    # Ortogonalización de Gram-Schmidt para garantizar R ortonormal
    r2 = r2 - producto_interno(r1, r2) * r1
    r2 = r2 / norma(r2, 2)
    r3 = producto_vectorial(r1, r2)

    R = np.zeros((3, 3), dtype=np.float64)
    R[:, 0] = r1
    R[:, 1] = r2
    R[:, 2] = r3

    t = lam * a3
    return R, t


# Fin.