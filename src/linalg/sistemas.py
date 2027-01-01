"""Resolución de sistemas lineales, inversión matricial y pseudoinversa."""

import numpy as np

from .descomposiciones import calcular_lu, svd_reducida
from .operaciones import multiplicar_matrices, traspuesta


def resolver_triangular(L: np.ndarray, b: np.ndarray, inferior: bool = True) -> np.ndarray | None:
    """Resuelve un sistema triangular L * x = b por sustitución hacia adelante o atrás."""
    if L is None or b is None:
        return None

    filas, columnas = L.shape
    if filas != columnas or b.shape[0] != filas:
        return None

    res = np.zeros(filas, dtype=np.float64)

    if inferior:
        for i in range(filas):
            suma = np.float64(0.0)
            for j in range(i):
                suma += L[i, j] * res[j]
            diag = L[i, i]
            if diag == 0.0:
                return None
            res[i] = (b[i] - suma) / diag
    else:
        for i in range(filas - 1, -1, -1):
            suma = np.float64(0.0)
            for j in range(i + 1, filas):
                suma += L[i, j] * res[j]
            diag = L[i, i]
            if diag == 0.0:
                return None
            res[i] = (b[i] - suma) / diag

    return res


def inversa(A: np.ndarray) -> np.ndarray | None:
    """Calcula la inversa de una matriz cuadrada mediante factorización LU."""
    if A is None or A.ndim != 2 or A.shape[0] != A.shape[1]:
        return None

    L, U = calcular_lu(A)
    if L is None or U is None:
        return None

    n = A.shape[0]
    identidad = np.eye(n, dtype=np.float64)
    res = np.zeros((n, n), dtype=np.float64)

    for i in range(n):
        e = identidad[:, i]
        y = resolver_triangular(L, e, inferior=True)
        if y is None:
            return None
        x = resolver_triangular(U, y, inferior=False)
        if x is None:
            return None
        res[:, i] = x

    return res


def pseudoinversa(A: np.ndarray, tol: float = 1e-15) -> np.ndarray:
    """Calcula la pseudoinversa de Moore-Penrose A^+ a partir de la SVD reducida."""
    u_hat, s_hat, v_hat = svd_reducida(A, tol=tol)
    k = len(s_hat)

    s_inv = np.zeros((k, k), dtype=np.float64)
    for i in range(k):
        s_inv[i, i] = 1.0 / s_hat[i]

    return multiplicar_matrices(
        multiplicar_matrices(v_hat, s_inv),
        traspuesta(u_hat),
    )


# Fin.