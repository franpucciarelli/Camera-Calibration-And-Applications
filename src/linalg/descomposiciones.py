"""Factorizaciones matriciales y cálculos espectrales implementados desde cero."""

import numpy as np

from .operaciones import (
    es_simetrica,
    multiplicar_matriz_vector,
    multiplicar_matrices,
    norma,
    producto_interno,
    traspuesta,
)


def calcular_lu(A: np.ndarray) -> tuple[np.ndarray, np.ndarray] | tuple[None, None]:
    """Factoriza una matriz cuadrada A = L * U sin pivoteo."""
    if A is None or A.ndim != 2:
        return None, None

    filas, columnas = A.shape
    if filas != columnas:
        return None, None

    U = np.copy(A).astype(np.float64)
    L = np.eye(filas, dtype=np.float64)

    for k in range(filas - 1):
        pivote = U[k, k]
        if pivote == 0.0:
            return None, None

        for i in range(k + 1, filas):
            mult = U[i, k] / pivote
            L[i, k] = mult

            uk_fila = U[k, k:filas]
            ui_fila = U[i, k:filas]
            for j in range(filas - k):
                ui_fila[j] = ui_fila[j] - mult * uk_fila[j]

    return L, U


def calcular_ldv(A: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray] | tuple[None, None, None]:
    """Factoriza una matriz cuadrada A = L * D * V a partir de su descomposición LU."""
    L, U = calcular_lu(A)
    if L is None or U is None:
        return None, None, None

    n = A.shape[0]
    D = np.zeros((n, n), dtype=np.float64)
    V = np.zeros((n, n), dtype=np.float64)

    for i in range(n):
        pivote = U[i, i]
        if pivote == 0.0:
            return None, None, None
        D[i, i] = pivote
        for j in range(n):
            V[i, j] = U[i, j] / pivote

    return L, D, V


def es_sdp(A: np.ndarray, atol: float = 1e-8) -> bool:
    """Verifica si una matriz es simétrica definida positiva (SDP)."""
    if not es_simetrica(A, atol=atol):
        return False

    L, D, V = calcular_ldv(A)
    if L is None or D is None or V is None:
        return False

    for i in range(A.shape[0]):
        if D[i, i] < atol:
            return False
    return True


def calcular_cholesky(A: np.ndarray, atol: float = 1e-8) -> np.ndarray | None:
    """Calcula el factor triangular inferior L de Cholesky tal que A = L * L^T."""
    if not es_sdp(A, atol=atol):
        return None

    L, D, _ = calcular_ldv(A)
    if L is None or D is None:
        return None

    D_sqrt = np.sqrt(D)
    return multiplicar_matrices(L, D_sqrt)


def qr_householder(A: np.ndarray, tol: float = 1e-12) -> tuple[np.ndarray, np.ndarray] | None:
    """Factoriza A = Q * R (m >= n) mediante reflexiones de Householder."""
    m, n = A.shape
    if m < n:
        return None

    R = np.copy(A).astype(np.float64)
    Q = np.eye(m, dtype=np.float64)

    for k in range(n):
        x = R[k:, k].copy()
        norm_x = norma(x, 2)
        if norm_x < tol:
            continue

        alpha = -norm_x if np.abs(x[0]) < tol else -np.sign(x[0]) * norm_x

        e1 = np.zeros_like(x)
        e1[0] = 1.0

        u = x - alpha * e1
        norm_u = norma(u, 2)
        if norm_u < tol:
            continue
        u = u / norm_u

        # Reflector Hk = I - 2 * u * u^T
        u_col = u.reshape(-1, 1)
        u_row = u.reshape(1, -1)
        hk = np.eye(len(u), dtype=np.float64) - 2.0 * multiplicar_matrices(u_col, u_row)

        h_tilde = np.eye(m, dtype=np.float64)
        h_tilde[k:, k:] = hk

        R = multiplicar_matrices(h_tilde, R)
        Q = multiplicar_matrices(Q, traspuesta(h_tilde))

    R[np.abs(R) < tol] = 0.0
    return Q, R


def metodo_potencia_2k(A: np.ndarray, tol: float = 1e-15, max_iter: int = 1000,) -> tuple[np.ndarray, float, int] | None:
    """Estima el autovector y autovalor dominante de una matriz cuadrada usando A^2."""
    A = np.asarray(A, dtype=np.float64)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        return None

    n = A.shape[0]
    v = np.random.rand(n).astype(np.float64)

    def _aplicar_normalizado(vector: np.ndarray) -> np.ndarray:
        av = multiplicar_matriz_vector(A, vector)
        norma_av = norma(av, 2)
        if norma_av < tol:
            return np.zeros_like(av)
        return av / norma_av

    v_tilde = _aplicar_normalizado(_aplicar_normalizado(v))
    alineacion = producto_interno(v_tilde, v)
    iteraciones = 0

    while np.abs(alineacion - 1.0) > tol and iteraciones < max_iter:
        v = v_tilde
        v_tilde = _aplicar_normalizado(_aplicar_normalizado(v))
        alineacion = producto_interno(v_tilde, v)
        iteraciones += 1

    av_tilde = multiplicar_matriz_vector(A, v_tilde)
    autovalor = producto_interno(v_tilde, av_tilde)
    return v_tilde, autovalor, iteraciones


def diagonalizar_householder(A: np.ndarray, tol: float = 1e-15, max_iter: int = 1000) -> tuple[np.ndarray, np.ndarray] | tuple[None, None]:
    """Diagonaliza una matriz simétrica A = S * D * S^T mediante potencia y deflación de Householder."""
    if not es_simetrica(A, atol=1e-8):
        return None, None

    n = A.shape[0]
    if n == 1:
        return np.array([[1.0]], dtype=np.float64), np.array([[A[0, 0]]], dtype=np.float64)

    v1, l1, _ = metodo_potencia_2k(A, tol=tol, max_iter=max_iter)

    e1 = np.zeros_like(v1)
    e1[0] = 1.0
    u = e1 - v1
    denom = producto_interno(u, u)

    if denom < tol:
        h_v1 = np.eye(n, dtype=np.float64)
    else:
        u_col = u.reshape(-1, 1)
        h_v1 = np.eye(n, dtype=np.float64) - 2.0 * multiplicar_matrices(u_col, traspuesta(u_col)) / denom

    B = multiplicar_matrices(h_v1, multiplicar_matrices(A, traspuesta(h_v1)))
    B = (B + traspuesta(B)) / 2.0
    B[np.abs(B) < tol] = 0.0

    if n == 2:
        return h_v1, B

    a_tilde = B[1:, 1:]
    s_tilde, d_tilde = diagonalizar_householder(a_tilde, tol=tol, max_iter=max_iter)

    D = np.eye(n, dtype=np.float64)
    D[0, 0] = l1
    D[1:, 1:] = d_tilde

    S = np.eye(n, dtype=np.float64)
    S[1:, 1:] = s_tilde
    S = multiplicar_matrices(h_v1, S)

    return S, D


def svd_reducida(A: np.ndarray, k: int | str = "max", tol: float = 1e-15) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Calcula la descomposición en valores singulares (SVD) reducida A = U * diag(S) * V^T."""
    A = np.asarray(A, dtype=np.float64)
    m, n = A.shape
    transpuesta_original = False

    if m < n:
        A = traspuesta(A)
        transpuesta_original = True
        m, n = A.shape

    k_max = n if k == "max" else min(int(k), n)

    hat_sig = np.zeros(k_max, dtype=np.float64)
    hat_v = np.zeros((n, k_max), dtype=np.float64)
    hat_u = np.zeros((m, k_max), dtype=np.float64)

    ata = multiplicar_matrices(traspuesta(A), A)
    S, D = diagonalizar_householder(ata)

    j = 0
    while j < k_max and D[j, j] > tol:
        hat_sig[j] = np.sqrt(D[j, j])
        hat_v[:, j] = S[:, j]
        hat_u[:, j] = multiplicar_matriz_vector(A, hat_v[:, j]) / hat_sig[j]
        j += 1

    hat_sig = hat_sig[:j]
    hat_v = hat_v[:, :j]
    hat_u = hat_u[:, :j]

    if transpuesta_original:
        return hat_v, hat_sig, hat_u

    return hat_u, hat_sig, hat_v


# Fin.