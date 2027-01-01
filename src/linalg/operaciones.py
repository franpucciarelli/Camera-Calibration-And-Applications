"""Operaciones fundamentales de álgebra lineal implementadas desde cero."""

import numpy as np


def es_cuadrada(matriz: np.ndarray) -> bool:
    """Verifica si una matriz 2D es cuadrada y no vacía."""
    if matriz.ndim != 2 or matriz.shape[0] == 0:
        return False
    return matriz.shape[0] == matriz.shape[1]


def traspuesta(matriz: np.ndarray) -> np.ndarray:
    """Calcula la traspuesta de una matriz 2D o convierte un vector 1D en columna."""
    if matriz.ndim == 1:
        n = matriz.shape[0]
        res = np.zeros((n, 1), dtype=np.float64)
        res[:, 0] = matriz[:]
        return res

    filas, columnas = matriz.shape
    res = np.zeros((columnas, filas), dtype=np.float64)
    for i in range(filas):
        res[:, i] = matriz[i, :]
    return res


def es_simetrica(matriz: np.ndarray, atol: float = 1e-12) -> bool:
    """Verifica si una matriz es simétrica dentro de una tolerancia absoluta."""
    if matriz is None or matriz.ndim != 2:
        return False

    filas, columnas = matriz.shape
    if filas != columnas:
        return False

    for i in range(filas):
        for j in range(i + 1, columnas):
            if np.abs(matriz[i, j] - matriz[j, i]) > atol:
                return False
    return True


def producto_interno(x1: np.ndarray, x2: np.ndarray) -> float:
    """Calcula el producto interno euclidiano entre dos vectores 1D."""
    if len(x1) != len(x2):
        raise ValueError("Los vectores deben tener la misma dimensión para el producto interno.")

    res = np.float64(0.0)
    for i in range(len(x1)):
        res += np.float64(x1[i] * x2[i])
    return float(res)


def producto_vectorial(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Calcula el producto vectorial (cruz) entre dos vectores en R^3."""
    if len(u) != 3 or len(v) != 3:
        raise ValueError("El producto vectorial solo está definido para vectores de dimensión 3.")

    return np.array([
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ], dtype=np.float64)


def determinante_3x3(matriz: np.ndarray) -> float:
    """Calcula el determinante de una matriz 3x3 por expansión de cofactores."""
    if matriz.shape != (3, 3):
        raise ValueError("La matriz debe tener dimensión 3x3.")

    return float(
        matriz[0, 0] * (matriz[1, 1] * matriz[2, 2] - matriz[1, 2] * matriz[2, 1])
        - matriz[0, 1] * (matriz[1, 0] * matriz[2, 2] - matriz[1, 2] * matriz[2, 0])
        + matriz[0, 2] * (matriz[1, 0] * matriz[2, 1] - matriz[1, 1] * matriz[2, 0])
    )


def multiplicar_matrices(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Multiplica dos matrices 2D (si B es 1D, lo interpreta como vector columna)."""
    if B.ndim == 1:
        B = B.reshape(-1, 1)

    filas_a, cols_a = A.shape
    filas_b, cols_b = B.shape

    if cols_a != filas_b:
        raise ValueError("Dimensiones incompatibles para la multiplicación matricial.")

    C = np.zeros((filas_a, cols_b), dtype=np.float64)
    for i in range(filas_a):
        for j in range(cols_b):
            suma = np.float64(0.0)
            for k in range(cols_a):
                suma += np.float64(A[i, k] * B[k, j])
            C[i, j] = suma
    return C


def multiplicar_matriz_vector(A: np.ndarray, x: np.ndarray, retornar_1d: bool = True) -> np.ndarray:
    """Calcula el producto matriz-vector A * x."""
    n_filas, n_cols = A.shape
    forma_x = x.shape

    if len(forma_x) == 2:
        f, c = forma_x
        if c == 1:
            x = x[:, 0]
        elif f == 1:
            x = x[0, :]
        else:
            raise ValueError("El segundo argumento no es un vector válido.")
    elif len(forma_x) != 1:
        raise ValueError("El segundo argumento no es un vector válido.")

    if len(x) != n_cols:
        raise ValueError("Dimensiones incompatibles para el producto A * x.")

    res = np.zeros((n_filas, 1), dtype=np.float64)
    for i in range(n_filas):
        fila_i = A[i]
        suma = np.float64(0.0)
        for j in range(n_cols):
            suma += fila_i[j] * x[j]
        res[i, 0] = suma

    return res[:, 0] if retornar_1d else res


def norma(x: np.ndarray, p: int | str = 2) -> float:
    """Calcula la norma p de un vector (admite enteros positivos o 'inf')."""
    x = np.asarray(x, dtype=np.float64)

    if p == "inf":
        max_val = np.float64(0.0)
        for val in x:
            abs_val = np.abs(val)
            if abs_val > max_val:
                max_val = abs_val
        return float(max_val)

    suma = np.float64(0.0)
    for val in x:
        suma += np.abs(val) ** p
    return float(suma ** (1.0 / p))


def matrices_iguales(A: np.ndarray, B: np.ndarray, tol: float = 1e-12) -> bool:
    """Compara si dos matrices son numéricamente iguales dentro de una tolerancia."""
    A = np.asarray(A, dtype=np.float64)
    B = np.asarray(B, dtype=np.float64)

    if A.shape != B.shape:
        return False

    return bool(np.all(np.abs(A - B) <= tol))


# Fin.