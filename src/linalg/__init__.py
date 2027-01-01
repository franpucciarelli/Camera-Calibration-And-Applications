"""Paquete de álgebra lineal computacional implementado desde cero."""

from .descomposiciones import (
    calcular_cholesky,
    calcular_ldv,
    calcular_lu,
    diagonalizar_householder,
    es_sdp,
    metodo_potencia_2k,
    qr_householder,
    svd_reducida,
)
from .operaciones import (
    determinante_3x3,
    es_cuadrada,
    es_simetrica,
    matrices_iguales,
    multiplicar_matriz_vector,
    multiplicar_matrices,
    norma,
    producto_interno,
    producto_vectorial,
    traspuesta,
)
from .sistemas import inversa, pseudoinversa, resolver_triangular

__all__ = [
    "calcular_cholesky",
    "calcular_ldv",
    "calcular_lu",
    "determinante_3x3",
    "diagonalizar_householder",
    "es_cuadrada",
    "es_sdp",
    "es_simetrica",
    "inversa",
    "matrices_iguales",
    "metodo_potencia_2k",
    "multiplicar_matriz_vector",
    "multiplicar_matrices",
    "norma",
    "producto_interno",
    "producto_vectorial",
    "pseudoinversa",
    "qr_householder",
    "resolver_triangular",
    "svd_reducida",
    "traspuesta",
]


# Fin.