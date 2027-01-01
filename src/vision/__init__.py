"""Algoritmos de calibración de cámara y estimación de pose."""

from .calibracion_2d import (
    armar_matriz_a,
    calcular_matriz_k_2d,
    obtener_pose_2d,
    obtener_q_2d,
    resolver_homografia_4pts,
    resolver_homografia_dlt,
)
from .calibracion_3d import (
    obtener_matrices_calibracion_3d,
    obtener_q_3d,
    resolver_dlt_3d,
)
from .posit import (
    aplicar_posit,
    calcular_lambda_mu,
    calcular_pose_posit,
    evaluar_pose,
)

__all__ = [
    "aplicar_posit",
    "armar_matriz_a",
    "calcular_lambda_mu",
    "calcular_matriz_k_2d",
    "calcular_pose_posit",
    "evaluar_pose",
    "obtener_matrices_calibracion_3d",
    "obtener_pose_2d",
    "obtener_q_2d",
    "obtener_q_3d",
    "resolver_dlt_3d",
    "resolver_homografia_4pts",
    "resolver_homografia_dlt",
]


# Fin.