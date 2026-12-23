"""Código 7 · GGH de brinquedo: Babai decifra com a base boa e falha com a ruim (Capítulo 7).

Chave privada: base boa V. Chave pública: base ruim W = V U, com U
unimodular (det U = ±1), que gera o MESMO reticulado.

    python -m codigos.codigo_07_ggh_babai
"""
import numpy as np


def babai_arredonda(B, t):
    """Babai por arredondamento: v = B round(B^{-1} t). Base nas COLUNAS de B."""
    return B @ np.round(np.linalg.solve(B, t))


def chaves_ggh():
    V = np.array([[17, 3, -2], [-1, 15, 4], [2, -3, 19]]).T           # quase ortogonal
    U = np.array([[1, 3, 2], [0, 1, 4], [0, 0, 1]]) @ np.array([[1, 0, 0], [5, 1, 0], [-3, 2, 1]])
    return V, U, V @ U


def cifrar(W, m, e):
    return W @ m + e                               # ponto do reticulado + erro pequeno


def decifrar(B, W, c):
    v = babai_arredonda(B, c)
    return np.round(np.linalg.solve(W, v)).astype(int)


def razao_hadamard(B):
    """(|det B| / prod ||b_i||)^{1/n}: perto de 1 para bases boas (7.2)."""
    n = B.shape[1]
    return (abs(np.linalg.det(B)) / np.prod(np.linalg.norm(B, axis=0))) ** (1 / n)


def main():
    rng = np.random.default_rng(5)
    V, U, W = chaves_ggh()
    m = np.array([3, -7, 2])                       # mensagem
    e = rng.choice([-2, 2], 3)                     # erro pequeno
    c = cifrar(W, m, e)
    print("mensagem:", m)
    for nome, B in [("base boa ", V), ("base ruim", W)]:
        print(nome, "->", decifrar(B, W, c), f"(razão de Hadamard {razao_hadamard(B):.3f})")
    print("det U =", round(np.linalg.det(U)))


if __name__ == "__main__":
    main()
