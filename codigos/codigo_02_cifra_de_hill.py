"""Código 2 · Cifra de Hill 2×2 e o ataque de texto claro conhecido (Capítulo 3).

Teorema 3.2: se C = K P (mod 26) e P é invertível módulo 26, então
K = C P^{-1} (mod 26). Quatro letras conhecidas bastam para uma chave 2×2.

    python -m codigos.codigo_02_cifra_de_hill
"""
from math import gcd

import numpy as np


def inv_mod_matriz2(K, m):
    """Inversa de uma matriz 2×2 módulo m (exige mdc(det, m) = 1)."""
    a, b, c, d = int(K[0][0]), int(K[0][1]), int(K[1][0]), int(K[1][1])
    det = (a * d - b * c) % m
    if gcd(det, m) != 1:
        raise ValueError(f"det = {det} não é invertível módulo {m}")
    det_inv = pow(det, -1, m)
    return np.array([[d, -b], [-c, a]]) * det_inv % m


def texto(s: str) -> np.ndarray:
    """'HELP' -> matriz 2×k cujas colunas são os blocos (A=0, ..., Z=25)."""
    return np.array([ord(ch) - 65 for ch in s]).reshape(-1, 2).T


def letras(M: np.ndarray) -> str:
    return "".join(chr(int(v) + 65) for v in M.T.ravel())


def cifrar(K, s: str) -> str:
    return letras(np.array(K) @ texto(s) % 26)


def decifrar(K, s: str) -> str:
    return letras(inv_mod_matriz2(K, 26) @ texto(s) % 26)


def ataque_texto_claro(claro: str, cifrado: str) -> np.ndarray:
    """Recupera K a partir de 2 blocos conhecidos (P invertível módulo 26)."""
    return texto(cifrado) @ inv_mod_matriz2(texto(claro), 26) % 26


def main():
    K = np.array([[3, 3], [2, 5]])                      # chave secreta, det = 9
    C = cifrar(K, "HELP")
    print("HELP ->", C)                                 # HIAT
    print("decifrado:", decifrar(K, C))
    print("chave recuperada:", ataque_texto_claro("HELP", C).tolist())  # [[3, 3], [2, 5]]
    print("Exercício 3.1: TEXT ->", cifrar(K, "TEXT"))  # RGWL


if __name__ == "__main__":
    main()
