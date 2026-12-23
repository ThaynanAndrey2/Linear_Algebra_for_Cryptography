"""Código 6 · Código de Hamming [7, 4] e correção de um erro por síndrome (Capítulo 5).

A síndrome s = H r^T = H e^T depende só do erro; para um erro único na
posição j, ela é a j-ésima coluna de H.

    python -m codigos.codigo_06_hamming_sindrome
"""
from math import comb, log2

import numpy as np

P = np.array([[1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 1]])
G = np.hstack([np.eye(4, dtype=int), P])      # G = [I | P]
H = np.hstack([P.T, np.eye(3, dtype=int)])    # H = [P^T | I]  (sobre F_2, -P^T = P^T)


def codificar(m):
    return np.array(m) @ G % 2


def corrigir(r):
    """Corrige até 1 erro. Devolve (palavra corrigida, síndrome, posição ou None)."""
    r = np.array(r).copy()
    sind = H @ r % 2
    if not sind.any():
        return r, sind, None
    pos = next(j for j in range(7) if (H[:, j] == sind).all())
    r[pos] ^= 1
    return r, sind, pos


def log2_prange(n, k, t):
    """log2 do número esperado de tentativas do ataque de Prange (5.2)."""
    return log2(comb(n, k)) - log2(comb(n - t, k))


def main():
    assert not (G @ H.T % 2).any()                 # G H^T = 0
    m = [1, 0, 1, 1]
    c = codificar(m)
    r = c.copy(); r[2] ^= 1                         # o canal troca o bit 2
    corrigida, sind, pos = corrigir(r)
    print(c, sind, pos, (corrigida == c).all())     # [1 0 1 1 0 1 0] [0 1 1] 2 True

    r2 = c.copy(); r2[0] ^= 1; r2[5] ^= 1           # Exercício 5.2: dois erros
    errada, sind2, pos2 = corrigir(r2)
    print("dois erros: síndrome", sind2, "aponta a posição", pos2,
          "-> bits errados depois da 'correção':", int((errada != c).sum()))

    print("Exercício 5.4: Prange no Classic McEliece ~ 2^%.0f tentativas"
          % log2_prange(3488, 2720, 64))


if __name__ == "__main__":
    main()
