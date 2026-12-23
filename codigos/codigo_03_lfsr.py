"""Código 3 · LFSR como matriz companheira e recuperação dos coeficientes (Capítulo 4).

Teorema 4.1: 2L bits consecutivos dão um sistema linear L×L (matriz de
Hankel) cuja solução são os coeficientes de realimentação.

    python -m codigos.codigo_03_lfsr
"""
import numpy as np

from codigos.comum import resolver_mod


def lfsr(taps, estado, n):
    """s_{t+L} = sum_i taps[i] * s_{t+i} (mod 2)."""
    s = list(estado)
    while len(s) < n:
        s.append(sum(c * x for c, x in zip(taps, s[-len(taps):])) % 2)
    return s


def matriz_companheira(taps):
    L = len(taps)
    C = np.eye(L, k=1, dtype=int)
    C[-1] = taps
    return C


def recuperar_taps(s, L):
    """Resolve o sistema de Hankel (4.3) com 2L bits da saída."""
    A = [s[i:i + L] for i in range(L)]
    b = [s[i + L] for i in range(L)]
    return resolver_mod(A, b, 2)


def periodo(taps, estado):
    """Menor t > 0 com x_t = x_0 (Exercício 4.4)."""
    C, x0 = matriz_companheira(taps), np.array(estado)
    x, t = C @ x0 % 2, 1
    while not (x == x0).all():
        x, t = C @ x % 2, t + 1
    return t


def main():
    taps = [1, 0, 0, 1, 0]                      # s_{t+5} = s_t + s_{t+3}
    L = len(taps)
    s = lfsr(taps, [1, 0, 0, 0, 0], 20)
    print("saída:", "".join(map(str, s)))

    # O estado avança por multiplicação pela matriz companheira
    C = matriz_companheira(taps)
    assert (C @ np.array(s[3:3 + L]) % 2 == np.array(s[4:4 + L])).all()

    print("taps recuperados com 2L = 10 bits:", recuperar_taps(s, L))  # [1, 0, 0, 1, 0]
    print("período:", periodo(taps, [1, 0, 0, 0, 0]))                  # 31 = 2^5 - 1


if __name__ == "__main__":
    main()
