"""Código 10 · Matriz negacíclica e a NTT como diagonalização, com q = 17 e n = 8 (Capítulo 8).

Em R_q = Z_q[x]/(x^n + 1), multiplicar por a(x) é a matriz negacíclica M_a.
A NTT (Vandermonde nas raízes de x^n + 1) diagonaliza TODAS as M_a de uma
vez: T M_a T^{-1} = diag(a(ζ), a(ζ³), ..., a(ζ^{2n-1})).

    python -m codigos.codigo_10_negaciclica_ntt
"""
import numpy as np

from codigos.comum import inversa_mod


def negaciclica(a, q):
    """Matriz da multiplicação por a(x) em Z_q[x]/(x^n + 1)."""
    n = len(a)
    M = np.zeros((n, n), int)
    for j in range(n):                     # coluna j = a(x) * x^j
        for i in range(n):
            k = i + j
            sinal = -1 if k >= n else 1    # x^n = -1
            M[k % n, j] = (M[k % n, j] + sinal * a[i]) % q
    return M


def mult_polinomio(a, b, q):
    n, c = len(a), [0] * len(a)
    for i in range(n):
        for j in range(n):
            k = i + j
            c[k % n] = (c[k % n] + (-1 if k >= n else 1) * a[i] * b[j]) % q
    return np.array(c)


def ordem_mod(g, q):
    k, x = 1, g % q
    while x != 1:
        x, k = x * g % q, k + 1
    return k


def matriz_ntt(zeta, n, q):
    pontos = [pow(zeta, 2 * k + 1, q) for k in range(n)]
    return np.array([[pow(w, j, q) for j in range(n)] for w in pontos]), pontos


def main():
    q, n = 17, 8
    a, b = np.arange(1, 9), np.array([3, 0, 1, 0, 0, 2, 0, 5])
    assert (negaciclica(a, q) @ b % q == mult_polinomio(a, b, q)).all()
    print("M_a · b = a(x)·b(x) em R_q: ok")

    zeta = 3                                 # 3 tem ordem 16 módulo 17
    assert ordem_mod(zeta, q) == 2 * n
    T, pontos = matriz_ntt(zeta, n, q)
    D = T @ negaciclica(a, q) @ np.array(inversa_mod(T.tolist(), q)) % q
    print("entradas fora da diagonal:", np.count_nonzero(D - np.diag(np.diag(D))))  # 0
    print("diagonal:          ", np.diag(D).tolist())
    print("a nas raízes ζ^(2k+1):", [int(np.polyval(a[::-1], w) % q) for w in pontos])

    print("Exercício 8.4: ordem de 17 módulo 3329 =", ordem_mod(17, 3329),
          "| 3328 =", "2^8 · 13" if 3328 == 2 ** 8 * 13 else "?")


if __name__ == "__main__":
    main()
