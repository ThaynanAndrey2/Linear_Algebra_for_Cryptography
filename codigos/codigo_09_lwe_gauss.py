"""Código 9 · LWE sem erro cai com eliminação gaussiana; com erro, não (Capítulo 8).

Também implementa a cifra de Regev de 1 bit (Seção 8.3): decifra certo
enquanto |r^T e| < q/4.

    python -m codigos.codigo_09_lwe_gauss
"""
import numpy as np

from codigos.comum import posto_mod, resolver_mod


def instancia(n=8, m=16, q=97, seed=0):
    rng = np.random.default_rng(seed)
    s = rng.integers(0, q, n)
    A = rng.integers(0, q, (m, n))
    e = rng.integers(-2, 3, m)
    return A, s, e


def ataque_gauss(A, b, q):
    n = A.shape[1]
    return np.array(resolver_mod(A[:n].tolist(), b[:n].tolist(), q))


def residuo_centrado(A, s, b, q):
    """max |A s - b| com representantes em (-q/2, q/2]."""
    return int(np.abs((A @ s - b + q // 2) % q - q // 2).max())


class Regev:
    """Cifra de Regev: pública (A, b = A s + e), privada s."""

    def __init__(self, n=32, m=64, q=3329, seed=1):
        self.rng = np.random.default_rng(seed)
        self.q = q
        self.s = self.rng.integers(0, q, n)
        self.A = self.rng.integers(0, q, (m, n))
        self.e = self.rng.integers(-2, 3, m)
        self.b = (self.A @ self.s + self.e) % q

    def cifrar(self, mu):
        r = self.rng.integers(0, 2, len(self.b))
        return r @ self.A % self.q, (r @ self.b + mu * (self.q // 2)) % self.q

    def bruto(self, cifra):
        u, v = cifra
        return (v - u @ self.s) % self.q          # = r^T e + mu ⌊q/2⌋

    def decifrar(self, cifra):
        x = self.bruto(cifra)
        return int(self.q // 4 < x < 3 * self.q // 4)


def main():
    q = 97
    A, s, e = instancia(q=q)
    n = A.shape[1]
    print("posto de A[:n] sobre Z_97:", posto_mod(A[:n].tolist(), q))
    b = A @ s % q
    print("sem erro, Gauss recupera s:", np.array_equal(ataque_gauss(A, b, q), s))   # True
    b_err = (A @ s + e) % q
    chute = ataque_gauss(A, b_err, q)
    print("com erro, Gauss recupera s:", np.array_equal(chute, s),
          "| resíduo máximo do chute:", residuo_centrado(A, chute, b_err, q),
          "(o verdadeiro s deixa resíduo", residuo_centrado(A, s, b_err, q), ")")

    regev = Regev()
    bits = [int(x) for x in np.random.default_rng(9).integers(0, 2, 200)]
    print("Regev decifra 200 bits:", [regev.decifrar(regev.cifrar(m)) for m in bits] == bits)
    print("Exercício 8.3: maior m seguro com erros em {-2..2} e q = 3329:", (3329 / 4 - 1e-9) // 2)


if __name__ == "__main__":
    main()
