"""Funções reaproveitadas por vários programas do guia.

* escalonar_mod / resolver_mod / inversa_mod: o Código 1 (Capítulo 3).
* gmul / ginv / sbox_aes: a aritmética de GF(2^8) do Código 4 (Capítulo 4).

Implementações didáticas: nunca as use para proteger dados reais.
"""
from __future__ import annotations

from functools import lru_cache


# --------------------------------------------------------------------------
# Eliminação gaussiana sobre Z_p (Código 1)
# --------------------------------------------------------------------------
def escalonar_mod(M, p):
    """Forma escalonada reduzida de M (lista de listas) sobre Z_p, p primo.

    Devolve (R, pivos): a matriz reduzida e as colunas dos pivôs.
    O número de pivôs é o posto de M sobre F_p.
    """
    M = [[int(x) % p for x in linha] for linha in M]
    linhas, colunas = len(M), len(M[0])
    pivos, r = [], 0
    for c in range(colunas):
        piv = next((i for i in range(r, linhas) if M[i][c]), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]                       # troca de linhas
        inv = pow(M[r][c], -1, p)
        M[r] = [x * inv % p for x in M[r]]                # pivô vira 1
        for i in range(linhas):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        pivos.append(c)
        r += 1
        if r == linhas:
            break
    return M, pivos


def posto_mod(M, p) -> int:
    return len(escalonar_mod(M, p)[1])


def resolver_mod(A, b, p):
    """Uma solução de A x = b sobre Z_p.

    Levanta ValueError se o sistema for incompatível (Exercício 3.4):
    isso acontece exatamente quando um pivô cai na coluna de b.
    As variáveis livres recebem 0.
    """
    n = len(A[0])
    R, pivos = escalonar_mod([list(linha) + [bi] for linha, bi in zip(A, b)], p)
    if n in pivos:
        raise ValueError("sistema incompatível")
    x = [0] * n
    for i, c in enumerate(pivos):
        x[c] = R[i][n]
    return x


def inversa_mod(M, p):
    """Inversa de M sobre Z_p por Gauss–Jordan em [M | I]."""
    k = len(M)
    R, pivos = escalonar_mod([list(map(int, M[i])) + [int(i == j) for j in range(k)]
                              for i in range(k)], p)
    if pivos[:k] != list(range(k)):
        raise ValueError("matriz não invertível módulo p")
    return [linha[k:] for linha in R]


# --------------------------------------------------------------------------
# Aritmética em GF(2^8) = F_2[x]/(x^8 + x^4 + x^3 + x + 1)  (Código 4)
# --------------------------------------------------------------------------
def gmul(a: int, b: int) -> int:
    """Multiplicação em GF(2^8), polinômio 0x11B (o do AES)."""
    r = 0
    while b:
        if b & 1:
            r ^= a
        a = (a << 1) ^ (0x11B if a & 0x80 else 0)
        b >>= 1
    return r


@lru_cache(maxsize=None)
def ginv(a: int) -> int:
    """Inverso multiplicativo em GF(2^8), com a convenção 0^{-1} := 0."""
    return 0 if a == 0 else next(x for x in range(1, 256) if gmul(a, x) == 1)


def bits(x: int) -> list[int]:
    """Byte -> vetor de F_2^8 (bit menos significativo primeiro)."""
    return [(x >> k) & 1 for k in range(8)]


def num(v) -> int:
    """Vetor de F_2^8 -> byte."""
    return int(sum(int(b) << k for k, b in enumerate(v)))


# Matriz afim da S-box: linha i tem 1s nas colunas i, i+4, i+5, i+6, i+7 (mod 8)
MATRIZ_AFIM = [[1 if (j - i) % 8 in (0, 4, 5, 6, 7) else 0 for j in range(8)]
               for i in range(8)]


@lru_cache(maxsize=1)
def sbox_aes() -> tuple[int, ...]:
    """S(x) = A·x^{-1} + 0x63, com x^{-1} em GF(2^8) visto como vetor de F_2^8."""
    tabela = []
    for x in range(256):
        v = bits(ginv(x))
        y = [(sum(MATRIZ_AFIM[i][j] * v[j] for j in range(8)) + c) % 2
             for i, c in enumerate(bits(0x63))]
        tabela.append(num(y))
    return tuple(tabela)
