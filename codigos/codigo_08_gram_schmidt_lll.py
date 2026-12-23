"""Código 8 · Gram–Schmidt exato e LLL com frações (Capítulo 7).

Base LLL-reduzida (δ = 3/4): |μ_ij| ≤ 1/2 e ||b*_k||² ≥ (δ - μ²_{k,k-1}) ||b*_{k-1}||².
Aritmética exata com Fraction: lento, mas sem erros de arredondamento.

    python -m codigos.codigo_08_gram_schmidt_lll
"""
import math
from fractions import Fraction as Fr

import numpy as np


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def gram_schmidt(B):
    """Devolve (B*, μ) com b*_i = b_i - sum_{j<i} μ_ij b*_j. Vetores nas LINHAS."""
    Bs, mu = [], [[Fr(0)] * len(B) for _ in B]
    for i, b in enumerate(B):
        v = [Fr(x) for x in b]
        for j in range(i):
            mu[i][j] = dot(b, Bs[j]) / dot(Bs[j], Bs[j])
            v = [x - mu[i][j] * y for x, y in zip(v, Bs[j])]
        Bs.append(v)
    return Bs, mu


def lll(B, delta=Fr(3, 4), contar_trocas=False):
    B = [list(b) for b in B]
    k, trocas = 1, 0
    while k < len(B):
        for j in range(k - 1, -1, -1):             # redução de tamanho
            _, mu = gram_schmidt(B)
            q = round(mu[k][j])
            if q:
                B[k] = [x - q * y for x, y in zip(B[k], B[j])]
        Bs, mu = gram_schmidt(B)
        if dot(Bs[k], Bs[k]) >= (delta - mu[k][k - 1] ** 2) * dot(Bs[k - 1], Bs[k - 1]):
            k += 1                                  # condição de Lovász ok
        else:
            B[k], B[k - 1] = B[k - 1], B[k]         # troca e volta
            k = max(k - 1, 1)
            trocas += 1
    return (B, trocas) if contar_trocas else B


def eh_lll_reduzida(B, delta=Fr(3, 4)) -> bool:
    Bs, mu = gram_schmidt(B)
    tamanho = all(abs(mu[i][j]) <= Fr(1, 2) for i in range(len(B)) for j in range(i))
    lovasz = all(dot(Bs[k], Bs[k]) >= (delta - mu[k][k - 1] ** 2) * dot(Bs[k - 1], Bs[k - 1])
                 for k in range(1, len(B)))
    return tamanho and lovasz


def razao_hadamard(B):
    Bs, _ = gram_schmidt(B)
    det = math.prod(math.sqrt(dot(v, v)) for v in Bs)          # (6.4): |det B| = prod ||b*_i||
    return (det / math.prod(math.sqrt(dot(b, b)) for b in B)) ** (1 / len(B))


def numero_de_condicao(B):
    s = np.linalg.svd(np.array(B, dtype=float), compute_uv=False)
    return s[0] / s[-1]


def main():
    ruim = [[201, 37, -61], [1648, 297, -500], [-1210, -213, 367]]
    boa, trocas = lll(ruim, contar_trocas=True)
    print("base LLL:", boa, f"({trocas} trocas)")                 # vetores curtos
    print("razão de Hadamard:", round(razao_hadamard(ruim), 4), "->", round(razao_hadamard(boa), 4))
    print("|det| =", round(abs(np.linalg.det(np.array(ruim, dtype=float)))),
          "(a base 'feia' é o próprio Z^3 disfarçado)")
    _, trocas99 = lll(ruim, Fr(99, 100), contar_trocas=True)
    print(f"Exercício 7.4: δ = 0,99 faz {trocas99} trocas (δ = 3/4 fez {trocas})")


if __name__ == "__main__":
    main()
