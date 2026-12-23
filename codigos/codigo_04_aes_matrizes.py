"""Código 4 · A S-box do AES pela matriz afim e a verificação de M M^{-1} = I (Capítulo 4).

Também calcula o número de ramificação (Definição 4.2) da MixColumns,
que vale 5: o máximo possível para uma matriz 4×4.

    python -m codigos.codigo_04_aes_matrizes
"""
from functools import reduce
from itertools import product

from codigos.comum import gmul, sbox_aes

MC = [[2, 3, 1, 1], [1, 2, 3, 1], [1, 1, 2, 3], [3, 1, 1, 2]]
IMC = [[14, 11, 13, 9], [9, 14, 11, 13], [13, 9, 14, 11], [11, 13, 9, 14]]


def matmul_gf(X, Y):
    """Produto de matrizes sobre GF(2^8): soma = XOR, produto = gmul."""
    return [[reduce(lambda u, v: u ^ v, (gmul(X[i][k], Y[k][j]) for k in range(len(Y))))
             for j in range(len(Y[0]))] for i in range(len(X))]


def aplicar(M, x):
    return [reduce(lambda u, v: u ^ v, (gmul(M[i][k], x[k]) for k in range(4))) for i in range(4)]


def numero_de_ramificacao(M, valores=range(256)):
    """min_{x≠0} wt(x) + wt(Mx), com o peso contado em bytes não nulos.

    Busca exaustiva sobre vetores com até 2 bytes não nulos (já atinge o
    mínimo 5 para o AES; a busca completa teria 2^32 vetores).
    """
    melhor = 9
    for posicoes in [(i,) for i in range(4)] + [(i, j) for i in range(4) for j in range(i + 1, 4)]:
        for vals in product(range(1, 256), repeat=len(posicoes)):
            x = [0] * 4
            for p, v in zip(posicoes, vals):
                x[p] = v
            peso = len(posicoes) + sum(1 for y in aplicar(M, x) if y)
            melhor = min(melhor, peso)
    return melhor


def main():
    sbox = sbox_aes()
    print("S(0x00) =", hex(sbox[0x00]), " S(0x53) =", hex(sbox[0x53]))   # 0x63 0xed
    print("é permutação:", sorted(sbox) == list(range(256)))
    print("MC · MC^{-1} =", matmul_gf(MC, IMC))                          # identidade
    print("número de ramificação da MixColumns:", numero_de_ramificacao(MC))  # 5


if __name__ == "__main__":
    main()
