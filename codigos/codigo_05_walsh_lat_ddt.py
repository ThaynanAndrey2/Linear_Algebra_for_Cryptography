"""Código 5 · LAT e tabela de diferenças da S-box do AES pela transformada de Walsh (Capítulo 4).

LAT(a, b) = #{x : a·x = b·S(x)} - 128 = W_{b·S}(a) / 2.
A transformada de Walsh–Hadamard rápida custa O(n 2^n), como a FFT.

    python -m codigos.codigo_05_walsh_lat_ddt
"""
import numpy as np

from codigos.comum import sbox_aes


def walsh(f_bits):
    """Transformada de Walsh–Hadamard rápida de (-1)^f, f: {0,1}^n -> {0,1}."""
    v = np.array([1 - 2 * b for b in f_bits], dtype=int)
    h = 1
    while h < len(v):
        for i in range(0, len(v), 2 * h):
            a, b = v[i:i + h].copy(), v[i + h:i + 2 * h].copy()
            v[i:i + h], v[i + h:i + 2 * h] = a + b, a - b
        h *= 2
    return v


def paridade(x: int) -> int:
    return bin(x).count("1") & 1


def lat(sbox):
    """Tabela de aproximações lineares: LAT[a][b] (a = máscara de entrada)."""
    return np.array([walsh([paridade(b & sbox[x]) for x in range(256)]) // 2
                     for b in range(256)]).T


def ddt(sbox):
    """Tabela de diferenças: DDT[dx][dy] = #{x : S(x) ^ S(x ^ dx) = dy}."""
    D = np.zeros((256, 256), int)
    for x in range(256):
        for dx in range(256):
            D[dx, sbox[x] ^ sbox[x ^ dx]] += 1
    return D


def empilhamento(vieses):
    """Lema do empilhamento: viés total = 2^{k-1} · prod(viés_i)."""
    return 2 ** (len(vieses) - 1) * np.prod(vieses)


def main():
    sbox = sbox_aes()
    L = lat(sbox)
    maximo = np.abs(L[1:, 1:]).max()
    print("max |LAT| =", maximo, "-> viés 2^%d, correlação 2^%d"
          % (np.log2(maximo / 256), np.log2(2 * maximo / 256)))         # 16 -> 2^-4, 2^-3
    D = ddt(sbox)
    print("max DDT =", D[1:].max(), "-> probabilidade diferencial 2^%d"
          % np.log2(D[1:].max() / 256))                                   # 4 -> 2^-6
    print("Exemplo 4.5: três S-boxes com viés 2^-4 ->", "2^%d" % np.log2(empilhamento([2**-4] * 3)))


if __name__ == "__main__":
    main()
