"""Código 11 · QFT unitária, picos em múltiplos de N/r e autovalores de U_a (Capítulo 10).

Inclui também Grover como rotação no plano span(|w>, |s>) (Seção 10.5).

    python -m codigos.codigo_11_qft_shor_grover
"""
import numpy as np


def qft(N):
    w = np.exp(2j * np.pi / N)
    return np.array([[w ** (j * k) for k in range(N)] for j in range(N)]) / np.sqrt(N)


def estado_periodico(N, r, x0=0):
    psi = np.array([1.0 if x % r == x0 % r else 0.0 for x in range(N)])
    return psi / np.linalg.norm(psi)


def operador_shor_na_orbita(a, Nm):
    """U_a restrita à órbita {1, a, a², ...}: permutação cíclica de tamanho r."""
    orbita = [1]
    while pow(a, len(orbita), Nm) != 1:
        orbita.append(pow(a, len(orbita), Nm))
    r = len(orbita)
    U = np.zeros((r, r))
    for k in range(r):
        U[(k + 1) % r, k] = 1
    return U, orbita


def autovetor_shor(s, orbita):
    """|u_s> = (1/√r) sum_k e^{-2πi s k / r} |a^k mod N>  (coordenadas na órbita)."""
    r = len(orbita)
    return np.array([np.exp(-2j * np.pi * s * k / r) for k in range(r)]) / np.sqrt(r)


def grover(n_itens, marcado, iteracoes):
    """G = (2|s><s| - I)(I - 2|w><w|) aplicada `iteracoes` vezes."""
    psi = np.full(n_itens, 1 / np.sqrt(n_itens))
    for _ in range(iteracoes):
        psi[marcado] *= -1
        psi = 2 * psi.mean() - psi
    return psi


def main():
    N = 16
    F = qft(N)
    print("QFT unitária:", np.allclose(F.conj().T @ F, np.eye(N)))            # True
    prob = np.abs(F @ estado_periodico(N, 4, 1)) ** 2
    print("picos da QFT de um estado de período 4:", np.nonzero(prob > 1e-9)[0])  # [0 4 8 12]

    U, orbita = operador_shor_na_orbita(7, 15)
    print("órbita de 1 sob ×7 mod 15:", orbita)                               # [1, 7, 4, 13]
    print("autovalores de U_7:", np.round(np.linalg.eigvals(U), 6))           # 1, i, -1, -i
    u1 = autovetor_shor(1, orbita)
    print("Exercício 10.3: U_7 |u_1> = i |u_1>:", np.allclose(U @ u1, 1j * u1))
    print("soma dos |u_s>/√r = |1>:",
          np.allclose(sum(autovetor_shor(s, orbita) for s in range(4)) / 2, [1, 0, 0, 0]))

    N_g = 1024
    k = int(np.floor(np.pi / 4 * np.sqrt(N_g)))
    print(f"Grover em N = {N_g}: {k} iterações, P[sucesso] = {grover(N_g, 77, k)[77] ** 2:.4f}")


if __name__ == "__main__":
    main()
