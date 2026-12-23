"""Código 13 · FGSM num modelo linear e o limite de Lipschitz de uma rede de duas camadas (Capítulo 12).

max_{||η||_∞ ≤ ε} w^T η = ε ||w||_1, atingido em η = ε sign(w) (dualidade de Hölder).
||f(x) - f(y)|| ≤ (prod ||W_l||_2) ||x - y|| para ativações 1-Lipschitz.

    python -m codigos.codigo_13_fgsm_lipschitz
"""
import numpy as np


def fgsm_linear(w, eps):
    return eps * np.sign(w)


def raio_certificado(normas_espectrais, margem):
    """Nenhuma perturbação com ||η||_2 < margem / Lip muda a classe."""
    return margem / np.prod(normas_espectrais)


def gradientes_integrados(f_grad, x, x_ref, passos=200):
    """IG_i = (x_i - x'_i) ∫ ∂f/∂x_i (x' + α(x - x')) dα  (regra do ponto médio)."""
    alphas = (np.arange(passos) + 0.5) / passos
    grads = np.array([f_grad(x_ref + a * (x - x_ref)) for a in alphas])
    return (x - x_ref) * grads.mean(axis=0)


def main():
    rng = np.random.default_rng(4)
    d = 100
    w = rng.normal(size=d)
    x = rng.normal(size=d)
    x -= (w @ x + 3.0) / (w @ w) * w               # ponto "malicioso" com escore w·x = -3
    print("escore original:", round(w @ x, 3))      # -3.0

    eps = 0.05
    eta = fgsm_linear(w, eps)
    print("ganho do FGSM:", round(w @ (x + eta) - w @ x, 3), "= ε||w||_1 =", round(eps * np.abs(w).sum(), 3))
    print("novo escore:", round(w @ (x + eta), 3), "(cruzou a fronteira)" if w @ (x + eta) > 0 else "")

    W1 = rng.normal(size=(64, d)) / np.sqrt(d)
    W2 = rng.normal(size=(1, 64)) / 8
    f = lambda z: W2 @ np.maximum(W1 @ z, 0)
    lip = np.linalg.norm(W2, 2) * np.linalg.norm(W1, 2)
    razoes = [abs((f(x + dz) - f(x))[0]) / np.linalg.norm(dz)
              for dz in rng.normal(scale=0.01, size=(500, d))]
    print("maior variação medida:", round(max(razoes), 3), "<= limite de Lipschitz", round(lip, 3))

    print("Exercício 12.1: η* =", fgsm_linear(np.array([3, -1, 2]), 0.1), "ganho", round(0.1 * 6, 3))
    print("Exercício 12.4: raio certificado =", round(raio_certificado([2, 1.5, 3], 0.9), 4))
    ig = gradientes_integrados(lambda z: np.array([z[1], z[0]]), np.array([2.0, 3.0]), np.zeros(2))
    print("Exercício 12.3: IG para f = x1·x2 em (2,3):", np.round(ig, 4), "soma =", round(ig.sum(), 4))


if __name__ == "__main__":
    main()
