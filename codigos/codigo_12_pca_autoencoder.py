"""Código 12 · PCA por SVD, pontuação residual e um autoencoder linear que aprende o mesmo subespaço (Capítulo 11).

Teorema 11.1: Q(x) = ||(I - P_k) x||² é a distância ao subespaço normal.
Baldi–Hornik: o autoencoder linear aprende o subespaço das k primeiras
componentes principais (a base dentro dele pode ser qualquer uma).

    python -m codigos.codigo_12_pca_autoencoder
"""
import numpy as np


def telemetria(seed=2, m=2000, d=6, latentes=2, ruido=0.1):
    rng = np.random.default_rng(seed)
    Wl = rng.normal(size=(d, latentes))
    return rng.normal(size=(m, latentes)) @ Wl.T + ruido * rng.normal(size=(m, d)), rng


def pca(X, k):
    mu = X.mean(axis=0)
    U, S, Vt = np.linalg.svd(X - mu, full_matrices=False)
    return mu, S, Vt, Vt[:k].T @ Vt[:k]


def residuo(x, mu, Pk):
    z = x - mu
    return float(np.linalg.norm(z - Pk @ z))


def mahalanobis(x, mu, Sigma):
    z = x - mu
    return float(np.sqrt(z @ np.linalg.solve(Sigma, z)))


def treinar_autoencoder(Xc, k, rng, passos=3000, taxa=0.05):
    d = Xc.shape[1]
    E = rng.normal(scale=0.1, size=(k, d))
    D = rng.normal(scale=0.1, size=(d, k))
    for _ in range(passos):
        Z = Xc @ E.T
        R = Z @ D.T - Xc                           # erro de reconstrução
        gD = R.T @ Z / len(Xc)
        gE = (R @ D).T @ Xc / len(Xc)
        D -= taxa * gD
        E -= taxa * gE
    return E, D


def cossenos_angulos_principais(A, B):
    Qa, _ = np.linalg.qr(A)
    Qb, _ = np.linalg.qr(B)
    return np.linalg.svd(Qa.T @ Qb, compute_uv=False)


def main():
    X, rng = telemetria()
    mu, S, Vt, Pk = pca(X, 2)
    print("variância explicada:", np.round(S ** 2 / (S ** 2).sum(), 3))   # 2 componentes ~ tudo
    normal, anomalo = X[0], X[0] + 1.5 * Vt[4]                            # foge do subespaço
    print("resíduo: normal", round(residuo(normal, mu, Pk), 3), "| anômalo", round(residuo(anomalo, mu, Pk), 3))

    E, D = treinar_autoencoder(X - mu, 2, rng)
    print("cossenos entre o subespaço do autoencoder e o da PCA:",
          np.round(cossenos_angulos_principais(D, Vt[:2].T), 4))          # ~ [1, 1]

    print("Exercício 11.4: d_M =", round(mahalanobis(np.ones(2), np.zeros(2), np.diag([4, 0.01])), 2),
          "contra euclidiana", round(float(np.sqrt(2)), 2))


if __name__ == "__main__":
    main()
