"""Gera as 11 figuras do guia (PNG) nesta pasta.

Uso, a partir da raiz do repositório:  python -m figuras.gerar_figuras
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Polygon, Rectangle, Circle

from codigos.comum import escalonar_mod, sbox_aes
from codigos.codigo_05_walsh_lat_ddt import lat
from codigos.codigo_09_lwe_gauss import Regev
from codigos.codigo_11_qft_shor_grover import qft, estado_periodico
from codigos.codigo_12_pca_autoencoder import telemetria, pca

OUT = Path(__file__).parent
AZ, LA, VE, RO, CI, VM = "#1F5A8C", "#E8871E", "#2E8B57", "#7B4FA0", "#888888", "#C0392B"
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})


def salvar(fig, nome):
    fig.tight_layout()
    fig.savefig(OUT / f"{nome}.png", dpi=130)
    plt.close(fig)
    print("ok", nome)


def seta(ax, v, cor, rot=None, origem=(0, 0), lw=2):
    ax.annotate("", xy=(origem[0] + v[0], origem[1] + v[1]), xytext=origem,
                arrowprops=dict(arrowstyle="-|>", color=cor, lw=lw))
    if rot:
        ax.text(origem[0] + v[0] * 1.08, origem[1] + v[1] * 1.08, rot, color=cor, fontsize=11)


# Figura 2.1 — transformação linear leva a grade em outra grade
def fig_2_1():
    A = np.array([[2, 1], [1, 2]])
    fig, axs = plt.subplots(1, 2, figsize=(8, 4))
    for ax, M, tit in [(axs[0], np.eye(2), "antes: base canônica"),
                       (axs[1], A, "depois de $A = [[2, 1], [1, 2]]$")]:
        for t in range(-3, 4):
            for P in ([[t, -3], [t, 3]], [[-3, t], [3, t]]):
                p = M @ np.array(P).T
                ax.plot(p[0], p[1], color="#ccc", lw=.8)
        ax.add_patch(Polygon((M @ np.array([[0, 0], [1, 0], [1, 1], [0, 1]]).T).T, color=LA, alpha=.3))
        seta(ax, M @ [1, 0], AZ, "$Ae_1$" if M is A else "$e_1$")
        seta(ax, M @ [0, 1], VM, "$Ae_2$" if M is A else "$e_2$")
        ax.set_xlim(-3.5, 4.5); ax.set_ylim(-3.5, 4.5); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(tit, fontsize=10)
    seta(axs[1], [2.1, 2.1], VE, "$\\lambda=3$", lw=1.5)
    seta(axs[1], [1.4, -1.4], RO, "$\\lambda=1$", lw=1.5)
    axs[1].text(-3.3, -3.3, "det A = 3: áreas multiplicadas por 3", fontsize=9)
    salvar(fig, "fig_2_1_transformacao_linear")


# Figura 3.1 — eliminação gaussiana sobre F_2
def fig_3_1():
    rng = np.random.default_rng(7)
    M = rng.integers(0, 2, (10, 14))
    R, pivos = escalonar_mod(M.tolist(), 2)
    R = np.array(R)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
    cmap = ListedColormap(["#f4f4f4", AZ])
    for ax, X, tit in [(axs[0], M, "matriz aleatória sobre $\\mathbb{F}_2$"),
                       (axs[1], R, f"forma escalonada reduzida (posto {len(pivos)})")]:
        ax.imshow(X, cmap=cmap, vmin=0, vmax=1)
        ax.set_xticks(np.arange(-.5, 14, 1), minor=True); ax.set_yticks(np.arange(-.5, 10, 1), minor=True)
        ax.grid(which="minor", color="white", lw=1); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(tit, fontsize=10)
    for i, c in enumerate(pivos):
        axs[1].add_patch(Rectangle((c - .5, i - .5), 1, 1, fill=False, ec=LA, lw=2.5))
    salvar(fig, "fig_3_1_eliminacao_gaussiana_f2")


# Figura 4.1 — LAT da S-box do AES
def fig_4_1():
    L = np.abs(lat(sbox_aes()))
    L[0, 0] = 0
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    im = axs[0].imshow(L, cmap="magma", interpolation="nearest")
    fig.colorbar(im, ax=axs[0], fraction=.046)
    axs[0].set_xlabel("máscara de saída $b$"); axs[0].set_ylabel("máscara de entrada $a$")
    axs[0].set_title("$|\\mathrm{LAT}(a,b)|$ da S-box do AES", fontsize=10)
    vals = L[1:, 1:].ravel()
    cont = np.bincount(vals)
    axs[1].bar(np.arange(len(cont))[cont > 0], cont[cont > 0], color=AZ, width=1.4)
    axs[1].set_yscale("log"); axs[1].set_xticks(range(0, 17, 2)); axs[1].set_xlabel("$|\\mathrm{LAT}(a,b)|$, $a,b\\neq0$")
    axs[1].set_ylabel("quantidade (escala log)")
    axs[1].set_title("máximo 16: viés $\\leq 2^{-4}$, correlação $\\leq 2^{-3}$", fontsize=10)
    salvar(fig, "fig_4_1_lat_aes")


# Figura 6.1 — projeção ortogonal e mínimos quadrados
def fig_6_1():
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    ax = axs[0]
    a, b = np.array([4, 1.5]), np.array([1.6, 3.2])
    p = (a @ b) / (a @ a) * a
    ax.plot([-1, 5.5], [-1 * a[1] / a[0], 5.5 * a[1] / a[0]], color="#ccc")
    seta(ax, a, AZ, "$a$"); seta(ax, b, VM, "$b$"); seta(ax, p, LA)
    ax.text(p[0] - .4, p[1] - .55, "$\\mathrm{proj}_a b$", color=LA)
    ax.plot([b[0], p[0]], [b[1], p[1]], "--", color=CI)
    ax.text((b[0] + p[0]) / 2 + .1, (b[1] + p[1]) / 2, "$b-p\\perp a$", fontsize=10)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title("projeção ortogonal", fontsize=10)
    ax = axs[1]
    rng = np.random.default_rng(3)
    x = np.linspace(0, 10, 14); y = 0.8 * x + 1 + rng.normal(scale=1.2, size=x.size)
    M = np.column_stack([np.ones_like(x), x])
    beta = np.linalg.solve(M.T @ M, M.T @ y)
    for xi, yi in zip(x, y):
        ax.plot([xi, xi], [yi, beta[0] + beta[1] * xi], color=LA, lw=1.2)
    ax.scatter(x, y, color=AZ, zorder=3); ax.plot(x, M @ beta, color=VM, lw=2)
    ax.set_title("mínimos quadrados: $\\hat\\beta=(M^\\top M)^{-1}M^\\top y$", fontsize=10)
    salvar(fig, "fig_6_1_projecao_minimos_quadrados")


def pontos_reticulado(B, lim):
    pts = [B @ np.array([i, j]) for i in range(-25, 26) for j in range(-25, 26)]
    return np.array([p for p in pts if abs(p[0]) <= lim and abs(p[1]) <= lim])


BOA = np.array([[2.0, 0.6], [0.4, 1.8]])            # colunas b1, b2
RUIM = BOA @ np.array([[3, 2], [4, 3]])              # det = 1: mesmo reticulado


# Figura 7.1 — base boa e base ruim do mesmo reticulado
def fig_7_1():
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.2))
    det = abs(np.linalg.det(BOA))
    for ax, B, tit in [(axs[0], BOA, f"base boa   (det $\\mathcal{{L}}$ = {det:.2f})"),
                       (axs[1], RUIM, "base ruim (mesmo reticulado, mesma área)")]:
        pts = pontos_reticulado(BOA, 11)
        ax.scatter(pts[:, 0], pts[:, 1], s=10, color="#555")
        ax.add_patch(Polygon([[0, 0], B[:, 0], B[:, 0] + B[:, 1], B[:, 1]], color=LA, alpha=.35))
        seta(ax, B[:, 0], AZ, "$b_1$"); seta(ax, B[:, 1], VM, "$b_2$")
        ax.set_xlim(-5, 10.5); ax.set_ylim(-4, 10.5); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(tit, fontsize=10)
    salvar(fig, "fig_7_1_bases_reticulado")


# Figura 7.2 — regiões de decisão do arredondamento de Babai
def fig_7_2():
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.2))
    g = np.linspace(-5, 5, 500)
    X, Y = np.meshgrid(g, g)
    T = np.stack([X.ravel(), Y.ravel()])
    alvo = np.array([1.3, 3.1])
    for ax, B, tit in [(axs[0], BOA, "base boa: regiões compactas"),
                       (axs[1], RUIM, "base ruim: regiões finas e longas")]:
        Z = np.round(np.linalg.solve(B, T))
        cor = ((Z[0] * 7 + Z[1] * 13) % 11).reshape(X.shape)
        ax.imshow(cor, extent=(-5, 5, -5, 5), origin="lower", cmap="tab20", alpha=.55)
        pts = pontos_reticulado(BOA, 5)
        ax.scatter(pts[:, 0], pts[:, 1], s=12, color="k")
        v = B @ np.round(np.linalg.solve(B, alvo))
        ax.plot(*alvo, "*", ms=15, color="gold", mec="k")
        ax.plot(*v, "s", ms=10, color=VM, mec="k")
        ax.set_xlim(-5, 5); ax.set_ylim(-5, 5); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(tit, fontsize=10)
    axs[0].text(-4.8, -4.7, "estrela: alvo; quadrado: resposta de Babai", fontsize=8.5,
                bbox=dict(fc="white", ec="none", alpha=.8))
    salvar(fig, "fig_7_2_regioes_babai")


# Figura 8.1 — decifração da cifra de Regev
def fig_8_1():
    regev = Regev()
    q = regev.q
    bits = np.random.default_rng(3).integers(0, 2, 1000)
    brutos = np.array([regev.bruto(regev.cifrar(int(m))) for m in bits])
    fig = plt.figure(figsize=(9, 3.8))
    ax = fig.add_subplot(1, 2, 1, projection="polar")
    ang = 2 * np.pi * brutos / q
    ax.scatter(ang[bits == 0], np.ones((bits == 0).sum()), s=8, color=AZ, label="bit 0")
    ax.scatter(ang[bits == 1], np.ones((bits == 1).sum()), s=8, color=LA, label="bit 1")
    ax.set_yticks([]); ax.set_xticks(np.pi * np.array([0, .5, 1, 1.5]))
    ax.set_xticklabels(["0", "$q/4$", "$q/2$", "$3q/4$"]); ax.set_theta_zero_location("E")
    ax.set_title("$v-\\langle u,s\\rangle$ em $\\mathbb{Z}_q$", fontsize=10)
    ax2 = fig.add_subplot(1, 2, 2)
    dist = np.where(bits == 0, (brutos + q // 2) % q - q // 2, brutos - q // 2)
    ax2.hist(dist[bits == 0], bins=30, color=AZ, alpha=.7, label="bit 0")
    ax2.hist(dist[bits == 1], bins=30, color=LA, alpha=.7, label="bit 1")
    ax2.set_xlabel("distância ao centro esperado (0 ou $q/2$)"); ax2.set_ylabel("contagem")
    ax2.set_title(f"erro acumulado $\\langle r,e\\rangle \\ll q/4 = {q / 4:.0f}$", fontsize=10)
    ax2.legend(frameon=False)
    salvar(fig, "fig_8_1_regev")


# Figura 9.1 — a SVD como geometria
def fig_9_1():
    rot = lambda t: np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    U, V = rot(0.5), rot(-0.3)
    A = U @ np.diag([3.5, 1.0]) @ V.T
    t = np.linspace(0, 2 * np.pi, 300)
    c = np.stack([np.cos(t), np.sin(t)])
    fig, axs = plt.subplots(1, 2, figsize=(9, 4))
    axs[0].plot(*c, color=AZ); seta(axs[0], V[:, 0], LA, "$v_1$"); seta(axs[0], V[:, 1], VM, "$v_2$")
    axs[0].set_title("círculo unitário", fontsize=10)
    e = A @ c
    axs[1].plot(*e, color=AZ); seta(axs[1], 3.5 * U[:, 0], LA, "$\\sigma_1 u_1$"); seta(axs[1], U[:, 1], VM, "$\\sigma_2 u_2$")
    axs[1].set_title("imagem por $A$: elipse com semi-eixos $\\sigma_1,\\sigma_2$", fontsize=10)
    axs[1].text(-3.6, -2.8, "$\\sigma_1 = 3{,}50$,  $\\sigma_2 = 1{,}00$")
    for ax in axs:
        ax.set_xlim(-4, 4); ax.set_ylim(-3, 3); ax.set_aspect("equal"); ax.axhline(0, color="#ddd", lw=.6); ax.axvline(0, color="#ddd", lw=.6)
        ax.set_xticks([]); ax.set_yticks([])
    salvar(fig, "fig_9_1_svd")


# Figura 10.1 — fases da QFT e picos
def fig_10_1():
    N = 16
    F = qft(N)
    psi = estado_periodico(N, 4, 1)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    im = axs[0].imshow(np.angle(F), cmap="twilight", vmin=-np.pi, vmax=np.pi)
    fig.colorbar(im, ax=axs[0], fraction=.046, ticks=[-np.pi, 0, np.pi]).ax.set_yticklabels(["$-\\pi$", "0", "$\\pi$"])
    axs[0].set_xlabel("$k$"); axs[0].set_ylabel("$j$")
    axs[0].set_title("fase de $F_{jk}=\\omega^{jk}/\\sqrt{N}$, $N=16$", fontsize=10)
    x = np.arange(N)
    axs[1].bar(x - .2, np.abs(psi) ** 2, width=.4, color=CI, label="$|\\psi_x|^2$ (período 4)")
    axs[1].bar(x + .2, np.abs(F @ psi) ** 2, width=.4, color=LA, label="$|(F\\psi)_y|^2$")
    axs[1].set_xticks(range(0, N, 2)); axs[1].legend(frameon=False, fontsize=9)
    axs[1].set_title("picos em múltiplos de $N/r=4$", fontsize=10)
    salvar(fig, "fig_10_1_qft")


# Figura 11.1 — PCA: subespaço principal, resíduo e espectro
def fig_11_1():
    rng = np.random.default_rng(1)
    t = rng.normal(size=300)
    D = np.column_stack([t * 2.0, t * 1.0]) + rng.normal(scale=.25, size=(300, 2))
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    ax = axs[0]
    ax.scatter(D[:, 0], D[:, 1], s=6, color=AZ, alpha=.6)
    v1 = np.array([2, 1]) / np.sqrt(5)
    ax.plot([-7 * v1[0], 7 * v1[0]], [-7 * v1[1], 7 * v1[1]], color=LA, lw=2)
    ax.text(5.2, 2.9, "$v_1$", color=LA, fontsize=12)
    anom = np.array([-2.5, 1.6])
    proj = (anom @ v1) * v1
    ax.plot(*anom, "o", color=VM, ms=8); ax.plot([anom[0], proj[0]], [anom[1], proj[1]], "--", color=VM)
    ax.text(anom[0] - 3.2, anom[1] + .5, "anomalia:\nresíduo grande", color=VM, fontsize=9)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("subespaço principal e resíduo", fontsize=10)
    X, _ = telemetria()
    _, S, _, _ = pca(X, 2)
    axs[1].semilogy(range(1, 7), S ** 2 / (S ** 2).sum(), "o-", color=AZ)
    axs[1].set_xlabel("componente"); axs[1].set_ylabel("$\\sigma_i^2/\\sum_j\\sigma_j^2$")
    axs[1].set_title("espectro (Código 12)", fontsize=10)
    salvar(fig, "fig_11_1_pca")


# Figura 12.1 — bolas l_inf e l_2 e o FGSM
def fig_12_1():
    w = np.array([1.0, 0.45])
    x = np.array([-0.55, -0.2])
    eps = 0.5
    fig, ax = plt.subplots(figsize=(5.5, 4.6))
    g = np.linspace(-1.6, 1.6, 2)
    ax.fill_between(g, -w[0] / w[1] * g, 3, color=VE, alpha=.08)
    ax.fill_between(g, -3, -w[0] / w[1] * g, color=VM, alpha=.08)
    ax.plot(g, -w[0] / w[1] * g, color="k", lw=1)
    ax.add_patch(Rectangle(x - eps, 2 * eps, 2 * eps, fill=False, ec=LA, lw=2))
    ax.add_patch(Circle(x, eps, fill=False, ec=AZ, lw=2))
    ax.plot(*x, "o", color="k")
    xa = x + eps * np.sign(w)
    seta(ax, xa - x, LA, origem=tuple(x))
    ax.plot(*xa, "o", color=LA)
    ax.text(xa[0] + .05, xa[1] - .02, "$x+\\varepsilon\\,\\mathrm{sign}(w)$", fontsize=10)
    xl2 = x + eps * w / np.linalg.norm(w)
    ax.plot(*xl2, "o", color=AZ)
    ax.text(x[0] - .25, x[1] - .12, "$x$", fontsize=11)
    ax.text(.45, 1.15, "$w^\\top x>0$: benigno", fontsize=9)
    ax.text(-1.5, -1.45, "$w^\\top x<0$: malicioso", fontsize=9)
    ax.text(-1.55, 1.42, "quadrado: bola $\\ell_\\infty$, ganho $\\varepsilon\\|w\\|_1$\n"
            "círculo: bola $\\ell_2$, ganho $\\varepsilon\\|w\\|_2$", fontsize=8.5, va="top")
    ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.6, 1.6); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    salvar(fig, "fig_12_1_fgsm_bolas")


if __name__ == "__main__":
    for f in [fig_2_1, fig_3_1, fig_4_1, fig_6_1, fig_7_1, fig_7_2, fig_8_1, fig_9_1, fig_10_1, fig_11_1, fig_12_1]:
        f()
