"""Confere que cada programa reproduz os resultados impressos no guia."""
import importlib
import pkgutil
from fractions import Fraction as Fr
from math import isclose

import numpy as np
import pytest

import codigos
from codigos.comum import escalonar_mod, ginv, gmul, inversa_mod, posto_mod, resolver_mod, sbox_aes
from codigos import (codigo_02_cifra_de_hill as hill, codigo_03_lfsr as lfsr,
                     codigo_04_aes_matrizes as aes, codigo_05_walsh_lat_ddt as walsh,
                     codigo_06_hamming_sindrome as ham, codigo_07_ggh_babai as ggh,
                     codigo_08_gram_schmidt_lll as lll, codigo_09_lwe_gauss as lwe,
                     codigo_10_negaciclica_ntt as ntt, codigo_11_qft_shor_grover as qft,
                     codigo_12_pca_autoencoder as pca, codigo_13_fgsm_lipschitz as adv)

PROGRAMAS = sorted(m.name for m in pkgutil.iter_modules(codigos.__path__) if m.name.startswith("codigo_"))


def test_sao_13_programas():
    assert len(PROGRAMAS) == 13


@pytest.mark.parametrize("nome", PROGRAMAS)
def test_cada_programa_roda(nome, capsys):
    importlib.import_module(f"codigos.{nome}").main()
    assert capsys.readouterr().out.strip()


# ---- Capítulos 1 a 3 -------------------------------------------------------
def test_codigo_01_posto_depende_do_corpo():
    A = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
    assert escalonar_mod(A, 2)[1] == [0, 1]
    assert escalonar_mod(A, 3)[1] == [0, 1, 2]
    assert resolver_mod(A, [1, 2, 0], 3) == [1, 0, 2]
    with pytest.raises(ValueError):
        resolver_mod(A, [1, 0, 0], 2)


def test_teorema_1_7_probabilidade_de_inversibilidade():
    rng = np.random.default_rng(0)
    n, ensaios = 8, 4000
    freq = sum(posto_mod(rng.integers(0, 2, (n, n)).tolist(), 2) == n for _ in range(ensaios)) / ensaios
    teorico = np.prod([1 - 2.0 ** -i for i in range(1, n + 1)])
    assert abs(freq - teorico) < 0.03 and isclose(teorico, 0.2899, abs_tol=1e-3)


def test_codigo_02_hill():
    K = np.array([[3, 3], [2, 5]])
    assert hill.cifrar(K, "HELP") == "HIAT"
    assert hill.cifrar(K, "TEXT") == "RGWL"                    # Exercício 3.1
    assert hill.ataque_texto_claro("HELP", "HIAT").tolist() == K.tolist()
    with pytest.raises(ValueError):                             # Exercício 3.2: det = 2
        hill.inv_mod_matriz2([[2, 4], [1, 3]], 26)


# ---- Capítulo 4 ------------------------------------------------------------
def test_codigo_03_lfsr():
    s = lfsr.lfsr([1, 0, 0, 1, 0], [1, 0, 0, 0, 0], 20)
    assert lfsr.recuperar_taps(s, 5) == [1, 0, 0, 1, 0]
    assert lfsr.periodo([1, 0, 0, 1, 0], [1, 0, 0, 0, 0]) == 31


def test_codigo_04_aes():
    sbox = sbox_aes()
    assert sbox[0x00] == 0x63 and sbox[0x53] == 0xED and sbox[0x01] == 0x7C
    assert gmul(0x57, 0x83) == 0xC1                             # exemplo do FIPS 197
    assert all(gmul(x, ginv(x)) == 1 for x in range(1, 256))
    assert aes.matmul_gf(aes.MC, aes.IMC) == [[int(i == j) for j in range(4)] for i in range(4)]
    assert aes.numero_de_ramificacao(aes.MC) == 5


def test_codigo_05_lat_ddt():
    sbox = sbox_aes()
    L = walsh.lat(sbox)
    assert np.abs(L[1:, 1:]).max() == 16
    assert walsh.ddt(sbox)[1:].max() == 4
    H = np.array([[1, 1], [1, -1]])
    H3 = np.kron(np.kron(H, H), H)
    assert (H3 @ H3 == 8 * np.eye(8)).all()                     # Exercício 4.3
    assert walsh.empilhamento([2 ** -4] * 3) == 2 ** -10


# ---- Capítulo 5 ------------------------------------------------------------
def test_codigo_06_hamming():
    assert not (ham.G @ ham.H.T % 2).any()
    c = ham.codificar([1, 0, 1, 1])
    for j in range(7):                                          # corrige qualquer erro único
        r = c.copy(); r[j] ^= 1
        corrigida, _, pos = ham.corrigir(r)
        assert pos == j and (corrigida == c).all()
    assert round(ham.log2_prange(3488, 2720, 64)) == 143        # Exercício 5.4


# ---- Capítulos 6 e 7 -------------------------------------------------------
def test_gram_schmidt_e_determinante():
    Bs, _ = lll.gram_schmidt([[3, 1], [2, 2]])                  # Exercício 6.1
    assert Bs[1] == [Fr(-2, 5), Fr(6, 5)]
    assert lll.dot(Bs[0], Bs[0]) * lll.dot(Bs[1], Bs[1]) == 16  # (6.4): (||b1*|| ||b2*||)² = det²


def test_codigo_07_ggh():
    V, U, W = ggh.chaves_ggh()
    assert round(np.linalg.det(U)) == 1
    c = ggh.cifrar(W, np.array([3, -7, 2]), np.array([2, -2, 2]))
    assert ggh.decifrar(V, W, c).tolist() == [3, -7, 2]
    assert ggh.decifrar(W, W, c).tolist() != [3, -7, 2]
    assert round(lll.numero_de_condicao(V.T), 1) == 1.3 and round(lll.numero_de_condicao(W.T)) == 1877  # Ex. 9.4


def test_codigo_08_lll():
    ruim = [[201, 37, -61], [1648, 297, -500], [-1210, -213, 367]]
    boa = lll.lll(ruim)
    assert lll.eh_lll_reduzida(boa)
    assert sorted(map(abs, sum(boa, []))) == [0] * 6 + [1] * 3  # Z^3 (vetores canônicos)
    assert round(lll.razao_hadamard(ruim), 4) == 0.0013 and isclose(lll.razao_hadamard(boa), 1)


# ---- Capítulo 8 ------------------------------------------------------------
def test_codigo_09_lwe():
    A, s, e = lwe.instancia()
    assert np.array_equal(lwe.ataque_gauss(A, A @ s % 97, 97), s)
    assert not np.array_equal(lwe.ataque_gauss(A, (A @ s + e) % 97, 97), s)
    regev = lwe.Regev()
    assert all(regev.decifrar(regev.cifrar(m)) == m for m in [0, 1] * 100)


def test_codigo_10_ntt():
    a = np.arange(1, 9)
    T, pontos = ntt.matriz_ntt(3, 8, 17)
    D = T @ ntt.negaciclica(a, 17) @ np.array(inversa_mod(T.tolist(), 17)) % 17
    assert np.count_nonzero(D - np.diag(np.diag(D))) == 0
    assert np.diag(D).tolist() == [int(np.polyval(a[::-1], w) % 17) for w in pontos]
    Ma, Mb = ntt.negaciclica([1, 2, 0, 0], 17), ntt.negaciclica([0, 1, 0, 0], 17)   # Exercício 8.1
    assert (Ma.T.tolist() == [[1, 2, 0, 0], [0, 1, 2, 0], [0, 0, 1, 2], [15, 0, 0, 1]])
    assert (Ma @ Mb % 17 == ntt.negaciclica([0, 1, 2, 0], 17)).all()
    assert ntt.ordem_mod(17, 3329) == 256                       # Exercício 8.4


# ---- Capítulos 9 e 10 ------------------------------------------------------
def test_fibonacci_por_diagonalizacao():                        # Exercício 9.1
    phi, psi = (1 + 5 ** 0.5) / 2, (1 - 5 ** 0.5) / 2
    F = np.linalg.matrix_power(np.array([[1, 1], [1, 0]]), 30)
    assert F[0, 1] == round((phi ** 30 - psi ** 30) / 5 ** 0.5) == 832040


def test_codigo_11_qft():
    F = qft.qft(16)
    assert np.allclose(F.conj().T @ F, np.eye(16))
    prob = np.abs(F @ qft.estado_periodico(16, 4, 1)) ** 2
    assert np.nonzero(prob > 1e-9)[0].tolist() == [0, 4, 8, 12]
    assert np.allclose(prob[[0, 4, 8, 12]], 0.25)               # Teorema 10.2: 1/r cada
    F4 = qft.qft(4)
    assert np.allclose(F4 @ F4, np.eye(4)[[0, 3, 2, 1]])        # Exercício 10.2: x -> -x mod 4
    U, orbita = qft.operador_shor_na_orbita(7, 15)
    assert orbita == [1, 7, 4, 13]
    autovalores = sorted(np.linalg.eigvals(U), key=np.angle)   # raízes 4as da unidade
    assert np.allclose(autovalores, sorted([1, 1j, -1, -1j], key=np.angle))
    assert qft.grover(1024, 3, 25)[3] ** 2 > 0.99


# ---- Capítulos 11 e 12 -----------------------------------------------------
def test_codigo_12_pca():
    X, rng = pca.telemetria()
    mu, S, Vt, Pk = pca.pca(X, 2)
    assert (S[:2] ** 2).sum() / (S ** 2).sum() > 0.99
    assert pca.residuo(X[0] + 1.5 * Vt[4], mu, Pk) > 5 * pca.residuo(X[0], mu, Pk)
    _, D = pca.treinar_autoencoder(X - mu, 2, rng)
    assert np.allclose(pca.cossenos_angulos_principais(D, Vt[:2].T), 1, atol=1e-3)
    assert round(pca.mahalanobis(np.ones(2), np.zeros(2), np.diag([4, 0.01])) ** 2, 2) == 100.25


def test_codigo_13_adversarial():
    rng = np.random.default_rng(0)
    w = rng.normal(size=50)
    eta = adv.fgsm_linear(w, 0.05)
    assert isclose(w @ eta, 0.05 * np.abs(w).sum())
    for _ in range(200):                                        # ninguém na bola l_inf ganha mais
        outro = rng.uniform(-0.05, 0.05, 50)
        assert w @ outro <= w @ eta + 1e-12
    assert isclose(adv.raio_certificado([2, 1.5, 3], 0.9), 0.1)
    ig = adv.gradientes_integrados(lambda z: np.array([z[1], z[0]]), np.array([2.0, 3.0]), np.zeros(2))
    assert np.allclose(ig, [3, 3]) and isclose(ig.sum(), 6)     # completude
