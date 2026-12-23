# Álgebra linear para criptografia, criptoanálise e defesa com IA

**De vetores e matrizes a reticulados, códigos corretores, criptoanálise linear, a transformada de Fourier quântica do algoritmo de Shor e a geometria das redes neurais.**

Guia de estudo didático em 12 capítulos, com teoria (definições, teoremas e provas), conexões diretas com a criptografia, **13 programas em Python executáveis e testados**, 11 figuras geradas por código e exercícios com respostas.

<p align="center">
  <img src="figuras/fig_7_2_regioes_babai.png" width="85%" alt="Regiões de decisão do algoritmo de Babai com uma base boa e uma base ruim">
</p>

> ⚠️ **Código didático.** Feito para estudar a matemática, nunca para proteger dados reais.

---

## 📚 Índice

| # | Capítulo | Programa | Figura |
|---|---|---|---|
| 1 | [Vetores e espaços vetoriais](capitulos/01-vetores-e-espacos-vetoriais.md) — corpos, $\mathbb{F}_q^n$, peso de Hamming, paridade mascarada | — | — |
| 2 | [Matrizes e transformações lineares](capitulos/02-matrizes-e-transformacoes.md) — núcleo, posto, inversa sobre $\mathbb{Z}_n$ e $\mathbb{Z}$ | — | [2.1](figuras/fig_2_1_transformacao_linear.png) |
| 3 | [Sistemas lineares e eliminação gaussiana](capitulos/03-sistemas-lineares-e-eliminacao.md) — a cifra de Hill cai | [Código 1](codigos/codigo_01_eliminacao_gaussiana.py), [Código 2](codigos/codigo_02_cifra_de_hill.py) | [3.1](figuras/fig_3_1_eliminacao_gaussiana_f2.png) |
| 4 | [Álgebra linear na criptografia simétrica](capitulos/04-algebra-linear-na-criptografia-simetrica.md) — LFSR, matrizes do AES, Walsh e LAT | [Código 3](codigos/codigo_03_lfsr.py), [4](codigos/codigo_04_aes_matrizes.py), [5](codigos/codigo_05_walsh_lat_ddt.py) | [4.1](figuras/fig_4_1_lat_aes.png) |
| 5 | [Códigos lineares](capitulos/05-codigos-lineares.md) — síndrome, MDS, McEliece, HQC, Prange | [Código 6](codigos/codigo_06_hamming_sindrome.py) | — |
| 6 | [Produto interno e projeções](capitulos/06-produto-interno-e-projecoes.md) — Hölder, Gram–Schmidt, mínimos quadrados | — | [6.1](figuras/fig_6_1_projecao_minimos_quadrados.png) |
| 7 | [Reticulados](capitulos/07-reticulados.md) — SVP, CVP, Babai, GGH, LLL | [Código 7](codigos/codigo_07_ggh_babai.py), [Código 8](codigos/codigo_08_gram_schmidt_lll.py) | [7.1](figuras/fig_7_1_bases_reticulado.png), [7.2](figuras/fig_7_2_regioes_babai.png) |
| 8 | [LWE e a álgebra do ML-KEM](capitulos/08-lwe-e-ml-kem.md) — cifra de Regev, anéis negacíclicos, NTT | [Código 9](codigos/codigo_09_lwe_gauss.py), [Código 10](codigos/codigo_10_negaciclica_ntt.py) | [8.1](figuras/fig_8_1_regev.png) |
| 9 | [Autovalores, decomposição espectral e SVD](capitulos/09-autovalores-e-svd.md) | — | [9.1](figuras/fig_9_1_svd.png) |
| 10 | [A álgebra linear da computação quântica](capitulos/10-computacao-quantica.md) — QFT, Shor, Grover | [Código 11](codigos/codigo_11_qft_shor_grover.py) | [10.1](figuras/fig_10_1_qft.png) |
| 11 | [Redes neurais e detecção de anomalias](capitulos/11-redes-neurais-e-anomalias.md) — PCA, autoencoder linear, Mahalanobis | [Código 12](codigos/codigo_12_pca_autoencoder.py) | [11.1](figuras/fig_11_1_pca.png) |
| 12 | [A geometria dos ataques adversariais](capitulos/12-ataques-adversariais.md) — FGSM, Lipschitz, gradientes integrados | [Código 13](codigos/codigo_13_fgsm_lipschitz.py) | [12.1](figuras/fig_12_1_fgsm_bolas.png) |
| — | [Respostas dos exercícios](capitulos/respostas.md) · [Referências](capitulos/referencias.md) | | |

O guia completo em PDF está em [`docs/`](docs/Algebra_linear_para_criptografia_e_defesa_com_IA.pdf).

## 🗺️ Como o guia está organizado

```
Base               Aplicações                         Geometria e espectro           Fronteiras
──────────────     ──────────────────────────────     ──────────────────────────     ─────────────────────────────
1 Vetores     ─┬─► 4 Cripto simétrica (AES, LFSR)     6 Produto interno ──► 7 Reticulados ──► 8 LWE / ML-KEM
2 Matrizes     ├─► 5 Códigos (McEliece, HQC)                                9 Autovalores/SVD ─┬─► 10 Quântico (Shor, Grover)
3 Gauss       ─┘                                                                              └─► 11 IA e anomalias ──► 12 Adversarial
```

Os capítulos 1 a 3 trabalham ao mesmo tempo sobre os reais e sobre corpos finitos, porque essa é a diferença que mais confunde quem vem de um curso tradicional. **Pré-requisitos:** aritmética modular básica ($\mathbb{Z}_n$, inverso modular, corpos finitos). Cálculo diferencial ajuda no capítulo 11, mas não é indispensável.

## ▶️ Rodando

```bash
git clone https://github.com/ThaynanAndrey2/Linear_Algebra_for_Cryptography.git
cd Linear_Algebra_for_Cryptography
pip install -r requirements.txt

python -m codigos.codigo_02_cifra_de_hill     # qualquer um dos 13 programas
python -m pytest                              # 30 testes: resultados do guia e respostas dos exercícios
python -m figuras.gerar_figuras               # regenera as 11 figuras
```

Requer Python 3.10+ e `numpy` (e `matplotlib` só para as figuras).

## 🔎 Alguns resultados que você mesmo pode reproduzir

| Resultado | Onde |
|---|---|
| Quatro letras de texto conhecido bastam para recuperar a chave da cifra de Hill (`HELP` → `HIAT`) | Código 2 |
| 10 bits de saída revelam um LFSR de 5 estágios, cujo período é 31 | Código 3 |
| A S-box do AES tem correlação linear máxima $2^{-3}$ e probabilidade diferencial máxima $2^{-6}$; a MixColumns tem número de ramificação 5 | Códigos 4 e 5 |
| O ataque de Prange contra parâmetros do Classic McEliece custa cerca de $2^{143}$ tentativas | Código 6 |
| Babai decifra o GGH com a base boa e devolve lixo com a ruim (mesmo reticulado, $\det U=1$) | Código 7 |
| O LLL leva uma base com razão de Hadamard 0,0013 a $\mathbb{Z}^3$ (razão 1) | Código 8 |
| Sem erro, o LWE cai por eliminação gaussiana; com erro de $\pm2$, não | Código 9 |
| A NTT diagonaliza a matriz negacíclica, e os autovalores são o polinômio avaliado nas raízes de $x^n+1$ | Código 10 |
| A QFT de um estado de período 4 só tem picos em 0, 4, 8 e 12; $U_7$ módulo 15 tem autovalores $1, i, -1, -i$ | Código 11 |
| Um autoencoder linear treinado por gradiente aprende exatamente o subespaço da PCA | Código 12 |
| Mudar cada atributo em 5% basta para o FGSM trocar a classe de um modelo linear com 100 atributos | Código 13 |

## 📁 Estrutura

```
capitulos/   12 capítulos em Markdown, respostas e referências
codigos/     os 13 programas (comum.py reúne o Código 1 e a aritmética de GF(2^8))
figuras/     as 11 figuras e o script que as gera
tests/       30 testes que conferem os resultados do guia e as respostas
docs/        o guia original em PDF
```

## 📝 Notas sobre esta versão

- Os 13 programas foram reorganizados em módulos com funções reutilizáveis e um `main()` que imprime os mesmos resultados do guia. Alguns ganharam verificações extras: o número de ramificação da MixColumns, o período do LFSR, a detecção de sistemas incompatíveis (Exercício 3.4) e a cifra de Regev completa.
- **Correções em relação ao PDF:** o Exercício 7.4 e um parágrafo da Seção 7.5 citam o "Código 7", mas o LLL está no Código 8. Já o Exercício 9.4 cita o "Código 8", mas a resposta ($\kappa\approx1{,}3$ e $\approx1877$) corresponde às bases do Código 7, o que foi verificado numericamente. Os capítulos em Markdown já trazem a numeração corrigida.
- As figuras foram redesenhadas a partir do próprio código, então diferem visualmente das do PDF, mas mostram o mesmo conteúdo.

## Licença

Código sob licença MIT ([LICENSE](LICENSE)).
